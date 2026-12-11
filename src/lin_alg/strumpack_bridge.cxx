/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* STRUMPACK sparse (multifrontal) LU solver interface for the Open FUSION Toolkit
*----------------------------------------------------------------------------*/
#ifdef HAVE_STRUMPACK
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <memory>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "StrumpackSparseSolver.hpp"

using namespace strumpack;

/* Solver options used for a factorization */
struct options_t {
    int comp_type;
    int leaf_size;
    int max_rank;
    int min_sep_size;
    int verbose;
    double rel_tol;
    double abs_tol;
    bool operator==(const options_t& o) const {
        return comp_type == o.comp_type && leaf_size == o.leaf_size && max_rank == o.max_rank
            && min_sep_size == o.min_sep_size && verbose == o.verbose
            && rel_tol == o.rel_tol && abs_tol == o.abs_tol;
    }
};

/* Factorization and the matrix size/options it was computed with */
struct factors_t {
    std::unique_ptr<SparseSolver<double,int>> sp;
    int n = 0;
    int nnz = 0;
    options_t opts = {};
    bool symm = false; /* EXPERIMENTAL: pattern structurally symmetric (checked once at the full setup) */
};

/* EXPERIMENTAL (mugtok_cleanup): OFT_STRUMPACK_NO_MATCHING=1 turns off MC64 matching/scaling. Each value update then
   skips apply_matching, and with a structurally symmetric pattern also symmetrize_sparsity (~4.6 s of serial work per
   refactorization on the MUG SPARC matrix). Less robust pivoting: STRUMPACK pivots only within fronts. */
static bool no_matching() {
    const char *e = std::getenv("OFT_STRUMPACK_NO_MATCHING");
    return e && e[0] == '1';
}

/* Is the CSR pattern structurally symmetric? (columns sorted per row; unsorted rows only give false negatives) */
static bool pattern_symmetric(int n, const int *rowptr, const int *colind) {
    bool symm = true;
#pragma omp parallel for reduction(&&:symm)
    for ( int i = 0; i < n; i++ ) {
        for ( int k = rowptr[i]; k < rowptr[i+1]; k++ ) {
            const int j = colind[k];
            if ( !std::binary_search(colind + rowptr[j], colind + rowptr[j+1], i) ) { symm = false; break; }
        }
    }
    return symm;
}

/* Create a new solver in f and apply options, returns false for invalid options */
static bool setup_solver(factors_t *f, const options_t& o) {
    CompressionType comp;
    if ( o.comp_type == 0 || o.comp_type == -1 ) {
        comp = CompressionType::NONE;
    } else if ( o.comp_type == 1 ) {
        comp = CompressionType::HSS;
    } else if ( o.comp_type == 2 ) {
        comp = CompressionType::BLR;
    } else {
        std::cerr << "Invalid comp_type=" << o.comp_type << " passed to oft_strumpack_sparse_c()" << std::endl;
        return false;
    }
    f->sp.reset(new SparseSolver<double,int>(o.verbose != 0));
    SPOptions<double>& opts = f->sp->options();
    opts.set_compression(comp);
    if ( o.rel_tol > 0.0 ) opts.set_compression_rel_tol(o.rel_tol);
    if ( o.abs_tol > 0.0 ) opts.set_compression_abs_tol(o.abs_tol);
    if ( o.leaf_size > 0 ) opts.set_compression_leaf_size(o.leaf_size);
    if ( o.max_rank > 0 ) {
        opts.HSS_options().set_max_rank(o.max_rank);
        opts.BLR_options().set_max_rank(o.max_rank);
    }
    if ( o.min_sep_size > 0 ) opts.set_compression_min_sep_size(o.min_sep_size);
    /* Single application of the (approximate) factorization, no outer iterative solver */
    opts.set_Krylov_solver(KrylovSolver::DIRECT);
    if ( no_matching() ) opts.set_matching(MatchingJob::NONE);
    f->opts = o;
    return true;
}

/*
* Compute matching, scaling and fill-reducing ordering for a new matrix.
*
* STRUMPACK pads the (matching-permuted) matrix to a symmetric non-zero pattern by
* appending the missing entries inside an OpenMP critical section, so with multiple
* threads the order of each row depends on thread scheduling. The graph passed to
* METIS then differs between runs, giving a different ordering and pivot sequence on
* every factorization. For indefinite matrices that need off-diagonal pivoting this
* occasionally yields a much less accurate factorization. This step is (almost) all
* serial, so run it with a single thread to keep the ordering deterministic.
*/
static ReturnCode reorder_serial(SparseSolver<double,int>& sp) {
#ifdef _OPENMP
    const int nthreads = omp_get_max_threads();
    omp_set_num_threads(1);
    ReturnCode ierr;
    try {
        ierr = sp.reorder();
    } catch (...) {
        omp_set_num_threads(nthreads);
        throw;
    }
    omp_set_num_threads(nthreads);
    return ierr;
#else
    return sp.reorder();
#endif
}

extern "C" void
oft_strumpack_sparse_c(int iopt, int n, int nnz, int nrhs,
                       double *values, int *colind, int *rowptr,
                       double *b, int ldb,
                       factors_t **f_factors,
                       int comp_type, double rel_tol, double abs_tol,
                       int leaf_size, int max_rank, int min_sep_size,
                       int verbose, int *info)
/*
* This routine can be called from Fortran.
*
* iopt (input) int
*      Specifies the operation:
*      = 1, performs reordering and LU decomposition for the first time
*      = 2, performs solve using existing factorization
*      = 3, refactor matrix with the same non-zero pattern (reuses the existing
*           reordering and MC64 matching/scaling, a full factorization is
*           performed instead if the solver options have changed)
*      = 4, free all the storage in the end
*
* values, colind, rowptr (input)
*      Matrix in CSR format with 0-based indices (copied by STRUMPACK)
*
* comp_type (input) int
*      Compression type for frontal matrices: 0 -> none, 1 -> HSS,
*      2 -> BLR, -1 -> STRUMPACK default (none)
*
* rel_tol, abs_tol, leaf_size, max_rank, min_sep_size (input)
*      Compression options, values <= 0 select the STRUMPACK default
*
* f_factors (input/output) ptr*
*      If iopt == 1, it is an output and contains the pointer pointing to
*                    the structure of the factored matrices.
*      Otherwise, it it an input.
*
*/
{
    const options_t o = {comp_type, leaf_size, max_rank, min_sep_size, verbose, rel_tol, abs_tol};
    *info = 0;
    try {
        if ( iopt == 1 || iopt == 3 ) { /* LU decomposition */
            if ( !*f_factors ) *f_factors = new factors_t;
            factors_t *f = *f_factors;
            const bool full = ( iopt == 1 ) || !f->sp || !( f->opts == o );
            /* EXPERIMENTAL (mugtok_cleanup debug timing): wall time of the setup/value update and the factorization */
            auto t_up0 = std::chrono::steady_clock::now();
            if ( full ) {
                if ( !setup_solver(f, o) ) {
                    f->sp.reset();
                    *info = -1;
                    return;
                }
                f->symm = pattern_symmetric(n, rowptr, colind); /* matching (when on) clears it inside STRUMPACK */
                if ( o.verbose ) std::cout << "# OFT-STRUMPACK: matching " << ( no_matching() ? "OFF" : "on" )
                                           << ", symmetric pattern passed: " << ( f->symm ? "yes" : "no" ) << std::endl;
                f->sp->set_csr_matrix(n, rowptr, colind, values, f->symm);
                f->n = n;
                f->nnz = nnz;
                ReturnCode ierr = reorder_serial(*f->sp);
                if ( ierr != ReturnCode::SUCCESS ) {
                    std::cerr << "STRUMPACK reordering failed: " << ierr << std::endl;
                    f->sp.reset();
                    *info = 1;
                    return;
                }
            } else {
                /* STRUMPACK does not report a changed non-zero pattern, so check size here */
                if ( n != f->n || nnz != f->nnz ) {
                    std::cerr << "Matrix size changed on refactor in oft_strumpack_sparse_c()" << std::endl;
                    *info = -1;
                    return;
                }
                f->sp->update_matrix_values(n, rowptr, colind, values, f->symm);
            }
            auto t_up1 = std::chrono::steady_clock::now();
            ReturnCode ierr = f->sp->factor();
            auto t_up2 = std::chrono::steady_clock::now();
            if ( o.verbose ) {
                std::cout << "# OFT-STRUMPACK timing: " << ( full ? "set_csr_matrix+reorder" : "update_matrix_values" ) << " = "
                          << std::chrono::duration<double>(t_up1 - t_up0).count() << " s, factor() = "
                          << std::chrono::duration<double>(t_up2 - t_up1).count() << " s" << std::endl;
            }
            if ( ierr != ReturnCode::SUCCESS ) {
                std::cerr << "STRUMPACK factorization failed: " << ierr << std::endl;
                *info = 1;
            }
        } else if ( iopt == 2 ) { /* Solve */
            factors_t *f = *f_factors;
            if ( !f || !f->sp ) {
                std::cerr << "Solve requested before factorization in oft_strumpack_sparse_c()" << std::endl;
                *info = -1;
                return;
            }
            if ( n != f->n ) {
                std::cerr << "Matrix size changed since factorization in oft_strumpack_sparse_c()" << std::endl;
                *info = -1;
                return;
            }
            /* Solve the system A*X=B, overwriting B with X (RHS copy required) */
            std::vector<double> rhs(b, b + (size_t)ldb*nrhs);
            ReturnCode ierr = f->sp->solve(nrhs, rhs.data(), ldb, b, ldb);
            if ( ierr != ReturnCode::SUCCESS ) {
                std::cerr << "STRUMPACK solve failed: " << ierr << std::endl;
                *info = 1;
            }
        } else if ( iopt == 4 ) { /* Free storage */
            delete *f_factors;
            *f_factors = nullptr;
        } else {
            std::cerr << "Invalid iopt=" << iopt << " passed to oft_strumpack_sparse_c()" << std::endl;
            *info = -1;
        }
    } catch (std::exception& e) {
        std::cerr << "STRUMPACK operation (iopt=" << iopt << ") failed: " << e.what() << std::endl;
        if ( *f_factors && iopt != 2 ) (*f_factors)->sp.reset();
        *info = 1;
    } catch (...) {
        std::cerr << "STRUMPACK operation (iopt=" << iopt << ") failed: unknown exception" << std::endl;
        if ( *f_factors && iopt != 2 ) (*f_factors)->sp.reset();
        *info = 1;
    }
}
#endif
