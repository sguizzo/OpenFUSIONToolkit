MODULE mugtok_td
USE oft_base
USE oft_io, ONLY: hdf5_read, xdmf_plot_file, oft_file_exist
USE oft_quadrature, ONLY: oft_quad_type
USE oft_mesh_type, ONLY: oft_bmesh, cell_is_curved
USE multigrid, ONLY: multigrid_mesh
USE oft_gauss_quadrature, ONLY: set_quad_1d
!
USE oft_la_base, ONLY: oft_vector, oft_matrix, oft_graph, oft_graph_ptr, map_list
USE oft_deriv_matrices, ONLY: oft_noop_matrix, oft_mf_matrix
USE oft_solver_base, ONLY: oft_solver
USE oft_native_solvers, ONLY: oft_nksolver, oft_native_gmres_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre, create_bjacobi_pre, create_native_pre
USE oft_lu, ONLY: oft_lusolver
USE oft_la_utils, ONLY: create_matrix, graph_add_dense_blocks, create_vector, create_dense_graph, create_local_stitch
USE oft_native_la, ONLY: oft_native_matrix, native_matrix_cast
USE oft_la_base, ONLY: oft_map
!
USE fem_composite, ONLY: oft_fem_comp_type, fem_graph_create
USE fem_utils, ONLY: fem_dirichlet_diag, fem_dirichlet_vec
USE oft_lag_basis, ONLY: oft_scalar_bfem, oft_blag_eval, oft_blag_geval, oft_blag_npos
USE oft_blag_operators, ONLY: oft_blag_vproject, oft_blag_getmop, oft_lag_bginterp
USE mhd_utils, ONLY: mu0, proton_mass, elec_charge
USE oft_gs, ONLY: gs_epsilon, gs_equil, gs_factory, gs_update_bounds, gs_test_bounds, flux_func, build_dels
USE oft_gs_td, ONLY: oft_tmaker_td_mfop, build_vac_op, apply_rhs
USE oft_mesh_local_util, ONLY: mesh_local_findedge
USE xmhd_2d, ONLY: oft_xmhd_2d_sim, build_approx_jacobian, xmhd_2d_freeze_eta_temp, xmhd_2d_floor_update
USE oft_stitching, ONLY: seam_list, oft_seam
IMPLICIT NONE
#include "local.h"
#if !defined(TDIFF_RST_LEN)
#define TDIFF_RST_LEN 5
#endif
PRIVATE
!> L2-projected poloidal gradient of F (dF/dR, dF/dZ); helper used by the C wrapper for output
PUBLIC :: compute_gradf

!-----------------------------------------------------------------------------------------
!> Combined MUG and TokaMaker time-dependent simulation object,
!> which allows simultaneous evolution of plasma, solid, and flowing conductor regions
!-----------------------------------------------------------------------------------------
TYPE, public :: oft_mugtok_td
CLASS(oft_vector), POINTER :: u => NULL() !< Current solution vector
CLASS(oft_vector), POINTER :: rhs => NULL() !< Temporary RHS vector
CLASS(oft_vector), POINTER :: tmp => NULL() !< Temporary storage vector
CLASS(oft_vector), POINTER :: aug_vec => NULL() !<  Augmented vector template (fields + coil currents)
TYPE(oft_tmaker_td_mfop), POINTER :: tkmr => NULL() !< TokaMaker time-dependent simulation object
TYPE(oft_xmhd_2d_sim), POINTER :: mug => NULL() !< MUG time-dependent simulation object
TYPE(oft_mf_matrix), POINTER :: mfmat => NULL() !< Matrix free Jacobian operator
TYPE(oft_mugtok_td_mfop), POINTER :: nlfun => NULL() ! !< Time-advance operator 
TYPE(oft_native_gmres_solver), POINTER :: mf_solver => NULL() !< Outer linear solver
CLASS(oft_solver), POINTER :: pre => NULL() !< Preconditioner for the approximate Jacobian (complete LU, or per-field block-Jacobi/LU in MHD-plasma mode)
TYPE(oft_nksolver) :: nksolver !< Newton-Krylov solver for time-advance
TYPE(oft_fem_comp_type), POINTER :: fe_rep => NULL() !< Finite element representation for solution fields (without coil currents)
LOGICAL :: pm = .TRUE.
LOGICAL :: save_rst = .FALSE. !< If true, write restart files ('mugtok_NNNNN.rst') for plotting
INTEGER(i4) :: rst_freq = 1 !< Restart-file output frequency (in steps)
INTEGER(i4) :: rst_count = 0 !< Completed-step counter (used as the restart-file index)
LOGICAL :: rst0_pending = .FALSE. !< The initial restart file (mugtok_00000.rst) is written at the start of the first step, after the caller has set the initial n and T (setup leaves defaults); cleared by restart
LOGICAL, ALLOCATABLE, DIMENSION(:) :: plasma_flag !< True for DOFs in or on the border of region 1 (the plasma)
INTEGER(i4) :: F0_node = 0 !< Index of the first plasma_flag=.TRUE. DOF, used to evolve F0 (0 if none)
LOGICAL :: hyper_visc = .FALSE. !< Hyperviscosity in the MHD plasma (xmhd_2d hyper_visc): set before setup/setup_mhd, which then creates the auxiliary W fields; the coefficient mug%nu4 is set after setup
LOGICAL :: ohmic = .FALSE. !< Ohmic heating in the MHD plasma (xmhd_2d ohmic): set before setup_mhd, which then creates the auxiliary J_phi field. Switching mug%ohmic on later in a run without it aborts
INTEGER(i4) :: coil_ind = 8 !< Block index of the coil currents in the augmented vector (fe_rep%nfields+1, set in setup)
REAL(r8) :: f_scale_prev = 1.d0 !< FF' scale (tkmr%f_scale) from previous timestep
CLASS(flux_func), POINTER :: I_prev => NULL() !< FF' profile (gs_equil%I) from previous timestep
LOGICAL :: mhd_plasma = .FALSE. !< True when the plasma (region 1) is evolved with MHD (set by setup_mhd)
INTEGER(i4) :: pre_freq = 1 !< Rebuild the approximate Jacobian and refactor the preconditioner every pre_freq steps (also on the first step, on any dt change, on request via pre_force_update, and before retrying a failed Newton solve with a stale preconditioner)
LOGICAL :: pre_built = .FALSE. !< The preconditioner has been built at least once. The first step always builds it; only that first factorization does the LU symbolic analysis (the Jacobian's sparsity pattern is fixed), later rebuilds refactor numerically (MUMPS job 2 instead of 4)
LOGICAL :: pre_force_update = .FALSE. !< Force a Jacobian/preconditioner rebuild on the next step (set by the caller after changing physics coefficients, e.g. nu, m_i, kappa); cleared by the rebuild. Only matters with pre_freq > 1
INTEGER(i4) :: pre_age = 0 !< Number of steps since the approximate Jacobian/preconditioner was last rebuilt
LOGICAL :: pre_rebuilt = .FALSE. !< Output of step: the accepted step started with (or was retried with) a freshly rebuilt preconditioner; used by the drivers' adaptive dt controller (mug_dt_control) to keep steps with an aging LU out of its GMRES history
LOGICAL :: lu_reduce_pinned = .FALSE. !< Full-LU preconditioner on the unpinned unknowns only (mugtok_pinned_lu): rows of the approximate Jacobian that hold only their diagonal (Dirichlet-pinned DOFs: velocities/n/T/W outside the MHD region, v_phi without toroidal flow, ...) are solved directly and left out of the factorization; exact, same preconditioner as the full LU. Set before setup_mhd
LOGICAL :: lu_symm_pattern = .FALSE. !< With lu_reduce_pinned: pad the reduced matrix to a structurally symmetric pattern (explicit zeros at the missing transpose positions, ~6% more entries on the SPARC VDE: the J_phi block mask is unsymmetric). Lets STRUMPACK skip its per-update symmetrize_sparsity; exact (same values). Set before setup_mhd
CHARACTER(LEN=OFT_PATH_SLEN) :: lu_dump_file = '' !< With lu_reduce_pinned: write the reduced matrix of the first factorization to this Matrix Market file (debug/benchmark; empty = off). Set before setup_mhd
CLASS(oft_solver), POINTER :: lu => NULL() !< The LU solver itself (self%pre, or the inner solver of the pinned-DOF reduction): set its package here
INTEGER(i4) :: nl_noise_test = 0 !< DIAGNOSTIC: after each of the first nl_noise_test converged steps, re-evaluate the Newton residual F = A(u) - rhs at the converged u and at u*(1 + eps*r) (r uniform in [-1,1]) for eps = 0, 1e-15 ... 1e-9, and print |F(u+du) - F(u)| per field block. Noise in F shows as a change that stays near |F| independent of eps; a smooth F gives a change proportional to eps. Costs 8 residual evaluations per tested step; 0 = off
LOGICAL :: use_full_lu = .TRUE. !< In MHD-plasma mode, use a complete LU of the coupled Jacobian (default) instead of per-field block-Jacobi (one LU per field block; less memory, poorer linear convergence in the stiff near-ideal regime). Set before setup_mhd
REAL(r8) :: lin_rtol = 1.d-14 !< Relative tolerance of the linear (GMRES) solve inside Newton: it stops when |r| < lin_tol (absolute) or |r|/|r0| < lin_rtol, whichever comes first (inexact Newton). The default leaves only the absolute tolerance active; e.g. 1e-6 lets an inexact preconditioner (spatial block-Jacobi) stop once the linear residual is a small fraction of the current |F|. Set before calling setup_mhd

contains
    !> Setup time-dependent simulation (Grad-Shafranov plasma + MHD conductors)
    procedure :: setup => setup_mugtok_td
    !> Setup time-dependent simulation with the plasma (region 1) evolved as a compressible MHD region
    procedure :: setup_mhd => setup_mugtok_mhd_td
    !> Delete time-dependent simulation
    procedure :: delete => delete_mugtok_td
    !> Take a timestep
    procedure :: step => step_mugtok_td
    !> Restore the state from an rst file to resume a run
    procedure :: restart => mugtok_rst_restore
    !> Set the I-coil currents in the solution, keeping the total poloidal flux (plasma + coil) unchanged
    procedure :: set_coils => mugtok_set_coil_currents
    !> Plot from rst files
    procedure :: plot => mugtok_td_plot
END TYPE oft_mugtok_td

!---------------------------------------------------------
!> Combined MUG and TokaMaker time-advance operator
!---------------------------------------------------------
type, extends(oft_noop_matrix) ::oft_mugtok_td_mfop
    real(r8) :: dt = 1.E-3 !< Time step size [s]
    CLASS(oft_matrix), POINTER :: jac_op => NULL() !<Approximate Jacobian operator for preconditioning
    TYPE(oft_mugtok_td), pointer :: parent_sim => NULL() !< Pointer to parent simulation object for access to parameters
contains
    !> Apply the nonlinear function
    procedure :: apply_real => nlfun_apply
    !> Delete time-advance operator
    procedure :: delete => delete_mfop
end type oft_mugtok_td_mfop

!---------------------------------------------------------------------------
!> LU preconditioner on the unpinned unknowns only. Rows of the matrix A that hold only their diagonal d_p
!! (pinned DOFs, found from the values at the first update) are solved as x_p = g_p/d_p; the rest is the
!! reduced system A_ff x_f = g_f - A_fp x_p, factorized by an inner LU solver. Equivalent to the LU of A.
!! Later updates check that those rows are still diagonal-only and redo the reduction otherwise.
!---------------------------------------------------------------------------
TYPE, EXTENDS(oft_solver) :: mugtok_pinned_lu
  CLASS(oft_solver), POINTER :: inner => NULL() !< LU solver of the reduced system
  CLASS(oft_matrix), POINTER :: rA => NULL() !< Reduced matrix (unpinned rows and columns)
  CLASS(oft_vector), POINTER :: ru => NULL(), rg => NULL() !< Reduced solution / right-hand side
  TYPE(oft_seam), POINTER :: rstitch => NULL() !< Local stitching of the reduced vectors
  TYPE(oft_map), POINTER :: rmap => NULL() !< Map of the reduced vectors
  INTEGER(i4) :: n = 0 !< Size of the full system
  INTEGER(i4) :: nred = 0 !< Size of the reduced system
  INTEGER(i4) :: npin_corr = 0 !< Applications with a nonzero pinned right-hand side (column correction done)
  LOGICAL :: symm_pattern = .FALSE. !< Pad the reduced pattern to structural symmetry (zeros where only the transpose exists)
  CHARACTER(LEN=OFT_PATH_SLEN) :: dump_file = '' !< Write the reduced matrix to this Matrix Market file once (empty = off)
  INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:) :: rkr => NULL(), rlc => NULL() !< Reduced CSR structure (only while building)
  INTEGER(i4), ALLOCATABLE :: ifree(:) !< Full index of each reduced unknown
  INTEGER(i4), ALLOCATABLE :: fmap(:) !< Reduced index of each full unknown (0 = pinned)
  INTEGER(i4), ALLOCATABLE :: ipin(:) !< Full indices of the pinned unknowns
  INTEGER(i4), ALLOCATABLE :: kdiag(:) !< Position of each pinned unknown's diagonal in the full matrix values
  INTEGER(i4), ALLOCATABLE :: gidx(:) !< Position in the full matrix values of each reduced matrix entry (0 = symmetry padding, value 0)
CONTAINS
  PROCEDURE :: apply => pinned_lu_apply
  PROCEDURE :: update => pinned_lu_update
  PROCEDURE :: delete => pinned_lu_delete
END TYPE mugtok_pinned_lu

TYPE(oft_mugtok_td), POINTER :: current_sim => NULL() !<Current mug/tokamaker simulation object
!---Per-step wall-clock timers [s] (reset at the start of each step, printed as the "Step timing" line)
INTEGER(i4), PARAMETER :: ntm = 12
INTEGER(i4), PARAMETER :: tm_tkupd=1, tm_jac=2, tm_lu=3, tm_rhs=4, tm_newton=5, tm_res_tk=6, tm_res_vac=7, &
  tm_res_mug=8, tm_res_f=9, tm_res=10, tm_post=11, tm_rst=12
REAL(r8) :: tm(ntm) = 0.d0 !< Accumulated wall time per category in the current step
INTEGER(i4) :: n_res = 0 !< Residual (nlfun_apply) evaluations in the current step
CLASS(oft_bmesh), POINTER, PUBLIC :: mesh => NULL() !< Pointer to FE mesh
CLASS(oft_scalar_bfem), POINTER :: lag_rep => NULL()!< Pointer to single field FE representation 

CONTAINS

!---------------------------------------------------------
!> Setup combined MUG and TokaMaker simulation object
!---------------------------------------------------------
subroutine setup_mugtok_td(self, equil, dt,lin_tol,nl_tol, mhd_flag, dens_reg, visc_reg, eta_reg, incomp, toroidal_flow)
CLASS(oft_mugtok_td), INTENT(inout), TARGET :: self !< Simulation object to be setup
TYPE(gs_equil), INTENT(inout), TARGET :: equil !< Tokamaker equilibrium object
REAL(8), INTENT(in) :: dt !< Desired timestep [s]
REAL(8), INTENT(in) :: lin_tol !< Linear solver tolerance
REAL(8), INTENT(in) :: nl_tol !< Non-linear solver tolerance
LOGICAL, INTENT(in) :: mhd_flag(:) !< True for regions where MHD should be used, false for TokaMaker
REAL(8), INTENT(in) :: dens_reg(:) !< Density [kg/m^3] in each region [unused where mhd_flag is false]
REAL(8), INTENT(in) :: visc_reg(:) !< Viscosity [m^2/s] in each region [unused where mhd_flag is false]
REAL(8), INTENT(in), optional :: eta_reg(:,:)!< Electrical resistivity [in plane, out of plane], in units of mu0, in each region. Defaults to TokaMaker region resistivites
LOGICAL, INTENT(in), optional :: incomp !< If true, use incompressible MHD model (false currently not supported)
LOGICAL, INTENT(in), optional :: toroidal_flow !< Allow toroidal (phi) flow in MHD regions 
CLASS(multigrid_mesh), POINTER :: mg_mesh 
LOGICAL :: tor_flow
INTEGER(i4) :: i,j,ierr
TYPE(oft_xmhd_2d_sim), POINTER :: mhd_sim
REAL(r8), POINTER, DIMENSION(:) :: tmp_arr, vals_out
TYPE(oft_graph_ptr), ALLOCATABLE :: graphs(:,:), fe_graphs(:,:), known_graphs(:)
INTEGER(i4) :: nkgraphs
TYPE(oft_graph), TARGET :: dense_graph, dense_graph7
type(oft_1d_int), pointer, dimension(:) :: bc_nodes, f0_nodes
integer(i4), allocatable :: dense_flag(:)
LOGICAL, ALLOCATABLE :: p_dir_set(:)
INTEGER(i4), POINTER, DIMENSION(:) :: cell_dofs, cell_dofs_p
type(seam_list), pointer, dimension(:) :: stitch_tmp
type(map_list), pointer, dimension(:) :: map_tmp
CLASS(oft_vector), pointer :: tmp_vec

!--Take mesh and single field FE reps from TokaMaker equilibrium
mesh => equil%device%mesh
lag_rep=>equil%device%fe_rep
mg_mesh => equil%device%ML_fe_rep%ml_mesh

!------------------------------------------------------------------------------
! Set up TokaMaker time-dependent object
!------------------------------------------------------------------------------
ALLOCATE(self%tkmr)
!--Build the diagnostic dels_full operator over the FULL mesh, before
!  masking the MHD regions below
IF(.NOT.ASSOCIATED(equil%device%dels_full)) &
    CALL build_dels(equil%device%dels_full, equil%device, "none")
equil%device%ignore_rmask = mhd_flag !ignore regions where MHD will be used

self%tkmr%dt=dt
CALL self%tkmr%setup(equil)
CALL build_vac_op(self%tkmr,self%tkmr%vac_op)

!--Current implementation only supports I coils, throw error if V coils present
IF(self%tkmr%gs_device%ncoils > 0)THEN
    DO i=1,self%tkmr%gs_device%ncoils
        IF(self%tkmr%gs_device%Rcoils(i) > 0.d0) &
            CALL oft_abort("V coils (Rcoils>0) are not supported; all coils must be prescribed I coils", &
                           "setup_mugtok_td", __FILE__)
    END DO
END IF

!------------------------------------------------------------------------------
! Set up MUG time-dependent object
!------------------------------------------------------------------------------
ALLOCATE(mhd_sim)
ALLOCATE(mhd_sim%ignore_rmask(mesh%nreg))
mhd_sim%ignore_rmask = .NOT. mhd_flag !ignore regions where MHD will not be used
ALLOCATE(mhd_sim%eta(mesh%nreg, 2))
ALLOCATE(mhd_sim%m_i(mesh%nreg))
ALLOCATE(mhd_sim%nu(mesh%nreg))
mhd_sim%m_i = dens_reg
mhd_sim%nu = visc_reg
IF(PRESENT(eta_reg)) THEN
   mhd_sim%eta = eta_reg
ELSE
  !Default to TokaMaker region resistivity if none are provided
  mhd_sim%eta(:,1) = self%tkmr%eta_reg 
  mhd_sim%eta(:,2) = self%tkmr%eta_reg
END IF

IF (PRESENT(incomp)) THEN
    mhd_sim%incomp = incomp
ELSE
    mhd_sim%incomp = .TRUE.
END IF
!Throw error if compressible, not currently supported/validated
IF (.NOT. mhd_sim%incomp) CALL oft_abort( &
    'Compressible flow (incomp=.FALSE.) is not currently supported; use incomp=.TRUE.', &
    'setup_mugtok_td', __FILE__)

tor_flow = .FALSE.
IF (PRESENT(toroidal_flow)) tor_flow = toroidal_flow
mhd_sim%cyl_flag = .TRUE.
mhd_sim%dt = dt
mhd_sim%den_scale = 1.d0
mhd_sim%vel_scale = 1.d0 !v in m/s on this (incompressible) path; vel_scale is only an option of setup_mugtok_mhd_td

mhd_sim%hyper_visc = self%hyper_visc
mhd_sim%ohmic = self%ohmic
CALL mhd_sim%setup(mg_mesh, lag_rep%order, fe_rep_in=lag_rep, evolve_vphi=tor_flow)

!------------------------------------------------------------------------------
! Set up plasma flag and F0 node
!------------------------------------------------------------------------------
! Flag DOFs that lie in (or on the border of) region 1, the plasma
ALLOCATE(self%plasma_flag(mhd_sim%fe_rep%fields(7)%fe%ne))
self%plasma_flag = .FALSE.
ALLOCATE(cell_dofs(lag_rep%nce))
DO i = 1, mesh%nc
    IF (mesh%reg(i) == 1) THEN
        CALL lag_rep%ncdofs(i, cell_dofs) ! By DOFs (order-2)
        DO j = 1, SIZE(cell_dofs)
            self%plasma_flag(cell_dofs(j)) = .TRUE.
        END DO
    END IF
END DO
DEALLOCATE(cell_dofs)
!---Index of the first plasma DOF, which will be used to evolve F0
self%F0_node = FINDLOC(self%plasma_flag, .TRUE., DIM=1)

!------------------------------------------------------------------------------
! Set boundary conditions in MUG solve
!------------------------------------------------------------------------------
IF (ASSOCIATED(mhd_sim%n_bc)) NULLIFY(mhd_sim%n_bc)
IF (ASSOCIATED(mhd_sim%velx_bc)) NULLIFY(mhd_sim%velx_bc)
IF (ASSOCIATED(mhd_sim%vely_bc)) NULLIFY(mhd_sim%vely_bc)
IF (ASSOCIATED(mhd_sim%velz_bc)) NULLIFY(mhd_sim%velz_bc)
IF (ASSOCIATED(mhd_sim%T_bc)) NULLIFY(mhd_sim%T_bc)
IF (ASSOCIATED(mhd_sim%psi_bc)) NULLIFY(mhd_sim%psi_bc)
IF (ASSOCIATED(mhd_sim%by_bc)) NULLIFY (mhd_sim%by_bc)

ALLOCATE(mhd_sim%n_bc(mhd_sim%fe_rep%fields(1)%fe%ne))
ALLOCATE(mhd_sim%velx_bc(mhd_sim%fe_rep%fields(2)%fe%ne))
ALLOCATE(mhd_sim%vely_bc(mhd_sim%fe_rep%fields(3)%fe%ne))
ALLOCATE(mhd_sim%velz_bc(mhd_sim%fe_rep%fields(4)%fe%ne))
ALLOCATE(mhd_sim%T_bc(mhd_sim%fe_rep%fields(5)%fe%ne))
ALLOCATE(mhd_sim%psi_bc(mhd_sim%fe_rep%fields(6)%fe%ne))
ALLOCATE(mhd_sim%by_bc(mhd_sim%fe_rep%fields(7)%fe%ne))

mhd_sim%psi_bc = .FALSE. 
mhd_sim%by_bc = .FALSE. 
mhd_sim%by_bc = mhd_sim%fe_rep%fields(7)%fe%be !F fixed on the outer mesh boundary (fixed TF current); clear mug%by_bc after setup for the natural condition
mhd_sim%velx_bc = .FALSE.
!Permit or restrict flow in toroidal direction
IF (tor_flow) THEN
  mhd_sim%vely_bc = .FALSE.
ELSE
  mhd_sim%vely_bc = .TRUE.
END IF
mhd_sim%velz_bc = .FALSE.
mhd_sim%n_bc = .TRUE.
mhd_sim%T_bc = .TRUE.


ALLOCATE(cell_dofs(lag_rep%nce))
ALLOCATE(cell_dofs_p(mhd_sim%fe_rep%fields(5)%fe%nce)) 
DO i = 1, mesh%nc
  call mhd_sim%fe_rep%fields(5)%fe%ncdofs(i,cell_dofs_p) ! pressure DOFs (order-1)
  call lag_rep%ncdofs(i,cell_dofs) ! velocity/psi/F DOFs
  DO j=1, SIZE(cell_dofs)
    IF (mhd_flag(mesh%reg(i))) THEN
      IF (.NOT. mhd_sim%incomp) mhd_sim%n_bc(cell_dofs(j)) = .FALSE. !Evolve density only in MHD regions (if not incompressible)
      ELSE
        mhd_sim%velx_bc(cell_dofs(j)) = .TRUE. !Pin velocity to 0 everywhere outside of MHD regions
        mhd_sim%vely_bc(cell_dofs(j)) = .TRUE.
        mhd_sim%velz_bc(cell_dofs(j)) = .TRUE.
      END IF
  END DO
  IF (mhd_flag(mesh%reg(i))) THEN
      DO j=1, SIZE(cell_dofs_p)
        mhd_sim%T_bc(cell_dofs_p(j)) = .FALSE. !Evolve pressure (or temperature) only in MHD regions
      END DO
  END IF
END DO

!If incompressible pin value of pressure at a single DOF in each MHD region to remove null space
IF (mhd_sim%incomp) THEN
    ALLOCATE(p_dir_set(mesh%nreg))
    p_dir_set = .FALSE.
    DO i=1, mesh%nc
        IF (mhd_flag(mesh%reg(i)) .AND. .NOT. p_dir_set(mesh%reg(i))) THEN
            call mhd_sim%fe_rep%fields(5)%fe%ncdofs(i,cell_dofs_p) 
            mhd_sim%T_bc(cell_dofs_p(1)) = .TRUE.
            p_dir_set(mesh%reg(i)) = .TRUE.
        END IF
    END DO
    DEALLOCATE(p_dir_set)
END IF
DEALLOCATE(cell_dofs, cell_dofs_p)

self%mug => mhd_sim

!------------------------------------------------------------------------------------
! Create solver fields, augmented with coil currents for compatibility with TokaMaker
!------------------------------------------------------------------------------------
self%fe_rep => self%mug%fe_rep
self%coil_ind = self%fe_rep%nfields + 1 !Coil currents follow the MUG fields in the augmented vector

!---Create augmented vector
IF (self%tkmr%gs_device%ncoils > 0) THEN
    ALLOCATE(stitch_tmp(self%coil_ind),map_tmp(self%coil_ind))
    DO i=1,self%fe_rep%nfields
        stitch_tmp(i)%s=>self%fe_rep%fields(i)%fe%linkage
        map_tmp(i)%m=>self%fe_rep%fields(i)%fe%map
    END DO
    stitch_tmp(self%coil_ind)%s=>self%tkmr%gs_device%coil_stitch
    map_tmp(self%coil_ind)%m=>self%tkmr%gs_device%coil_map
    CALL create_vector(self%aug_vec,stitch_tmp,map_tmp)
    DEALLOCATE(stitch_tmp,map_tmp)
    CALL self%aug_vec%new(self%u)
    CALL self%aug_vec%new(self%rhs)
    CALL self%aug_vec%new(self%tmp)
ELSE
    CALL self%fe_rep%vec_create(self%u)
    call self%fe_rep%vec_create(self%rhs)
    call self%fe_rep%vec_create(self%tmp)
END IF


!------------------------------------------------------------------------------
! Set initial field values
!------------------------------------------------------------------------------
CALL self%u%set(1.d0, 1)
CALL self%u%set(0.d0, 2)
CALL self%u%set(0.d0, 3)
CALL self%u%set(0.d0, 4)
CALL self%u%set(0.d0, 5)
CALL self%u%set(self%tkmr%gs_equil%I%f_offset, 7) !Set initial F to F0 value from TokaMaker equilibrium

!Initialize field 6 (plasma poloidal flux) and field 8 (coil currents) from the
!TokaMaker equilibrium, and populate MUG's vacuum flux (mug%psi_vac) from the coils.
NULLIFY(tmp_arr, vals_out)
CALL self%tkmr%gs_device%fe_rep%vec_create(tmp_vec)
CALL tmp_vec%add(0.d0,1.d0,self%tkmr%gs_equil%psi) ! tmp_vec = total poloidal flux
IF (self%tkmr%gs_device%ncoils > 0) THEN
    CALL self%u%get_local(vals_out,self%coil_ind)
    DO i=1,self%tkmr%gs_device%ncoils
        !---Subtract the coil (vacuum) flux, leaving the plasma poloidal flux for field 6
        CALL tmp_vec%add(1.d0,-self%tkmr%gs_equil%coil_currs(i),self%tkmr%gs_device%psi_coil(i)%f)
        vals_out(i)=self%tkmr%gs_equil%coil_currs(i)
    END DO
    CALL self%u%restore_local(vals_out,self%coil_ind)
    DEALLOCATE(vals_out)
END IF
CALL tmp_vec%get_local(tmp_arr)
CALL self%u%restore_local(tmp_arr,6)

CALL build_psi_vac(self, self%tkmr%gs_equil%coil_currs)

!---Free the scratch total-flux vector used to build the initial condition
CALL tmp_vec%delete
DEALLOCATE(tmp_vec)

!------------------------------------------------------------------------------
! Build the nonlinear function, approximate Jacobian, preconditioner and solvers
!------------------------------------------------------------------------------
CALL mugtok_finalize_setup(self, dt, lin_tol, nl_tol)
end subroutine setup_mugtok_td

!---------------------------------------------------------------------------
!> Build the nonlinear function object, approximate-Jacobian structure,
!! preconditioner and solvers. Shared by both setup entry points; the F0
!! dense-coupling block is included only when F0_node>0 (Grad-Shafranov plasma).
!---------------------------------------------------------------------------
subroutine mugtok_finalize_setup(self, dt, lin_tol, nl_tol)
class(oft_mugtok_td), intent(inout), target :: self !< Simulation object
real(r8), intent(in) :: dt !< Timestep [s]
real(r8), intent(in) :: lin_tol !< Linear solver tolerance
real(r8), intent(in) :: nl_tol !< Nonlinear solver tolerance
TYPE(oft_graph_ptr), ALLOCATABLE :: graphs(:,:), fe_graphs(:,:), known_graphs(:)
INTEGER(i4) :: nkgraphs, i, j
TYPE(oft_graph), TARGET :: dense_graph, dense_graph7
type(oft_1d_int), pointer, dimension(:) :: bc_nodes, f0_nodes
integer(i4), allocatable :: dense_flag(:)
class(oft_vector), pointer :: tmp_vec

ALLOCATE(self%nlfun)
self%nlfun%dt=dt
self%nlfun%parent_sim => self

!---Scratch vector in the TokaMaker (device) space, used as a template for the
!   coil dense-coupling graphs
CALL self%tkmr%gs_device%fe_rep%vec_create(tmp_vec)

!------------------------------------------------------------------------------
! Setup structure of approximate Jacobian matrix used for preconditioning
!------------------------------------------------------------------------------
IF(ALLOCATED(self%mug%jac_mask))THEN !Hyperviscosity: W fields couple only to their own velocity component
    CALL fem_graph_create(self%fe_rep, fe_graphs, known_graphs, nkgraphs, self%mug%jac_mask)
ELSE
    CALL fem_graph_create(self%fe_rep, fe_graphs, known_graphs, nkgraphs) !Setup graphs for base finite element fields
END IF

!Allocate overall matrix of graphs
IF (self%tkmr%gs_device%ncoils > 0) THEN
    ALLOCATE(graphs(self%fe_rep%nfields+1,self%fe_rep%nfields+1))
ELSE
    ALLOCATE(graphs(self%fe_rep%nfields,self%fe_rep%nfields))
END IF

!Populate graphs with the finite element graphs
DO i = 1, self%fe_rep%nfields
    DO j = 1, self%fe_rep%nfields
        IF(.NOT.ASSOCIATED(fe_graphs(i,j)%g))CYCLE !Block masked out (jac_mask)
        ALLOCATE(graphs(i,j)%g)
        graphs(i,j)%g%nnz=fe_graphs(i,j)%g%nnz
        graphs(i,j)%g%nr=fe_graphs(i,j)%g%nr
        graphs(i,j)%g%nrg=fe_graphs(i,j)%g%nrg
        graphs(i,j)%g%nc=fe_graphs(i,j)%g%nc
        graphs(i,j)%g%ncg=fe_graphs(i,j)%g%ncg
        graphs(i,j)%g%kr=>fe_graphs(i,j)%g%kr
        graphs(i,j)%g%lc=>fe_graphs(i,j)%g%lc
    END DO
END DO

! Add dense regions to psi(6,6) block for free-boundary
ALLOCATE(bc_nodes(1))
bc_nodes(1)%n = lag_rep%nbe
bc_nodes(1)%v => lag_rep%lbe
ALLOCATE(dense_flag(lag_rep%ne))
dense_flag = 0
dense_flag(bc_nodes(1)%v) = 1
CALL graph_add_dense_blocks(graphs(6,6)%g,dense_graph,dense_flag,bc_nodes)
NULLIFY(graphs(6,6)%g%kr,graphs(6,6)%g%lc)
graphs(6,6)%g%nnz=dense_graph%nnz
graphs(6,6)%g%kr=>dense_graph%kr
graphs(6,6)%g%lc=>dense_graph%lc
DEALLOCATE(dense_flag, bc_nodes)

!---Add F0 coupling to the F(7,7) block: every plasma DOF is coupled to the F0 node
IF(self%F0_node > 0)THEN
  ALLOCATE(f0_nodes(1))
  f0_nodes(1)%n = 1
  ALLOCATE(f0_nodes(1)%v(1))
  f0_nodes(1)%v(1) = self%F0_node
  ALLOCATE(dense_flag(lag_rep%ne))
  dense_flag = MERGE(1, 0, self%plasma_flag)
  CALL graph_add_dense_blocks(graphs(7,7)%g,dense_graph7,dense_flag,f0_nodes)
  NULLIFY(graphs(7,7)%g%kr,graphs(7,7)%g%lc)
  graphs(7,7)%g%nnz=dense_graph7%nnz
  graphs(7,7)%g%kr=>dense_graph7%kr
  graphs(7,7)%g%lc=>dense_graph7%lc
  DEALLOCATE(dense_flag, f0_nodes(1)%v)
  DEALLOCATE(f0_nodes)
END IF

!--- Add dense blocks for coil coupling if coils are present
IF(self%tkmr%gs_device%ncoils > 0)THEN
    CALL create_dense_graph(graphs(self%coil_ind,6)%g,self%tkmr%gs_device%coil_vec,tmp_vec)
    CALL create_dense_graph(graphs(6,self%coil_ind)%g,tmp_vec,self%tkmr%gs_device%coil_vec)
    CALL create_dense_graph(graphs(self%coil_ind,self%coil_ind)%g,self%tkmr%gs_device%coil_vec,self%tkmr%gs_device%coil_vec)
END IF

!Create jacobian matrix
CALL create_matrix(self%nlfun%jac_op,graphs,self%aug_vec,self%aug_vec)

DO i=1,nkgraphs
    DEALLOCATE(known_graphs(i)%g)
END DO
DEALLOCATE(graphs, known_graphs)
CALL tmp_vec%delete
DEALLOCATE(tmp_vec)
DEALLOCATE(fe_graphs)

!------------------------------------------------------------------------------
! Preconditioner for the approximate Jacobian (cf. xmhd_2d):
!  - MHD-plasma mode (default): per-field block-Jacobi with an LU factorization
!    of each field block. The monolithic LU of the coupled compressible system is
!    memory-hungry (dense free-boundary/coil blocks). Set use_full_lu=.TRUE. to
!    force a complete LU instead -- needed when the block preconditioner's linear
!    convergence is too poor in the stiff, near-ideal (low physical eta) regime.
!  - incompressible / Grad-Shafranov plasma: always a complete LU.
!------------------------------------------------------------------------------
IF(self%mhd_plasma .AND. .NOT.self%use_full_lu)THEN
    CALL create_bjacobi_pre(self%pre, -1) ! one LU block per field block
    self%lu=>self%pre
ELSE IF(self%lu_reduce_pinned)THEN
    IF(oft_env%nprocs>1)CALL oft_abort('lu_reduce_pinned needs a single MPI process','setup_mugtok_td',__FILE__)
    ALLOCATE(mugtok_pinned_lu::self%pre)
    SELECT TYPE(this=>self%pre)
      TYPE IS(mugtok_pinned_lu)
        CALL create_native_pre(this%inner, "lu")
        this%dump_file = self%lu_dump_file
        this%symm_pattern = self%lu_symm_pattern
        self%lu=>this%inner
    END SELECT
ELSE
    CALL create_native_pre(self%pre, "lu")
    self%lu=>self%pre
END IF
self%pre%A=>self%nlfun%jac_op

!------------------------------------------------------------------------------
! Setup matrix free solver
!------------------------------------------------------------------------------
ALLOCATE(self%mfmat)
CALL self%mfmat%setup(self%tmp,self%nlfun)

ALLOCATE(self%mf_solver)
self%mfmat%b0=1.d-3
self%mf_solver%A=>self%mfmat
self%mf_solver%its=250
self%mf_solver%nrits=40
self%mf_solver%atol=lin_tol
self%mf_solver%rtol=self%lin_rtol
self%mf_solver%itplot=1
oft_env%pm = self%pm
self%mf_solver%pm=oft_env%pm
self%mf_solver%pre=>self%pre
!------------------------------------------------------------------------------
! Setup Newton Solver
!------------------------------------------------------------------------------
self%nksolver%A=>self%nlfun
self%nksolver%J_inv=>self%mf_solver
self%nksolver%its=20
self%nksolver%atol=nl_tol
self%nksolver%rtol=1.d-20 ! Disable relative tolerance
self%nksolver%backtrack=.FALSE.
self%nksolver%J_update=>mugtok_mfnk_update
self%nksolver%up_freq=1

!---Save initial FF' profile for F RHS
CALL snapshot_f_profile(self)

!---The initial restart file is written at the start of the first step (rst0_pending), so it holds the
!   initial state the caller sets after setup (e.g. n and T)
self%rst0_pending = self%save_rst
end subroutine mugtok_finalize_setup

!---------------------------------------------------------------------------
!> Setup a combined simulation in which the plasma (region 1) is evolved as a
!! compressible MHD region rather than by Grad-Shafranov. Arguments as `setup`
!! (equilibrium, dt, tolerances, MHD regions, toroidal flow, default on); the
!! structure-setting flags hyper_visc (W fields) and ohmic (J_phi field) are set
!! on the object before this call. Everything else has a default and may be set
!! after the call, on self%mug (and changed again at any step, e.g. per phase):
!!  - m_i: proton mass; nu: 1 m^2/s; nu_bulk, nu4: 0; kappa: 1.542e20 1/(m s) in
!!    the MHD regions (cond_par_ratio: 1e5); D_diff: 1e-6 m^2/s in the MHD regions;
!!    eta: TokaMaker region eta; use_spitzer: .TRUE.;
!!    evolve_pressure, ohmic_eta_implicit: .FALSE.; T_floor: off;
!!  - den_scale (density normalization of field 1, default 1e19 m^-3): set it
!!    before writing n or loading a restart (restart files store n/den_scale);
!!  - initial n [m^-3]/den_scale and T [eV] in fields 1 and 5 of self%u
!!    (restore_local), including the values pinned outside the MHD regions.
!!    Defaults: flat n (= den_scale) and T = P(psi)/(2*k*n) inside the plasma, 0
!!    outside. Call xmhd_2d_freeze_eta_temp(self%mug, self%u) after changing them.
!! psi and F are set from the equilibrium; F is fixed on the outer mesh boundary
!! (clear mug%by_bc for the natural condition). Temperature is evolved in the MHD
!! regions (pinned at their boundary and outside).
!---------------------------------------------------------------------------
subroutine setup_mugtok_mhd_td(self, equil, dt, lin_tol, nl_tol, mhd_flag, toroidal_flow)
CLASS(oft_mugtok_td), INTENT(inout), TARGET :: self !< Simulation object to be setup
TYPE(gs_equil), INTENT(inout), TARGET :: equil !< Tokamaker equilibrium object
REAL(8), INTENT(in) :: dt !< Desired timestep [s]
REAL(8), INTENT(in) :: lin_tol !< Linear solver tolerance
REAL(8), INTENT(in) :: nl_tol !< Non-linear solver tolerance
LOGICAL, INTENT(in) :: mhd_flag(:) !< True for regions where MHD should be used (must include region 1)
LOGICAL, INTENT(in), optional :: toroidal_flow !< Allow toroidal (phi) flow in MHD regions (default .TRUE.)
CLASS(multigrid_mesh), POINTER :: mg_mesh
LOGICAL :: tor_flow
INTEGER(i4) :: i,j
TYPE(oft_xmhd_2d_sim), POINTER :: mhd_sim
REAL(r8), POINTER, DIMENSION(:) :: tmp_arr, vals_out
INTEGER(i4), POINTER, DIMENSION(:) :: cell_dofs
type(seam_list), pointer, dimension(:) :: stitch_tmp
type(map_list), pointer, dimension(:) :: map_tmp
CLASS(oft_vector), pointer :: tmp_vec

IF(.NOT.mhd_flag(1)) CALL oft_abort('setup_mhd requires mhd_flag(1)=.TRUE. (plasma region evolved with MHD)', &
                                    'setup_mugtok_mhd_td', __FILE__)
self%mhd_plasma = .TRUE.
current_sim => self

!--Take mesh and single field FE reps from TokaMaker equilibrium
mesh => equil%device%mesh
lag_rep => equil%device%fe_rep
mg_mesh => equil%device%ML_fe_rep%ml_mesh

!------------------------------------------------------------------------------
! Set up TokaMaker time-dependent object (region 1 ignored via ignore_rmask)
!------------------------------------------------------------------------------
ALLOCATE(self%tkmr)
IF(.NOT.ASSOCIATED(equil%device%dels_full)) &
    CALL build_dels(equil%device%dels_full, equil%device, "none")
equil%device%ignore_rmask = mhd_flag !ignore regions where MHD will be used
self%tkmr%dt=dt
CALL self%tkmr%setup(equil)
CALL build_vac_op(self%tkmr,self%tkmr%vac_op)

IF(self%tkmr%gs_device%ncoils > 0)THEN
    DO i=1,self%tkmr%gs_device%ncoils
        IF(self%tkmr%gs_device%Rcoils(i) > 0.d0) &
            CALL oft_abort("V coils (Rcoils>0) are not supported; all coils must be prescribed I coils", &
                           "setup_mugtok_mhd_td", __FILE__)
    END DO
END IF

!------------------------------------------------------------------------------
! Set up MUG time-dependent object (compressible)
!------------------------------------------------------------------------------
ALLOCATE(mhd_sim)
ALLOCATE(mhd_sim%ignore_rmask(mesh%nreg))
mhd_sim%ignore_rmask = .NOT. mhd_flag !ignore regions where MHD will not be used
ALLOCATE(mhd_sim%eta(mesh%nreg, 2))
ALLOCATE(mhd_sim%m_i(mesh%nreg))
ALLOCATE(mhd_sim%nu(mesh%nreg))
ALLOCATE(mhd_sim%gamma(mesh%nreg))
ALLOCATE(mhd_sim%chi(mesh%nreg))
ALLOCATE(mhd_sim%D_diff(mesh%nreg))
!---Coefficients: defaults below; the caller may set any of them after setup (on self%mug, and again at
!   any step). Negative values in an MHD region abort the step (mugtok_check_coefs)
mhd_sim%m_i = proton_mass
mhd_sim%nu = 1.d0 !kinematic shear viscosity [m^2/s]
mhd_sim%gamma = 5.d0/3.d0
mhd_sim%D_diff = 0.d0
WHERE (mhd_flag) mhd_sim%D_diff = 1.d-6
mhd_sim%evolve_pressure = .FALSE.
!---Thermal conductivity kappa=chi*n (xmhd_2d uses chi=kappa/n pointwise): default 1.542e20 1/(m s) in the
!   MHD regions (chi ~ 1.5 m^2/s at 1e20 m^-3; M3D-C1's kappa_perp = 1e-6 normalized, as all DIII-D/SPARC runs)
mhd_sim%chi = 0.d0 !unused: replaced by kappa
ALLOCATE(mhd_sim%kappa(mesh%nreg))
mhd_sim%kappa = 0.d0
WHERE (mhd_flag) mhd_sim%kappa = 1.542d20
!---Anisotropic thermal conduction: kappa(:) is the cross-field conductivity, field-aligned faster by cond_par_ratio
mhd_sim%aniso_conduction = .TRUE.
mhd_sim%eta(:,1) = self%tkmr%eta_reg
mhd_sim%eta(:,2) = self%tkmr%eta_reg
mhd_sim%use_spitzer = .TRUE. !Spitzer resistivity eta(n,T) in the MHD regions, from the evolved temperature

tor_flow = .TRUE. !Toroidal flow evolved in MHD regions by default
IF (PRESENT(toroidal_flow)) tor_flow = toroidal_flow
mhd_sim%cyl_flag = .TRUE.
mhd_sim%incomp = .FALSE. !compressible model (so pressure = 2*k*n*T enters momentum)
mhd_sim%dt = dt
!Density field 1 is n/den_scale (xmhd_2d default den_scale 1e19 m^-3; the caller may change it after setup,
!before writing n or loading a restart)

mhd_sim%hyper_visc = self%hyper_visc
mhd_sim%ohmic = self%ohmic
CALL mhd_sim%setup(mg_mesh, lag_rep%order, fe_rep_in=lag_rep, evolve_vphi=tor_flow)

!------------------------------------------------------------------------------
! Boundary conditions: psi and F evolve; velocity, (when evolved) temperature,
! and (when evolved) density evolve in the MHD regions and are pinned elsewhere
!------------------------------------------------------------------------------
IF (ASSOCIATED(mhd_sim%n_bc)) NULLIFY(mhd_sim%n_bc)
IF (ASSOCIATED(mhd_sim%velx_bc)) NULLIFY(mhd_sim%velx_bc)
IF (ASSOCIATED(mhd_sim%vely_bc)) NULLIFY(mhd_sim%vely_bc)
IF (ASSOCIATED(mhd_sim%velz_bc)) NULLIFY(mhd_sim%velz_bc)
IF (ASSOCIATED(mhd_sim%T_bc)) NULLIFY(mhd_sim%T_bc)
IF (ASSOCIATED(mhd_sim%psi_bc)) NULLIFY(mhd_sim%psi_bc)
IF (ASSOCIATED(mhd_sim%by_bc)) NULLIFY (mhd_sim%by_bc)

ALLOCATE(mhd_sim%n_bc(mhd_sim%fe_rep%fields(1)%fe%ne))
ALLOCATE(mhd_sim%velx_bc(mhd_sim%fe_rep%fields(2)%fe%ne))
ALLOCATE(mhd_sim%vely_bc(mhd_sim%fe_rep%fields(3)%fe%ne))
ALLOCATE(mhd_sim%velz_bc(mhd_sim%fe_rep%fields(4)%fe%ne))
ALLOCATE(mhd_sim%T_bc(mhd_sim%fe_rep%fields(5)%fe%ne))
ALLOCATE(mhd_sim%psi_bc(mhd_sim%fe_rep%fields(6)%fe%ne))
ALLOCATE(mhd_sim%by_bc(mhd_sim%fe_rep%fields(7)%fe%ne))

mhd_sim%psi_bc = .FALSE.
mhd_sim%by_bc = .FALSE.
!F (= R B_phi) fixed on the outer mesh boundary at its initial value (fixed TF current, as M3D-C1 iconst_bz=1);
!clear mug%by_bc after setup for the natural (no-current) condition
mhd_sim%by_bc = mhd_sim%fe_rep%fields(7)%fe%be
mhd_sim%n_bc = .FALSE. !density evolved in the MHD regions (pinned outside, below)
!Temperature: evolved (free); pinned (Dirichlet) below on any DOF touched by a
!non-MHD cell (including the MHD/non-MHD interface)
mhd_sim%T_bc = .FALSE.
mhd_sim%velx_bc = .FALSE.
mhd_sim%velz_bc = .FALSE.
IF (tor_flow) THEN
  mhd_sim%vely_bc = .FALSE.
ELSE
  mhd_sim%vely_bc = .TRUE.
END IF
!Pin velocity, temperature and density to their boundary values outside the MHD regions
ALLOCATE(cell_dofs(lag_rep%nce))
DO i=1,mesh%nc
  IF(.NOT.mhd_flag(mesh%reg(i)))THEN
    CALL lag_rep%ncdofs(i,cell_dofs)
    DO j=1,SIZE(cell_dofs)
      mhd_sim%velx_bc(cell_dofs(j)) = .TRUE.
      mhd_sim%vely_bc(cell_dofs(j)) = .TRUE.
      mhd_sim%velz_bc(cell_dofs(j)) = .TRUE.
      mhd_sim%T_bc(cell_dofs(j)) = .TRUE.
      mhd_sim%n_bc(cell_dofs(j)) = .TRUE.
    END DO
  END IF
END DO
DEALLOCATE(cell_dofs)

self%mug => mhd_sim

!------------------------------------------------------------------------------------
! Create solver fields, augmented with coil currents for compatibility with TokaMaker
!------------------------------------------------------------------------------------
self%fe_rep => self%mug%fe_rep
self%coil_ind = self%fe_rep%nfields + 1 !Coil currents follow the MUG fields in the augmented vector
IF (self%tkmr%gs_device%ncoils > 0) THEN
    ALLOCATE(stitch_tmp(self%coil_ind),map_tmp(self%coil_ind))
    DO i=1,self%fe_rep%nfields
        stitch_tmp(i)%s=>self%fe_rep%fields(i)%fe%linkage
        map_tmp(i)%m=>self%fe_rep%fields(i)%fe%map
    END DO
    stitch_tmp(self%coil_ind)%s=>self%tkmr%gs_device%coil_stitch
    map_tmp(self%coil_ind)%m=>self%tkmr%gs_device%coil_map
    CALL create_vector(self%aug_vec,stitch_tmp,map_tmp)
    DEALLOCATE(stitch_tmp,map_tmp)
    CALL self%aug_vec%new(self%u)
    CALL self%aug_vec%new(self%rhs)
    CALL self%aug_vec%new(self%tmp)
ELSE
    CALL self%fe_rep%vec_create(self%u)
    CALL self%fe_rep%vec_create(self%rhs)
    CALL self%fe_rep%vec_create(self%tmp)
END IF

!------------------------------------------------------------------------------
! Set initial field values
!------------------------------------------------------------------------------
CALL self%u%set(1.d0, 1) !default: flat density (physical n = den_scale)
CALL self%u%set(0.d0, 2)
CALL self%u%set(0.d0, 3)
CALL self%u%set(0.d0, 4)
CALL self%u%set(0.d0, 5)
CALL self%u%set(self%tkmr%gs_equil%I%f_offset, 7) !F0 outside the plasma; overwritten inside below

!Initialize field 6 (plasma poloidal flux) and field 8 (coil currents) from the
!TokaMaker equilibrium, and populate MUG's vacuum flux (mug%psi_vac) from the coils.
NULLIFY(tmp_arr, vals_out)
CALL self%tkmr%gs_device%fe_rep%vec_create(tmp_vec)
CALL tmp_vec%add(0.d0,1.d0,self%tkmr%gs_equil%psi) ! tmp_vec = total poloidal flux
IF (self%tkmr%gs_device%ncoils > 0) THEN
    CALL self%u%get_local(vals_out,self%coil_ind)
    DO i=1,self%tkmr%gs_device%ncoils
        CALL tmp_vec%add(1.d0,-self%tkmr%gs_equil%coil_currs(i),self%tkmr%gs_device%psi_coil(i)%f)
        vals_out(i)=self%tkmr%gs_equil%coil_currs(i)
    END DO
    CALL self%u%restore_local(vals_out,self%coil_ind)
    DEALLOCATE(vals_out)
END IF
CALL tmp_vec%get_local(tmp_arr)
CALL self%u%restore_local(tmp_arr,6)
DEALLOCATE(tmp_arr)
CALL tmp_vec%delete
DEALLOCATE(tmp_vec)

CALL build_psi_vac(self, self%tkmr%gs_equil%coil_currs)

!---Update plasma bounds from the total flux, then set F and the default T from the equilibrium (mugtok_init_default)
CALL mugtok_refresh_bounds(self, self%u)
CALL mugtok_init_default(self)

!---Capture the seeded temperature for the Spitzer resistivity, so the first
!   Jacobian build below sees the initial eta profile
CALL xmhd_2d_freeze_eta_temp(self%mug, self%u)

!------------------------------------------------------------------------------
! Build the nonlinear function, approximate Jacobian, preconditioner and solvers
!------------------------------------------------------------------------------
CALL mugtok_finalize_setup(self, dt, lin_tol, nl_tol)
end subroutine setup_mugtok_mhd_td

!---------------------------------------------------------------------------
!> Abort if a coefficient in use was set to a non-physical value in any MHD region: m_i <= 0; a negative shear,
!! bulk or hyper viscosity (the dynamic mu, mu_bulk, mu4 where allocated, else nu, nu_bulk, nu4); a negative
!! eta (when Spitzer eta is off), kappa or D_diff; cond_par_ratio <= 0 (with aniso_conduction); den_scale <= 0
!---------------------------------------------------------------------------
subroutine mugtok_check_coefs(self)
class(oft_mugtok_td), intent(in) :: self !< Simulation object
integer(i4) :: r
IF(.NOT.self%mhd_plasma)RETURN
IF(self%mug%den_scale <= 0.d0)CALL oft_abort('Density normalization den_scale <= 0','mugtok_check_coefs',__FILE__)
IF(self%mug%aniso_conduction .AND. (self%mug%cond_par_ratio <= 0.d0)) &
  CALL oft_abort('Parallel/perpendicular conductivity ratio cond_par_ratio <= 0','mugtok_check_coefs',__FILE__)
DO r=1,SIZE(self%mug%ignore_rmask)
  IF(self%mug%ignore_rmask(r))CYCLE
  IF(self%mug%m_i(r) <= 0.d0)CALL oft_abort('Ion mass m_i <= 0 in an MHD region','mugtok_check_coefs',__FILE__)
  IF(ALLOCATED(self%mug%mu))THEN
    IF(self%mug%mu(r) < 0.d0)CALL oft_abort('Negative dynamic viscosity mu in an MHD region','mugtok_check_coefs',__FILE__)
  ELSE
    IF(self%mug%nu(r) < 0.d0)CALL oft_abort('Negative viscosity nu in an MHD region','mugtok_check_coefs',__FILE__)
  END IF
  IF(ALLOCATED(self%mug%mu_bulk))THEN
    IF(self%mug%mu_bulk(r) < 0.d0)CALL oft_abort('Negative dynamic bulk viscosity mu_bulk in an MHD region','mugtok_check_coefs',__FILE__)
  ELSE
    IF(self%mug%nu_bulk(r) < 0.d0)CALL oft_abort('Negative bulk viscosity nu_bulk in an MHD region','mugtok_check_coefs',__FILE__)
  END IF
  IF(ALLOCATED(self%mug%mu4))THEN
    IF(self%mug%mu4(r) < 0.d0)CALL oft_abort('Negative dynamic hyperviscosity mu4 in an MHD region','mugtok_check_coefs',__FILE__)
  ELSE
    IF(self%mug%nu4(r) < 0.d0)CALL oft_abort('Negative hyperviscosity nu4 in an MHD region','mugtok_check_coefs',__FILE__)
  END IF
  IF(ANY(self%mug%eta(r,:) < 0.d0).AND.(.NOT.self%mug%use_spitzer)) &
    CALL oft_abort('Negative resistivity eta in an MHD region','mugtok_check_coefs',__FILE__)
  IF(self%mug%kappa(r) < 0.d0)CALL oft_abort('Negative conductivity kappa in an MHD region','mugtok_check_coefs',__FILE__)
  IF(self%mug%D_diff(r) < 0.d0)CALL oft_abort('Negative density diffusivity D_diff in an MHD region','mugtok_check_coefs',__FILE__)
END DO
end subroutine mugtok_check_coefs

!---------------------------------------------------------------------------
!> Update the equilibrium plasma bounds (and the P/I flux-function bounds)
!! from the current total poloidal flux (field 6 + vacuum). Called at setup, on restart and at the end of
!! each accepted step (plasma-MHD mode).
!---------------------------------------------------------------------------
subroutine mugtok_refresh_bounds(self, vec)
class(oft_mugtok_td), intent(inout) :: self !< Simulation object
class(oft_vector), intent(inout) :: vec !< Field vector whose psi (field 6) sets the bounds
type(gs_equil), pointer :: eq
real(r8), pointer, dimension(:) :: psi6, pvac, eqpsi
eq => self%tkmr%gs_equil
NULLIFY(psi6, pvac, eqpsi)
CALL vec%get_local(psi6, 6)
CALL self%mug%psi_vac%get_local(pvac)
CALL eq%psi%get_local(eqpsi)
eqpsi = psi6 + pvac ! total poloidal flux
CALL eq%psi%restore_local(eqpsi)
CALL gs_update_bounds(eq, track_opoint=.TRUE.)
eq%P%plasma_bounds = eq%plasma_bounds
eq%I%plasma_bounds = eq%plasma_bounds
DEALLOCATE(psi6, pvac, eqpsi)
end subroutine mugtok_refresh_bounds

!---------------------------------------------------------------------------
!> Set the toroidal field function F (field 7) from the equilibrium, F = sqrt(f_scale*FF'(psi) + F0^2)
!! inside the plasma and F0 outside, and the default temperature (field 5), T = P(psi)/(2*k*n) inside the
!! plasma with the flat default density n = den_scale, 0 outside (the caller normally overwrites n and T).
!! Assumes mugtok_refresh_bounds has set eq%psi to the total flux.
!---------------------------------------------------------------------------
subroutine mugtok_init_default(self)
class(oft_mugtok_td), intent(inout) :: self !< Simulation object
type(gs_equil), pointer :: eq
real(r8), pointer, dimension(:) :: f_vals, t_vals, eqpsi
integer(i4), allocatable :: cell_dofs_l(:)
real(r8) :: f_pos(3), coord(3), psi_dof, F0_val, f_scale_i, p_scale_i, p_eq
logical :: in_plasma
integer(i4) :: ic, jd, gd
eq => self%tkmr%gs_equil
F0_val = eq%I%f_offset
f_scale_i = self%tkmr%f_scale
p_scale_i = eq%p_scale
NULLIFY(f_vals, t_vals, eqpsi)
CALL self%u%get_local(f_vals, 7)
CALL self%u%get_local(t_vals, 5)
CALL eq%psi%get_local(eqpsi) ! total poloidal flux (set by mugtok_refresh_bounds)
ALLOCATE(cell_dofs_l(lag_rep%nce))
DO ic=1,mesh%nc
  IF(mesh%reg(ic) /= 1) CYCLE ! plasma region only
  CALL lag_rep%ncdofs(ic, cell_dofs_l)
  DO jd=1,lag_rep%nce
    gd = cell_dofs_l(jd)
    CALL oft_blag_npos(lag_rep, ic, jd, f_pos)   ! DOF logical position
    coord = mesh%log2phys(ic, f_pos)             ! -> physical (R,Z)
    psi_dof = eqpsi(gd)
    in_plasma = gs_test_bounds(eq, coord(1:2)) .AND. (psi_dof > eq%plasma_bounds(1))
    IF(in_plasma)THEN
      f_vals(gd) = SIGN(1.d0,F0_val)*SQRT(f_scale_i*eq%I%f(psi_dof) + F0_val**2) ! F carries the sign of F0 (as TokaMaker's signed branch)
      p_eq = p_scale_i*eq%P%f(psi_dof)/mu0
    ELSE
      f_vals(gd) = F0_val
      p_eq = 0.d0
    END IF
    t_vals(gd) = MAX(p_eq, 0.d0)/(2.d0*elec_charge*self%mug%den_scale)
  END DO
END DO
DEALLOCATE(cell_dofs_l)
CALL self%u%restore_local(f_vals, 7)
CALL self%u%restore_local(t_vals, 5)
DEALLOCATE(f_vals, t_vals, eqpsi)
end subroutine mugtok_init_default




subroutine step_mugtok_td(self,coil_currents,time,dt,nl_its,lin_its,nretry)
CLASS(oft_mugtok_td), target, intent(inout) :: self !< Simulation object
REAL(r8), INTENT(in) :: coil_currents(:) !< Prescribed I-coil currents for this step (size ncoils)
REAL(8), INTENT(inout) :: time,dt !< Current time and desired timestep size [s]
INTEGER(4), INTENT(out) :: nl_its,lin_its,nretry !< Number of nonlinear and linear iterations, and number of retries
INTEGER(4) :: i,j
INTEGER(8) :: c_step0, c_step1, c_jac0, c_rate
REAL(r8) :: t_step, t_jac
LOGICAL :: rebuilt
REAL(r8) :: t0
CHARACTER(LEN=12) :: pre_why
REAL(r8), pointer :: tmp_arr(:), currs_tmp(:)
CLASS(oft_vector), pointer :: tmp_vec
CLASS(oft_native_matrix), POINTER :: P => NULL()
CLASS(oft_matrix), pointer :: pre

current_sim=>self
CALL mugtok_check_coefs(self)
IF(self%rst0_pending)THEN
    CALL mugtok_rst_save(self, time)
    self%rst0_pending = .FALSE.
END IF
CALL SYSTEM_CLOCK(c_step0, c_rate)
t_jac = 0.d0
tm = 0.d0
n_res = 0
rebuilt = .FALSE.
pre_why = 'reuse'


!Freeze the temperature used for the Spitzer resistivity at the start of the step,
!so that eta is the same coefficient in the RHS and LHS residual passes below
CALL xmhd_2d_freeze_eta_temp(self%mug, self%u)

!Update plasma time advance operator
t0 = tm_now()
CALL self%tkmr%update()
tm(tm_tkupd) = tm(tm_tkupd) + tm_now() - t0

!Update timestep if it has changed: forces a rebuild of the Jacobian, the vacuum operator and the preconditioner
IF(dt/=self%nlfun%dt)THEN
    dt=ABS(dt)
    self%nlfun%dt=dt
    self%mug%dt = dt
    self%tkmr%dt=dt
    pre_why = 'dt change'
END IF
t0 = tm_now()
CALL self%tkmr%update()
tm(tm_tkupd) = tm(tm_tkupd) + tm_now() - t0

!Rebuild approximate jacobian and refactor preconditioner: on the first step, on a dt change (above),
!on request (pre_force_update), and every pre_freq steps
IF(.NOT.self%pre_built)THEN
    pre_why = 'first step'
ELSE IF((pre_why=='reuse').AND.self%pre_force_update)THEN
    pre_why = 'forced'
ELSE IF((pre_why=='reuse').AND.(self%pre_age>=MAX(1,self%pre_freq)))THEN
    pre_why = 'pre_freq'
END IF
IF(pre_why/='reuse')THEN
    CALL SYSTEM_CLOCK(c_jac0)
    t0 = tm_now()
    CALL build_mugtok_td_jacobian(self, self%nlfun%jac_op, self%u, update_vac = .TRUE.)
    tm(tm_jac) = tm(tm_jac) + tm_now() - t0
    t0 = tm_now()
    CALL self%pre%update(.NOT.self%pre_built) ! symbolic analysis only for the first factorization
    CALL pre_factor_now(self)
    tm(tm_lu) = tm(tm_lu) + tm_now() - t0
    self%pre_built = .TRUE.
    self%pre_age=0
    self%pre_force_update=.FALSE.
    rebuilt = .TRUE.
    CALL SYSTEM_CLOCK(c_step1)
    t_jac = REAL(c_step1-c_jac0,8)/REAL(c_rate,8)
ELSE
    WRITE(*,'(A,I4,A)')' Reusing preconditioner (age ',self%pre_age,' steps)'
END IF
self%pre_age=self%pre_age+1

!Per-cell temperature-floor source for this step (xmhd_2d T_floor; no-op when off)
CALL xmhd_2d_floor_update(self%mug, .FALSE.)

!Build RHS
CALL self%tmp%add(0.d0,1.d0,self%u)
t0 = tm_now()
CALL apply_rhs_mugtok(self%nlfun,self%u,self%rhs)
tm(tm_rhs) = tm(tm_rhs) + tm_now() - t0

NULLIFY(currs_tmp)
DO j = 1,4
    !---Prescribe the I-coil currents using the coil current input vector
    IF(self%tkmr%gs_device%ncoils > 0)THEN
        CALL self%rhs%get_local(currs_tmp,self%coil_ind)
        DO i=1,self%tkmr%gs_device%ncoils
            currs_tmp(i)=coil_currents(i)
        END DO
        CALL self%rhs%restore_local(currs_tmp,self%coil_ind)
        CALL self%u%get_local(currs_tmp,self%coil_ind)
        DO i=1,self%tkmr%gs_device%ncoils
            currs_tmp(i)=coil_currents(i)
        END DO
        CALL self%u%restore_local(currs_tmp,self%coil_ind)
    END IF
    !Run the nonlinear solver
    t0 = tm_now()
    CALL self%nksolver%apply(self%u,self%rhs)
    tm(tm_newton) = tm(tm_newton) + tm_now() - t0
    IF(self%nksolver%cits<0)THEN
        CALL self%u%add(0.d0,1.d0,self%tmp)
        CALL xmhd_2d_floor_update(self%mug, .TRUE.) ! raise the floor source from this attempt's flags
        !---A stale preconditioner may be the cause: refresh it and retry at the same dt first
        IF(self%pre_age>1)THEN
            WRITE(*,*)'Newton failed with a stale preconditioner; rebuilding and retrying at same dt'
            t0 = tm_now()
            CALL build_mugtok_td_jacobian(self, self%nlfun%jac_op, self%u, update_vac = .TRUE.)
            tm(tm_jac) = tm(tm_jac) + tm_now() - t0
            t0 = tm_now()
            CALL self%pre%update(.FALSE.)
            CALL pre_factor_now(self)
            tm(tm_lu) = tm(tm_lu) + tm_now() - t0
            self%pre_age=1
            rebuilt = .TRUE.
            pre_why = 'retry'
            CYCLE
        END IF
        self%nlfun%dt=self%nlfun%dt/2.d0
        self%mug%dt=self%nlfun%dt
        self%tkmr%dt=self%nlfun%dt
        t0 = tm_now()
        CALL self%tkmr%update()
        tm(tm_tkupd) = tm(tm_tkupd) + tm_now() - t0
        t0 = tm_now()
        CALL build_mugtok_td_jacobian(self, self%nlfun%jac_op, self%u, update_vac = .TRUE.)
        tm(tm_jac) = tm(tm_jac) + tm_now() - t0
        t0 = tm_now()
        CALL self%pre%update(.FALSE.)
        CALL pre_factor_now(self)
        tm(tm_lu) = tm(tm_lu) + tm_now() - t0
        self%pre_age=1
        rebuilt = .TRUE.
        pre_why = 'retry dt/2'
        t0 = tm_now()
        CALL apply_rhs_mugtok(self%nlfun,self%u,self%rhs)
        tm(tm_rhs) = tm(tm_rhs) + tm_now() - t0
        CYCLE
    ELSE
        EXIT
    END IF
END DO

!---DIAGNOSTIC (nl_noise_test): is the residual at the converged state smooth or noisy?
IF((j<=4).AND.(self%nl_noise_test>0))THEN
    self%nl_noise_test = self%nl_noise_test - 1
    CALL mugtok_noise_test(self)
END IF

nl_its=self%nksolver%nlits
lin_its=self%nksolver%lits

!---Every attempt failed (as main): leave time, the solution (restored above) and the equilibrium unchanged,
!   put all sub-operators back on the requested timestep, and return nretry = -4 (the caller must stop or change dt)
IF(j>4)THEN
    nretry=-4
    self%nlfun%dt = dt
    self%mug%dt = dt
    self%tkmr%dt = dt
    CALL build_vac_op(self%tkmr,self%tkmr%vac_op) ! the next call only rebuilds it if dt changes
    IF(ASSOCIATED(currs_tmp))DEALLOCATE(currs_tmp)
    RETURN
END IF

!Advance time and return iteration counts (nretry = extra Newton attempts this step: stale-preconditioner
!retries and dt halvings)
nretry=j-1
time=time+self%nlfun%dt
dt=self%nlfun%dt

CALL SYSTEM_CLOCK(c_step1)
t_step = REAL(c_step1-c_step0,8)/REAL(c_rate,8)
self%pre_rebuilt = rebuilt
WRITE(*,'(A,ES11.4,A,I3,A,I4,A,F8.1,A,F8.1,A,I4,2A)') &
    ' Step summary: dt =',dt,'  Newton',nl_its,'  GMRES',lin_its,'  wall',t_step,' s  jac+pre',t_jac, &
    ' s  LU age',self%pre_age,'  pre: ',TRIM(pre_why)


!Update equilibrium object to use the coil currents (field 8) 
!and psi (field 6 + coil vaccum flux) from the converged solution vector 
t0 = tm_now()
IF(self%tkmr%gs_device%ncoils > 0)THEN
    CALL self%u%get_local(currs_tmp,self%coil_ind)
    DO i=1,self%tkmr%gs_device%ncoils
        self%tkmr%gs_equil%coil_currs(i)=currs_tmp(i)
    END DO
END IF
IF(ASSOCIATED(currs_tmp))DEALLOCATE(currs_tmp)

NULLIFY(tmp_arr)
CALL self%u%get_local(tmp_arr,6)
CALL self%tkmr%gs_equil%psi%restore_local(tmp_arr)
DEALLOCATE(tmp_arr)
DO i=1,self%tkmr%gs_device%ncoils
    CALL self%tkmr%gs_equil%psi%add(1.d0,self%tkmr%gs_equil%coil_currs(i),self%tkmr%gs_device%psi_coil(i)%f)
END DO
!---MHD-plasma model: O-point, X-point/limiter and plasma bounds of the accepted state (read by callers, e.g. the
!   axis position; the residual itself does not use them)
IF(self%mhd_plasma) CALL mugtok_refresh_bounds(self, self%u)

!---Optionally write a restart file for later plotting
self%rst_count = self%rst_count + 1
IF(self%save_rst .AND. MOD(self%rst_count, self%rst_freq)==0)THEN
    tm(tm_rst) = tm_now()
    CALL mugtok_rst_save(self, time)
    tm(tm_rst) = tm_now() - tm(tm_rst)
END IF

!---Save the profile from this iteration to be used as the RHS in future timesteps
CALL snapshot_f_profile(self)
tm(tm_post) = tm_now() - t0
!---Where the step's time went. LU = factorization (forced by pre_factor_now, plus one zero solve); Newton =
!   residual evaluations (TokaMaker operator, psi_vac, MUG, F terms) + triangular solves/GMRES (the difference);
!   post = equilibrium update, plasma bounds, restart file
WRITE(*,'(A,6(A,F7.2),A,I4,A,5(A,F7.2),A,2(A,F7.2))')' Step timing [s]:','  tk_update',tm(tm_tkupd), &
    '  jac',tm(tm_jac),'  LU',tm(tm_lu),'  rhs',tm(tm_rhs),'  newton',tm(tm_newton), &
    '  = residual',tm(tm_res),' (',n_res,' calls:','  tk',tm(tm_res_tk),'  vac',tm(tm_res_vac),'  mug',tm(tm_res_mug), &
    '  F',tm(tm_res_f),')  + solve/gmres',tm(tm_newton)-tm(tm_res),'  |','  post',tm(tm_post),'  rst',tm(tm_rst)
SELECT TYPE(this=>self%pre)
  TYPE IS(mugtok_pinned_lu)
    IF(this%npin_corr>0)WRITE(*,'(A,I6)')' Pinned-DOF LU: applications with nonzero pinned RHS (cumulative):',this%npin_corr
END SELECT
end subroutine step_mugtok_td

!------------------------------------------------------------------------------
!> DIAGNOSTIC (nl_noise_test): evaluate the Newton residual F(x) = A(x) - rhs (as nksolver_apply, BCs included)
!! at the converged state u, and at u*(1 + eps*r) with one fixed random r in [-1,1] per unknown, for
!! eps = 0 (same state again: determinism), 1e-15 ... 1e-9. Prints |F(u)| and |F(u*(1+eps*r)) - F(u)| per field
!! block. A smooth residual gives a change proportional to eps; roundoff noise gives a change of the size of the
!! floor that does not shrink with eps. The last evaluation is at u again, so the state-dependent side data
!! (psi_vac, plasma bounds, f_scale) are left as the step had them. Serial (one MPI rank) only.
!------------------------------------------------------------------------------
subroutine mugtok_noise_test(self)
CLASS(oft_mugtok_td), target, intent(inout) :: self
CLASS(oft_vector), POINTER :: f0, f1, up
REAL(r8), POINTER, DIMENSION(:) :: ua, pa, fa
REAL(r8), ALLOCATABLE :: r(:), nf0(:), ndf(:)
REAL(r8), PARAMETER :: eps_list(8) = [0.d0, 1.d-15, 1.d-14, 1.d-13, 1.d-12, 1.d-11, 1.d-10, 1.d-9]
CHARACTER(LEN=6), PARAMETER :: fname(7) = ['n     ','v_R   ','v_phi ','v_Z   ','T     ','psi   ','F     ']
CHARACTER(LEN=6) :: lab
INTEGER(i4) :: k, ib, nb
nb = self%u%nblocks
CALL self%u%new(f0)
CALL self%u%new(f1)
CALL self%u%new(up)
ALLOCATE(nf0(nb), ndf(nb))
!---F at the converged state
CALL noise_resid(self%u, f0)
DO ib=1,nb
    nf0(ib) = blk_norm(f0, ib)
END DO
NULLIFY(ua, pa)
CALL self%u%get_local(ua)
ALLOCATE(r(SIZE(ua)), pa(SIZE(ua)))
CALL RANDOM_NUMBER(r)
r = 2.d0*r - 1.d0
WRITE(*,'(A,ES11.4,A,ES11.4,A,I3,A)')' Noise test: dt =',self%nlfun%dt,'  |F(u)| =',SQRT(f0%dot(f0)),'  (',nb,' blocks)'
WRITE(*,'(A)',ADVANCE='NO')'   block           '
DO ib=1,nb
    lab = 'blk   '
    IF(ib<=7) lab = fname(ib)
    IF(ib==self%coil_ind) lab = 'coils '
    IF((ib>7).AND.(ib/=self%coil_ind)) WRITE(lab,'(A,I2)')'blk',ib
    WRITE(*,'(A11)',ADVANCE='NO')lab
END DO
WRITE(*,*)
WRITE(*,'(A)',ADVANCE='NO')'   |F(u)|          '
WRITE(*,'(*(ES11.3))')nf0
!---Perturbed states
DO k=1,SIZE(eps_list)
    pa = ua*(1.d0 + eps_list(k)*r)
    CALL up%restore_local(pa)
    CALL noise_resid(up, f1)
    CALL f1%add(1.d0,-1.d0,f0)
    DO ib=1,nb
        ndf(ib) = blk_norm(f1, ib)
    END DO
    WRITE(*,'(A,ES8.1,A,ES10.3,A)',ADVANCE='NO')'   eps',eps_list(k),' |dF|',SQRT(f1%dot(f1)),' :'
    WRITE(*,'(*(ES11.3))')ndf
END DO
!---Leave the side data (psi_vac, bounds, f_scale) at the converged state
CALL noise_resid(self%u, f1)
CALL f0%delete(); CALL f1%delete(); CALL up%delete()
DEALLOCATE(f0, f1, up, ua, pa, r, nf0, ndf)
contains
subroutine noise_resid(x, v)
CLASS(oft_vector), INTENT(inout) :: x, v
CALL self%nlfun%apply(x, v)
CALL v%add(1.d0, -1.d0, self%rhs)
IF(ASSOCIATED(self%nksolver%bc)) CALL self%nksolver%bc%apply(v)
end subroutine noise_resid
function blk_norm(v, iblk) result(nrm)
CLASS(oft_vector), INTENT(inout) :: v
INTEGER(i4), INTENT(in) :: iblk
REAL(r8) :: nrm
REAL(r8), POINTER, DIMENSION(:) :: a
NULLIFY(a)
CALL v%get_local(a, iblk)
nrm = SQRT(SUM(a**2))
DEALLOCATE(a)
end function blk_norm
end subroutine mugtok_noise_test

!------------------------------------------------------
!Compute the RHS of the coupled MUG + TokaMaker system 
!------------------------------------------------------
subroutine apply_rhs_mugtok(self, a, b)
class(oft_mugtok_td_mfop), intent(inout) :: self !< Time-advance operator 
class(oft_vector), target, intent(inout) :: a !< Source field
class(oft_vector), intent(inout) :: b !< Result of metric function
class(oft_vector), pointer :: tmp_in, tmp_out 
REAL(r8), POINTER, DIMENSION(:) :: tmp_arr1, tmp_arr2, coil_arr

!------------------------------------------------------
!Compute MUG contribution
!------------------------------------------------------
self%parent_sim%mug%nlfun%dt = 0.d0 !Set dt = 0 for MUG RHS

!---Rebuild psi_vac from input coil currents (currents from previous timestep)
IF(self%parent_sim%tkmr%gs_device%ncoils > 0)THEN
  NULLIFY(coil_arr)
  CALL a%get_local(coil_arr, self%parent_sim%coil_ind)
  CALL build_psi_vac(self%parent_sim, coil_arr)
  CALL a%restore_local(coil_arr, self%parent_sim%coil_ind)
  DEALLOCATE(coil_arr)
END IF


!---Apply MUG RHS operator
CALL b%set(0.d0)
CALL self%parent_sim%mug%nlfun%apply_real(a,b)

!---Add F RHS in the non-MHD regions, which are currently not computed in either code
CALL add_f_terms(self, a, b, 0.d0) !use dt = 0 to get RHS 
NULLIFY(tmp_arr1)
CALL b%get_local(tmp_arr1, 6) !put psi RHS into tmp array to add to TokaMaker

!------------------------------------------------------
!Compute TokaMaker contribution
!------------------------------------------------------
IF (self%parent_sim%tkmr%gs_device%ncoils > 0) THEN
    CALL self%parent_sim%tkmr%gs_device%aug_vec%new(tmp_in)
    CALL self%parent_sim%tkmr%gs_device%aug_vec%new(tmp_out)
ELSE
    CALL lag_rep%vec_create(tmp_in)
    CALL lag_rep%vec_create(tmp_out)
END IF
CALL tmp_in%set(0.d0)
CALL tmp_out%set(0.d0)

! Extract component 6 from a and put into component 1 of tmp_in
! (get_local allocates an unassociated pointer: every array fetched here is deallocated after use)
NULLIFY(tmp_arr2)
CALL a%get_local(tmp_arr2, 6)
CALL tmp_in%restore_local(tmp_arr2, 1)
DEALLOCATE(tmp_arr2)

! Extract the coil-current block (coil_ind) from a and put into component 2 of tmp_in
IF (self%parent_sim%tkmr%gs_device%ncoils > 0) THEN
    CALL a%get_local(tmp_arr2, self%parent_sim%coil_ind)
    CALL tmp_in%restore_local(tmp_arr2, 2)
    DEALLOCATE(tmp_arr2)
END IF

!Compute TokaMaker RHS
CALL apply_rhs(self%parent_sim%tkmr, tmp_in, tmp_out)
CALL self%parent_sim%tkmr%gs_device%zerob_bc%apply(tmp_out) !Apply BCs

!------------------------------------------------------
! Combine
!------------------------------------------------------
CALL tmp_out%get_local(tmp_arr2, 1)
tmp_arr1 = tmp_arr1 + tmp_arr2
CALL b%restore_local(tmp_arr1, 6)
DEALLOCATE(tmp_arr1, tmp_arr2)

! Extract component 2 from tmp_out and put in the coil-current block
IF (self%parent_sim%tkmr%gs_device%ncoils > 0) THEN
    CALL tmp_out%get_local(tmp_arr2, 2)
    CALL b%restore_local(tmp_arr2, self%parent_sim%coil_ind)
    DEALLOCATE(tmp_arr2)
END IF

! Cleanup
CALL tmp_in%delete()
CALL tmp_out%delete()
DEALLOCATE(tmp_in, tmp_out)
end subroutine apply_rhs_mugtok

!------------------------------------------------------
!Compute the LHS of the coupled MUG + TokaMaker system 
!------------------------------------------------------
subroutine nlfun_apply(self, a, b)
class(oft_mugtok_td_mfop), intent(inout) :: self !< Time-advance operator
class(oft_vector), target, intent(inout) :: a !< Source field
class(oft_vector), intent(inout) :: b !< Result of metric function
class(oft_vector), pointer :: tmp_in, tmp_out
REAL(r8), POINTER, DIMENSION(:) :: tmp_arr1, tmp_arr2, coil_arr
REAL(r8) :: t0, t1
t0 = tm_now()
n_res = n_res + 1

!----------------------------------------------------------------------------------------
!Compute TokaMaker contribution (must happen first so f_scale, plasma bounds are updated)
!----------------------------------------------------------------------------------------
NULLIFY(tmp_arr2)
CALL a%get_local(tmp_arr2, 6)

IF (self%parent_sim%tkmr%gs_device%ncoils > 0) THEN
    CALL self%parent_sim%tkmr%gs_device%aug_vec%new(tmp_in)
    CALL self%parent_sim%tkmr%gs_device%aug_vec%new(tmp_out)
ELSE
    CALL lag_rep%vec_create(tmp_in)
    CALL lag_rep%vec_create(tmp_out)
END IF

CALL tmp_in%set(0.d0)
CALL tmp_out%set(0.d0)
CALL tmp_in%restore_local(tmp_arr2, 1) !Put current psi into tokamaker vector
DEALLOCATE(tmp_arr2) ! (get_local allocates an unassociated pointer: free every fetched array)

IF (self%parent_sim%tkmr%gs_device%ncoils > 0) THEN
    CALL a%get_local(tmp_arr2, self%parent_sim%coil_ind)
    CALL tmp_in%restore_local(tmp_arr2, 2) !Put coil currents into tokamaker vector
    DEALLOCATE(tmp_arr2)
END IF

!Apply tokamaker LHS
t1 = tm_now()
CALL self%parent_sim%tkmr%apply_real(tmp_in, tmp_out) 
tm(tm_res_tk) = tm(tm_res_tk) + tm_now() - t1
CALL tmp_out%get_local(tmp_arr2, 1) !Put psi LHS into temp vector for adding

!------------------------------------------------------
!Compute MUG contribution
!------------------------------------------------------
self%parent_sim%mug%nlfun%dt = self%dt !Use real timestep for LHS

!---Rebuild psi_vac from input coil currents (currents from previous timestep)
t1 = tm_now()
IF(self%parent_sim%tkmr%gs_device%ncoils > 0)THEN
  NULLIFY(coil_arr)
  CALL a%get_local(coil_arr, self%parent_sim%coil_ind)
  CALL build_psi_vac(self%parent_sim, coil_arr)
  CALL a%restore_local(coil_arr, self%parent_sim%coil_ind)
  DEALLOCATE(coil_arr)
END IF
tm(tm_res_vac) = tm(tm_res_vac) + tm_now() - t1


CALL b%set(0.d0)
t1 = tm_now()
CALL self%parent_sim%mug%nlfun%apply_real(a,b) !Apply MUG LHS
tm(tm_res_mug) = tm(tm_res_mug) + tm_now() - t1

!---Add F LHS in the non-MHD regions, which are currently not computed in either code
t1 = tm_now()
CALL add_f_terms(self, a, b, self%dt)
tm(tm_res_f) = tm(tm_res_f) + tm_now() - t1
NULLIFY(tmp_arr1)
CALL b%get_local(tmp_arr1, 6)

!------------------------------------------------------
! Combine
!------------------------------------------------------
tmp_arr1 = tmp_arr1 + tmp_arr2
CALL b%restore_local(tmp_arr1, 6)
DEALLOCATE(tmp_arr2, tmp_arr1)

! Put coil current RHS into the coil-current block
IF (self%parent_sim%tkmr%gs_device%ncoils > 0) THEN
    CALL tmp_out%get_local(tmp_arr2, 2)
    CALL b%restore_local(tmp_arr2, self%parent_sim%coil_ind)
    DEALLOCATE(tmp_arr2)
END IF

! Cleanup
CALL tmp_in%delete()
CALL tmp_out%delete()
DEALLOCATE(tmp_in, tmp_out)
tm(tm_res) = tm(tm_res) + tm_now() - t0
end subroutine nlfun_apply

!-------------------------------------------------------------------------------------------
!! Compute remaining contributions to F residual which are not handled in MUG or TokaMaker:
!! 1) F diffusion residual in solid conducting regions (and vacuum, with high resistivity)
!! 2) Residual for F0 node from Faraday's law (plasma toroidal flux + limiter voltage integrals)
!! 3) Residual for plasma nodes (F-F(F0_node)) to drive F to a constant in the plasma
!-------------------------------------------------------------------------------------------
subroutine add_f_terms(self, a, b, dt)
class(oft_mugtok_td_mfop), intent(inout) :: self
class(oft_vector), target, intent(inout) :: a !< Source field
class(oft_vector), intent(inout) :: b !< Result
real(r8), intent(in) :: dt !< Timestep (0 for the RHS)
real(r8), pointer, dimension(:) :: by_weights, by_res
type(oft_quad_type), pointer :: quad
integer(i4) :: i
real(r8) :: eta_fallback

!------------------------------------------------------
! F diffusion in solid conductors
!------------------------------------------------------
!---Large-but-finite resistivity used where the region eta is
! undefined/negative (vacuum)
eta_fallback = 1.d-1/mu0
quad => lag_rep%quad
NULLIFY(by_weights, by_res)
CALL a%get_local(by_weights, 7)
CALL b%get_local(by_res, 7)
BLOCK
LOGICAL :: curved
INTEGER(i4) :: m, jr
INTEGER(i4), ALLOCATABLE :: cell_dofs(:)
REAL(r8) :: by, dby(3), jac_mat(3,4), jac_det, int_factor, coords(3), eta1
REAL(r8), ALLOCATABLE :: basis_vals(:), basis_grads(:,:), by_weights_loc(:), res_loc(:)
!$omp parallel private(m,jr,curved,cell_dofs,by,dby,jac_mat,jac_det,int_factor,coords,eta1, &
!$omp   basis_vals,basis_grads,by_weights_loc,res_loc)
ALLOCATE(basis_vals(lag_rep%nce), basis_grads(3,lag_rep%nce))
ALLOCATE(by_weights_loc(lag_rep%nce), cell_dofs(lag_rep%nce), res_loc(lag_rep%nce))
! Unordered: atomic adds (vectors) and row locks (matrix); summation order varies in the last digits.
! Dynamic chunks: the cells a loop skips (other regions) are clustered in the cell numbering, so
! static blocks leave threads idle
!$omp do schedule(dynamic,64)
DO i=1,mesh%nc
  !---Only the non-MHD regions (those the MUG solve ignores)
  IF(.NOT.self%parent_sim%mug%ignore_rmask(mesh%reg(i)))CYCLE
  curved=cell_is_curved(mesh,i)
  CALL lag_rep%ncdofs(i,cell_dofs)
  res_loc = 0.d0
  by_weights_loc = by_weights(cell_dofs)
  eta1 = self%parent_sim%mug%eta(mesh%reg(i),1)
  IF(eta1 <= 0.d0) eta1 = eta_fallback
  DO m=1,quad%np
    IF(curved.OR.(m==1))CALL mesh%jacobian(i,quad%pts(:,m),jac_mat,jac_det)
    DO jr=1,lag_rep%nce
      CALL oft_blag_eval(lag_rep,i,jr,quad%pts(:,m),basis_vals(jr))
      CALL oft_blag_geval(lag_rep,i,jr,quad%pts(:,m),basis_grads(:,jr),jac_mat)
    END DO
    coords = mesh%log2phys(i,quad%pts(:,m))
    by = 0.d0; dby = 0.d0
    basis_grads(3,:) = basis_grads(2,:)
    basis_grads(2,:) = 0.d0
    int_factor = jac_det*quad%wts(m)
    DO jr=1,lag_rep%nce
      by = by + by_weights_loc(jr)*basis_vals(jr)
      dby = dby + by_weights_loc(jr)*basis_grads(:,jr)
    END DO
    DO jr=1,lag_rep%nce
      res_loc(jr) = res_loc(jr) &
        + basis_vals(jr)*by*int_factor/(coords(1)+gs_epsilon) &
        + dt*eta1*DOT_PRODUCT(basis_grads(:,jr),dby)*int_factor/(coords(1)+gs_epsilon)
    END DO
  END DO
  !---Add local values to the full residual vector
  DO jr=1,lag_rep%nce
    IF(self%parent_sim%mug%by_bc(cell_dofs(jr))) CYCLE !Dirichlet F rows (outer boundary) keep the MUG Dirichlet residual
    !$omp atomic
    by_res(cell_dofs(jr)) = by_res(cell_dofs(jr)) + res_loc(jr)
  END DO
END DO
DEALLOCATE(basis_vals,basis_grads,by_weights_loc,cell_dofs,res_loc)
!$omp end parallel
END BLOCK

!------------------------------------------------------
! Constrain plasma nodes and F0 toroidal flux integral
!------------------------------------------------------
IF(self%parent_sim%F0_node > 0)THEN
BLOCK
TYPE(gs_equil), POINTER :: eq
TYPE(gs_factory), POINTER :: dev
CLASS(flux_func), POINTER :: ffp 
REAL(r8) :: f_scale_use 
TYPE(oft_quad_type) :: quad_1d
REAL(r8), ALLOCATABLE :: by_res_plasma(:), psi_weights_loc(:), basis_vals_2(:), &
                         basis_vals(:), basis_grads(:,:), by_weights_loc(:), ff(:)
REAL(r8), POINTER, DIMENSION(:) :: psi_weights, pvac, eqpsi
INTEGER(i4), ALLOCATABLE :: cell_dofs_2(:), cell_b_dofs(:), elist(:,:)
INTEGER(i4) :: i, m, jr, k, je, cell, ed, nlim, F0
LOGICAL :: curved
REAL(r8) :: F0_res, psi, coords(3), jac_mat(3,4), jac_det, x1, y1, x2, y2, signed_area
REAL(r8) :: pts(2,2), dl(2), dn(3), dby(3), eta_p_loc
eq => self%parent_sim%tkmr%gs_equil
dev => self%parent_sim%tkmr%gs_device
F0 = self%parent_sim%F0_node
!---LHS (dt>0) uses the current TokaMaker profile (updated in apply_mfop)
!---RHS (dt=0) uses the previous-step snapshot
IF(dt > 0.d0)THEN
  f_scale_use = self%parent_sim%tkmr%f_scale
  ffp => eq%I
ELSE
  f_scale_use = self%parent_sim%f_scale_prev
  ffp => self%parent_sim%I_prev
END IF

!---Constrain F to a constant (= F0) over the plasma DOFs
ALLOCATE(by_res_plasma(lag_rep%ne))
by_res_plasma = by_weights - by_weights(F0)
CALL fem_dirichlet_vec(lag_rep, by_res_plasma, by_res, self%parent_sim%plasma_flag)
DEALLOCATE(by_res_plasma)

!---Get the total poloidal flux (psi + psi_vac) for the bounds test
NULLIFY(psi_weights, pvac)
CALL a%get_local(psi_weights, 6)
CALL self%parent_sim%mug%psi_vac%get_local(pvac)

NULLIFY(eqpsi)
CALL eq%psi%get_local(eqpsi)
eqpsi = psi_weights + pvac
CALL eq%psi%restore_local(eqpsi)
DEALLOCATE(eqpsi)
CALL gs_update_bounds(eq, track_opoint=.TRUE.)
ffp%plasma_bounds = eq%plasma_bounds
F0_res = 0.d0
!---Integrate toroidal flux over the plasma region (region 1)
!$omp parallel private(m,jr,curved,cell_dofs_2,psi_weights_loc,basis_vals_2, &
!$omp   jac_mat,jac_det,coords,psi) reduction(+:F0_res)
ALLOCATE(basis_vals_2(lag_rep%nce), psi_weights_loc(lag_rep%nce), cell_dofs_2(lag_rep%nce))
!$omp do
DO i=1,mesh%nc
  IF(mesh%reg(i) /= 1)CYCLE ! plasma region only
  curved = cell_is_curved(mesh,i)
  CALL lag_rep%ncdofs(i, cell_dofs_2)
  psi_weights_loc = psi_weights(cell_dofs_2) + pvac(cell_dofs_2) ! total flux
  DO m=1,quad%np
    IF(curved.OR.(m==1))CALL mesh%jacobian(i,quad%pts(:,m),jac_mat,jac_det)
    DO jr=1,lag_rep%nce
      CALL oft_blag_eval(lag_rep,i,jr,quad%pts(:,m),basis_vals_2(jr))
    END DO
    coords = mesh%log2phys(i,quad%pts(:,m))
    psi = 0.d0
    DO jr=1,lag_rep%nce
      psi = psi + psi_weights_loc(jr)*basis_vals_2(jr)
    END DO
    IF(gs_test_bounds(eq,coords(1:2)) .AND. psi > eq%plasma_bounds(1))THEN
      ! inside the plasma: F = sqrt(f_scale*F*F'(psi) + F0^2)
      F0_res = F0_res + SQRT(f_scale_use*ffp%f(psi) + by_weights(F0)**2) &
               *jac_det*quad%wts(m)/(coords(1)+gs_epsilon)
    ELSE
      ! in-region but outside the plasma:  F = F0
      F0_res = F0_res + by_weights(F0)*jac_det*quad%wts(m)/(coords(1)+gs_epsilon)
    END IF
  END DO
END DO
DEALLOCATE(basis_vals_2, psi_weights_loc, cell_dofs_2)
!$omp end parallel

!---Voltage integral around the limiter contour
nlim = dev%nlim_con
signed_area = 0.d0
ALLOCATE(elist(2,nlim))
!---For each contour segment, find the non-plasma cell and its local edge index
DO i=1,nlim
  IF(i < nlim)THEN
    je = ABS(mesh_local_findedge(mesh,[dev%lim_con(i),dev%lim_con(i+1)]))
    x1 = mesh%r(1,dev%lim_con(i));   y1 = mesh%r(2,dev%lim_con(i))
    x2 = mesh%r(1,dev%lim_con(i+1)); y2 = mesh%r(2,dev%lim_con(i+1))
    signed_area = signed_area + (x1*y2 - x2*y1) !used to figure out orientation of contour
  ELSE
    je = ABS(mesh_local_findedge(mesh,[dev%lim_con(nlim),dev%lim_con(1)]))
  END IF
  !---Pick the cell on the non-plasma (region /= 1) side of the edge
  IF(mesh%reg(mesh%lec(mesh%kec(je))) /= 1)THEN
    elist(2,i) = mesh%lec(mesh%kec(je))
  ELSE
    elist(2,i) = mesh%lec(mesh%kec(je)+1)
  END IF
  DO m=1,3
    IF(je == ABS(mesh%lce(m,elist(2,i))))THEN
      elist(1,i) = m
      EXIT
    END IF
  END DO
END DO
!---Integrate eta_p*dt*(dBy/dn)/R along the contour
CALL set_quad_1d(quad_1d, lag_rep%order+2)
!$omp parallel private(cell,ed,eta_p_loc,cell_b_dofs,by_weights_loc,pts,dl,dn,k,ff, &
!$omp   coords,jac_mat,jac_det,jr,basis_vals,basis_grads,dby) reduction(+:F0_res)
ALLOCATE(cell_b_dofs(lag_rep%nce), basis_vals(lag_rep%nce), basis_grads(3,lag_rep%nce), &
         by_weights_loc(lag_rep%nce), ff(SIZE(quad%pts,1)))
!$omp do
DO i=1,nlim
  cell = elist(2,i)
  ed = elist(1,i)
  eta_p_loc = self%parent_sim%mug%eta(mesh%reg(cell),1) ! in-plane (poloidal) resistivity
  IF(eta_p_loc <= 0.d0) eta_p_loc = eta_fallback
  CALL lag_rep%ncdofs(cell, cell_b_dofs)
  by_weights_loc = by_weights(cell_b_dofs)
  pts(:,1) = mesh%r(1:2, mesh%lc(mesh%cell_ed(1,ed),cell))
  pts(:,2) = mesh%r(1:2, mesh%lc(mesh%cell_ed(2,ed),cell))
  dl = pts(:,1) - pts(:,2)
  IF(dev%lim_con(i) == mesh%lc(mesh%cell_ed(2,ed),cell)) dl = -dl
  dn = [-dl(2), dl(1), 0.d0] 
  DO k=1,quad_1d%np
    ff = 0.d0
    ff(mesh%cell_ed(1,ed)) = quad_1d%pts(1,k)
    ff(mesh%cell_ed(2,ed)) = 1.d0 - quad_1d%pts(1,k)
    coords = mesh%log2phys(cell, ff)
    CALL mesh%jacobian(cell, ff, jac_mat, jac_det)
    DO jr=1,lag_rep%nce
      CALL oft_blag_eval(lag_rep, cell, jr, ff, basis_vals(jr))
      CALL oft_blag_geval(lag_rep, cell, jr, ff, basis_grads(:,jr), jac_mat)
    END DO
    dby = 0.d0
    DO jr=1,lag_rep%nce
      dby = dby + by_weights_loc(jr)*basis_grads(:,jr)
    END DO
    F0_res = F0_res - SIGN(1.d0,signed_area)*eta_p_loc*dt*DOT_PRODUCT(dby,dn) &
             *quad_1d%wts(k)/(coords(1)+gs_epsilon)
  END DO
END DO
DEALLOCATE(cell_b_dofs, basis_vals, basis_grads, by_weights_loc, ff)
!$omp end parallel
DEALLOCATE(elist)
!---Overwrite the F0-node residual with the computed value
by_res(F0) = F0_res
DEALLOCATE(psi_weights, pvac) ! read-only copies (get_local allocated them)
END BLOCK
END IF
CALL b%restore_local(by_res, 7)
DEALLOCATE(by_res, by_weights) ! by_weights: read-only copy of field 7
end subroutine add_f_terms




!------------------------------------------------------------------------------
!> Snapshot current FF' profile and f_scale into the sim's
!! f_scale_prev / I_prev, so the next step's RHS pass of add_f_diff uses
!! these previous-step values while the LHS uses whatever is set/computed for
!! the next step
!------------------------------------------------------------------------------
subroutine snapshot_f_profile(self)
class(oft_mugtok_td), intent(inout) :: self !< Simulation object
IF(ASSOCIATED(self%I_prev))THEN
  CALL self%I_prev%delete()
  DEALLOCATE(self%I_prev)
END IF
CALL self%tkmr%gs_equil%I%copy(self%I_prev)
self%f_scale_prev = self%tkmr%f_scale
end subroutine snapshot_f_profile

!------------------------------------------------------------------------------
!> Compute vacuum psi from a set of coil currents, for use in MUG
!------------------------------------------------------------------------------
subroutine build_psi_vac(self, coil_currents)
class(oft_mugtok_td), intent(inout) :: self !< Simulation object
real(r8), intent(in) :: coil_currents(:) !< Coil currents (size ncoils)
real(r8), pointer, dimension(:) :: pv, cw
integer(i4) :: i
IF(self%tkmr%gs_device%ncoils <= 0) RETURN
NULLIFY(pv, cw)
CALL self%mug%psi_vac%get_local(pv)
pv = 0.d0
DO i=1,self%tkmr%gs_device%ncoils
  CALL self%tkmr%gs_device%psi_coil(i)%f%get_local(cw)
  pv = pv + coil_currents(i)*cw
END DO
CALL self%mug%psi_vac%restore_local(pv)
DEALLOCATE(pv)
IF(ASSOCIATED(cw))DEALLOCATE(cw)
end subroutine build_psi_vac

!------------------------------------------------------------------------------
!> Add approximate Jacobian entries corresponding to add_f_terms
!!  1) F resistive-diffusion Jacobian in solid conductor (and vacuum) regions
!!  2) An approximate F0/F0 diagonal = integral over the plasma region of dA/R
!!     (no profile effects).
!!  3) The plasma-DOF constraint rows F(ind) - F0
!------------------------------------------------------------------------------
subroutine add_f_jac(self, mat)
class(oft_mugtok_td), intent(inout) :: self !< simulation object
class(oft_matrix), pointer, intent(inout) :: mat !< Matrix to add entries to
type(oft_quad_type), pointer :: quad
integer(i4) :: i, m, jr, jc, F0, j
integer(i4), allocatable :: cell_dofs(:)
real(r8) :: eta1, eta_fallback, dt, coords(3), jac_mat(3,4), jac_det, int_factor, F0_diag
real(r8), allocatable :: basis_vals(:), basis_grads(:,:), jac_loc(:,:)
logical :: curved
logical, allocatable :: plasma_no_F0(:)
real(r8) :: nval(1,1), pval(1,1)
!---Vacuum By diffusion Jacobian is assembled regardless of the F0 model;
!   only the F0-specific constraint block below is gated on F0_node>0.
dt = self%nlfun%dt
quad => lag_rep%quad
!------------------------------------------------------
! F diffusion in solid conductors
!------------------------------------------------------
eta_fallback = 1.d-1/mu0 !Large-but-finite resistivity in vacuum, matching add_f_diff
!$omp parallel private(m,jr,jc,curved,cell_dofs,eta1,jac_loc,basis_vals,basis_grads, &
!$omp   jac_mat,jac_det,coords,int_factor)
ALLOCATE(basis_vals(lag_rep%nce), basis_grads(3,lag_rep%nce), &
         jac_loc(lag_rep%nce,lag_rep%nce), cell_dofs(lag_rep%nce))
!$omp do
DO i=1,mesh%nc
  IF(.NOT.self%mug%ignore_rmask(mesh%reg(i))) CYCLE ! non-MHD regions only
  curved = cell_is_curved(mesh,i)
  CALL lag_rep%ncdofs(i,cell_dofs)
  eta1 = self%mug%eta(mesh%reg(i),1)
  IF(eta1 < 0.d0) eta1 = eta_fallback
  jac_loc = 0.d0
  DO m=1,quad%np
    IF(curved.OR.(m==1)) CALL mesh%jacobian(i,quad%pts(:,m),jac_mat,jac_det)
    DO jr=1,lag_rep%nce
      CALL oft_blag_eval(lag_rep,i,jr,quad%pts(:,m),basis_vals(jr))
      CALL oft_blag_geval(lag_rep,i,jr,quad%pts(:,m),basis_grads(:,jr),jac_mat)
    END DO
    coords = mesh%log2phys(i,quad%pts(:,m))
    basis_grads(3,:) = basis_grads(2,:) 
    basis_grads(2,:) = 0.d0
    int_factor = jac_det*quad%wts(m)
    DO jr=1,lag_rep%nce
      DO jc=1,lag_rep%nce
        jac_loc(jr,jc) = jac_loc(jr,jc) &
          + basis_vals(jr)*basis_vals(jc)*int_factor/(coords(1)+gs_epsilon) &
          + dt*eta1*DOT_PRODUCT(basis_grads(:,jr),basis_grads(:,jc))*int_factor/(coords(1)+gs_epsilon)
      END DO
    END DO
  END DO
  !$omp critical
  DO jr=1,lag_rep%nce
    IF(self%F0_node > 0 .AND. self%plasma_flag(cell_dofs(jr))) CYCLE !In the F0 model plasma DOFs get the F0 constraint instead; without it they get diffusion (matching add_f_res) on top of the MHD induction
    IF(self%mug%by_bc(cell_dofs(jr))) CYCLE !Dirichlet F rows keep their identity row
    CALL mat%add_values([cell_dofs(jr)], cell_dofs, RESHAPE(jac_loc(jr,:),[1,lag_rep%nce]), &
                        1, lag_rep%nce, 7, 7)
  END DO
  !$omp end critical
END DO
DEALLOCATE(basis_vals, basis_grads, jac_loc, cell_dofs)
!$omp end parallel
!--------------------------------------------------------------------
! F0 reduced-model constraint (only when the F0 model is active)
!--------------------------------------------------------------------
IF(self%F0_node > 0)THEN
  F0 = self%F0_node
  !------------------------------------------------------------------
  ! Approximate F0/F0 diagonal (integral of dA/R over the plasma region)
  !------------------------------------------------------------------
  F0_diag = 0.d0
  !$omp parallel do private(m,curved,jac_mat,jac_det,coords) reduction(+:F0_diag)
  DO i=1,mesh%nc
    IF(mesh%reg(i) /= 1) CYCLE ! plasma region only
    curved = cell_is_curved(mesh,i)
    DO m=1,quad%np
      IF(curved.OR.(m==1)) CALL mesh%jacobian(i,quad%pts(:,m),jac_mat,jac_det)
      coords = mesh%log2phys(i,quad%pts(:,m))
      F0_diag = F0_diag + jac_det*quad%wts(m)/(coords(1)+gs_epsilon)
    END DO
  END DO
  !$omp end parallel do
  pval(1,1) = F0_diag
  CALL mat%add_values([F0],[F0], pval, 1,1, 7,7)
  !------------------------------------------------------
  ! Plasma DOF constraints (F(ind) - F0)
  !------------------------------------------------------
  ALLOCATE(plasma_no_F0(SIZE(self%plasma_flag)))
  plasma_no_F0 = self%plasma_flag
  plasma_no_F0(F0) = .FALSE.
  CALL fem_dirichlet_diag(lag_rep, mat, plasma_no_F0, 7) !1 on diagonal
  nval(1,1) = -1.d0 !-1 for F0 column
  DO i=1,lag_rep%ne
    IF(lag_rep%be(i) .OR. (.NOT.plasma_no_F0(i))) CYCLE
    CALL mat%add_values([i],[F0], nval, 1,1, 7,7)
  END DO
  DO i=1,lag_rep%nbe
    IF(.NOT.lag_rep%linkage%leo(i)) CYCLE
    j = lag_rep%lbe(i)
    IF(plasma_no_F0(j)) CALL mat%add_values([j],[F0], nval, 1,1, 7,7)
  END DO
  DEALLOCATE(plasma_no_F0)
END IF
end subroutine add_f_jac


!------------------------------------------------------
! Build approximate Jacobian for preconditioning
!------------------------------------------------------
subroutine build_mugtok_td_jacobian(self, mat, a, update_vac)
class(oft_mugtok_td), intent(inout) :: self !< Simulation object
class(oft_matrix), pointer, intent(inout) :: mat !< Jacobian matrix to populate
class(oft_vector), intent(inout) :: a !< Solution for computing Jacobian
LOGICAL, INTENT(in), optional :: update_vac !< Whether to update the vacuum psi operator (default: true)
class(oft_matrix), pointer:: vac_op, mug_native
CLASS(oft_native_matrix), POINTER :: V => NULL()
CLASS(oft_native_matrix), POINTER :: M => NULL()
INTEGER(4) :: i, colcount, row_block, col_block, jp, jn
INTEGER(4), ALLOCATABLE :: cols(:)
REAL(r8), ALLOCATABLE :: vals(:)
INTEGER(4), ALLOCATABLE :: bc_rows(:)
INTEGER(4) :: nbc_rows, k
class(oft_vector), pointer :: tmp

CALL mat%zero !Zero input matrix

!Cast matrices to native types for access to entries 
select type(vac_op => self%tkmr%vac_op)
type is (oft_native_matrix)
    V => vac_op
class default
    call oft_abort("vac_op must be an oft_native_matrix", &
                   "build_mugtok_td_jacobian", __FILE__)
end select

select type(mug_jac => self%mug%jacobian)
type is (oft_native_matrix)
    M => mug_jac
class default
    call oft_abort("mug jacobian must be oft_native_matrix", &
                   "build_mugtok_td_jacobian", __FILE__)
end select

!Populate MUG and TokaMaker Jacobian matrices
self%mug%jac_dt = self%nlfun%dt
CALL build_approx_jacobian(self%mug, a)
IF (PRESENT(update_vac)) THEN
    IF (update_vac) CALL build_vac_op(self%tkmr,self%tkmr%vac_op)
ELSE
    CALL build_vac_op(self%tkmr,self%tkmr%vac_op)
END IF

!---Zero the plasma_flag rows + F0 row of the MUG Jacobian's By block before
! copying, so add_f_jac can define these rows instead
IF(self%F0_node > 0)THEN
    nbc_rows = COUNT(self%plasma_flag)
    ALLOCATE(bc_rows(nbc_rows))
    k = 0
    DO i = 1, SIZE(self%plasma_flag)
        IF(self%plasma_flag(i))THEN
            k = k + 1
            bc_rows(k) = i
        END IF
    END DO
    CALL M%zero_rows(nbc_rows, bc_rows, 7)
    DEALLOCATE(bc_rows)
END IF

!Copy MUG Jacobian for all fields 
DO row_block = 1, M%ni
    DO col_block = 1, M%nj
        IF(.NOT.ASSOCIATED(M%map(row_block,col_block)%ext))CYCLE !Block masked out (jac_mask)
        DO i = 1, M%i_map(row_block)%n
            jp=M%map(row_block,col_block)%ext(1,i)
            jn=M%map(row_block,col_block)%ext(2,i)
            colcount = jn-jp+1
            ALLOCATE(cols(colcount), vals(colcount))
            cols = M%lc(jp:jn)
            vals = M%M(jp:jn)
            cols = cols - M%j_map(col_block)%offset
            CALL mat%add_values([i], cols, RESHAPE(vals, [1,colcount]), &
                1, colcount, row_block, col_block)
            DEALLOCATE(cols, vals)
        END DO
    END DO 
END DO

!Add TokaMaker Jacobian to psi(6,6) block
row_block = 1
col_block = 1
DO i = 1, V%i_map(row_block)%n
    jp=V%map(row_block,col_block)%ext(1,i)
    jn=V%map(row_block,col_block)%ext(2,i)
    colcount = jn-jp+1
    ! write(*,*) colcount
    ALLOCATE(cols(colcount), vals(colcount))
    cols = V%lc(jp:jn)
    vals = V%M(jp:jn)
    cols = cols - V%j_map(col_block)%offset
    CALL mat%add_values([i], cols, RESHAPE(vals, [1,colcount]), &
        1, colcount, 6, 6)
    DEALLOCATE(cols, vals)
END DO

!Add TokaMaker Jacobian to 6,8 block (MAYBE UNNECESSARY FOR ICOILS)
row_block = 1
col_block = 2
DO i = 1, V%i_map(row_block)%n
    jp=V%map(row_block,col_block)%ext(1,i)
    jn=V%map(row_block,col_block)%ext(2,i)
    colcount = jn-jp+1
    ALLOCATE(cols(colcount), vals(colcount))
    cols = V%lc(jp:jn)
    vals = V%M(jp:jn)
    cols = cols - V%j_map(col_block)%offset
    CALL mat%add_values([i], cols, RESHAPE(vals, [1,colcount]), &
        1, colcount, 6, self%coil_ind)
    DEALLOCATE(cols, vals)
END DO

!Add TokaMaker Jacobian to 8,6 block (MAYBE UNNECESSARY FOR ICOILS)
row_block = 2
col_block = 1
DO i = 1, V%i_map(row_block)%n
    jp=V%map(row_block,col_block)%ext(1,i)
    jn=V%map(row_block,col_block)%ext(2,i)
    colcount = jn-jp+1
    ALLOCATE(cols(colcount), vals(colcount))
    cols = V%lc(jp:jn)
    vals = V%M(jp:jn)
    cols = cols - V%j_map(col_block)%offset
    CALL mat%add_values([i], cols, RESHAPE(vals, [1,colcount]), &
        1, colcount, self%coil_ind, 6)
    DEALLOCATE(cols, vals)
END DO

!Add TokaMaker Jacobian to 8,8 block
row_block = 2
col_block = 2
DO i = 1, V%i_map(row_block)%n
    jp=V%map(row_block,col_block)%ext(1,i)
    jn=V%map(row_block,col_block)%ext(2,i)
    colcount = jn-jp+1
    ALLOCATE(cols(colcount), vals(colcount))
    cols = V%lc(jp:jn)
    vals = V%M(jp:jn)
    cols = cols - V%j_map(col_block)%offset
    CALL mat%add_values([i], cols, RESHAPE(vals, [1,colcount]), &
        1, colcount, self%coil_ind, self%coil_ind)
    DEALLOCATE(cols, vals)
END DO

!---Add missing F contributions corresponding to add_f_terms 
CALL add_f_jac(self, mat)

CALL self%aug_vec%new(tmp)
CALL mat%assemble(tmp)
CALL tmp%delete()

end subroutine build_mugtok_td_jacobian


!---------------------------
! Delete simulation object 
!---------------------------
subroutine delete_mugtok_td(self)
class(oft_mugtok_td), intent(inout) :: self !< NL operator object
DEBUG_STACK_PUSH

IF(ASSOCIATED(self%I_prev))THEN
    CALL self%I_prev%delete()
    DEALLOCATE(self%I_prev)
END IF
!
IF(ASSOCIATED(self%nlfun))THEN
    CALL self%nlfun%delete()
    DEALLOCATE(self%nlfun)
END IF
!
IF(ASSOCIATED(self%rhs))THEN
    CALL self%rhs%delete()
    CALL self%tmp%delete()
    DEALLOCATE(self%rhs,self%tmp)
    NULLIFY(self%u)

    CALL self%mfmat%delete()
    DEALLOCATE(self%mfmat)
    !
    CALL self%pre%delete()
    CALL self%mf_solver%delete()
    DEALLOCATE(self%mf_solver)
    !
    CALL self%nksolver%delete()
END IF
DEBUG_STACK_POP
end subroutine

!------------------------------------------------------------------------------
!> Save the current solution (the MUG fields of the augmented vector) to
!> a restart file 'mugtok_NNNNN.rst', indexed by the step counter
!------------------------------------------------------------------------------
subroutine mugtok_rst_save(self, t)
class(oft_mugtok_td), intent(inout) :: self
real(r8), intent(in) :: t !< Current solution time
class(oft_vector), pointer :: mug_vec
real(r8), pointer :: tmp(:)
character(LEN=TDIFF_RST_LEN) :: rst_char
integer(i4) :: i
NULLIFY(mug_vec, tmp)
!---Copy the MUG fields (1-7, plus the hyperviscosity W fields if any) out of the augmented solution vector
CALL self%mug%fe_rep%vec_create(mug_vec)
DO i=1,self%mug%fe_rep%nfields
    NULLIFY(tmp)
    CALL self%u%get_local(tmp, i)
    CALL mug_vec%restore_local(tmp, i)
    DEALLOCATE(tmp) ! get_local allocated it
END DO
!---Write via the MUG restart functionality (handles the composite FE layout)
WRITE(rst_char,'(I5.5)') self%rst_count
CALL self%mug%rst_save(mug_vec, t, self%nlfun%dt, 'mugtok_'//rst_char//'.rst', 'U')
CALL mug_vec%delete
DEALLOCATE(mug_vec)
end subroutine mugtok_rst_save

!------------------------------------------------------------------------------
!> Restore the solution (fields 1-7), time and timestep from the restart file
!> 'mugtok_NNNNN.rst' written by mugtok_rst_save, to resume a run from that step.
!> Call after setup/setup_mhd, with the same inputs (mesh, equilibrium, coil
!> currents) as the original run. Subsequent restart files continue the numbering
!> from rst_index. Not stored in the restart file, and so reset here from the
!> restored state: I_prev/f_scale_prev (FF' snapshot)
!------------------------------------------------------------------------------
subroutine mugtok_rst_restore(self, rst_index, t, dt)
class(oft_mugtok_td), intent(inout) :: self
integer(i4), intent(in) :: rst_index !< Index of the restart file to load
real(r8), intent(out) :: t !< Time of the restored solution
real(r8), intent(out) :: dt !< Timestep used for the step that produced the restored solution
class(oft_vector), pointer :: mug_vec
real(r8), pointer :: tmp(:), pvac(:)
character(LEN=TDIFF_RST_LEN) :: rst_char
character(LEN=OFT_PATH_SLEN) :: file_tmp
integer(i4) :: i
NULLIFY(mug_vec, tmp, pvac)
WRITE(rst_char,'(I5.5)') rst_index
file_tmp='mugtok_'//rst_char//'.rst'
IF(.NOT.oft_file_exist(TRIM(file_tmp))) &
  CALL oft_abort('Restart file "'//TRIM(file_tmp)//'" not found','mugtok_rst_restore',__FILE__)
CALL self%mug%fe_rep%vec_create(mug_vec)
CALL self%mug%rst_load(mug_vec, TRIM(file_tmp), 'U', t, dt)
!---The saved field 6 is the total flux; remove the vacuum (coil) flux to recover
!   the plasma flux (coil currents, and so psi_vac, are those set up from the equilibrium)
CALL mug_vec%get_local(tmp, 6)
CALL self%mug%psi_vac%get_local(pvac)
tmp = tmp - pvac
CALL mug_vec%restore_local(tmp, 6)
DEALLOCATE(tmp, pvac)
!---Copy the MUG fields (1-7, plus W if any) into the augmented solution vector (the coil currents are kept)
DO i=1,self%mug%fe_rep%nfields
  NULLIFY(tmp)
  CALL mug_vec%get_local(tmp, i)
  CALL self%u%restore_local(tmp, i)
  DEALLOCATE(tmp)
END DO
CALL mug_vec%delete
DEALLOCATE(mug_vec)
!---Update equilibrium psi and plasma bounds from the restored flux; search for
!   the O-point from scratch since the plasma may have moved far from its initial position
self%tkmr%gs_equil%o_point(1) = -1.d0
CALL mugtok_refresh_bounds(self, self%u)
CALL snapshot_f_profile(self)
CALL xmhd_2d_freeze_eta_temp(self%mug, self%u)
self%rst_count = rst_index
self%rst0_pending = .FALSE.
end subroutine mugtok_rst_restore

!------------------------------------------------------------------------------
!> Set the I-coil currents held in the solution vector (and psi_vac) to coil_currents,
!> shifting field 6 (plasma flux = total - psi_vac) so that the TOTAL poloidal flux is
!> unchanged. Use after a restart when the coil currents at the restart time differ
!> from the equilibrium ones (mugtok_rst_restore subtracts the equilibrium psi_vac), or
!> to start a run whose prescribed coil currents differ from the equilibrium values.
!------------------------------------------------------------------------------
subroutine mugtok_set_coil_currents(self, coil_currents)
class(oft_mugtok_td), intent(inout) :: self
real(r8), intent(in) :: coil_currents(:) !< Coil currents (size ncoils, same units/order as equil%coil_currs)
real(r8), pointer :: pold(:), pnew(:), psi(:), currs(:)
integer(i4) :: i
IF(self%tkmr%gs_device%ncoils <= 0) RETURN
NULLIFY(pold, pnew, psi, currs)
CALL self%mug%psi_vac%get_local(pold)
CALL build_psi_vac(self, coil_currents)
CALL self%mug%psi_vac%get_local(pnew)
CALL self%u%get_local(psi, 6)
psi = psi + pold - pnew
CALL self%u%restore_local(psi, 6)
CALL self%u%get_local(currs, self%coil_ind)
DO i=1,self%tkmr%gs_device%ncoils
  currs(i) = coil_currents(i)
  self%tkmr%gs_equil%coil_currs(i) = coil_currents(i)
END DO
CALL self%u%restore_local(currs, self%coil_ind)
DEALLOCATE(pold, pnew, psi, currs)
end subroutine mugtok_set_coil_currents

!------------------------------------------------------------------------------
!> Plot saved restart states to XDMF/HDF5 output
!! Runtime options are set in the main input file using the group
!! `mugtok_plot_options`.
!! **Option group:** `mugtok_plot_options`
!! |  Option    |  Description  | Type [dim] |
!! |------------|---------------|------------|
!! | `rst_start=0`      | First restart-file index to read | int |
!! | `rst_end=99999`    | Last restart-file index to read (stops earlier at the first missing file) | int |
!------------------------------------------------------------------------------
subroutine mugtok_td_plot(self)
class(oft_mugtok_td), intent(inout) :: self
class(oft_vector), pointer :: ux,uy,uz,v_lag,u
type(oft_lag_bginterp) :: grad_psi
CLASS(oft_solver), POINTER :: lminv => NULL()
class(oft_matrix), pointer :: lmop => NULL()
real(r8), pointer :: plot_vals(:), plot_vec(:,:), pvac(:)
real(r8), allocatable :: r_vals(:)
integer(i4), allocatable :: cell_dofs_plot(:)
real(r8) :: f_pos(3), coord(3)
INTEGER(i4) :: ierr, io_unit, io_stat, nplotted
INTEGER(i4) :: rst_start=0, rst_end=99999, rst_cur, rst_tmp
INTEGER(i4) :: ic, jd, gd
CHARACTER(LEN=OFT_PATH_SLEN) :: file_tmp
CHARACTER(LEN=TDIFF_RST_LEN) :: rst_char
LOGICAL :: rst_exist
real(r8) :: t
TYPE(xdmf_plot_file) :: xdmf_plot, xdmf_plot_p
namelist/mugtok_plot_options/rst_start,rst_end

! Read plotting options from input file if they exist
open(NEWUNIT=io_unit,FILE=oft_env%ifile)
read(io_unit,mugtok_plot_options,IOSTAT=ierr)
close(io_unit)
!---------------------------------------------------------------------------
! Set up grad-psi -> B projection
!---------------------------------------------------------------------------
call self%mug%fe_rep%vec_create(u)
call lag_rep%vec_create(ux)
call lag_rep%vec_create(uy)
call lag_rep%vec_create(uz)
call lag_rep%vec_create(v_lag)
call lag_rep%vec_create(grad_psi%u)
NULLIFY(lmop)
call oft_blag_getmop(lag_rep,lmop)
CALL create_cg_solver(lminv)
lminv%A=>lmop
lminv%its=-2
CALL create_diag_pre(lminv%pre)
ALLOCATE(plot_vec(3,v_lag%n))
NULLIFY(plot_vals)
CALL grad_psi%setup(lag_rep)
!---Physical R coordinate of each Lagrange DOF (used for the poloidal current)
ALLOCATE(r_vals(lag_rep%ne))
ALLOCATE(cell_dofs_plot(lag_rep%nce))
DO ic=1,mesh%nc
  CALL lag_rep%ncdofs(ic, cell_dofs_plot)
  DO jd=1,lag_rep%nce
    gd = cell_dofs_plot(jd)
    CALL oft_blag_npos(lag_rep, ic, jd, f_pos)
    coord = mesh%log2phys(ic, f_pos)
    r_vals(gd) = coord(1)
  END DO
END DO
DEALLOCATE(cell_dofs_plot)
!---------------------------------------------------------------------------
! Pass 1: main fields (n, V, psi, B, poloidal current, and T if compressible)
! on the full-order mesh
!---------------------------------------------------------------------------
CALL xdmf_plot%setup("mugtok_td")
CALL mesh%setup_io(xdmf_plot,lag_rep%order)
!---Extract vacuum flux to add to solved psi for plotting
NULLIFY(pvac)
CALL self%mug%psi_vac%get_local(pvac)
110 FORMAT (I TDIFF_RST_LEN.TDIFF_RST_LEN)
nplotted=0
rst_cur=rst_start
!Loop through restart files
DO
  IF(rst_cur > rst_end) EXIT
  WRITE(rst_char,110)rst_cur
  READ(rst_char,110,IOSTAT=io_stat)rst_tmp
  IF((io_stat/=0).OR.(rst_tmp/=rst_cur)) &
    CALL oft_abort("Step count exceeds format width","mugtok_td_plot",__FILE__)
  file_tmp='mugtok_'//rst_char//'.rst'
  rst_exist=oft_file_exist(TRIM(file_tmp))
  CALL oft_mpi_barrier(ierr)
  IF(.NOT.rst_exist) EXIT ! reached the end of the saved restart files
  CALL hdf5_read(t,TRIM(file_tmp),'t')
  CALL self%mug%rst_load(u,TRIM(file_tmp),'U')
  CALL xdmf_plot%add_timestep(t)
  nplotted=nplotted+1
  !---Density
  NULLIFY(plot_vals)
  CALL u%get_local(plot_vals,1)
  plot_vals = plot_vals*self%mug%den_scale
  CALL mesh%save_vertex_scalar(plot_vals,xdmf_plot,'n')
  !---Velocity
  CALL u%get_local(plot_vals,2)
  plot_vec(1,:)=plot_vals*self%mug%vel_scale
  CALL u%get_local(plot_vals,3)
  plot_vec(2,:)=plot_vals*self%mug%vel_scale
  CALL u%get_local(plot_vals,4)
  plot_vec(3,:)=plot_vals*self%mug%vel_scale
  CALL mesh%save_vertex_vector(plot_vec,xdmf_plot,'V')
  !---Temperature (compressible only)
  IF(.NOT.self%mug%incomp)THEN
    NULLIFY(plot_vals)
    CALL u%get_local(plot_vals,5)
    CALL mesh%save_vertex_scalar(plot_vals,xdmf_plot,'T')
  END IF
  !---Total psi (psi_solved + psi_vac)
  NULLIFY(plot_vals)
  CALL u%get_local(plot_vals,6)
  CALL mesh%save_vertex_scalar(plot_vals,xdmf_plot,'psi')
  !--- B from grad(psi + psi_vac) and F
  CALL grad_psi%u%restore_local(plot_vals)
  CALL grad_psi%setup(lag_rep)
  CALL oft_blag_vproject(lag_rep,grad_psi,ux,uy,uz)
  CALL v_lag%set(0.d0)
  CALL lminv%apply(v_lag,ux)
  CALL ux%add(0.d0,1.d0,v_lag)
  CALL v_lag%set(0.d0)
  CALL lminv%apply(v_lag,uy)
  CALL uy%add(0.d0,1.d0,v_lag)
  CALL uy%get_local(plot_vals)
  plot_vec(1,:)=-plot_vals
  CALL ux%get_local(plot_vals)
  plot_vec(3,:)=plot_vals
  CALL u%get_local(plot_vals,7)
  plot_vec(2,:)=plot_vals
  IF (self%mug%cyl_flag) THEN
    CALL mesh%save_vertex_vector(plot_vec,xdmf_plot,'B*R')
  ELSE
    CALL mesh%save_vertex_vector(plot_vec,xdmf_plot,'B')
  END IF
  !--- Poloidal current: grad(F) x phi_hat / R (F = field 7 = R*B_phi)
  NULLIFY(plot_vals)
  CALL u%get_local(plot_vals,7)
  CALL grad_psi%u%restore_local(plot_vals)
  CALL grad_psi%setup(lag_rep)
  CALL oft_blag_vproject(lag_rep,grad_psi,ux,uy,uz)
  CALL v_lag%set(0.d0)
  CALL lminv%apply(v_lag,ux)
  CALL ux%add(0.d0,1.d0,v_lag)
  CALL v_lag%set(0.d0)
  CALL lminv%apply(v_lag,uy)
  CALL uy%add(0.d0,1.d0,v_lag)
  CALL uy%get_local(plot_vals)
  plot_vec(1,:)=-plot_vals/(r_vals+gs_epsilon)
  CALL ux%get_local(plot_vals)
  plot_vec(3,:)=plot_vals/(r_vals+gs_epsilon)
  plot_vec(2,:)=0.d0
  CALL mesh%save_vertex_vector(plot_vec,xdmf_plot,'Jpol')
  rst_cur=rst_cur+self%rst_freq
END DO
IF(nplotted==0.AND.oft_env%head_proc) &
  WRITE(*,'(A)')'mugtok_td_plot: no mugtok_*.rst files found, nothing to plot'
CALL self%mug%psi_vac%restore_local(pvac)
NULLIFY(pvac)
!---------------------------------------------------------------------------
! Pass 2: incompressible pressure (order-1)
!---------------------------------------------------------------------------
! IF(self%mug%incomp)THEN
!   CALL xdmf_plot_p%setup("mugtok_td_p","pressure/")
!   CALL mesh%setup_io(xdmf_plot_p,lag_rep%order-1)
!   rst_cur=rst_start
!   nplotted=0
!   DO
!     IF(rst_cur > rst_end) EXIT
!     WRITE(rst_char,110)rst_cur
!     file_tmp='mugtok_'//rst_char//'.rst'
!     rst_exist=oft_file_exist(TRIM(file_tmp))
!     CALL oft_mpi_barrier(ierr)
!     IF(.NOT.rst_exist) EXIT
!     CALL hdf5_read(t,TRIM(file_tmp),'t')
!     CALL self%mug%rst_load(u,TRIM(file_tmp),'U')
!     CALL xdmf_plot_p%add_timestep(t)
!     NULLIFY(plot_vals)
!     CALL u%get_local(plot_vals,5)
!     CALL mesh%save_vertex_scalar(plot_vals,xdmf_plot_p,'p')
!     nplotted=nplotted+1
!     rst_cur=rst_cur+self%rst_freq
!   END DO
! END IF
!---Cleanup
CALL u%delete
CALL ux%delete
CALL uy%delete
CALL uz%delete
CALL v_lag%delete
DEALLOCATE(u,ux,uy,uz,v_lag)
IF(ASSOCIATED(plot_vals))DEALLOCATE(plot_vals)
IF(ASSOCIATED(plot_vec))DEALLOCATE(plot_vec)
DEALLOCATE(r_vals)
end subroutine mugtok_td_plot

!---------------------------------------------------------------------------------
!> Compute the projected poloidal gradient of F (for poloidal current calculation)
!---------------------------------------------------------------------------------
subroutine compute_gradf(self, gradf_r, gradf_z)
class(oft_mugtok_td), intent(inout) :: self
real(r8), intent(inout) :: gradf_r(:) !< dF/dR at nodes (length lag_rep%ne)
real(r8), intent(inout) :: gradf_z(:) !< dF/dZ at nodes (length lag_rep%ne)
class(oft_vector), pointer :: ux, uy, uz, v_lag
type(oft_lag_bginterp) :: grad_psi
class(oft_matrix), pointer :: lmop => NULL()
class(oft_solver), pointer :: lminv => NULL()
real(r8), pointer, dimension(:) :: fvals

!---Set up the Lagrange mass-matrix solve 
call lag_rep%vec_create(ux)
call lag_rep%vec_create(uy)
call lag_rep%vec_create(uz)
call lag_rep%vec_create(v_lag)
call lag_rep%vec_create(grad_psi%u)
call oft_blag_getmop(lag_rep, lmop)
CALL create_cg_solver(lminv)
lminv%A => lmop
lminv%its = -2
CALL create_diag_pre(lminv%pre)
!---Project grad(F)
NULLIFY(fvals)
CALL self%u%get_local(fvals, 7)
CALL grad_psi%u%restore_local(fvals)
CALL grad_psi%setup(lag_rep)
CALL oft_blag_vproject(lag_rep, grad_psi, ux, uy, uz)
CALL v_lag%set(0.d0)
CALL lminv%apply(v_lag, ux)
CALL ux%add(0.d0, 1.d0, v_lag)
CALL v_lag%set(0.d0)
CALL lminv%apply(v_lag, uy)
CALL uy%add(0.d0, 1.d0, v_lag)
!---Copy out dF/dR and dF/dZ
CALL ux%get_local(fvals)
gradf_r = fvals
CALL uy%get_local(fvals)
gradf_z = fvals
DEALLOCATE(fvals)
!---Cleanup
CALL ux%delete; CALL uy%delete; CALL uz%delete; CALL v_lag%delete
CALL grad_psi%u%delete
DEALLOCATE(ux, uy, uz, v_lag)
NULLIFY(lminv%A)
CALL lminv%delete
DEALLOCATE(lminv)
CALL lmop%delete
DEALLOCATE(lmop)
end subroutine compute_gradf

!---------------------------
! Delete matrix-free operator 
!---------------------------
subroutine delete_mfop(self)
class(oft_mugtok_td_mfop), intent(inout) :: self !< Time-advance operator
DEBUG_STACK_PUSH

self%dt=-1.d0
IF(ASSOCIATED(self%jac_op))THEN
    CALL self%jac_op%delete()
    DEALLOCATE(self%jac_op)
END IF
DEBUG_STACK_POP
end subroutine

!---------------------------
! Update matrix-free operatior 
!---------------------------
SUBROUTINE mugtok_mfnk_update(a)
CLASS(oft_vector), TARGET, INTENT(inout) :: a !< Current solution vector
CALL current_sim%mfmat%update(a)
END SUBROUTINE mugtok_mfnk_update
!---------------------------------------------------------------------------
!> Update the pinned-DOF LU: on the first call (or when a pinned row gained off-diagonal values) find the
!! diagonal-only rows of A and build the reduced structure; then copy the values and update the inner LU
!---------------------------------------------------------------------------
SUBROUTINE pinned_lu_update(self, new_pattern)
CLASS(mugtok_pinned_lu), INTENT(inout) :: self
LOGICAL, OPTIONAL, INTENT(in) :: new_pattern
CLASS(oft_native_matrix), POINTER :: Af, Ar
REAL(r8), POINTER, CONTIGUOUS :: vals(:)
LOGICAL :: rebuild, newpat
INTEGER(i4) :: i, k, ip
newpat = .FALSE.
IF(PRESENT(new_pattern))newpat = new_pattern
IF(.NOT.native_matrix_cast(Af,self%A))CALL oft_abort('Native matrix required','pinned_lu_update',__FILE__)
IF(ASSOCIATED(Af%Mfull))THEN
  vals=>Af%Mfull
ELSE
  vals=>Af%M
END IF
!---Check that the pinned rows are still diagonal-only
rebuild = .NOT.ALLOCATED(self%ifree)
IF(.NOT.rebuild)THEN
  DO ip=1,SIZE(self%ipin)
    i = self%ipin(ip)
    DO k=Af%kr(i),Af%kr(i+1)-1
      IF((k/=self%kdiag(ip)).AND.(vals(k)/=0.d0))THEN
        rebuild = .TRUE.
        EXIT
      END IF
    END DO
    IF(rebuild)EXIT
  END DO
  IF(rebuild.AND.oft_env%head_proc)WRITE(*,'(A)')' Pinned-DOF LU: a pinned row gained off-diagonal entries; redoing the reduction'
END IF
IF(rebuild)THEN
  CALL pinned_lu_build(self, Af, vals)
  newpat = .TRUE.
END IF
!---Copy the reduced values
IF(.NOT.native_matrix_cast(Ar,self%rA))CALL oft_abort('Native reduced matrix required','pinned_lu_update',__FILE__)
!$omp parallel do
DO k=1,SIZE(self%gidx)
  IF(self%gidx(k)>0)THEN
    Ar%M(k) = vals(self%gidx(k))
  ELSE
    Ar%M(k) = 0.d0
  END IF
END DO
IF(LEN_TRIM(self%dump_file) > 0)THEN ! once: the reduced matrix of the first factorization
  CALL pinned_lu_dump(self, Ar)
  self%dump_file = ''
END IF
CALL self%inner%update(newpat)
END SUBROUTINE pinned_lu_update
!---------------------------------------------------------------------------
!> Find the diagonal-only rows of the full matrix and build the reduced matrix, vectors and index maps
!---------------------------------------------------------------------------
SUBROUTINE pinned_lu_build(self, Af, vals)
CLASS(mugtok_pinned_lu), INTENT(inout) :: self
CLASS(oft_native_matrix), INTENT(in) :: Af
REAL(r8), CONTIGUOUS, INTENT(in) :: vals(:)
TYPE(oft_graph_ptr) :: graphs(1,1)
TYPE(seam_list) :: stitch_tmp(1)
TYPE(map_list) :: map_tmp(1)
CLASS(oft_native_matrix), POINTER :: Ar
LOGICAL, ALLOCATABLE :: pinned(:)
INTEGER(i4) :: i, k, kd, nnzr, npin, ip
LOGICAL :: offd
!---Free previous reduction
IF(ALLOCATED(self%ifree))THEN
  CALL self%rA%delete(); DEALLOCATE(self%rA)
  CALL self%ru%delete(); CALL self%rg%delete(); DEALLOCATE(self%ru, self%rg)
  DEALLOCATE(self%ifree, self%fmap, self%ipin, self%kdiag, self%gidx)
END IF
self%n = Af%nr
ALLOCATE(pinned(self%n))
pinned = .FALSE.
DO i=1,self%n
  kd = 0
  offd = .FALSE.
  DO k=Af%kr(i),Af%kr(i+1)-1
    IF(Af%lc(k)==i)THEN
      kd = k
    ELSE IF(vals(k)/=0.d0)THEN
      offd = .TRUE.
    END IF
  END DO
  IF(kd>0)pinned(i) = (.NOT.offd).AND.(vals(kd)/=0.d0)
END DO
npin = COUNT(pinned)
self%nred = self%n - npin
ALLOCATE(self%ifree(self%nred), self%fmap(self%n), self%ipin(npin), self%kdiag(npin))
self%fmap = 0
k = 0; ip = 0
DO i=1,self%n
  IF(pinned(i))THEN
    ip = ip + 1
    self%ipin(ip) = i
    DO kd=Af%kr(i),Af%kr(i+1)-1
      IF(Af%lc(kd)==i)self%kdiag(ip) = kd
    END DO
  ELSE
    k = k + 1
    self%ifree(k) = i
    self%fmap(i) = k
  END IF
END DO
!---Reduced CSR structure (column order kept: fmap is monotone)
nnzr = 0
DO i=1,self%n
  IF(pinned(i))CYCLE
  DO k=Af%kr(i),Af%kr(i+1)-1
    IF(self%fmap(Af%lc(k))>0)nnzr = nnzr + 1
  END DO
END DO
ALLOCATE(self%rkr(self%nred+1), self%rlc(nnzr), self%gidx(nnzr))
nnzr = 0
self%rkr(1) = 1
DO i=1,self%n
  IF(pinned(i))CYCLE
  DO k=Af%kr(i),Af%kr(i+1)-1
    IF(self%fmap(Af%lc(k))>0)THEN
      nnzr = nnzr + 1
      self%rlc(nnzr) = self%fmap(Af%lc(k))
      self%gidx(nnzr) = k
    END IF
  END DO
  self%rkr(self%fmap(i)+1) = nnzr + 1
END DO
DEALLOCATE(pinned)
IF(self%symm_pattern)CALL pinned_lu_symmetrize(self, nnzr)
!---Reduced vectors and matrix
IF(.NOT.ASSOCIATED(self%rstitch))THEN
  ALLOCATE(self%rstitch, self%rmap)
ELSE
  DEALLOCATE(self%rstitch, self%rmap)
  ALLOCATE(self%rstitch, self%rmap)
END IF
CALL create_local_stitch(self%rstitch, self%rmap, self%nred)
stitch_tmp(1)%s=>self%rstitch
map_tmp(1)%m=>self%rmap
CALL create_vector(self%ru, stitch_tmp, map_tmp)
CALL self%ru%new(self%rg)
ALLOCATE(graphs(1,1)%g)
graphs(1,1)%g%nr = self%nred; graphs(1,1)%g%nrg = self%nred
graphs(1,1)%g%nc = self%nred; graphs(1,1)%g%ncg = self%nred
graphs(1,1)%g%nnz = nnzr
graphs(1,1)%g%kr=>self%rkr
graphs(1,1)%g%lc=>self%rlc
CALL create_matrix(self%rA, graphs, self%ru, self%ru)
DEALLOCATE(graphs(1,1)%g)
!---The values are copied entry by entry (gidx), so the reduced matrix must keep this CSR order
IF(.NOT.native_matrix_cast(Ar,self%rA))CALL oft_abort('Native reduced matrix required','pinned_lu_build',__FILE__)
IF((Ar%nnz/=nnzr).OR.ANY(Ar%kr/=self%rkr).OR.ANY(Ar%lc/=self%rlc)) &
  CALL oft_abort('Reduced matrix structure reordered by create_matrix','pinned_lu_build',__FILE__)
DEALLOCATE(self%rkr, self%rlc) ! create_matrix keeps its own copy
self%inner%A=>self%rA
IF(oft_env%head_proc)WRITE(*,'(A,I9,A,I9,A,I9,A,I10,A,I11,A)')' Pinned-DOF LU: ',npin,' of ',self%n, &
  ' unknowns pinned; reduced system ',self%nred,' unknowns, ',nnzr,' nonzeros (full ',Af%nnz,')'
END SUBROUTINE pinned_lu_build
!---------------------------------------------------------------------------
!> Pad the reduced CSR structure (rkr, rlc, gidx; columns sorted per row) to the pattern of A + A^T. Added entries get
!! gidx = 0 (value 0). nnzr is updated
!---------------------------------------------------------------------------
SUBROUTINE pinned_lu_symmetrize(self, nnzr)
CLASS(mugtok_pinned_lu), INTENT(inout) :: self
INTEGER(i4), INTENT(inout) :: nnzr
INTEGER(i4), ALLOCATABLE :: tkr(:), tlc(:), tpos(:), nkr(:), nlc(:), ngidx(:)
INTEGER(i4) :: i, j, k, a, b, ea, eb, n, nnew, nadd
n = self%nred
!---Transpose pattern (rows of A^T = columns of A; columns come out sorted)
ALLOCATE(tkr(n+1), tlc(nnzr), tpos(n))
tkr = 0
DO k=1,nnzr
  tkr(self%rlc(k)+1) = tkr(self%rlc(k)+1) + 1
END DO
tkr(1) = 1
DO i=1,n
  tkr(i+1) = tkr(i+1) + tkr(i)
END DO
tpos = tkr(1:n)
DO i=1,n
  DO k=self%rkr(i),self%rkr(i+1)-1
    j = self%rlc(k)
    tlc(tpos(j)) = i
    tpos(j) = tpos(j) + 1
  END DO
END DO
DEALLOCATE(tpos)
!---Union row by row (two sorted lists): count, then fill
ALLOCATE(nkr(n+1))
nkr(1) = 1
DO i=1,n
  a = self%rkr(i); ea = self%rkr(i+1); b = tkr(i); eb = tkr(i+1); nnew = 0
  DO WHILE((a<ea).OR.(b<eb))
    IF(b>=eb)THEN
      a = a + 1
    ELSE IF(a>=ea)THEN
      b = b + 1
    ELSE IF(self%rlc(a)<tlc(b))THEN
      a = a + 1
    ELSE IF(self%rlc(a)>tlc(b))THEN
      b = b + 1
    ELSE
      a = a + 1; b = b + 1
    END IF
    nnew = nnew + 1
  END DO
  nkr(i+1) = nkr(i) + nnew
END DO
ALLOCATE(nlc(nkr(n+1)-1), ngidx(nkr(n+1)-1))
DO i=1,n
  a = self%rkr(i); ea = self%rkr(i+1); b = tkr(i); eb = tkr(i+1); k = nkr(i)
  DO WHILE((a<ea).OR.(b<eb))
    IF(b>=eb)THEN ! only A entries left
      nlc(k) = self%rlc(a); ngidx(k) = self%gidx(a); a = a + 1
    ELSE IF(a>=ea)THEN ! only transpose entries left: padding
      nlc(k) = tlc(b); ngidx(k) = 0; b = b + 1
    ELSE IF(self%rlc(a)<tlc(b))THEN
      nlc(k) = self%rlc(a); ngidx(k) = self%gidx(a); a = a + 1
    ELSE IF(self%rlc(a)>tlc(b))THEN
      nlc(k) = tlc(b); ngidx(k) = 0; b = b + 1
    ELSE ! in both
      nlc(k) = self%rlc(a); ngidx(k) = self%gidx(a); a = a + 1; b = b + 1
    END IF
    k = k + 1
  END DO
END DO
nadd = nkr(n+1) - 1 - nnzr
DEALLOCATE(tkr, tlc, self%rkr, self%rlc, self%gidx)
ALLOCATE(self%rkr(n+1), self%rlc(SIZE(nlc)), self%gidx(SIZE(nlc)))
self%rkr = nkr; self%rlc = nlc; self%gidx = ngidx
DEALLOCATE(nkr, nlc, ngidx)
nnzr = nnzr + nadd
IF(oft_env%head_proc)WRITE(*,'(A,I10,A)')' Pinned-DOF LU: symmetric pattern, ',nadd,' zero entries added'
END SUBROUTINE pinned_lu_symmetrize
!---------------------------------------------------------------------------
!> Write the reduced matrix in Matrix Market coordinate format (real general, 1-based, full precision)
!---------------------------------------------------------------------------
SUBROUTINE pinned_lu_dump(self, Ar)
CLASS(mugtok_pinned_lu), INTENT(in) :: self
CLASS(oft_native_matrix), INTENT(in) :: Ar
INTEGER(i4) :: io, i, k
OPEN(NEWUNIT=io, FILE=TRIM(self%dump_file), STATUS='replace', ACTION='write')
WRITE(io,'(A)')'%%MatrixMarket matrix coordinate real general'
WRITE(io,'(A)')'% mugtok_td pinned-DOF reduced approximate Jacobian (lu_dump_file)'
WRITE(io,'(3I12)')Ar%nr, Ar%nc, Ar%nnz
DO i=1,Ar%nr
  DO k=Ar%kr(i),Ar%kr(i+1)-1
    WRITE(io,'(2I10,ES25.16E3)')i, Ar%lc(k), Ar%M(k)
  END DO
END DO
CLOSE(io)
IF(oft_env%head_proc)WRITE(*,'(4A,I10,A,I11,A)')' Pinned-DOF LU: reduced matrix written to ',TRIM(self%dump_file), &
  ' (Matrix Market, ',' n =',Ar%nr,', nnz =',Ar%nnz,')'
END SUBROUTINE pinned_lu_dump
!---------------------------------------------------------------------------
!> Apply: x_p = g_p/d_p, then the reduced solve A_ff x_f = g_f - A_fp x_p (the correction only when g_p /= 0)
!---------------------------------------------------------------------------
RECURSIVE SUBROUTINE pinned_lu_apply(self, u, g)
CLASS(mugtok_pinned_lu), INTENT(inout) :: self
CLASS(oft_vector), INTENT(inout) :: u
CLASS(oft_vector), INTENT(inout) :: g
CLASS(oft_native_matrix), POINTER :: Af
REAL(r8), POINTER, DIMENSION(:) :: gv, uv, rv, vals
INTEGER(i4) :: i, k, ip, j
IF(.NOT.ALLOCATED(self%ifree))CALL oft_abort('Pinned-DOF LU applied before update','pinned_lu_apply',__FILE__)
IF(.NOT.native_matrix_cast(Af,self%A))CALL oft_abort('Native matrix required','pinned_lu_apply',__FILE__)
IF(ASSOCIATED(Af%Mfull))THEN
  vals=>Af%Mfull
ELSE
  vals=>Af%M
END IF
NULLIFY(gv, uv, rv)
CALL g%get_local(gv)
ALLOCATE(uv(self%n))
uv = 0.d0
DO ip=1,SIZE(self%ipin)
  uv(self%ipin(ip)) = gv(self%ipin(ip))/vals(self%kdiag(ip))
END DO
ALLOCATE(rv(self%nred))
DO k=1,self%nred
  rv(k) = gv(self%ifree(k))
END DO
IF(ANY(uv/=0.d0))THEN ! column coupling to nonzero pinned values
  self%npin_corr = self%npin_corr + 1
  DO k=1,self%nred
    i = self%ifree(k)
    DO j=Af%kr(i),Af%kr(i+1)-1
      IF(self%fmap(Af%lc(j))==0)rv(k) = rv(k) - vals(j)*uv(Af%lc(j))
    END DO
  END DO
END IF
CALL self%rg%restore_local(rv)
CALL self%ru%set(0.d0)
CALL self%inner%apply(self%ru, self%rg)
CALL self%ru%get_local(rv)
DO k=1,self%nred
  uv(self%ifree(k)) = rv(k)
END DO
CALL u%restore_local(uv)
DEALLOCATE(gv, uv, rv)
END SUBROUTINE pinned_lu_apply
!---------------------------------------------------------------------------
!> Delete the pinned-DOF LU and its inner solver
!---------------------------------------------------------------------------
SUBROUTINE pinned_lu_delete(self, propogate)
CLASS(mugtok_pinned_lu), INTENT(inout) :: self
LOGICAL, OPTIONAL, INTENT(in) :: propogate !< Interface only: the inner solver is always deleted
IF(PRESENT(propogate))CONTINUE
IF(ASSOCIATED(self%inner))THEN
  CALL self%inner%delete(); DEALLOCATE(self%inner)
END IF
IF(ALLOCATED(self%ifree))THEN
  CALL self%rA%delete(); DEALLOCATE(self%rA)
  CALL self%ru%delete(); CALL self%rg%delete(); DEALLOCATE(self%ru, self%rg)
  DEALLOCATE(self%ifree, self%fmap, self%ipin, self%kdiag, self%gidx)
END IF
IF(ASSOCIATED(self%rstitch))DEALLOCATE(self%rstitch, self%rmap)
NULLIFY(self%A)
END SUBROUTINE pinned_lu_delete
!---------------------------------------------------------------------------
!> Factorize the preconditioner now (pre%update only flags a refactor, which otherwise happens at the first
!! application inside GMRES), so the step timers separate the factorization (LU) from the solves. Costs one
!! extra triangular solve of a zero right-hand side; the factorization itself is unchanged.
!---------------------------------------------------------------------------
SUBROUTINE pre_factor_now(self)
CLASS(oft_mugtok_td), INTENT(inout) :: self
CLASS(oft_vector), POINTER :: x, g
CALL self%u%new(x)
CALL self%u%new(g)
CALL x%set(0.d0)
CALL g%set(0.d0)
CALL self%pre%apply(x, g)
CALL x%delete(); CALL g%delete()
DEALLOCATE(x, g)
CALL lu_status_check(self)
END SUBROUTINE pre_factor_now
!---------------------------------------------------------------------------
!> Report the MUMPS status of the last factorization (oft_lu does not check it): an error (INFOG(1) < 0) or warning
!! (> 0), and the delayed pivots (INFOG(13)) and null pivots (INFOG(28)) that signal a degraded factorization
!---------------------------------------------------------------------------
SUBROUTINE lu_status_check(self)
CLASS(oft_mugtok_td), INTENT(inout) :: self
IF(.NOT.ASSOCIATED(self%lu))RETURN
SELECT TYPE(lu=>self%lu)
  TYPE IS(oft_lusolver)
#ifdef HAVE_MUMPS
    IF(lu%package(1:5)=='mumps')THEN
      IF(lu%mumps_struct%infog(1)/=0 .OR. lu%mumps_struct%infog(13)>0 .OR. lu%mumps_struct%infog(28)>0)THEN
        WRITE(*,'(A,I6,A,I10,A,I10,A,I10)')' MUMPS status: INFOG(1) =',lu%mumps_struct%infog(1),'  INFOG(2) =', &
          lu%mumps_struct%infog(2),'  delayed pivots INFOG(13) =',lu%mumps_struct%infog(13), &
          '  null pivots INFOG(28) =',lu%mumps_struct%infog(28)
      END IF
      IF(lu%mumps_struct%infog(1)<0)CALL oft_warn('MUMPS factorization failed (INFOG(1) < 0): the preconditioner is invalid')
    END IF
#endif
END SELECT
END SUBROUTINE lu_status_check
!---------------------------------------------------------------------------
!> Wall-clock time [s] (SYSTEM_CLOCK, 64-bit counter) for the step timers
!---------------------------------------------------------------------------
FUNCTION tm_now() RESULT(t)
REAL(r8) :: t
INTEGER(8) :: c, rate
CALL SYSTEM_CLOCK(c, rate)
t = REAL(c,8)/REAL(rate,8)
END FUNCTION tm_now


END MODULE mugtok_td