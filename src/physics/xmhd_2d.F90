!---------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!---------------------------------------------------------------------------
!> @file xmhd_2d.F90
!
!> Solve time-dependent MHD equations in 2D with lagrange basis set
!---------------------------------------------------------------------------
MODULE xmhd_2d
#if !defined(XMHD_RST_LEN)
#define XMHD_RST_LEN 5
#endif
#define XMHD_ITCACHE 10
USE oft_base
USE oft_io, ONLY: hdf5_read, hdf5_write, oft_file_exist, &
  hdf5_field_exist, oft_bin_file, xdmf_plot_file
USE oft_quadrature
USE oft_mesh_type, ONLY: oft_bmesh, cell_is_curved
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct_surf
!
USE oft_la_base, ONLY: oft_vector, oft_matrix, oft_local_mat, oft_vector_ptr, &
  vector_extrapolate, oft_graph, oft_graph_ptr
USE oft_solver_utils, ONLY: create_solver_xml, create_diag_pre
USE oft_deriv_matrices, ONLY: oft_noop_matrix, oft_mf_matrix
USE oft_solver_base, ONLY: oft_solver
USE oft_native_solvers, ONLY: oft_nksolver, oft_native_gmres_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre, create_native_pre
!
USE fem_base, ONLY: oft_ml_fem_type
USE fem_composite, ONLY: oft_fem_comp_type
USE fem_utils, ONLY: fem_dirichlet_diag, fem_dirichlet_vec, bfem_map_flag
USE oft_lag_basis, ONLY: oft_lag_setup,oft_scalar_bfem, oft_blag_eval, oft_blag_geval, oft_2D_lagrange_cast
USE oft_blag_operators, ONLY: oft_blag_vproject,oft_blag_project, oft_blag_getmop, oft_lag_bginterp
USE oft_scalar_inits, ONLY: poss_scalar_bfield
USE mhd_utils, ONLY: mu0, elec_charge, proton_mass
USE oft_gs, ONLY: gs_epsilon
USE oft_la_utils, ONLY: create_matrix
IMPLICIT NONE
#include "local.h"
#if !defined(TDIFF_RST_LEN)
#define TDIFF_RST_LEN 5
#endif
PRIVATE

!------------------------------------------------------------------------------
!> Interface for an optional temperature closure. When supplied (compressible
!! runs only), the temperature and its spatial gradient are computed pointwise
!! from the other local fields via this subroutine, instead of being
!! reconstructed from the temperature field's own degrees of freedom. This lets
!! T be a prescribed function (e.g. T = T(psi)) with no separate field to evolve
!! or project. The temperature DOFs should be pinned (T_bc=.TRUE.) in this mode.
!------------------------------------------------------------------------------
ABSTRACT INTERFACE
  SUBROUTINE xmhd_2d_temp_func(coords, n, dn, psi, dpsi, by, dby, T, dT, dT_dpsi)
    IMPORT :: r8
    REAL(r8), INTENT(in) :: coords(3) !< Physical coordinates (R, phi, Z)
    REAL(r8), INTENT(in) :: n         !< Physical number density at the point
    REAL(r8), INTENT(in) :: dn(3)     !< Gradient of the number density
    REAL(r8), INTENT(in) :: psi       !< Total poloidal flux (solved + vacuum)
    REAL(r8), INTENT(in) :: dpsi(3)   !< Gradient of the total poloidal flux
    REAL(r8), INTENT(in) :: by        !< Toroidal field function (R*B_phi)
    REAL(r8), INTENT(in) :: dby(3)    !< Gradient of the toroidal field function
    REAL(r8), INTENT(out) :: T        !< Temperature at the point
    REAL(r8), INTENT(out) :: dT(3)    !< Spatial gradient of the temperature
    REAL(r8), INTENT(out), OPTIONAL :: dT_dpsi !< Derivative dT/dpsi (of T wrt the poloidal-flux value); needed for the resistivity Jacobian when eta=eta(T(psi))
  END SUBROUTINE xmhd_2d_temp_func
END INTERFACE

!------------------------------------------------------------------------------
!> Interface for an optional closure that tests whether the temperature sink
!! term (T_sink/tau_sink) should be applied at a point, evaluated pointwise at
!! each quadrature point (like xmhd_2d_temp_func). When not supplied, the sink
!! term is never applied.
!------------------------------------------------------------------------------
ABSTRACT INTERFACE
  FUNCTION xmhd_2d_sink_func(coords, psi) RESULT(apply_sink)
    IMPORT :: r8
    REAL(r8), INTENT(in) :: coords(3) !< Physical coordinates (R, phi, Z)
    REAL(r8), INTENT(in) :: psi       !< Total poloidal flux at the point
    LOGICAL :: apply_sink             !< True if the sink term should be applied at this point
  END FUNCTION xmhd_2d_sink_func
END INTERFACE

!------------------------------------------------------------------------------
!> Object to compute left-hand side of system for nonlinear solves
!------------------------------------------------------------------------------
TYPE, extends(oft_noop_matrix) :: xmhd_2d_nlfun
  REAL(r8) :: dt = -1.d0 !< time step
  REAL(r8) :: diag_vals(5) = 0.d0 !< diagnostic values
  TYPE(oft_xmhd_2d_sim), pointer :: parent_sim => NULL() !< pointer to parent simulation object for access to parameters
  CONTAINS
  !> Apply the matrix
  PROCEDURE :: apply_real => nlfun_apply
END TYPE xmhd_2d_nlfun

!------------------------------------------------------------------------------
!> Object to compute left-hand side of system for linear solves
!------------------------------------------------------------------------------
TYPE, extends(oft_noop_matrix) :: xmhd_2d_mfun
  REAL (r8) :: diag_vals(5) = 0.d0 !< diagnostic values
  TYPE(oft_xmhd_2d_sim), pointer :: parent_sim => NULL() !< pointer to parent simulation object for access to parameters
  CONTAINS
  !> Apply the matrix
  PROCEDURE :: apply_real => mfun_apply
END TYPE xmhd_2d_mfun
!------------------------------------------------------------------------------
!> Main 2D MHD simulation object
!------------------------------------------------------------------------------
TYPE, public :: oft_xmhd_2d_sim
  LOGICAL :: mfnk = .FALSE. !< Use matrix free method?
  LOGICAL :: cyl_flag = .FALSE. !Use cylindrical coordinates
  LOGICAL :: incomp = .FALSE. !Run incompressible MHD?
  LOGICAL :: linear = .FALSE. !Run sim. in linear mode
  LOGICAL :: drop_convection = .FALSE. !< Drop the convective derivative (v.grad(v)) term from the momentum equation. Default off (full nonlinear momentum equation)
  LOGICAL :: evolve_pressure = .FALSE. !< Add -(T/n)*D_diff*lap(n)/(gamma-1) to the temperature equation so that density diffusion conserves pressure (p=nT) instead of acting as a source/sink of pressure. Default off
  LOGICAL :: timestep_cn = .FALSE. ! Use Crank-Nicolson timestep
  INTEGER(i4) :: nsteps = -1 !< # of timesteps
  INTEGER(i4) :: rst_base = 0 !< starting index of restart files
  INTEGER(i4) :: rst_freq = 10 !< frequency to generate restart files
  INTEGER(i4) :: pre_freq = 1 !< frequency to update preconditioner
  INTEGER(i4) :: ittarget = 40 !< Needs docs
  REAL(r8) :: dt = -1.d0 !< timestep
  REAL(r8) :: jac_dt = -1.d0 !< timestep for computing  approximate jacobian
  REAL(r8) :: t = 0.d0 !< current time
  REAL(r8), ALLOCATABLE :: chi(:) !< thermal diffusivity, by region. When chi_aniso=.FALSE. this is the (isotropic) diffusivity; when .TRUE. it is the cross-field (perpendicular) diffusivity
  REAL(r8), ALLOCATABLE :: kappa(:) !< Optional thermal conductivity kappa=chi*n [1/(m s)], by region. If allocated, it is used in place of chi(:), with chi=kappa/n evaluated pointwise (cross-field value when chi_aniso=.TRUE.)
  LOGICAL :: chi_aniso = .FALSE. !< If true, use anisotropic thermal conduction: chi(:) is the cross-field diffusivity and the field-aligned diffusivity is chi(:)*chi_par_mult (default false: isotropic, using chi(:) in all directions)
  REAL(r8) :: chi_par_mult = 1.d5 !< Ratio of field-aligned to cross-field thermal diffusivity when chi_aniso=.TRUE.
  REAL(r8), ALLOCATABLE :: nu(:) !< kinematic viscosity [m^2/s], by region. This is the TOTAL viscosity nu1+nu2 (see nu2_ratio); the momentum equation uses nu1=nu/(1+nu2_ratio) as the shear (grad^2) coefficient and nu2=nu1*nu2_ratio as the bulk (grad(div)) coefficient
  REAL(r8), ALLOCATABLE :: nu_n(:) !< Optional fixed dynamic viscosity, given as nu*n [1/(m s)], by region. If allocated, it is used in place of nu(:), with the (total) kinematic viscosity nu=nu_n/n evaluated pointwise, so the dynamic viscosity m_i*n*nu is uniform within a region (as with M3D-C1's amu/amuc); nu2_ratio splits it into shear and bulk parts as usual
  LOGICAL :: hyper_visc = .FALSE. !< Hyperviscosity -nu4*grad^4(v) in the momentum equation (set before setup). As the hyper-diffusivity d2_dens of xmhd.F90, through auxiliary Lagrange fields W_k = (vector Laplacian of v)_k/w_scale, one per velocity component (fields 8.., after by): W_k is defined weakly by int(phi W_k) + int(grad(phi).grad(v_k))/w_scale (+ the cylindrical v_k/R^2 part for R, phi) = 0, and the momentum flux nu1*grad(v_k) gains -nu4*w_scale*grad(W_k). W = 0 wherever v is Dirichlet (no-slip wall), the second boundary condition of the grad^4 operator
  LOGICAL :: hyper_visc_pol = .FALSE. !< With hyper_visc: hyperviscosity on the poloidal components (v_R, v_Z) only (2 auxiliary fields instead of 3)
  INTEGER(i4) :: w_ind(3) = 0 !< Field index of the auxiliary W field for each velocity component (R, phi, Z); 0 = none
  REAL(r8), ALLOCATABLE :: nu4(:) !< Kinematic hyperviscosity [m^4/s], by region (with hyper_visc; allocated as 0 by setup)
  REAL(r8), ALLOCATABLE :: nu4_n(:) !< Optional fixed dynamic hyperviscosity nu4*n [m^2/s], by region: if allocated, nu4 = nu4_n/n pointwise (as nu_n)
  INTEGER(i4), ALLOCATABLE :: jac_mask(:,:) !< Block mask of the Jacobian (with hyper_visc: W_k couples only to v_k and itself), as xmhd.F90's xmhd_mat_mask; unallocated = all blocks
  REAL(r8) :: w_scale = 1.d0 !< Scale of the auxiliary W fields, (order/hrms)^2 (as xmhd.F90's n2_scale/j2_scale), so that W ~ v in magnitude
  REAL(r8) :: visc_sol_mult = 1.d0 !< Multiplier on the kinematic viscosity in cold (SOL) plasma: nu -> nu*(1+(visc_sol_mult-1)*f(T)) with f = (1-tanh((T-visc_sol_T0)/visc_sol_dT))/2, so f~1 for T << visc_sol_T0 and ~0 in the hot core. T is the frozen per-step snapshot when T is evolved with Spitzer eta (so the factor is constant over a step and adds no Jacobian terms), else the current T. 1 = off
  REAL(r8) :: visc_sol_T0 = 50.d0 !< Temperature [eV] at the middle of the visc_sol_mult transition
  REAL(r8) :: visc_sol_dT = 10.d0 !< Width [eV] of the visc_sol_mult tanh transition
  LOGICAL :: visc_sol_on_psi = .FALSE. !< Key the visc_sol_mult boost on normalized flux instead of T: f = (1+tanh((psiN-visc_sol_psiN0)/visc_sol_dpsiN))/2, so f~1 outside the LCFS (psiN > 1) and ~0 inside; psiN = (psi_axis-psi)/(psi_axis-psi_lcfs) from psi_norm_bounds, using the current iterate's psi (no Jacobian term for the psi dependence)
  REAL(r8) :: visc_sol_psiN0 = 1.d0 !< Normalized flux at the middle of the psi-keyed visc_sol_mult transition
  REAL(r8) :: visc_sol_dpsiN = 0.002d0 !< Width in normalized flux of the psi-keyed visc_sol_mult transition
  REAL(r8) :: drag_rate = 0.d0 !< Linear drag rate kappa [1/s] on the poloidal velocity (R and Z): adds +kappa*v to dv/dt, i.e. a force -m_i*n*kappa*v_pol in the MHD region (a TSC-style 'drag term'). Not gradient based, so it damps flow at all scales equally and adds no wall-layer dissipation; 0 = off
  REAL(r8) :: kappa_sol = -1.d0 !< Cross-field conductivity kappa=chi*n [1/(m s)] on open field lines (lower or higher than kappa(reg)): kappa_perp -> kappa(reg) + (kappa_sol - kappa(reg))*f with f = (1+tanh((psiN-kappa_sol_psiN0)/kappa_sol_dpsiN))/2 (psiN from psi_norm_bounds, current iterate's psi, no Jacobian term for the psi dependence); the field-aligned conductivity chi_par_mult*kappa(reg) is kept. For a TQ kappa_perp raised only inside the LCFS. <= 0 or kappa not allocated: off
  REAL(r8) :: kappa_sol_psiN0 = 1.d0 !< Normalized flux at the middle of the kappa_sol transition
  REAL(r8) :: kappa_sol_dpsiN = 0.01d0 !< Width in normalized flux of the kappa_sol transition
  REAL(r8) :: psi_norm_bounds(2) = [0.d0,1.d0] !< [LCFS, axis] poloidal flux for psiN (set by the caller each step, e.g. from gs_equil%plasma_bounds)
  REAL(r8) :: nu2_ratio = 0.d0 !< Ratio nu2/nu1 of bulk (compressive) to shear kinematic viscosity. Adds a -nu2*grad(div(v)) bulk-viscosity term to the momentum equation, damping compressive motion independently of shear (nu1). Default 0 recovers the original pure-shear (grad^2) viscosity exactly, with nu1=nu(:)
  REAL(r8), ALLOCATABLE :: gamma(:) !< adiabatic index, by region, by region
  REAL(r8), ALLOCATABLE :: D_diff(:) !< diffusivity, by region
  REAL(r8) :: k_boltz = elec_charge !< Boltzmann constant (use elec_charge for T in eV)
  REAL(r8) :: den_scale = 1.d19 !< scale factor used to normalize density
  PROCEDURE(xmhd_2d_temp_func), POINTER, NOPASS :: T_func => NULL() !< Optional closure giving T (and dT) as a function of the local fields; when associated (compressible only), T is evaluated from this instead of from its own DOFs
  PROCEDURE(xmhd_2d_sink_func), POINTER, NOPASS :: sink_func => NULL() !< Optional closure testing whether the temperature sink term should be applied at a point; evaluated pointwise at each quadrature point (compressible only)
  REAL(r8) :: T_sink = -1.d0 !< Temperature the sink term relaxes towards where `sink_func` returns true, dT/dt = -(T-T_sink)/tau_sink. Only meaningful when `tau_sink>0`
  REAL(r8) :: tau_sink = -1.d0 !< Relaxation timescale for the temperature sink term. The sink term is disabled unless explicitly set to a positive value
  REAL(r8) :: rad_tau = -1.d0 !< One-sided radiation-like sink (crude radiation model, e.g. for a radiative thermal quench): dT/dt = -smax(T - rad_T0)/rad_tau, smax(x) = (x + sqrt(x^2 + rad_dT^2))/2, so it only cools plasma hotter than ~rad_T0 and leaves colder plasma (e.g. the SOL) essentially untouched. Applied in the whole MHD region, independent of sink_func. <= 0 disables (default)
  REAL(r8) :: rad_T0 = 10.d0 !< Temperature [eV] the radiation-like sink relaxes hot plasma towards (see rad_tau)
  REAL(r8) :: rad_dT = 1.d0 !< Width [eV] of the smooth max in the radiation-like sink (see rad_tau); cooling rate at T = rad_T0 is rad_dT/(2 rad_tau)
  REAL(r8) :: T_floor = -1.d0 !< Temperature floor [eV], per-cell scheme of the 3D xmhd.F90 (temp_floor): (1) every term except the dT/dt mass term uses max(T,T_floor); (2) cells where T < T_floor at any quadrature point are flagged (T_floor_flag = max (T_floor-T)/T_floor); at each step start the per-cell source T_floor_src = max(T_floor_src/2, min(2,flag)) (dropped below 1e-2) adds heating dT/dt = +T_floor_src*T_floor/(4 dt) in that cell (explicit, no Jacobian term). <= 0 disables; compressible, evolved T only
  REAL(r8) :: p_floor_T = -1.d0 !< Momentum-only pressure floor [eV]: the pressure force in the momentum equation uses p_m = 2 n k T_m with T_m = smooth max(T, p_floor_T) (so grad p_m = 2k (T_m grad n + s grad T), s = dT_m/dT in [0,1]); the temperature equation is unchanged. <= 0 disables
  REAL(r8) :: p_floor_dT = 1.d0 !< Width [eV] of the smooth max for p_floor_T: T_m = (T + p_floor_T + sqrt((T-p_floor_T)^2 + p_floor_dT^2))/2
  REAL(r8) :: T_floor_cap = 2.d0 !< Cap on the per-cell floor source amplitude T_floor_src (the flag is the relative deficit (T_floor-T)/T_floor); 2 = xmhd.F90
  REAL(r8) :: T_floor_rate = 0.25d0 !< Floor heating per step as a fraction of T_floor*T_floor_src: dT/dt = T_floor_rate*T_floor_src*T_floor/dt (0.25 = xmhd.F90's 1/4)
  REAL(r8), ALLOCATABLE :: T_floor_flag(:) !< Per cell: max (T_floor-T)/T_floor seen since the last source update (see T_floor)
  REAL(r8), ALLOCATABLE :: T_floor_src(:) !< Per cell: floor heating amplitude for the current step (see T_floor)
  LOGICAL :: use_spitzer = .FALSE. !< If true (compressible only), override the region eta with Spitzer resistivity eta(n,T) at each quadrature point
  CLASS(oft_vector), POINTER :: T_eta => NULL() !< Snapshot of the temperature field used to evaluate the Spitzer resistivity when T is evolved. Frozen once per timestep by `xmhd_2d_freeze_eta_temp` so that eta is identical in the RHS (dt=0) and LHS (dt>0) evaluations of the residual; see that routine for why this matters
  CLASS(oft_vector), POINTER :: n_eta => NULL() !< Snapshot of the (normalized) density field used with `T_eta` for the Spitzer resistivity; frozen alongside it by `xmhd_2d_freeze_eta_temp`
  LOGICAL :: T_eta_valid = .FALSE. !< True once `T_eta` (and `n_eta`) hold a valid snapshot
  LOGICAL :: eta_implicit = .FALSE. !< Backward-Euler Spitzer resistivity (evolved T): eta = eta(n,T) of the current iterate in both residual passes instead of the `T_eta` snapshot. The psi equation (divided by eta) then uses (psi - psi^n)/eta with psi^n the `psi_n` snapshot, so its RHS (dt=0) pass contributes nothing on the plasma cells and no grad(eta) term arises; F uses eta inside its diffusion flux. Ohmic heating uses the same implicit eta. Jacobian: d(eta)/dT couplings in the (psi,T) and (F,T) blocks
  LOGICAL :: eta_implicit_jac = .TRUE. !< With eta_implicit: add the d(eta)/dT couplings to the (psi,T) and (F,T) blocks of the approximate Jacobian (preconditioner only; the matrix-free Newton product always has them). .FALSE. leaves them out, for testing whether they help the preconditioner
  CLASS(oft_vector), POINTER :: psi_n => NULL() !< Snapshot of psi (field 6, without psi_vac) at the start of the step, taken with `T_eta` by `xmhd_2d_freeze_eta_temp`; used by `eta_implicit`
  LOGICAL :: ohmic = .FALSE. !< Ohmic heating eta*J^2 in the temperature equation (compressible, evolved T only). The current is frozen once per timestep by `xmhd_2d_freeze_ohmic` (explicit source, no Jacobian term); eta and n are the same frozen values as for the Spitzer resistivity
  LOGICAL :: ohmic_eta_implicit = .FALSE. !< With `ohmic` and lagged eta (eta_implicit off): evaluate the eta in the Ohmic heating from the current Newton iterate's T (backward Euler for the heating only; psi and F keep the frozen eta, as M3D-C1). Removes the step-to-step T/Ohmic-power alternation of the explicit source in conduction-limited cold plasma (step factor ~ -1.5*(T-T_wall)/(T-T_off)). The current and density stay frozen; Jacobian: d(eta)/dT*J^2/(n k) in the (T,T) block
  CLASS(oft_vector), POINTER :: ohm_q => NULL() !< Frozen q = Delta*psi/R (cylindrical; lap(psi) otherwise) from a mass-matrix projection, so that mu0*J_phi = -q
  CLASS(oft_vector), POINTER :: ohm_by => NULL() !< Frozen F (= R B_phi, field 7), for J_pol = grad(F) x grad(phi)/mu0
  LOGICAL :: ohm_valid = .FALSE. !< True once `ohm_q` and `ohm_by` hold a valid snapshot
  REAL(r8) :: ohm_power = 0.d0 !< Total Ohmic power [W] (2*pi*R-weighted in cylindrical geometry) over the MHD region, from the last `xmhd_2d_freeze_ohmic`
  CLASS(oft_matrix), POINTER :: ohm_mop => NULL() !< Lagrange mass matrix for the J_phi projection
  CLASS(oft_solver), POINTER :: ohm_minv => NULL() !< CG solver for the J_phi projection
  REAL(r8), ALLOCATABLE :: m_i(:) !< ion mass, by region
  REAL(r8), ALLOCATABLE :: eta(:, :) !< electrical resistivity, in units of mu0, by region. First column is in plane, second column is out of plane (for anisotropic resistivity)
  LOGICAL, ALLOCATABLE :: ignore_rmask(:) !< Mask for regions to ignore when populating physics (defaults to false)
  REAL(r8) :: lin_tol = 1.d-8 !< absolute tolerance for linear solver
  REAL(r8) :: nl_tol = 1.d-5 !< absolute tolerance for nonlinear solver
  REAL (r8) :: B_0(3) = 0.d0 !< background, static magnetic field
  LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: n_bc => NULL() !< n BC flag
  LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: velx_bc => NULL() !< vel BC flag
  LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: vely_bc => NULL() !< vel BC flag
  LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: velz_bc => NULL() !< vel BC flag
  LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: slip_bc => NULL() !< Free-slip wall DOFs (mugtok_td slip_wall): only the normal (R,Z) velocity is constrained (v.n = 0) and the tangential velocity is free, so the wall exerts no viscous drag (zero tangential stress is the natural condition of the grad(phi).grad(v) viscous term). Not associated = off
  REAL(r8), ALLOCATABLE :: slip_n(:,:) !< (2,ne) unit wall normal (R,Z) at the slip_bc DOFs (consistent normal: int grad(phi_j) over the MHD cells)
  LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: T_bc => NULL() !< T BC flag
  LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: psi_bc => NULL() !< psi BC flag
  LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: by_bc => NULL() !< by BC flag
  TYPE(oft_fem_comp_type), POINTER :: fe_rep => NULL() !< Finite element representation for solution field
  TYPE(xdmf_plot_file) :: xdmf_plot
  CLASS(oft_vector), POINTER :: u => NULL() !< current solution vector
  CLASS(oft_vector), POINTER :: psi_vac => NULL() !< vacuum poloidal flux offset added to the psi field (matches psi/oft_blagrange space)
  CLASS(oft_vector), POINTER :: u0 => NULL() !< equilibrium solution vector (used for linearization if linear = True)
  CLASS(oft_matrix), POINTER :: jacobian => NULL() !< approximate jacobian matrix
  TYPE(oft_mf_matrix), POINTER :: mf_mat => NULL() !< Matrix free operator
  TYPE(xmhd_2d_nlfun), POINTER :: nlfun => NULL() !< Nonlinear function
  TYPE(xmhd_2d_mfun), POINTER :: mfun => NULL() !< mass matrix function
  TYPE(xml_node):: xml_root !< XML root element
  TYPE(xml_node):: xml_pre_def !< XML element for preconditioner definition
  contains
  !> Setup
  PROCEDURE :: setup => setup
  !> Set default boundary conditions
  PROCEDURE :: setup_bc => setup_bc
  !> Run simulation
  PROCEDURE :: run_simulation => run_simulation
  !> Run simulation in linear mode
  PROCEDURE :: run_lin_simulation => run_lin_simulation
  !> Save restart file
  PROCEDURE :: rst_save => rst_save
  !> Load restart file
  PROCEDURE :: rst_load => rst_load
END TYPE oft_xmhd_2d_sim
TYPE(oft_xmhd_2d_sim), POINTER :: current_sim => NULL() !Active 2D MHD simulation
LOGICAL, PUBLIC :: spitzer_smooth = .FALSE. !< Smooth cap in spitzer_eta: eta = 1/(sigma_Spitzer + 1/eta_cap) (conductivities add) instead of min(eta_Spitzer, eta_cap). Removes the kink (d(eta)/dT jumping from 0 to its steepest value at the cap, T - T_off = (spitzer_fac*C/eta_cap)^(2/3), 0.31 eV for spitzer_fac = 1) that makes Newton non-smooth with eta_implicit. Same limits: eta -> eta_cap below T_off, -> eta_Spitzer far above; at the old cap point eta is eta_cap/2
REAL(r8), PUBLIC :: spitzer_T_off = 7.5d0 !< Temperature offset T_off [eV] in spitzer_eta, eta ~ (T - T_off)^(-3/2). 7.5 = M3D-C1 eta_te_offset (all runs before 2026-11-24); 0 = plain Spitzer
REAL(r8), PUBLIC :: spitzer_fac = 1.d0 !< Factor on the Spitzer coefficient in spitzer_eta (applied before the cap). 1 = the perpendicular coefficient 1.03e-4*Z*lnLam used so far; 0.511 = parallel Spitzer (the 0.51 Spitzer-Harm factor for Z=1), which is what M3D-C1's eta field shows (eta_C1 = 0.511 x this formula, 2026-10-27)
!
CLASS(multigrid_mesh), POINTER :: mg_mesh => NULL() !< Multigrid mesh object
CLASS(oft_bmesh), POINTER, PUBLIC :: mesh => NULL() !< Current mesh level
TYPE(oft_ml_fem_type), TARGET, PUBLIC :: ML_oft_blagrange !< Multilevel finite element representation
CLASS(oft_scalar_bfem), POINTER, PUBLIC :: oft_blagrange => NULL() !< Lagrange finite element representation
TYPE(oft_ml_fem_type), TARGET, PUBLIC :: ML_oft_blagrange_p !< Multilevel finite element representation for pressure (if incompressible)
CLASS(oft_scalar_bfem), POINTER, PUBLIC :: oft_blagrange_p => NULL() !< Lagrange finite element representation for pressure (if incompressible)
PUBLIC xmhd_2d_plot, build_approx_jacobian, xmhd_2d_freeze_eta_temp, xmhd_2d_freeze_ohmic, xmhd_2d_floor_update, xmhd_2d_force_terms
CONTAINS

!---------------------------------------------------------------------------
!Main driver for 2D MHD nonlinear time advance
!---------------------------------------------------------------------------
subroutine run_simulation(self)
class(oft_xmhd_2d_sim), target, intent(inout) :: self
type(oft_nksolver) :: nksolver
!---Solver objects
class(oft_vector), pointer :: u,v,up
type(oft_native_gmres_solver), target :: solver
type(oft_timer) :: mytimer
!---History file fields
TYPE(oft_bin_file) :: hist_file
integer(i4) :: hist_i4(3)
real(4) :: hist_r4(6)
!---Timestep control
integer(i4) :: itcount(XMHD_ITCACHE)
real(r8) :: dtin,dthist(XMHD_ITCACHE)
!---
!---Extrapolation fields
integer(i4), parameter :: maxextrap=2
integer(i4) :: nextrap
real(r8), allocatable, dimension(:) :: extrapt
type(oft_vector_ptr), allocatable, dimension(:) :: extrap_fields
!---
character(LEN=TDIFF_RST_LEN) :: rst_char
integer(i4) :: i,j,io_stat,rst_tmp,npre
real(r8) :: n_avg, u_avg(3), T_avg, psi_avg, by_avg,elapsed_time
real(r8), pointer :: plot_vals(:),plot_vec(:,:)
current_sim=>self
!---------------------------------------------------------------------------
! Create solver fields
!---------------------------------------------------------------------------
call self%fe_rep%vec_create(u)
call self%fe_rep%vec_create(up)
call self%fe_rep%vec_create(v)
!---

ALLOCATE(extrap_fields(maxextrap),extrapt(maxextrap))
DO i=1,maxextrap
  CALL self%fe_rep%vec_create(extrap_fields(i)%f)
  extrapt(i)=0.d0
END DO
nextrap=0
!---Set initial time and load initial solution vector from driver
self%t=0.d0
CALL u%add(0.d0,1.d0,self%u)
!---Create initial conditions restart file
104 FORMAT (I TDIFF_RST_LEN.TDIFF_RST_LEN)
WRITE(rst_char,104)0
CALL self%rst_save(u, self%t, self%dt, 'xmhd2d_'//rst_char//'.rst', 'U')

!---Freeze the resistivity temperature for the first Jacobian build
CALL xmhd_2d_freeze_eta_temp(self,u)
CALL xmhd_2d_freeze_ohmic(self,u)

!---Fill timestep control cache
itcount=self%ittarget
dthist=self%dt
dtin=self%dt
!---------------------------------------------------------------------------
! Setup linear solver
!---------------------------------------------------------------------------
self%jac_dt=self%dt
IF(self%timestep_cn)self%jac_dt=self%dt/2.d0
CALL build_approx_jacobian(self,u)
IF(self%mfnk)THEN
  ALLOCATE(self%mf_mat)
  CALL up%set(1.d0)
  CALL self%mf_mat%setup(u,self%nlfun,up)
  self%mf_mat%b0=1.d-5
  solver%A=>self%mf_mat
ELSE
  solver%A=>self%jacobian
END IF
solver%its=self%ittarget*4
solver%atol=self%lin_tol
solver%itplot=1
solver%nrits=40
solver%pm=oft_env%pm
NULLIFY(solver%pre)
IF(self%xml_pre_def%associated())THEN
  CALL create_solver_xml(solver%pre,self%xml_pre_def)
ELSE IF(self%incomp)THEN
  ! If incompressible, default to a complete LU preconditioner
  CALL create_native_pre(solver%pre,"lu")
ELSE
  CALL create_diag_pre(solver%pre)
END IF
solver%pre%A=>self%jacobian

!---------------------------------------------------------------------------
! Setup nonlinear solver
!---------------------------------------------------------------------------
nksolver%A=>self%nlfun
nksolver%J_inv=>solver
nksolver%its=30
nksolver%atol=self%nl_tol
nksolver%rtol=1.d-20 ! Disable relative tolerance
IF(self%mfnk)THEN
  nksolver%J_update=>mfnk_update
  nksolver%up_freq=1
ELSE
  nksolver%J_update=>update_jacobian
  nksolver%up_freq=4
END IF

!---------------------------------------------------------------------------
! Setup history file
!---------------------------------------------------------------------------
IF(oft_env%head_proc)THEN
  CALL hist_file%setup('xmhd_2d.hist', desc="History file for non-linear 2D xMHD run")
  CALL hist_file%add_field('ts',   'i4', desc="Time step index")
  CALL hist_file%add_field('lits', 'i4', desc="Linear iteration count")
  CALL hist_file%add_field('nlits','i4', desc="Non-linear iteration count")
  CALL hist_file%add_field('time', 'r4', desc="Simulation time [s]")
  CALL hist_file%add_field('men',  'r4', desc="Magnetic energy [J*(2*mu0)]")
  CALL hist_file%add_field('ven',  'r4', desc="Kinetic energy [J]")
  CALL hist_file%add_field('ne',   'r4', desc="Average density [m^-3]")
  CALL hist_file%add_field('ti',   'r4', desc="Average temperature [eV]")
  CALL hist_file%add_field('stime','r4', desc="Walltime [s]")
  CALL hist_file%write_header
  CALL hist_file%open ! Open history file
END IF

!---------------------------------------------------------------------------
! Begin time stepping
!---------------------------------------------------------------------------
npre=0
DO i=1,self%nsteps
  IF(oft_env%head_proc)CALL mytimer%tick()
  !---Freeze eta's temperature at the start of the step, so the RHS and LHS
  !   passes below use the same resistivity
  CALL xmhd_2d_freeze_eta_temp(self,u)
  CALL xmhd_2d_freeze_ohmic(self,u)
  IF(self%timestep_cn)THEN
    self%nlfun%dt=-self%dt/2.0
  ELSE
    self%nlfun%dt=0.d0
  END IF
  CALL self%nlfun%apply(u,v)
  IF(self%timestep_cn)THEN
    self%nlfun%dt=self%dt/2.0
    self%jac_dt=self%dt/2.d0
  ELSE
    self%nlfun%dt=self%dt
    self%jac_dt=self%dt
  END IF
  npre = npre + 1
  IF((.NOT.self%mfnk).OR.MOD(npre,self%pre_freq)==0)THEN
    CALL update_jacobian(u)
    CALL solver%pre%update(.TRUE.)
  END IF
  !
  DO j=maxextrap,2,-1
    CALL extrap_fields(j)%f%add(0.d0,1.d0,extrap_fields(j-1)%f)
    extrapt(j)=extrapt(j-1)
  END DO
  IF(nextrap<maxextrap)nextrap=nextrap+1
  CALL extrap_fields(1)%f%add(0.d0,1.d0,u)
  extrapt(1)=self%t
  IF(i>maxextrap)CALL vector_extrapolate(extrapt,extrap_fields,nextrap,self%t+self%dt,u)
  CALL nksolver%apply(u,v)
  IF(nksolver%cits<0)CALL oft_abort("Nonlinear solve failed","run_simulation",__FILE__)
  !---------------------------------------------------------------------------
  ! Write out initial solution progress
  !---------------------------------------------------------------------------
  n_avg=self%nlfun%diag_vals(3)/self%nlfun%diag_vals(5)
  T_avg = self%nlfun%diag_vals(4)/ self%nlfun%diag_vals(5)
  IF(oft_env%head_proc)THEN
    elapsed_time=mytimer%tock()
    hist_i4=[self%rst_base+i-1,nksolver%lits,nksolver%nlits]
    hist_r4=REAL([self%t,self%nlfun%diag_vals(1), self%nlfun%diag_vals(2), n_avg, T_avg,elapsed_time],4)
103 FORMAT(' Timestep',I8,ES14.6,2X,I4,2X,I4,F12.3,ES12.2)
    WRITE(*,103)self%rst_base+i,self%t+self%dt,nksolver%lits,nksolver%nlits,elapsed_time,self%dt
    IF(oft_debug_print(1))WRITE(*,*)
    CALL hist_file%write(data_i4=hist_i4, data_r4=hist_r4)
  END IF
  !---------------------------------------------------------------------------
  ! Update timestep and save solution
  !---------------------------------------------------------------------------
  self%t=self%t+self%dt
  CALL self%u%add(0.d0,1.d0,u)
  IF(MOD(i,self%rst_freq)==0)THEN
    IF(oft_env%head_proc)CALL mytimer%tick
    !---Create restart file
    WRITE(rst_char,104)self%rst_base+i
    READ(rst_char,104,IOSTAT=io_stat)rst_tmp
    IF((io_stat/=0).OR.(rst_tmp/=self%rst_base+i))CALL oft_abort("Step count exceeds format width", "run_simulation", __FILE__)
    CALL self%rst_save(u, self%t, self%dt, 'xmhd2d_'//rst_char//'.rst', 'U')
    IF(oft_env%head_proc)THEN
      elapsed_time=mytimer%tock()
      WRITE(*,'(2X,A,F12.3)')'I/O Time = ',elapsed_time
      CALL hist_file%flush
    END IF
    !---
  END IF
  !---
  itcount(MOD(i,XMHD_ITCACHE)+1)=nksolver%lits
  dthist(MOD(i,XMHD_ITCACHE)+1)=self%dt
  self%dt=self%ittarget*SUM(dthist)/SUM(itcount)
  IF(self%dt>dtin)self%dt=dtin
  IF(self%dt<1.d-3*dtin)CALL oft_abort('Time step dropped too low!','run_simulation',__FILE__)
  IF(ABS(1.d0-(self%dt-dthist(MOD(i,XMHD_ITCACHE)+1))/dthist(MOD(i,XMHD_ITCACHE)+1))>0.1d0)npre=-1
END DO
CALL hist_file%close()
CALL nksolver%delete()
CALL solver%delete()
CALL u%delete()
CALL up%delete()
CALL v%delete()
DEALLOCATE(u,up,v)
end subroutine run_simulation
!---------------------------------------------------------------------------
!> Main driver for 2D MHD linear time advance
!---------------------------------------------------------------------------
SUBROUTINE run_lin_simulation(self)
CLASS(oft_xmhd_2d_sim), TARGET, INTENT(INOUT) :: self
!---Solver objects
CLASS(oft_vector), POINTER :: u, v, up,un1,un2
TYPE(oft_native_gmres_solver), TARGET :: solver
TYPE(OFT_TIMER) :: mytimer
!---History file fields
TYPE(oft_bin_file) :: hist_file
INTEGER(i4) :: hist_i4(3)
REAL(4) :: hist_r4(6)
!---Extrapolation fields
integer(i4), parameter :: maxextrap=2
integer(i4) :: nextrap
real(r8), allocatable, dimension(:) :: extrapt
type(oft_vector_ptr), allocatable, dimension(:) :: extrap_fields
!---
character(LEN=TDIFF_RST_LEN) :: rst_char
integer(i4) :: i,j,io_stat,rst_tmp,npre
real(r8) :: n_avg, u_avg(3), T_avg, psi_avg, by_avg,elapsed_time,diag_save(5)
real(r8), pointer :: plot_vals(:),plot_vec(:,:)
current_sim=>self
!---------------------------------------------------------------------------
! Set boundary conditions not alreadys set
!---------------------------------------------------------------------------
CALL self%setup_bc()
!---------------------------------------------------------------------------
! Create solver fields
!---------------------------------------------------------------------------
IF(self%cyl_flag)CALL oft_abort( &
        "Cylindrical mode not currently supported for linear solve","run_lin_simulation",__FILE__)


call self%fe_rep%vec_create(u)
call self%fe_rep%vec_create(up)
call self%fe_rep%vec_create(v)
!---

ALLOCATE(extrap_fields(maxextrap),extrapt(maxextrap))
DO i=1,maxextrap
  CALL self%fe_rep%vec_create(extrap_fields(i)%f)
  extrapt(i)=0.d0
END DO
nextrap=0

self%t=0.d0
CALL u%add(0.d0,1.d0,self%u)
!---Create initial conditions restart file
104 FORMAT (I TDIFF_RST_LEN.TDIFF_RST_LEN)
WRITE(rst_char,104)0
CALL self%rst_save(self%u0, self%t, self%dt, 'xmhd2d_eq.rst', 'U')
CALL self%rst_save(u, self%t, self%dt, 'xmhd2d_'//rst_char//'.rst', 'U')

ALLOCATE(self%mfun)
self%mfun%parent_sim=>self

! Construct the linear advance matrix with equilibrium fields
self%jac_dt=self%dt
CALL build_approx_jacobian(self,self%u0)
!---------------------------------------------------------------------------
! Setup linear solver
!---------------------------------------------------------------------------
solver%A=>self%jacobian
solver%its=400
solver%atol=self%lin_tol
solver%itplot=1
solver%nrits=20
solver%pm=oft_env%pm
NULLIFY(solver%pre)
IF(self%xml_pre_def%associated())THEN
  CALL create_solver_xml(solver%pre,self%xml_pre_def)
ELSE IF(self%incomp)THEN
  ! If incompressible, default to a complete LU preconditioner
  CALL create_native_pre(solver%pre,"lu")
ELSE
  CALL create_diag_pre(solver%pre)
END IF
solver%pre%A=>self%jacobian

!---------------------------------------------------------------------------
! Setup history file
!---------------------------------------------------------------------------
IF(oft_env%head_proc)THEN
  CALL hist_file%setup('xmhd_2d.hist', desc="History file for linear 2D xMHD run")
  CALL hist_file%add_field('ts',   'i4', desc="Time step index")
  CALL hist_file%add_field('lits', 'i4', desc="Linear iteration count")
  CALL hist_file%add_field('nlits','i4', desc="Non-linear iteration count")
  CALL hist_file%add_field('time', 'r4', desc="Simulation time [s]")
  CALL hist_file%add_field('men',  'r4', desc="Magnetic energy [J*(2*mu0)]")
  CALL hist_file%add_field('ven',  'r4', desc="Kinetic energy [J]")
  CALL hist_file%add_field('ne',   'r4', desc="Average density [m^-3]")
  CALL hist_file%add_field('ti',   'r4', desc="Average temperature [eV]")
  CALL hist_file%add_field('stime','r4', desc="Walltime [s]")
  CALL hist_file%write_header
  CALL hist_file%open ! Open history file
END IF
!------------------------------------------------------------------------------
! Begin time stepping
!------------------------------------------------------------------------------
IF(self%timestep_cn)THEN
  CALL self%fe_rep%vec_create(un1)
  CALL self%fe_rep%vec_create(un2)
  CALL un2%add(0.d0,1.d0,u)
  CALL un1%add(0.d0,1.d0,u)
END IF
DO i=1,self%nsteps
  IF(oft_env%head_proc)CALL mytimer%tick
  DO j=maxextrap,2,-1
    CALL extrap_fields(j)%f%add(0.d0,1.d0,extrap_fields(j-1)%f)
    extrapt(j)=extrapt(j-1)
  END DO
  IF(nextrap<maxextrap)nextrap=nextrap+1
  CALL extrap_fields(1)%f%add(0.d0,1.d0,u)
  extrapt(1)=self%t
  IF(self%timestep_cn)THEN
    CALL un2%add(0.d0,1.d0,un1)
    CALL un1%add(0.d0,1.d0,u)
  END IF
  IF(self%timestep_cn.AND.(i>1))THEN
    IF(i==2)THEN
      self%jac_dt=self%dt*2.d0/3.d0
      CALL build_approx_jacobian(self,self%u0)
      CALL solver%pre%update(.TRUE.)
    END IF
    CALL un2%add(-1.d0,4.d0,un1)
    CALL un2%scale(1.d0/3.d0)
    CALL self%mfun%apply(u,v) ! This double call and diag swap should be replaced with a better approach
    diag_save=self%mfun%diag_vals
    CALL self%mfun%apply(un2,v)
    self%mfun%diag_vals=diag_save
  ELSE
    CALL self%mfun%apply(u,v)
  END IF
  IF(i>maxextrap)CALL vector_extrapolate(extrapt,extrap_fields,nextrap,self%t+self%dt,u)
  CALL solver%apply(u,v)
  !---------------------------------------------------------------------------
  ! Write out initial solution progress
  !---------------------------------------------------------------------------
  n_avg=self%mfun%diag_vals(3)/self%mfun%diag_vals(5)
  T_avg = self%mfun%diag_vals(4)/ self%mfun%diag_vals(5)
  IF(oft_env%head_proc)THEN
    elapsed_time=mytimer%tock()
    hist_i4=(/self%rst_base+i-1,solver%cits,0/)
    hist_r4=REAL([self%t,self%mfun%diag_vals(1), self%mfun%diag_vals(2), n_avg, T_avg,elapsed_time],4)
103 FORMAT(' Timestep',I8,ES14.6,2X,I4,F12.3,ES12.2)
    WRITE(*,103)self%rst_base+i,self%t,solver%cits,elapsed_time,self%dt
    IF(oft_debug_print(1))WRITE(*,*)
    CALL hist_file%write(data_i4=hist_i4, data_r4=hist_r4)
  END IF
  !---------------------------------------------------------------------------
  ! Update timestep and save solution
  !---------------------------------------------------------------------------
  self%t=self%t+self%dt
  CALL self%u%add(0.d0,1.d0,u)
  IF(MOD(i,self%rst_freq)==0)THEN
    IF(oft_env%head_proc)CALL mytimer%tick
    !---Create restart file
    WRITE(rst_char,104)self%rst_base+i
    READ(rst_char,104,IOSTAT=io_stat)rst_tmp
    IF((io_stat/=0).OR.(rst_tmp/=self%rst_base+i))CALL oft_abort("Step count exceeds format width", "run_simulation", __FILE__)
    CALL self%rst_save(u, self%t, self%dt, 'xmhd2d_'//rst_char//'.rst', 'U')
    IF(oft_env%head_proc)THEN
      elapsed_time=mytimer%tock()
      WRITE(*,'(2X,A,F12.3)')'I/O Time = ',elapsed_time
      CALL hist_file%flush
    END IF
    !---
  END IF
END DO
CALL hist_file%close()
CALL solver%delete()
CALL u%delete()
CALL up%delete()
CALL v%delete()
DEALLOCATE(u,up,v)
IF(self%timestep_cn)THEN
  CALL un1%delete()
  CALL un2%delete()
  DEALLOCATE(un1,un2)
END IF
END SUBROUTINE run_lin_simulation
!---------------------------------------------------------------------------
!> Compute the mass matrix for RHS
!---------------------------------------------------------------------------
SUBROUTINE mfun_apply(self,a,b)
class(xmhd_2d_mfun), intent(inout) :: self !< mass function object
class(oft_vector), target, intent(inout) :: a !< Source field
class(oft_vector), intent(inout) :: b !< Result of metric function
type(oft_quad_type), pointer :: quad
LOGICAL :: cyl_flag, incomp
INTEGER(i4) :: i
REAL(r8) :: diag_vals(5), B_0(3), gamma, eta(2)
REAL(r8), POINTER, DIMENSION(:) :: n_weights,T_weights,psi_weights,by_weights, T_res, &
                              n_res, psi_res, by_res, vtmp, velx_res, vely_res, velz_res
REAL(r8), POINTER, DIMENSION(:,:) :: vel_weights
REAL(r8), POINTER, DIMENSION(:) :: psi_vac_weights
quad=>oft_blagrange%quad
NULLIFY(n_weights, vel_weights, T_weights, psi_weights, by_weights, &
n_res, velx_res, vely_res, velz_res, T_res, psi_res, by_res)

!---Get weights from solution vector
ALLOCATE(vel_weights(3,oft_blagrange%ne))
CALL a%get_local(n_weights,1)
vtmp => vel_weights(1, :)
CALL a%get_local(vtmp ,2)
vtmp => vel_weights(2, :)
CALL a%get_local(vtmp ,3)
vtmp => vel_weights(3, :)
CALL a%get_local(vtmp, 4)
CALL a%get_local(T_weights,5)
CALL a%get_local(psi_weights,6)
CALL a%get_local(by_weights,7)
!---Get vacuum poloidal flux offset (added to the psi field reconstruction)
NULLIFY(psi_vac_weights)
CALL self%parent_sim%psi_vac%get_local(psi_vac_weights)

B_0 = self%parent_sim%B_0
cyl_flag = self%parent_sim%cyl_flag
incomp = self%parent_sim%incomp

!---Zero result and get storage array
CALL b%set(0.d0)
CALL b%get_local(n_res, 1)
CALL b%get_local(velx_res, 2)
CALL b%get_local(vely_res, 3)
CALL b%get_local(velz_res, 4)
CALL b%get_local(T_res, 5)
CALL b%get_local(psi_res, 6)
CALL b%get_local(by_res, 7)
diag_vals=0.d0

BLOCK
INTEGER(i4) :: m, jr
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: cell_dofs
LOGICAL :: curved
REAL(r8), ALLOCATABLE, DIMENSION(:) :: basis_vals,T_weights_loc,n_weights_loc, &
                     psi_weights_loc, by_weights_loc
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: vel_weights_loc, basis_grads,res_loc
REAL(r8) :: jac_det,int_factor, btmp(3), tmp1(3), coords(3)
REAL(r8) :: n, vel(3), T, psi, by, dT(3),dn(3),dpsi(3),dby(3),&
         dvel(3,3),div_vel,jac_mat(3,4)
!$omp parallel private(m,jr,cell_dofs,curved,basis_vals,T_weights_loc,n_weights_loc, &
!$omp psi_weights_loc, by_weights_loc,vel_weights_loc,basis_grads,res_loc, &
!$omp jac_det,int_factor,btmp,tmp1,coords,n,vel,T,psi,by,dT,dn,dpsi,dby,dvel,div_vel,jac_mat, &
!$omp  eta, gamma) reduction(+:diag_vals)
ALLOCATE(basis_vals(oft_blagrange%nce),basis_grads(3,oft_blagrange%nce))
ALLOCATE(T_weights_loc(oft_blagrange%nce),n_weights_loc(oft_blagrange%nce),&
        psi_weights_loc(oft_blagrange%nce), by_weights_loc(oft_blagrange%nce),&
        vel_weights_loc(3, oft_blagrange%nce))
ALLOCATE(cell_dofs(oft_blagrange%nce),res_loc(oft_blagrange%nce,7))
! Unordered: atomic adds (vectors) and row locks (matrix); summation order varies in the last digits.
! Dynamic chunks: the cells a loop skips (other regions) are clustered in the cell numbering, so
! static blocks leave threads idle
!$omp do schedule(dynamic,64)
DO i=1,mesh%nc
  IF(self%parent_sim%ignore_rmask(mesh%reg(i)))CYCLE ! Skip cells in ignored regions
  curved=cell_is_curved(mesh,i) ! Straight cell test
  call oft_blagrange%ncdofs(i,cell_dofs) ! Get global index of local DOFs
  res_loc = 0.d0 ! Zero local (cell) contribution to function
  n_weights_loc = n_weights(cell_dofs)
  vel_weights_loc = vel_weights(:, cell_dofs)
  !---Field 5 is pressure when incompressible -> no RHS term
  !-- Set weights to 0 so it is not reconstructed 
  IF(incomp)THEN
    T_weights_loc = 0.d0
  ELSE
    T_weights_loc = T_weights(cell_dofs)
  END IF
  psi_weights_loc = psi_weights(cell_dofs) + psi_vac_weights(cell_dofs)
  by_weights_loc = by_weights(cell_dofs)

  !Set constant values
  gamma = self%parent_sim%gamma(mesh%reg(i))
  eta = self%parent_sim%eta(mesh%reg(i), :)
  !---------------------------------------------------------------------------
  ! Quadrature Loop
  !---------------------------------------------------------------------------
  DO m=1,quad%np
    if(curved.OR.(m==1))call mesh%jacobian(i,quad%pts(:,m),jac_mat,jac_det) ! Evaluate spatial jacobian
    !---Evaluate value and gradients of basis functions at current point
    DO jr=1,oft_blagrange%nce ! Loop over degrees of freedom
      CALL oft_blag_eval(oft_blagrange,i,jr,quad%pts(:,m),basis_vals(jr))
      CALL oft_blag_geval(oft_blagrange,i,jr,quad%pts(:,m),basis_grads(:,jr),jac_mat)
    END DO
    !--Extract spatial coordinates at current point
    coords = mesh%log2phys(i,quad%pts(:,m))
    !---Reconstruct values of solution fields
    n = 0.d0; dn = 0.d0; vel = 0.d0; dvel = 0.d0
    T = 0.d0; dT = 0.d0; psi = 0.d0; dpsi=0.d0
    by = 0.d0; dby = 0.d0
    basis_grads(3, :) = basis_grads(2,:)
    basis_grads(2,:) = 0.d0
    int_factor = jac_det*quad%wts(m)
    DO jr=1,oft_blagrange%nce
      n = n + n_weights_loc(jr)*basis_vals(jr)
      vel = vel + vel_weights_loc(:, jr)*basis_vals(jr)
      T = T + T_weights_loc(jr)*basis_vals(jr)
      psi = psi + psi_weights_loc(jr)*basis_vals(jr)
      by = by + by_weights_loc(jr)*basis_vals(jr)
      dn = dn + n_weights_loc(jr)*basis_grads(:,jr)
      !Note: in cylindrical coordinates, dvel is not the actual gradient of the velocity vector,
      ! but the gradient of each component, in a matrix
      dvel(:, 1) = dvel(:, 1) + vel_weights_loc(:, jr)*basis_grads(1, jr)
      dvel(:, 2) = 0.d0
      dvel(:, 3) = dvel(:, 3) + vel_weights_loc(:, jr)*basis_grads(3, jr)
      dT = dT + T_weights_loc(jr)*basis_grads(:,jr)
      dpsi = dpsi + psi_weights_loc(jr)*basis_grads(:,jr)
      dby = dby + by_weights_loc(jr)*basis_grads(:,jr)
    END DO
    n = n * self%parent_sim%den_scale
    dn = dn * self%parent_sim%den_scale
    div_vel = dvel(1,1) + dvel(3,3)
    btmp = cross_product(dpsi, [0.d0,1.d0,0.d0]) + by*[0.d0,1.d0,0.d0] + B_0

    diag_vals(1) = diag_vals(1) + DOT_PRODUCT(btmp,btmp)*int_factor
    diag_vals(2) = diag_vals(2) + 0.5d0*self%parent_sim%m_i(i)*n*DOT_PRODUCT(vel,vel)*int_factor
    diag_vals(3) = diag_vals(3) + n*int_factor
    diag_vals(4) = diag_vals(4) + T*int_factor
    diag_vals(5) = diag_vals(5) + int_factor !total volume
    !---Compute local function contributions
    DO jr=1,oft_blagrange%nce
      !---Diffusion
      res_loc(jr,1) = res_loc(jr, 1) &
        + basis_vals(jr)*n*int_factor
      !---Momentum
      res_loc(jr, 2:4) = res_loc(jr, 2:4) &
      + basis_vals(jr)*vel*int_factor
      !---Temperature (compressible only)
      IF(.NOT.incomp) res_loc(jr,5) = res_loc(jr, 5) &
        + basis_vals(jr)*T*int_factor/(gamma-1)
      !---Induction
      res_loc(jr, 6) = res_loc(jr, 6) &
        + basis_vals(jr)*psi*int_factor/eta(2)
      res_loc(jr, 7) = res_loc(jr, 7) &
      + basis_vals(jr)*by*int_factor
    END DO
  END DO
  !---Add local values to full vector
  DO jr=1,oft_blagrange%nce
    !$omp atomic
    n_res(cell_dofs(jr)) = n_res(cell_dofs(jr)) + res_loc(jr,1)/self%parent_sim%den_scale
    !$omp atomic
    velx_res(cell_dofs(jr)) = velx_res(cell_dofs(jr)) + res_loc(jr,2)
    !$omp atomic
    vely_res(cell_dofs(jr)) = vely_res(cell_dofs(jr)) + res_loc(jr,3)
    !$omp atomic
    velz_res(cell_dofs(jr)) = velz_res(cell_dofs(jr)) + res_loc(jr,4)
    IF(.NOT.incomp)THEN !---Skip field 5 (pressure)for incompressible
      !$omp atomic
      T_res(cell_dofs(jr)) = T_res(cell_dofs(jr)) + res_loc(jr,5)
    END IF
    !$omp atomic
    psi_res(cell_dofs(jr)) = psi_res(cell_dofs(jr)) + res_loc(jr,6)
    !$omp atomic
    by_res(cell_dofs(jr)) = by_res(cell_dofs(jr)) + res_loc(jr,7)
  END DO
END DO
!---Cleanup thread-local storage
DEALLOCATE(basis_vals,basis_grads,n_weights_loc,T_weights_loc,&
          vel_weights_loc, psi_weights_loc, by_weights_loc,cell_dofs,res_loc)
!$omp end parallel
END BLOCK
IF(oft_debug_print(2))write(*,'(4X,A)')'Applying BCs'
CALL fem_dirichlet_vec(oft_blagrange,n_weights,n_res,self%parent_sim%n_bc)
IF(ASSOCIATED(self%parent_sim%slip_bc))CALL xmhd_2d_slip_res(self%parent_sim,vel_weights(1,:),vel_weights(3,:),velx_res,velz_res)
CALL fem_dirichlet_vec(oft_blagrange,vel_weights(1, :),velx_res,self%parent_sim%velx_bc)
CALL fem_dirichlet_vec(oft_blagrange,vel_weights(2, :),vely_res,self%parent_sim%vely_bc)
CALL fem_dirichlet_vec(oft_blagrange,vel_weights(3, :),velz_res,self%parent_sim%velz_bc)
CALL fem_dirichlet_vec(oft_blagrange,T_weights,T_res,self%parent_sim%T_bc)
CALL fem_dirichlet_vec(oft_blagrange,psi_weights,psi_res,self%parent_sim%psi_bc)
CALL fem_dirichlet_vec(oft_blagrange,by_weights,by_res,self%parent_sim%by_bc)

!---Put results into full vector
CALL b%restore_local(n_res,1,add=.TRUE.,wait=.TRUE.)
CALL b%restore_local(velx_res,2,add=.TRUE.,wait=.TRUE.)
CALL b%restore_local(vely_res,3,add=.TRUE.,wait=.TRUE.)
CALL b%restore_local(velz_res,4,add=.TRUE.,wait=.TRUE.)
CALL b%restore_local(T_res,5,add=.TRUE.,wait=.TRUE.)
CALL b%restore_local(psi_res,6,add=.TRUE.,wait=.TRUE.)
CALL b%restore_local(by_res,7,add=.TRUE.)
self%diag_vals=oft_mpi_sum(diag_vals,5)
!---Cleanup remaining storage
DEALLOCATE(n_res,velx_res,vely_res, velz_res, T_res, psi_res, by_res, &
        n_weights,vel_weights, T_weights, psi_weights, by_weights)
DEALLOCATE(psi_vac_weights)
end subroutine mfun_apply
!---------------------------------------------------------------------------
!> Compute the NL error function, where we are solving F(x) = 0
!!
!! b = F(a)
!---------------------------------------------------------------------------
subroutine nlfun_apply(self,a,b)
class(xmhd_2d_nlfun), intent(inout) :: self !< NL function object
class(oft_vector), target, intent(inout) :: a !< Source field
class(oft_vector), intent(inout) :: b !< Result of metric function
type(oft_quad_type), pointer :: quad
LOGICAL :: linear,cyl_flag, incomp, eta_lag, eta_impl, use_kappa, use_nu_n
INTEGER(i4) :: i,l
REAL(r8) :: k_boltz = elec_charge
REAL(r8) :: m_i=proton_mass
REAL(r8) :: chi, eta(2), nu, nu1, nu2, D_diff, gamma, diag_vals(5), B_0(3), diag_vec(3)
REAL(r8) :: T_visc, visc_fac, psiN_visc, par_mult
REAL(r8), POINTER, DIMENSION(:) :: n_weights,T_weights,psi_weights,by_weights, T_res, &
                              n_res, psi_res, by_res, vtmp, velx_res, vely_res, velz_res
REAL(r8), POINTER, DIMENSION(:,:) :: vel_weights
REAL(r8), POINTER, DIMENSION(:) :: psi_vac_weights, T_eta_weights, n_eta_weights, psi_n_weights
REAL(r8), POINTER, DIMENSION(:) :: ohm_q_weights, ohm_by_weights
LOGICAL :: ohm_on !< Ohmic heating active (frozen current snapshot available)
LOGICAL :: ohm_impl !< Ohmic heating with eta from the current iterate (ohmic_eta_implicit)
LOGICAL :: hyp_on !< Hyperviscosity auxiliary fields present (w_ind)
REAL(r8), POINTER, DIMENSION(:,:) :: W_weights
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: W_res
REAL(r8), POINTER, DIMENSION(:) :: wtmp
REAL(r8) :: convect_fac !< Zeroes the convective derivative term below when parent_sim%drop_convection=.TRUE.
REAL(r8) :: pres_fac !< Enables the pressure-conserving density diffusion term in the temperature equation when parent_sim%evolve_pressure=.TRUE.
quad=>oft_blagrange%quad
NULLIFY(n_weights, vel_weights, T_weights, psi_weights, by_weights, &
n_res, velx_res, vely_res, velz_res, T_res, psi_res, by_res)

!---Get weights from solution vector
ALLOCATE(vel_weights(3,oft_blagrange%ne))
CALL a%get_local(n_weights,1)
vtmp => vel_weights(1, :)
CALL a%get_local(vtmp ,2)
vtmp => vel_weights(2, :)
CALL a%get_local(vtmp ,3)
vtmp => vel_weights(3, :)
CALL a%get_local(vtmp, 4)
CALL a%get_local(T_weights,5)
CALL a%get_local(psi_weights,6)
CALL a%get_local(by_weights,7)
!---Get vacuum poloidal flux offset (added to the psi field reconstruction)
NULLIFY(psi_vac_weights)
CALL self%parent_sim%psi_vac%get_local(psi_vac_weights)
!---Hyperviscosity auxiliary fields W (one per velocity component, 0 where absent)
hyp_on = (self%parent_sim%w_ind(1) > 0)
NULLIFY(W_weights)
IF(hyp_on)THEN
  ALLOCATE(W_weights(3,oft_blagrange%ne), W_res(3,oft_blagrange%ne))
  W_weights = 0.d0; W_res = 0.d0
  DO l=1,3
    IF(self%parent_sim%w_ind(l)==0)CYCLE
    wtmp => W_weights(l,:)
    CALL a%get_local(wtmp, self%parent_sim%w_ind(l))
  END DO
END IF

B_0 = self%parent_sim%B_0
cyl_flag = self%parent_sim%cyl_flag
incomp = self%parent_sim%incomp
use_kappa = ALLOCATED(self%parent_sim%kappa)
use_nu_n = ALLOCATED(self%parent_sim%nu_n)
convect_fac = MERGE(0.d0, 1.d0, self%parent_sim%drop_convection)
pres_fac = MERGE(1.d0, 0.d0, self%parent_sim%evolve_pressure)
!---When T is evolved, Spitzer eta is evaluated from the frozen temperature
!   snapshot rather than the current iterate (see xmhd_2d_freeze_eta_temp)
NULLIFY(T_eta_weights, n_eta_weights)
eta_lag = self%parent_sim%use_spitzer .AND. (.NOT.incomp) &
          .AND. (.NOT.ASSOCIATED(self%parent_sim%T_func)) .AND. self%parent_sim%T_eta_valid
IF(eta_lag)CALL self%parent_sim%T_eta%get_local(T_eta_weights)
IF(eta_lag)CALL self%parent_sim%n_eta%get_local(n_eta_weights)
!---Implicit (backward-Euler) eta: eta from the current iterate, psi time derivative against psi^n
eta_impl = eta_lag .AND. self%parent_sim%eta_implicit
NULLIFY(psi_n_weights)
IF(eta_impl)CALL self%parent_sim%psi_n%get_local(psi_n_weights)
!---Ohmic heating: current frozen at the start of the step (see xmhd_2d_freeze_ohmic)
NULLIFY(ohm_q_weights, ohm_by_weights)
ohm_on = self%parent_sim%ohmic .AND. self%parent_sim%ohm_valid .AND. (.NOT.incomp) &
         .AND. (.NOT.ASSOCIATED(self%parent_sim%T_func))
IF(ohm_on)CALL self%parent_sim%ohm_q%get_local(ohm_q_weights)
IF(ohm_on)CALL self%parent_sim%ohm_by%get_local(ohm_by_weights)
!---Heating-only implicit eta (lagged eta elsewhere): eta in the Ohmic source from the iterate's T
ohm_impl = ohm_on .AND. eta_lag .AND. (.NOT.eta_impl) .AND. self%parent_sim%ohmic_eta_implicit

!---Zero result and get storage array
CALL b%set(0.d0)
CALL b%get_local(n_res, 1)
CALL b%get_local(velx_res, 2)
CALL b%get_local(vely_res, 3)
CALL b%get_local(velz_res, 4)
CALL b%get_local(T_res, 5)
CALL b%get_local(psi_res, 6)
CALL b%get_local(by_res, 7)
diag_vals=0.d0
IF((self%parent_sim%T_floor>0.d0).AND.(.NOT.ALLOCATED(self%parent_sim%T_floor_flag)))THEN
  ALLOCATE(self%parent_sim%T_floor_flag(mesh%nc),self%parent_sim%T_floor_src(mesh%nc))
  self%parent_sim%T_floor_flag=0.d0; self%parent_sim%T_floor_src=0.d0
END IF

!!$omp parallel reduction(+:diag_vals)
BLOCK
LOGICAL :: curved
INTEGER(i4) :: k,m,jr
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: cell_dofs, cell_dofs_p
REAL(r8) :: n,vel(3),T,psi,by,dT(3),dn(3),dpsi(3),dpsi_0(3),dby(3),T_eta_val,n_eta_val,psi_dt
REAL(r8) :: dvel(3,3),div_vel,jac_mat(3,4),jac_det,int_factor,btmp(3),tmp1(3),coords(3),kappa_T(3,3)
REAL(r8) :: sink_term, T_mass, q_ohm, dby_ohm(3), heat_ohm, n_ohm, eta_ohm(2), xrad, qrad
REAL(r8) :: nu4q, rfac, Wv(3), dW(3,3), Tm, sm, qpf
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: W_weights_loc, resW_loc
REAL(r8), ALLOCATABLE, DIMENSION(:) :: basis_vals,basis_vals_p,T_weights_loc,n_weights_loc,psi_weights_loc,by_weights_loc
REAL(r8), ALLOCATABLE, DIMENSION(:) :: T_eta_loc, n_eta_loc, ohm_q_loc, ohm_by_loc, psi_n_loc
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: vel_weights_loc,basis_grads, basis_grads_p, res_loc
!$omp parallel private(k,m,jr,curved,coords,cell_dofs,cell_dofs_p,basis_vals,basis_grads, basis_vals_p, basis_grads_p, T_weights_loc, &
!$omp n_weights_loc,psi_weights_loc, by_weights_loc,vel_weights_loc,res_loc,jac_mat, &
!$omp jac_det,int_factor,T,n,psi,by,vel,dT,dn,dpsi,dpsi_0,dby,dvel,div_vel,btmp, tmp1, kappa_T, &
!$omp T_eta_loc,T_eta_val,n_eta_loc,n_eta_val, sink_term, T_mass, psi_n_loc, psi_dt, xrad, qrad, &
!$omp ohm_q_loc, ohm_by_loc, q_ohm, dby_ohm, heat_ohm, n_ohm, eta_ohm, &
!$omp nu4q, rfac, Wv, dW, W_weights_loc, resW_loc, Tm, sm, qpf, &
!$omp chi, par_mult, m_i, eta, nu, nu1, nu2, T_visc, visc_fac, psiN_visc, gamma, D_diff) reduction(+:diag_vals)
ALLOCATE(basis_vals(oft_blagrange%nce),basis_grads(3,oft_blagrange%nce))
ALLOCATE(n_weights_loc(oft_blagrange%nce),&
        psi_weights_loc(oft_blagrange%nce), by_weights_loc(oft_blagrange%nce),&
        vel_weights_loc(3, oft_blagrange%nce))
IF (incomp) THEN
  ALLOCATE(T_weights_loc(oft_blagrange_p%nce))
ELSE
  ALLOCATE(T_weights_loc(oft_blagrange%nce))
END IF
IF (eta_lag) ALLOCATE(T_eta_loc(oft_blagrange%nce), n_eta_loc(oft_blagrange%nce))
IF (eta_impl) ALLOCATE(psi_n_loc(oft_blagrange%nce))
IF (ohm_on) ALLOCATE(ohm_q_loc(oft_blagrange%nce), ohm_by_loc(oft_blagrange%nce))
ALLOCATE(cell_dofs(oft_blagrange%nce), res_loc(oft_blagrange%nce,7))
IF (hyp_on) ALLOCATE(W_weights_loc(3,oft_blagrange%nce), resW_loc(oft_blagrange%nce,3))
IF (incomp) ALLOCATE(basis_vals_p(oft_blagrange_p%nce), basis_grads_p(3,oft_blagrange_p%nce), cell_dofs_p(oft_blagrange_p%nce))
! Unordered: atomic adds (vectors) and row locks (matrix); summation order varies in the last digits.
! Dynamic chunks: the cells a loop skips (other regions) are clustered in the cell numbering, so
! static blocks leave threads idle
!$omp do schedule(dynamic,64)
DO i=1,mesh%nc
  curved=cell_is_curved(mesh,i) ! Straight cell test
  IF(self%parent_sim%ignore_rmask(mesh%reg(i)))CYCLE ! Skip cells in ignored regions
  call oft_blagrange%ncdofs(i,cell_dofs) ! Get global index of local DOFs
  IF (incomp) call oft_blagrange_p%ncdofs(i,cell_dofs_p) ! Get global index of local DOFs for pressure
  res_loc = 0.d0 ! Zero local (cell) contribution to function
  IF (incomp) THEN
    T_weights_loc = T_weights(cell_dofs_p)
  ELSE
    T_weights_loc = T_weights(cell_dofs)
  END IF
  vel_weights_loc = vel_weights(:, cell_dofs)
  n_weights_loc = n_weights(cell_dofs)
  psi_weights_loc = psi_weights(cell_dofs) + psi_vac_weights(cell_dofs)
  by_weights_loc = by_weights(cell_dofs)
  IF (hyp_on) THEN
    W_weights_loc = W_weights(:,cell_dofs)
    resW_loc = 0.d0
  END IF
  IF (eta_lag) T_eta_loc = T_eta_weights(cell_dofs)
  IF (eta_lag) n_eta_loc = n_eta_weights(cell_dofs)
  IF (eta_impl) psi_n_loc = psi_n_weights(cell_dofs) + psi_vac_weights(cell_dofs)
  IF (ohm_on) ohm_q_loc = ohm_q_weights(cell_dofs)
  IF (ohm_on) ohm_by_loc = ohm_by_weights(cell_dofs)

  !Set material properties
  chi = self%parent_sim%chi(mesh%reg(i))
  m_i = self%parent_sim%m_i(mesh%reg(i))
  eta = self%parent_sim%eta(mesh%reg(i), :)
  nu = self%parent_sim%nu(mesh%reg(i))
  nu1 = nu/(1.d0+self%parent_sim%nu2_ratio) !< Shear viscosity (grad^2 term)
  nu2 = nu1*self%parent_sim%nu2_ratio !< Bulk viscosity (grad(div) term), 0 by default
  gamma = self%parent_sim%gamma(mesh%reg(i))
  D_diff = self%parent_sim%D_diff(mesh%reg(i))
  !---------------------------------------------------------------------------
  ! Quadrature Loop
  !---------------------------------------------------------------------------
  DO m=1,quad%np
    if(curved.OR.(m==1))call mesh%jacobian(i,quad%pts(:,m),jac_mat,jac_det) ! Evaluate spatial jacobian
    !---Evaluate value and gradients of basis functions at current point
    DO jr=1,oft_blagrange%nce ! Loop over degrees of freedom
      CALL oft_blag_eval(oft_blagrange,i,jr,quad%pts(:,m),basis_vals(jr))
      CALL oft_blag_geval(oft_blagrange,i,jr,quad%pts(:,m),basis_grads(:,jr),jac_mat)
    END DO
    IF (incomp) THEN
      DO jr=1,oft_blagrange_p%nce ! Loop over degrees of freedom
        CALL oft_blag_eval(oft_blagrange_p,i,jr,quad%pts(:,m),basis_vals_p(jr))
        CALL oft_blag_geval(oft_blagrange_p,i,jr,quad%pts(:,m),basis_grads_p(:,jr),jac_mat)
      END DO
    END IF
    !--Extract spatial coordinates at current point
    coords = mesh%log2phys(i,quad%pts(:,m))
    !---Reconstruct values of solution fields
    n = 0.d0; dn = 0.d0; vel = 0.d0; dvel = 0.d0
    T = 0.d0; dT = 0.d0; psi = 0.d0; dpsi=0.d0; dpsi_0=0.d0
    by = 0.d0; dby = 0.d0
    basis_grads(3, :) = basis_grads(2,:)
    basis_grads(2,:) = 0.d0
    IF (incomp) THEN
       basis_grads_p(3, :) = basis_grads_p(2,:)
       basis_grads_p(2,:) = 0.d0
    END IF
    int_factor = jac_det*quad%wts(m)
    DO jr=1,oft_blagrange%nce
      vel = vel + vel_weights_loc(:, jr)*basis_vals(jr)
      n = n + n_weights_loc(jr)*basis_vals(jr)
      psi = psi + psi_weights_loc(jr)*basis_vals(jr)
      by = by + by_weights_loc(jr)*basis_vals(jr)
      !Note: in cylindrical coordinates, dvel is not the actual gradient of the velocity vector,
      ! but the gradient of each component, in a matrix
      dvel(:, 1) = dvel(:, 1) + vel_weights_loc(:, jr)*basis_grads(1, jr)
      dvel(:, 2) = 0.d0
      dvel(:, 3) = dvel(:, 3) + vel_weights_loc(:, jr)*basis_grads(3, jr)
      dn = dn + n_weights_loc(jr)*basis_grads(:,jr)
      dpsi = dpsi + psi_weights_loc(jr)*basis_grads(:,jr)
      ! dpsi_0 excludes the vacuum flux psi_vac (gradient of the solved psi only)
      dpsi_0 = dpsi_0 + psi_weights(cell_dofs(jr))*basis_grads(:,jr)
      dby = dby + by_weights_loc(jr)*basis_grads(:,jr)
    END DO
    IF (hyp_on) THEN
      Wv = 0.d0; dW = 0.d0
      DO jr=1,oft_blagrange%nce
        Wv = Wv + W_weights_loc(:,jr)*basis_vals(jr)
        dW(:,1) = dW(:,1) + W_weights_loc(:,jr)*basis_grads(1,jr)
        dW(:,3) = dW(:,3) + W_weights_loc(:,jr)*basis_grads(3,jr)
      END DO
    END IF
    IF (incomp) THEN
      DO jr=1,oft_blagrange_p%nce
        T = T + T_weights_loc(jr)*basis_vals_p(jr)
        dT = dT + T_weights_loc(jr)*basis_grads_p(:,jr)
      END DO
    ELSE IF (.NOT.ASSOCIATED(self%parent_sim%T_func)) THEN
      DO jr=1,oft_blagrange%nce
        T = T + T_weights_loc(jr)*basis_vals(jr)
        dT = dT + T_weights_loc(jr)*basis_grads(:,jr)
      END DO
    END IF
    n = n * self%parent_sim%den_scale
    dn = dn * self%parent_sim%den_scale
    !---Prescribed-temperature closure (compressible only): evaluate T and dT
    !   from the local fields instead of from the temperature DOFs. Uses the
    !   physical (scaled) density and the total poloidal flux.
    IF ((.NOT.incomp) .AND. ASSOCIATED(self%parent_sim%T_func)) THEN
      CALL self%parent_sim%T_func(coords, n, dn, psi, dpsi, by, dby, T, dT)
    END IF
    !---Temperature sink term dT/dt = -(T-T_sink)/tau_sink, active where
    !   sink_func returns true at this point. Disabled unless tau_sink has
    !   been set to a positive value.
    sink_term = 0.d0
    IF ((.NOT.incomp) .AND. (self%parent_sim%tau_sink>0.d0) .AND. ASSOCIATED(self%parent_sim%sink_func)) THEN
      IF (self%parent_sim%sink_func(coords, psi)) THEN
        sink_term = (T-self%parent_sim%T_sink)/(self%parent_sim%tau_sink*(gamma-1.d0))
      END IF
    END IF
    !---One-sided radiation-like sink (rad_tau > 0): dT/dt = -smax(T - rad_T0)/rad_tau in the whole MHD region
    IF ((.NOT.incomp) .AND. (self%parent_sim%rad_tau>0.d0)) THEN
      xrad = T - self%parent_sim%rad_T0; qrad = SQRT(xrad*xrad + self%parent_sim%rad_dT**2)
      sink_term = sink_term + 0.5d0*(xrad + qrad)/(self%parent_sim%rad_tau*(gamma-1.d0))
    END IF
    !---Temperature floor (per-cell scheme of xmhd.F90): flag the cell, use max(T,T_floor) in every
    !   term except the dT/dt mass term (T_mass), and add this step's per-cell heating source
    T_mass = T
    IF ((.NOT.incomp) .AND. (.NOT.ASSOCIATED(self%parent_sim%T_func)) .AND. (self%parent_sim%T_floor>0.d0)) THEN
      IF (T<self%parent_sim%T_floor) THEN
        self%parent_sim%T_floor_flag(i) = MAX(self%parent_sim%T_floor_flag(i), &
          (self%parent_sim%T_floor-T)/self%parent_sim%T_floor)
        T = self%parent_sim%T_floor
      END IF
      IF ((self%parent_sim%T_floor_src(i)>0.d0) .AND. (self%dt>0.d0)) sink_term = sink_term &
        - self%parent_sim%T_floor_rate*self%parent_sim%T_floor_src(i)*self%parent_sim%T_floor/(self%dt*(gamma-1.d0))
    END IF
    !---Momentum-only pressure floor (p_floor_T): smooth max of T and its derivative, used only in grad p below
    Tm = T; sm = 1.d0
    IF (self%parent_sim%p_floor_T > 0.d0) THEN
      qpf = SQRT((T-self%parent_sim%p_floor_T)**2 + self%parent_sim%p_floor_dT**2)
      Tm = 0.5d0*(T + self%parent_sim%p_floor_T + qpf)
      sm = 0.5d0*(1.d0 + (T-self%parent_sim%p_floor_T)/qpf)
    END IF
    !---Spitzer resistivity: override the region eta with a T-dependent value.
    !   When T is evolved, eta uses the frozen snapshot (eta_lag) so that it is
    !   the same coefficient in the RHS and LHS passes of a timestep; otherwise
    !   it uses the temperature above (the closure value when T_func is set).
    !   With eta_implicit it uses the current iterate, and the psi time derivative is
    !   taken against the psi^n snapshot (psi_dt), so the RHS pass gives 0 for psi.
    psi_dt = psi
    IF (eta_impl) psi_dt = psi - DOT_PRODUCT(psi_n_loc, basis_vals)
    IF ((.NOT.incomp) .AND. self%parent_sim%use_spitzer) THEN
      IF (eta_lag .AND. (.NOT.eta_impl)) THEN
        T_eta_val = 0.d0; n_eta_val = 0.d0
        DO jr=1,oft_blagrange%nce
          T_eta_val = T_eta_val + T_eta_loc(jr)*basis_vals(jr)
          n_eta_val = n_eta_val + n_eta_loc(jr)*basis_vals(jr)
        END DO
        CALL spitzer_eta(n_eta_val*self%parent_sim%den_scale, T_eta_val, eta)
      ELSE
        CALL spitzer_eta(n, T, eta)
      END IF
    END IF
    div_vel = dvel(1,1) + dvel(3,3)
    btmp = cross_product(dpsi, [0.d0,1.d0,0.d0]) + by*[0.d0,1.d0,0.d0] + B_0
    IF(cyl_flag)THEN
      div_vel = dvel(1,1) +vel(1)/(coords(1)+gs_epsilon) + dvel(3,3)
      btmp = cross_product(dpsi/(coords(1)+gs_epsilon), [0.d0,1.d0,0.d0]) + by*[0.d0,1.d0,0.d0]/(coords(1)+gs_epsilon) + B_0
    END IF
    IF (use_kappa) chi = self%parent_sim%kappa(mesh%reg(i))/n !< Fixed conductivity kappa=chi*n
    IF (use_nu_n) THEN !< Fixed dynamic viscosity: nu=nu_n/n
      nu = self%parent_sim%nu_n(mesh%reg(i))/n
      nu1 = nu/(1.d0+self%parent_sim%nu2_ratio)
      nu2 = nu1*self%parent_sim%nu2_ratio
    END IF
    IF (hyp_on) THEN !< Hyperviscosity coefficient (fixed dynamic value nu4_n/n if allocated); not SOL-boosted
      nu4q = self%parent_sim%nu4(mesh%reg(i))
      IF (ALLOCATED(self%parent_sim%nu4_n)) nu4q = self%parent_sim%nu4_n(mesh%reg(i))/n
      rfac = 1.d0
      IF (cyl_flag) rfac = coords(1)
    END IF
    IF (self%parent_sim%visc_sol_mult /= 1.d0) THEN !< Cold-plasma (SOL) viscosity boost
      IF (eta_lag) THEN
        T_visc = 0.d0
        DO jr=1,oft_blagrange%nce
          T_visc = T_visc + T_eta_loc(jr)*basis_vals(jr)
        END DO
      ELSE
        T_visc = T
      END IF
      IF (self%parent_sim%visc_sol_on_psi) THEN
        psiN_visc = (self%parent_sim%psi_norm_bounds(2)-psi)/ &
          (self%parent_sim%psi_norm_bounds(2)-self%parent_sim%psi_norm_bounds(1))
        visc_fac = 1.d0 + (self%parent_sim%visc_sol_mult-1.d0)*0.5d0* &
          (1.d0 + TANH((psiN_visc-self%parent_sim%visc_sol_psiN0)/self%parent_sim%visc_sol_dpsiN))
      ELSE
        visc_fac = 1.d0 + (self%parent_sim%visc_sol_mult-1.d0)*0.5d0* &
          (1.d0 - TANH((T_visc-self%parent_sim%visc_sol_T0)/self%parent_sim%visc_sol_dT))
      END IF
      IF (.NOT.use_nu_n) nu = self%parent_sim%nu(mesh%reg(i))
      nu1 = nu*visc_fac/(1.d0+self%parent_sim%nu2_ratio)
      nu2 = nu1*self%parent_sim%nu2_ratio
    END IF
    par_mult = self%parent_sim%chi_par_mult
    IF (use_kappa) CALL kappa_sol_adjust(self%parent_sim, psi, self%parent_sim%kappa(mesh%reg(i)), n, chi, par_mult)
    kappa_T = chi_tensor(chi, par_mult, self%parent_sim%chi_aniso, btmp)
    !---Ohmic heating per particle, Q/(n k) [eV/s] with Q = eta_pol*J_pol^2 + eta_tor*J_phi^2:
    !   J_pol = grad(F) x grad(phi)/mu0 from the frozen F, mu0*J_phi = -q from the frozen projection;
    !   eta is the (frozen) resistivity above, stored as eta_phys/mu0; n is the frozen density when
    !   the Spitzer snapshot is used, so the whole source is fixed over the step (explicit)
    heat_ohm = 0.d0
    IF (ohm_on) THEN
      q_ohm = 0.d0; dby_ohm = 0.d0
      DO jr=1,oft_blagrange%nce
        q_ohm = q_ohm + ohm_q_loc(jr)*basis_vals(jr)
        dby_ohm = dby_ohm + ohm_by_loc(jr)*basis_grads(:,jr)
      END DO
      n_ohm = n
      IF (eta_lag .AND. (.NOT.eta_impl)) n_ohm = n_eta_val*self%parent_sim%den_scale ! n_eta_val is only set in the frozen-eta branch
      eta_ohm = eta
      IF (ohm_impl) CALL spitzer_eta(n, T, eta_ohm) ! ohmic_eta_implicit: iterate T (n frozen above)
      IF (cyl_flag) THEN
        heat_ohm = (eta_ohm(1)*DOT_PRODUCT(dby_ohm,dby_ohm)/(coords(1)+gs_epsilon)**2 + eta_ohm(2)*q_ohm**2)/mu0
      ELSE
        heat_ohm = (eta_ohm(1)*DOT_PRODUCT(dby_ohm,dby_ohm) + eta_ohm(2)*q_ohm**2)/mu0
      END IF
      heat_ohm = heat_ohm/(n_ohm*k_boltz)
    END IF
    IF(cyl_flag)THEN
      diag_vals(1) = diag_vals(1) + DOT_PRODUCT(btmp,btmp)*int_factor*coords(1)
      diag_vals(2) = diag_vals(2) + 0.5d0*m_i*n*DOT_PRODUCT(vel,vel)*int_factor*coords(1)
      diag_vals(3) = diag_vals(3) + n*int_factor*coords(1)
      diag_vals(4) = diag_vals(4) + T*int_factor*coords(1)
      diag_vals(5) = diag_vals(5) + int_factor*coords(1) !total volume
      diag_vals(3) = diag_vals(3) +self%dt*2.d0*k_boltz*dT(3)*int_factor*coords(1)/m_i &
          + self%dt*2.d0*k_boltz*T*dn(3)*int_factor*coords(1)/(m_i*n)
    ELSE
      diag_vals(1) = diag_vals(1) + DOT_PRODUCT(btmp,btmp)*int_factor
      diag_vals(2) = diag_vals(2) + 0.5d0*m_i*n*DOT_PRODUCT(vel,vel)*int_factor
      diag_vals(3) = diag_vals(3) + n*int_factor
      diag_vals(4) = diag_vals(4) + T*int_factor
      diag_vals(5) = diag_vals(5) + int_factor !total volume
    END IF
    !---Compute local function contributions
    IF (incomp) THEN
      DO jr=1,oft_blagrange_p%nce
        !---Continuity
        IF (cyl_flag) THEN
          res_loc(jr,5) = res_loc(jr, 5) &
            + basis_vals_p(jr)*div_vel*int_factor*coords(1)
        ELSE
          res_loc(jr,5) = res_loc(jr, 5) &
            + basis_vals_p(jr)*div_vel*int_factor
        END IF
      END DO
    ELSE
      DO jr=1,oft_blagrange%nce
        !---Temperature
        IF (cyl_flag) THEN
          res_loc(jr,5) = res_loc(jr, 5) &
            + basis_vals(jr)*T_mass*int_factor*coords(1)/(gamma-1) &
            + self%dt*basis_vals(jr)*DOT_PRODUCT(vel, dT)*int_factor*coords(1)/(gamma-1) &
            + self%dt*basis_vals(jr)*T*div_vel*int_factor*coords(1) &
            + self%dt*DOT_PRODUCT(MATMUL(kappa_T,dT), basis_grads(:,jr))*int_factor*coords(1) &
            - self%dt*basis_vals(jr)*DOT_PRODUCT(dn, MATMUL(kappa_T,dT))*int_factor*coords(1)/n &
            + self%dt*basis_vals(jr)*sink_term*int_factor*coords(1) &
            - self%dt*basis_vals(jr)*heat_ohm*int_factor*coords(1) &
            - pres_fac*self%dt*D_diff*T*DOT_PRODUCT(dn,basis_grads(:,jr))*int_factor*coords(1)/(n*(gamma-1)) & ! -(T/n)*D*lap(n), grad(phi) part
            - pres_fac*self%dt*D_diff*basis_vals(jr)*(DOT_PRODUCT(dT,dn)/n - T*DOT_PRODUCT(dn,dn)/n**2)*int_factor*coords(1)/(gamma-1) ! grad(T/n) part
        ELSE
          res_loc(jr,5) = res_loc(jr, 5) &
            + basis_vals(jr)*T_mass*int_factor/(gamma-1) &
            + self%dt*basis_vals(jr)*DOT_PRODUCT(vel, dT)*int_factor/(gamma-1) &
            + self%dt*basis_vals(jr)*T*div_vel*int_factor &
            + self%dt*DOT_PRODUCT(MATMUL(kappa_T,dT), basis_grads(:,jr))*int_factor &
            - self%dt*basis_vals(jr)*DOT_PRODUCT(dn, MATMUL(kappa_T,dT))*int_factor/n &
            + self%dt*basis_vals(jr)*sink_term*int_factor &
            - self%dt*basis_vals(jr)*heat_ohm*int_factor &
            - pres_fac*self%dt*D_diff*T*DOT_PRODUCT(dn,basis_grads(:,jr))*int_factor/(n*(gamma-1)) & ! -(T/n)*D*lap(n), grad(phi) part
            - pres_fac*self%dt*D_diff*basis_vals(jr)*(DOT_PRODUCT(dT,dn)/n - T*DOT_PRODUCT(dn,dn)/n**2)*int_factor/(gamma-1) ! grad(T/n) part
        END IF
      END DO
    END IF

    DO jr=1,oft_blagrange%nce
      !---Diffusion
      IF(cyl_flag)THEN
        res_loc(jr,1) = res_loc(jr, 1) &
          + basis_vals(jr)*n*int_factor*coords(1) &
          +self%dt*basis_vals(jr)*DOT_PRODUCT(dn, vel)*int_factor*coords(1) &
          +self%dt*basis_vals(jr)*n*div_vel*int_factor*coords(1) &
          +self%dt*D_diff*DOT_PRODUCT(dn,basis_grads(:,jr))*int_factor*coords(1)
      ELSE
        res_loc(jr,1) = res_loc(jr, 1) &
          + basis_vals(jr)*n*int_factor &
          +self%dt*basis_vals(jr)*DOT_PRODUCT(dn, vel)*int_factor &
          +self%dt*basis_vals(jr)*n*div_vel*int_factor &
          +self%dt*D_diff*DOT_PRODUCT(dn,basis_grads(:,jr))*int_factor
      END IF
      !---Momentum
      IF(cyl_flag)THEN
        res_loc(jr, 2:4) = res_loc(jr, 2:4) &
          + basis_vals(jr)*vel*int_factor*coords(1) & 
          + self%dt*DOT_PRODUCT(btmp,basis_grads(:,jr))*btmp*int_factor*coords(1)/(mu0*m_i*n) & 
          - self%dt*DOT_PRODUCT(btmp,btmp)*basis_grads(:,jr)*int_factor*coords(1)/(2*mu0*m_i*n)
        IF (incomp) THEN
          res_loc(jr, 2:4) = res_loc(jr, 2:4) &
          -self%dt*T*basis_grads(:,jr)*int_factor*coords(1)/(m_i*n)
          res_loc(jr,2) = res_loc(jr,2) &
          -self%dt*basis_vals(jr)*T*int_factor/(m_i*n)
        ELSE
          res_loc(jr, 2:4) = res_loc(jr, 2:4) &
          - self%dt*basis_vals(jr)*DOT_PRODUCT(dn,btmp)*btmp*int_factor*coords(1)/(mu0*m_i*n**2) &
          + self%dt*basis_vals(jr)*DOT_PRODUCT(btmp,btmp)*dn*int_factor*coords(1)/(2*mu0*m_i*n**2) &
          + self%dt*basis_vals(jr)*2.d0*k_boltz*sm*dT*int_factor*coords(1)/m_i &
          + self%dt*basis_vals(jr)*2.d0*k_boltz*Tm*dn*int_factor*coords(1)/(m_i*n)
        END IF
        DO k=1,3
          res_loc(jr,k+1) = res_loc(jr, k+1) &
            + convect_fac*basis_vals(jr)*self%dt*DOT_PRODUCT(vel,dvel(k,:))*int_factor*coords(1) &
            + nu1*self%dt*DOT_PRODUCT(basis_grads(:,jr),dvel(k,:))*int_factor*coords(1) &
            - nu1*basis_vals(jr)*self%dt*DOT_PRODUCT(dn,dvel(k,:))*int_factor*coords(1)/n
        END DO
        !---Bulk viscosity: -nu2*grad(div(v)), density-weighted conservative form (0 by default).
        !   No phi/y component: div(v) has no phi-dependence (axisymmetric).
        res_loc(jr,2) = res_loc(jr,2) &
          + nu2*self%dt*basis_grads(1,jr)*div_vel*int_factor*coords(1) &
          - nu2*basis_vals(jr)*self%dt*div_vel*dn(1)*int_factor*coords(1)/n &
          + nu2*self%dt*basis_vals(jr)*div_vel*int_factor
        res_loc(jr,4) = res_loc(jr,4) &
          + nu2*self%dt*basis_grads(3,jr)*div_vel*int_factor*coords(1) &
          - nu2*basis_vals(jr)*self%dt*div_vel*dn(3)*int_factor*coords(1)/n
        !---Linear drag on the poloidal velocity (0 by default)
        res_loc(jr,2) = res_loc(jr,2) + self%parent_sim%drag_rate*self%dt*basis_vals(jr)*vel(1)*int_factor*coords(1)
        res_loc(jr,4) = res_loc(jr,4) + self%parent_sim%drag_rate*self%dt*basis_vals(jr)*vel(3)*int_factor*coords(1)
        res_loc(jr,2) = res_loc(jr,2) &
        + self%dt*basis_vals(jr)*(btmp(2)**2-btmp(1)**2-btmp(3)**2)*int_factor/(2.d0*mu0*m_i*n) &
        + self%dt*basis_vals(jr)*nu1*vel(1)*int_factor/(coords(1)+gs_epsilon)  &
        - convect_fac*self%dt*basis_vals(jr)*vel(2)**2*int_factor
        res_loc(jr,3) = res_loc(jr,3) &
        - self%dt*basis_vals(jr)*btmp(1)*btmp(2)*int_factor/(mu0*m_i*n) & !!nonzero
        + self%dt*basis_vals(jr)*nu1*vel(2)*int_factor/(coords(1)+gs_epsilon) &
        + convect_fac*self%dt*basis_vals(jr)*vel(1)*vel(2)*int_factor
      ELSE
        res_loc(jr, 2:4) = res_loc(jr, 2:4) &
          + basis_vals(jr)*vel*int_factor&
          + self%dt*DOT_PRODUCT(btmp,basis_grads(:,jr))*btmp*int_factor/(mu0*m_i*n) & 
          - self%dt*DOT_PRODUCT(btmp,btmp)*basis_grads(:,jr)*int_factor/(2*mu0*m_i*n)
        IF(incomp) THEN
          res_loc(jr, 2:4) = res_loc(jr, 2:4) &
          -self%dt*T*basis_grads(:,jr)*int_factor/(m_i*n)
        ELSE
          res_loc(jr,2:4) = res_loc(jr,2:4) &
          - self%dt*basis_vals(jr)*DOT_PRODUCT(dn,btmp)*btmp*int_factor/(mu0*m_i*n**2) &
          + self%dt*basis_vals(jr)*DOT_PRODUCT(btmp,btmp)*dn*int_factor/(2*mu0*m_i*n**2) &
          + self%dt*basis_vals(jr)*2.d0*k_boltz*sm*dT*int_factor/m_i &
          + self%dt*basis_vals(jr)*2.d0*k_boltz*Tm*dn*int_factor/(m_i*n)
        END IF
        DO k=1,3
          res_loc(jr,k+1) = res_loc(jr, k+1) &
            + convect_fac*basis_vals(jr)*self%dt*DOT_PRODUCT(vel,dvel(k,:))*int_factor &
            + nu1*self%dt*DOT_PRODUCT(basis_grads(:,jr),dvel(k,:))*int_factor &
            - nu1*basis_vals(jr)*self%dt*DOT_PRODUCT(dn,dvel(k,:))*int_factor/n
        END DO
        !---Bulk viscosity: -nu2*grad(div(v)), density-weighted conservative form (0 by default).
        res_loc(jr,2) = res_loc(jr,2) &
          + nu2*self%dt*basis_grads(1,jr)*div_vel*int_factor &
          - nu2*basis_vals(jr)*self%dt*div_vel*dn(1)*int_factor/n
        res_loc(jr,4) = res_loc(jr,4) &
          + nu2*self%dt*basis_grads(3,jr)*div_vel*int_factor &
          - nu2*basis_vals(jr)*self%dt*div_vel*dn(3)*int_factor/n
        !---Linear drag on the poloidal velocity (0 by default)
        res_loc(jr,2) = res_loc(jr,2) + self%parent_sim%drag_rate*self%dt*basis_vals(jr)*vel(1)*int_factor
        res_loc(jr,4) = res_loc(jr,4) + self%parent_sim%drag_rate*self%dt*basis_vals(jr)*vel(3)*int_factor
      END IF
      !---Hyperviscosity, -nu4*grad^4(v) = -nu4*w_scale*(vector Laplacian of W): the viscous operator of nu1
      !   (same density weighting and hoop terms) applied to W with coefficient -nu4*w_scale. Then the W rows,
      !   W = (vector Laplacian of v)/w_scale, assembled only for dt > 0 (as xmhd.F90's N2), so they are 0 in the RHS
      IF(hyp_on)THEN
        DO k=1,3
          IF(self%parent_sim%w_ind(k)==0)CYCLE
          res_loc(jr,k+1) = res_loc(jr,k+1) &
            - nu4q*self%parent_sim%w_scale*self%dt*(DOT_PRODUCT(basis_grads(:,jr),dW(k,:)) &
            - basis_vals(jr)*DOT_PRODUCT(dn,dW(k,:))/n)*int_factor*rfac
          IF(cyl_flag.AND.(k<3))res_loc(jr,k+1) = res_loc(jr,k+1) &
            - nu4q*self%parent_sim%w_scale*self%dt*basis_vals(jr)*Wv(k)*int_factor/(coords(1)+gs_epsilon)
          IF(self%dt>0.d0)THEN
            resW_loc(jr,k) = resW_loc(jr,k) + basis_vals(jr)*Wv(k)*int_factor*rfac &
              + DOT_PRODUCT(basis_grads(:,jr),dvel(k,:))*int_factor*rfac/self%parent_sim%w_scale
            IF(cyl_flag.AND.(k<3))resW_loc(jr,k) = resW_loc(jr,k) &
              + basis_vals(jr)*vel(k)*int_factor/((coords(1)+gs_epsilon)*self%parent_sim%w_scale)
          END IF
        END DO
      END IF
      !---Psi
      tmp1 = cross_product(B_0,vel)
      IF(cyl_flag)THEN
        res_loc(jr, 6) = res_loc(jr, 6) &
        + basis_vals(jr)*psi_dt*int_factor/(eta(2)*(coords(1)+gs_epsilon)) &
        + basis_vals(jr)*self%dt*DOT_PRODUCT(vel, dpsi)*int_factor/(eta(2)*(coords(1)+gs_epsilon)) &
        + basis_vals(jr)*self%dt*tmp1(2)*int_factor/(eta(2)*(coords(1)+gs_epsilon)) &
        + self%dt*DOT_PRODUCT(basis_grads(:,jr), dpsi_0)*int_factor/(coords(1)+gs_epsilon)
      ELSE
        res_loc(jr, 6) = res_loc(jr, 6) &
        + basis_vals(jr)*psi_dt*int_factor/eta(2) &
        + basis_vals(jr)*self%dt*DOT_PRODUCT(vel, dpsi)*int_factor/eta(2) &
        + basis_vals(jr)*self%dt*tmp1(2)*int_factor/eta(2) &
        + self%dt*DOT_PRODUCT(basis_grads(:,jr), dpsi_0)*int_factor
      END IF
      ! --By
      tmp1 = cross_product(dpsi,dvel(2, :))
      IF(cyl_flag)THEN
        res_loc(jr,7) = res_loc(jr,7) &
        + basis_vals(jr)*by*int_factor/(coords(1)+gs_epsilon) &
        + self%dt*basis_vals(jr)*tmp1(2)*int_factor/(coords(1)+gs_epsilon) &
        - self%dt*basis_vals(jr)*vel(2)*dpsi(3)*int_factor/(coords(1)+gs_epsilon)**2 & ! v_phi*grad(1/R) part of R^2*B_p.grad(v_phi/R)
        + self%dt*basis_vals(jr)*dvel(1,1)*by*int_factor/(coords(1)+gs_epsilon) &
        + self%dt*basis_vals(jr)*dvel(3,3)*by*int_factor/(coords(1)+gs_epsilon) &
        + self%dt*basis_vals(jr)*DOT_PRODUCT(vel, dby)*int_factor/(coords(1)+gs_epsilon) &
        - self%dt*basis_vals(jr)*vel(1)*by*int_factor/(coords(1)+gs_epsilon)**2 &
        + self%dt*eta(1)*DOT_PRODUCT(basis_grads(:,jr), dby)*int_factor/(coords(1)+gs_epsilon)
      ELSE
        res_loc(jr, 7) = res_loc(jr, 7) &
        + basis_vals(jr)*by*int_factor &
        + basis_vals(jr)*self%dt*tmp1(2)*int_factor &
        + basis_vals(jr)*self%dt*DOT_PRODUCT(vel, dby)*int_factor &
        + basis_vals(jr)*self%dt*by*div_vel*int_factor &
        + self%dt*eta(1)*DOT_PRODUCT(basis_grads(:,jr), dby)*int_factor
      END IF
    END DO
  END DO
  !---Add local values to full vector
  IF(incomp) THEN
      DO jr=1,oft_blagrange_p%nce
        !$omp atomic
        T_res(cell_dofs_p(jr)) = T_res(cell_dofs_p(jr)) + res_loc(jr,5)
      END DO
  ELSE
      DO jr=1,oft_blagrange%nce
        !$omp atomic
        T_res(cell_dofs(jr)) = T_res(cell_dofs(jr)) + res_loc(jr,5)
      END DO
  END IF
  DO jr=1,oft_blagrange%nce
    !$omp atomic
    n_res(cell_dofs(jr)) = n_res(cell_dofs(jr)) + res_loc(jr,1)/self%parent_sim%den_scale
    !$omp atomic
    velx_res(cell_dofs(jr)) = velx_res(cell_dofs(jr)) + res_loc(jr,2)
    !$omp atomic
    vely_res(cell_dofs(jr)) = vely_res(cell_dofs(jr)) + res_loc(jr,3)
    !$omp atomic
    velz_res(cell_dofs(jr)) = velz_res(cell_dofs(jr)) + res_loc(jr,4)
    !$omp atomic
    psi_res(cell_dofs(jr)) = psi_res(cell_dofs(jr)) + res_loc(jr,6)
    !$omp atomic
    by_res(cell_dofs(jr)) = by_res(cell_dofs(jr)) + res_loc(jr,7)
  END DO
  IF (hyp_on) THEN
    DO jr=1,oft_blagrange%nce
      DO k=1,3
        IF(self%parent_sim%w_ind(k)==0)CYCLE
        !$omp atomic
        W_res(k,cell_dofs(jr)) = W_res(k,cell_dofs(jr)) + resW_loc(jr,k)
      END DO
    END DO
  END IF
END DO
!---Cleanup thread-local storage
DEALLOCATE(basis_vals,basis_grads, n_weights_loc,T_weights_loc,&
          vel_weights_loc, psi_weights_loc, by_weights_loc,cell_dofs, res_loc)
IF (eta_lag) DEALLOCATE(T_eta_loc, n_eta_loc)
IF (eta_impl) DEALLOCATE(psi_n_loc)
IF (ohm_on) DEALLOCATE(ohm_q_loc, ohm_by_loc)
IF (hyp_on) DEALLOCATE(W_weights_loc, resW_loc)
IF (incomp) DEALLOCATE(basis_vals_p, basis_grads_p, cell_dofs_p)
!$omp end parallel
END BLOCK
!!$omp end parallel
IF(oft_debug_print(2))write(*,'(4X,A)')'Applying BCs'
IF (incomp) THEN
   CALL fem_dirichlet_vec(oft_blagrange_p,T_weights,T_res,self%parent_sim%T_bc)
ELSE      
  CALL fem_dirichlet_vec(oft_blagrange,T_weights,T_res,self%parent_sim%T_bc)
END IF
IF(ASSOCIATED(self%parent_sim%slip_bc))CALL xmhd_2d_slip_res(self%parent_sim,vel_weights(1,:),vel_weights(3,:),velx_res,velz_res)
CALL fem_dirichlet_vec(oft_blagrange,vel_weights(1, :),velx_res,self%parent_sim%velx_bc)
CALL fem_dirichlet_vec(oft_blagrange,vel_weights(2, :),vely_res,self%parent_sim%vely_bc)
CALL fem_dirichlet_vec(oft_blagrange,vel_weights(3, :),velz_res,self%parent_sim%velz_bc)
CALL fem_dirichlet_vec(oft_blagrange,n_weights,n_res,self%parent_sim%n_bc)
CALL fem_dirichlet_vec(oft_blagrange,psi_weights,psi_res,self%parent_sim%psi_bc)
CALL fem_dirichlet_vec(oft_blagrange,by_weights,by_res,self%parent_sim%by_bc)
!---Put results into full vector
CALL b%restore_local(n_res,1,add=.TRUE.,wait=.TRUE.)
CALL b%restore_local(velx_res,2,add=.TRUE.,wait=.TRUE.)
CALL b%restore_local(vely_res,3,add=.TRUE.,wait=.TRUE.)
CALL b%restore_local(velz_res,4,add=.TRUE.,wait=.TRUE.)
CALL b%restore_local(T_res,5,add=.TRUE.,wait=.TRUE.)
CALL b%restore_local(psi_res,6,add=.TRUE.,wait=.TRUE.)
CALL b%restore_local(by_res,7,add=.TRUE.,wait=hyp_on)
IF(hyp_on)THEN
  !---W rows: W = 0 wherever the matching velocity component is Dirichlet
  BLOCK
  LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: wbc
  REAL(r8), POINTER, DIMENSION(:) :: wres, wwt
  INTEGER(i4) :: klast
  klast = MAXLOC(self%parent_sim%w_ind,DIM=1)
  DO l=1,3
    IF(self%parent_sim%w_ind(l)==0)CYCLE
    SELECT CASE(l)
    CASE(1); wbc=>self%parent_sim%velx_bc
    CASE(2); wbc=>self%parent_sim%vely_bc
    CASE DEFAULT; wbc=>self%parent_sim%velz_bc
    END SELECT
    ALLOCATE(wres(oft_blagrange%ne), wwt(oft_blagrange%ne))
    wres = W_res(l,:); wwt = W_weights(l,:)
    CALL fem_dirichlet_vec(oft_blagrange,wwt,wres,wbc)
    CALL b%restore_local(wres,self%parent_sim%w_ind(l),add=.TRUE.,wait=(l/=klast))
    DEALLOCATE(wres, wwt)
  END DO
  END BLOCK
  DEALLOCATE(W_weights, W_res)
END IF
self%diag_vals=oft_mpi_sum(diag_vals,5)
!---Cleanup remaining storage
DEALLOCATE(n_res,velx_res,vely_res, velz_res, T_res, psi_res, by_res, &
        n_weights,vel_weights, T_weights, psi_weights, by_weights)
DEALLOCATE(psi_vac_weights)
IF(ASSOCIATED(T_eta_weights))DEALLOCATE(T_eta_weights)
IF(ASSOCIATED(n_eta_weights))DEALLOCATE(n_eta_weights)
IF(ASSOCIATED(ohm_q_weights))DEALLOCATE(ohm_q_weights)
IF(ASSOCIATED(ohm_by_weights))DEALLOCATE(ohm_by_weights)
IF(ASSOCIATED(psi_n_weights))DEALLOCATE(psi_n_weights)
END SUBROUTINE nlfun_apply
!---------------------------------------------------------------------------------
!> Update the per-cell temperature-floor heating source (xmhd.F90 scheme, see T_floor).
!! At the start of a step (retry=.FALSE.): halve the source, drop it below 1e-2, raise it to
!! min(2,flag) where flagged, clear the flags and report the number of floored cells. After a failed
!! Newton attempt (retry=.TRUE.): raise the source from the flags and clear them, without halving.
!---------------------------------------------------------------------------------
SUBROUTINE xmhd_2d_floor_update(self, retry)
CLASS(oft_xmhd_2d_sim), INTENT(inout) :: self
LOGICAL, INTENT(in) :: retry
IF(self%T_floor<=0.d0)RETURN
IF(.NOT.ALLOCATED(self%T_floor_flag))RETURN
IF(.NOT.retry)THEN
  self%T_floor_src = self%T_floor_src/2.d0
  WHERE(self%T_floor_src<1.d-2) self%T_floor_src = 0.d0
END IF
WHERE(self%T_floor_flag>0.d0) self%T_floor_src = MAX(self%T_floor_src, MIN(self%T_floor_cap, self%T_floor_flag))
IF(oft_env%head_proc.AND.(.NOT.retry))WRITE(*,'(A,I8,A,ES10.2)')' T-FLOOR cells ',COUNT(self%T_floor_src>0.d0), &
  ', max source',MAXVAL(self%T_floor_src)
self%T_floor_flag = 0.d0
END SUBROUTINE xmhd_2d_floor_update
!---------------------------------------------------------------------------------
!> Diagnostic: split the momentum equation of the state `a` (fields 1-7, as passed to the residual) into its
!! terms, as nodal accelerations [m/s^2] obtained from the same weak forms as nlfun_apply (cylindrical only),
!! lumped-mass normalised: a_term(i) = -(weak term at test function i)/(int phi_i R dA). Terms: 1 JxB (incl.
!! the compressible grad(n) pieces and the 1/R row terms), 2 -grad p, 3 convection -(v.grad)v, 4 shear
!! viscosity, 5 bulk viscosity, 6 linear drag, 7 hyperviscosity (0 without W fields); dv/dt = sum of all seven. Same coefficients as the residual
!! (nu_n/n, cold-plasma boost from the frozen T, T_floor clip), evaluated at the state, not over a step.
!! Each term is written with rst_save as force_<name>_<tag>.rst: fields 2-4 = (a_R, a_phi, a_Z), field 1 =
!! the lumped mass int phi_i R dA, other fields zero (field 6 then holds psi_vac, as rst_save adds it).
!---------------------------------------------------------------------------------
SUBROUTINE xmhd_2d_force_terms(self, a, t_out, tag)
CLASS(oft_xmhd_2d_sim), INTENT(inout) :: self
CLASS(oft_vector), INTENT(inout) :: a !< State (fields 1-7 used)
REAL(r8), INTENT(in) :: t_out !< Time written to the output files
CHARACTER(LEN=*), INTENT(in) :: tag !< File tag
INTEGER(i4), PARAMETER :: NT = 7
CHARACTER(LEN=8), PARAMETER :: tname(NT) = [CHARACTER(LEN=8) :: 'JxB', 'gradp', 'convect', 'visc', 'bulk', 'drag', 'hyper']
type(oft_quad_type), pointer :: quad
LOGICAL :: eta_lag, use_nu_n, curved
INTEGER(i4) :: i, m, jr, k, it
REAL(r8) :: k_boltz, m_i, nu, nu1, nu2, n, vel(3), T, psi, by, dT(3), dn(3), dpsi(3), dby(3), dvel(3,3), &
  div_vel, jac_mat(3,4), jac_det, int_factor, btmp(3), coords(3), R, T_visc, visc_fac, psiN_visc, B2, f(3,NT), &
  nu4q, Wv(3), dW(3,3)
REAL(r8), POINTER, DIMENSION(:) :: n_w, T_w, psi_w, by_w, vtmp, pvac_w, T_eta_w, out_tmp
REAL(r8), POINTER, DIMENSION(:,:) :: vel_w, W_w
REAL(r8), ALLOCATABLE :: basis_vals(:), basis_grads(:,:), acc(:,:,:), mass(:), T_eta_loc(:)
INTEGER(i4), ALLOCATABLE :: cell_dofs(:)
CLASS(oft_vector), POINTER :: v
IF(.NOT.self%cyl_flag)CALL oft_abort('cylindrical only','xmhd_2d_force_terms',__FILE__)
k_boltz = elec_charge
quad=>oft_blagrange%quad
NULLIFY(n_w, T_w, psi_w, by_w, pvac_w, T_eta_w)
ALLOCATE(vel_w(3,oft_blagrange%ne))
CALL a%get_local(n_w,1)
vtmp => vel_w(1,:); CALL a%get_local(vtmp,2)
vtmp => vel_w(2,:); CALL a%get_local(vtmp,3)
vtmp => vel_w(3,:); CALL a%get_local(vtmp,4)
CALL a%get_local(T_w,5); CALL a%get_local(psi_w,6); CALL a%get_local(by_w,7)
CALL self%psi_vac%get_local(pvac_w)
!---Hyperviscosity auxiliary fields (term 7 'hyper'; zero without hyperviscosity)
ALLOCATE(W_w(3,oft_blagrange%ne)); W_w = 0.d0
DO k=1,3
  IF(self%w_ind(k)==0)CYCLE
  vtmp => W_w(k,:); CALL a%get_local(vtmp,self%w_ind(k))
END DO
use_nu_n = ALLOCATED(self%nu_n)
eta_lag = self%use_spitzer .AND. (.NOT.self%incomp) .AND. (.NOT.ASSOCIATED(self%T_func)) .AND. self%T_eta_valid
IF(eta_lag)CALL self%T_eta%get_local(T_eta_w)
ALLOCATE(acc(oft_blagrange%ne,3,NT), mass(oft_blagrange%ne))
acc = 0.d0; mass = 0.d0
ALLOCATE(basis_vals(oft_blagrange%nce), basis_grads(3,oft_blagrange%nce), cell_dofs(oft_blagrange%nce), &
  T_eta_loc(oft_blagrange%nce))
DO i=1,mesh%nc
  IF(self%ignore_rmask(mesh%reg(i)))CYCLE
  curved = cell_is_curved(mesh,i)
  CALL oft_blagrange%ncdofs(i,cell_dofs)
  IF(eta_lag)T_eta_loc = T_eta_w(cell_dofs)
  m_i = self%m_i(mesh%reg(i))
  nu = self%nu(mesh%reg(i))
  nu1 = nu/(1.d0+self%nu2_ratio); nu2 = nu1*self%nu2_ratio
  DO m=1,quad%np
    IF(curved.OR.(m==1))CALL mesh%jacobian(i,quad%pts(:,m),jac_mat,jac_det)
    DO jr=1,oft_blagrange%nce
      CALL oft_blag_eval(oft_blagrange,i,jr,quad%pts(:,m),basis_vals(jr))
      CALL oft_blag_geval(oft_blagrange,i,jr,quad%pts(:,m),basis_grads(:,jr),jac_mat)
    END DO
    coords = mesh%log2phys(i,quad%pts(:,m))
    basis_grads(3,:) = basis_grads(2,:); basis_grads(2,:) = 0.d0
    int_factor = jac_det*quad%wts(m)
    n = 0.d0; dn = 0.d0; vel = 0.d0; dvel = 0.d0; T = 0.d0; dT = 0.d0; psi = 0.d0; dpsi = 0.d0; by = 0.d0; dby = 0.d0
    DO jr=1,oft_blagrange%nce
      k = cell_dofs(jr)
      vel = vel + vel_w(:,k)*basis_vals(jr)
      n = n + n_w(k)*basis_vals(jr)
      psi = psi + (psi_w(k)+pvac_w(k))*basis_vals(jr)
      by = by + by_w(k)*basis_vals(jr)
      dvel(:,1) = dvel(:,1) + vel_w(:,k)*basis_grads(1,jr)
      dvel(:,3) = dvel(:,3) + vel_w(:,k)*basis_grads(3,jr)
      dn = dn + n_w(k)*basis_grads(:,jr)
      dpsi = dpsi + (psi_w(k)+pvac_w(k))*basis_grads(:,jr)
      dby = dby + by_w(k)*basis_grads(:,jr)
      T = T + T_w(k)*basis_vals(jr)
      dT = dT + T_w(k)*basis_grads(:,jr)
    END DO
    Wv = 0.d0; dW = 0.d0
    IF(self%w_ind(1)>0)THEN
      DO jr=1,oft_blagrange%nce
        k = cell_dofs(jr)
        Wv = Wv + W_w(:,k)*basis_vals(jr)
        dW(:,1) = dW(:,1) + W_w(:,k)*basis_grads(1,jr)
        dW(:,3) = dW(:,3) + W_w(:,k)*basis_grads(3,jr)
      END DO
    END IF
    n = n*self%den_scale; dn = dn*self%den_scale
    IF(self%T_floor>0.d0) T = MAX(T, self%T_floor)
    R = coords(1)+gs_epsilon
    nu4q = 0.d0
    IF(self%w_ind(1)>0)THEN
      nu4q = self%nu4(mesh%reg(i))
      IF(ALLOCATED(self%nu4_n)) nu4q = self%nu4_n(mesh%reg(i))/n
    END IF
    div_vel = dvel(1,1) + vel(1)/R + dvel(3,3)
    btmp = cross_product(dpsi/R, [0.d0,1.d0,0.d0]) + by*[0.d0,1.d0,0.d0]/R + self%B_0
    B2 = DOT_PRODUCT(btmp,btmp)
    IF(use_nu_n)THEN
      nu = self%nu_n(mesh%reg(i))/n
      nu1 = nu/(1.d0+self%nu2_ratio); nu2 = nu1*self%nu2_ratio
    END IF
    IF(self%visc_sol_mult /= 1.d0)THEN
      T_visc = T
      IF(eta_lag) T_visc = DOT_PRODUCT(T_eta_loc, basis_vals)
      IF(self%visc_sol_on_psi)THEN
        psiN_visc = (self%psi_norm_bounds(2)-psi)/(self%psi_norm_bounds(2)-self%psi_norm_bounds(1))
        visc_fac = 1.d0 + (self%visc_sol_mult-1.d0)*0.5d0*(1.d0 + TANH((psiN_visc-self%visc_sol_psiN0)/self%visc_sol_dpsiN))
      ELSE
        visc_fac = 1.d0 + (self%visc_sol_mult-1.d0)*0.5d0*(1.d0 - TANH((T_visc-self%visc_sol_T0)/self%visc_sol_dT))
      END IF
      IF(.NOT.use_nu_n) nu = self%nu(mesh%reg(i))
      nu1 = nu*visc_fac/(1.d0+self%nu2_ratio); nu2 = nu1*self%nu2_ratio
    END IF
    DO jr=1,oft_blagrange%nce
      f = 0.d0
      !---1: J x B (same pieces as the residual's magnetic terms, incl. compressible grad(n) parts and 1/R rows)
      f(:,1) = DOT_PRODUCT(btmp,basis_grads(:,jr))*btmp*coords(1)/(mu0*m_i*n) &
        - B2*basis_grads(:,jr)*coords(1)/(2.d0*mu0*m_i*n)
      IF(.NOT.self%incomp) f(:,1) = f(:,1) - basis_vals(jr)*DOT_PRODUCT(dn,btmp)*btmp*coords(1)/(mu0*m_i*n**2) &
        + basis_vals(jr)*B2*dn*coords(1)/(2.d0*mu0*m_i*n**2)
      f(1,1) = f(1,1) + basis_vals(jr)*(btmp(2)**2-btmp(1)**2-btmp(3)**2)/(2.d0*mu0*m_i*n)
      f(2,1) = f(2,1) - basis_vals(jr)*btmp(1)*btmp(2)/(mu0*m_i*n)
      !---2: pressure gradient
      IF(self%p_floor_T > 0.d0)THEN !< momentum-only pressure floor, as nlfun_apply
        f(:,2) = basis_vals(jr)*2.d0*k_boltz*0.5d0*(1.d0+(T-self%p_floor_T)/SQRT((T-self%p_floor_T)**2+self%p_floor_dT**2))*dT &
          *coords(1)/m_i + basis_vals(jr)*2.d0*k_boltz*0.5d0*(T+self%p_floor_T+SQRT((T-self%p_floor_T)**2+self%p_floor_dT**2)) &
          *dn*coords(1)/(m_i*n)
      ELSE
        f(:,2) = basis_vals(jr)*2.d0*k_boltz*dT*coords(1)/m_i + basis_vals(jr)*2.d0*k_boltz*T*dn*coords(1)/(m_i*n)
      END IF
      !---3: convection
      DO k=1,3
        f(k,3) = basis_vals(jr)*DOT_PRODUCT(vel,dvel(k,:))*coords(1)
      END DO
      f(1,3) = f(1,3) - basis_vals(jr)*vel(2)**2
      f(2,3) = f(2,3) + basis_vals(jr)*vel(1)*vel(2)
      IF(self%drop_convection) f(:,3) = 0.d0
      !---4: shear viscosity
      DO k=1,3
        f(k,4) = nu1*DOT_PRODUCT(basis_grads(:,jr),dvel(k,:))*coords(1) - nu1*basis_vals(jr)*DOT_PRODUCT(dn,dvel(k,:))*coords(1)/n
      END DO
      f(1,4) = f(1,4) + basis_vals(jr)*nu1*vel(1)/R
      f(2,4) = f(2,4) + basis_vals(jr)*nu1*vel(2)/R
      !---5: bulk viscosity
      f(1,5) = nu2*basis_grads(1,jr)*div_vel*coords(1) - nu2*basis_vals(jr)*div_vel*dn(1)*coords(1)/n + nu2*basis_vals(jr)*div_vel
      f(3,5) = nu2*basis_grads(3,jr)*div_vel*coords(1) - nu2*basis_vals(jr)*div_vel*dn(3)*coords(1)/n
      !---6: linear drag
      f(1,6) = self%drag_rate*basis_vals(jr)*vel(1)*coords(1)
      f(3,6) = self%drag_rate*basis_vals(jr)*vel(3)*coords(1)
      !---7: hyperviscosity (as nlfun_apply: the shear operator applied to W with -nu4*w_scale)
      DO k=1,3
        IF(self%w_ind(k)==0)CYCLE
        f(k,7) = -nu4q*self%w_scale*(DOT_PRODUCT(basis_grads(:,jr),dW(k,:)) &
          - basis_vals(jr)*DOT_PRODUCT(dn,dW(k,:))/n)*coords(1)
        IF(k<3) f(k,7) = f(k,7) - nu4q*self%w_scale*basis_vals(jr)*Wv(k)/R
      END DO
      k = cell_dofs(jr)
      acc(k,:,:) = acc(k,:,:) - f*int_factor
      mass(k) = mass(k) + basis_vals(jr)*coords(1)*int_factor
    END DO
  END DO
END DO
!---Normalise by the lumped mass and write one file per term
CALL self%fe_rep%vec_create(v)
ALLOCATE(out_tmp(oft_blagrange%ne))
DO it=1,NT
  CALL v%set(0.d0)
  out_tmp = mass; CALL v%restore_local(out_tmp,1)
  DO k=1,3
    out_tmp = 0.d0
    WHERE(ABS(mass)>0.d0) out_tmp = acc(:,k,it)/mass
    CALL v%restore_local(out_tmp,k+1)
  END DO
  CALL self%rst_save(v, t_out, 0.d0, 'force_'//TRIM(tname(it))//'_'//TRIM(tag)//'.rst', 'U')
END DO
CALL v%delete; DEALLOCATE(v)
DEALLOCATE(out_tmp, acc, mass, basis_vals, basis_grads, cell_dofs, T_eta_loc, vel_w, W_w, n_w, T_w, psi_w, by_w, pvac_w)
IF(ASSOCIATED(T_eta_w))DEALLOCATE(T_eta_w)
END SUBROUTINE xmhd_2d_force_terms
!---------------------------------------------------------------------------
!> Spitzer resistivity as a function of density and temperature. Returns the
!! in-plane (perpendicular) and out-of-plane (parallel) resistivity in units
!! of mu0 (i.e. magnetic diffusivity, m^2/s), matching the stored eta convention.
!---------------------------------------------------------------------------
! subroutine spitzer_eta(n, T, eta, deta_dT)
! real(r8), intent(in) :: n       !< Physical number density [m^-3]
! real(r8), intent(in) :: T       !< Temperature [eV]
! real(r8), intent(out) :: eta(2) !< [in-plane, out-of-plane] resistivity in units of mu0
! real(r8), intent(out), optional :: deta_dT(2) !< d(eta)/dT [in-plane, out-of-plane], units of mu0 per eV
! real(r8), parameter :: Zi = 1.d0      ! ion charge number
! real(r8), parameter :: T_floor = 1.d0 ! temperature floor [eV] to bound eta
! real(r8) :: Tuse, n_cm3, lnLam, lnLam_raw, eta_par, eta_perp, dlnLam_dT, deta_par_dT
! Tuse = MAX(T, T_floor)
! n_cm3 = MAX(n, 1.d0)*1.d-6
! !---NRL electron-ion Coulomb logarithm (T > 10 Z^2 eV), n in cm^-3, T in eV
! lnLam_raw = 24.d0 - LOG(SQRT(n_cm3)/Tuse)
! lnLam = MAX(lnLam_raw, 1.d0)
! !---Spitzer resistivity [Ohm*m] (T in eV, Z=1): parallel and perpendicular
! eta_par = 5.2d-5*Zi*lnLam/Tuse**1.5d0
! eta_perp = 1.96d0*eta_par
! lnLam_raw = 24.d0 - LOG(SQRT(n_cm3)/T_floor)
! lnLam = MAX(lnLam_raw, 1.d0)
! ! write(*,*) 'vac eta: ', 5.2d-5*Zi*lnLam/T_floor**1.5d0/mu0
! ! write(*,*) eta_par
! !---Store as magnetic diffusivity (eta_physical/mu0), matching the eta convention
! eta(1) = eta_perp/mu0 ! in-plane (perpendicular)
! eta(2) = eta_par/mu0  ! out-of-plane (parallel ~ toroidal)
! !---Temperature derivative d(eta)/dT (for the resistivity Jacobian). Respect the
! !   floors: d(eta)/dT = 0 where T is pinned to T_floor, and dlnLam/dT = 0 where
! !   the Coulomb log is floored.
! IF(PRESENT(deta_dT))THEN
!   IF(T <= T_floor)THEN
!     deta_dT = 0.d0
!   ELSE
!     dlnLam_dT = 0.d0
!     IF(lnLam_raw > 1.d0) dlnLam_dT = 1.d0/Tuse
!     deta_par_dT = 5.2d-5*Zi*(dlnLam_dT/Tuse**1.5d0 - 1.5d0*lnLam/Tuse**2.5d0)
!     deta_dT(2) = deta_par_dT/mu0
!     deta_dT(1) = 1.96d0*deta_par_dT/mu0
!   END IF
! END IF
! !eta = 1.d-8 ! NOTE: eta temporarily hardcoded to a constant; deta_dT above is the true Spitzer derivative
! end subroutine spitzer_eta

!---------------------------------------------------------------------------
!> Resistivity matched to M3D-C1 (iresfunc=4, "Spitzer resistivity with
!! offset") as a function of temperature. Returns the in-plane and
!! out-of-plane resistivity in units of mu0 (i.e. magnetic diffusivity,
!! m^2/s), matching the stored eta convention.
!!
!! eta = 1.03e-4*Zi*lnLam/(T - T_off)**1.5  [Ohm*m], capped at eta_cap
!!
!! M3D-C1 uses one isotropic eta with the perpendicular Spitzer coefficient,
!! a fixed Coulomb log (lambda_coulomb = 17), T_off = eta_te_offset = 7.5 eV (spitzer_T_off),
!! and a cap of eta_max = eta_vac = 1 (normalized) = 1.94 Ohm*m. Density is
!! not used (fixed lnLam) but is kept in the interface.
!---------------------------------------------------------------------------
subroutine spitzer_eta(n, T, eta, deta_dT)
real(r8), intent(in) :: n       !< Physical number density [m^-3] (unused)
real(r8), intent(in) :: T       !< Temperature [eV]
real(r8), intent(out) :: eta(2) !< [in-plane, out-of-plane] resistivity in units of mu0
real(r8), intent(out), optional :: deta_dT(2) !< d(eta)/dT [in-plane, out-of-plane], units of mu0 per eV
real(r8), parameter :: Zi = 1.d0         ! ion charge number
real(r8), parameter :: lnLam = 17.d0     ! M3D-C1 lambda_coulomb (default)
real(r8), parameter :: eta_cap = 1.0d-2  ! M3D-C1 eta_max = eta_vac [Ohm*m]
real(r8), parameter :: C_sp = 1.03d-4*Zi*lnLam ! perpendicular Spitzer coefficient [Ohm*m*eV^1.5]
real(r8) :: dT, eta_phys, deta_phys_dT, sig_sp, dsig_dT
LOGICAL :: capped
!---Offset Spitzer, capped at eta_cap (the hard cap is reached for T < spitzer_T_off + (spitzer_fac*C_sp/eta_cap)**(2/3),
!   0.31 eV for spitzer_fac = 1); with spitzer_smooth the conductivities add instead (smooth, no kink)
dT = T - spitzer_T_off
IF(spitzer_smooth)THEN
  sig_sp = 0.d0; dsig_dT = 0.d0
  IF(dT > 0.d0)THEN
    sig_sp = dT**1.5d0/(spitzer_fac*C_sp)
    dsig_dT = 1.5d0*SQRT(dT)/(spitzer_fac*C_sp)
  END IF
  eta_phys = 1.d0/(sig_sp + 1.d0/eta_cap)
  eta(1) = eta_phys/mu0
  eta(2) = eta_phys/mu0
  IF(PRESENT(deta_dT))THEN
    deta_dT(1) = -eta_phys**2*dsig_dT/mu0
    deta_dT(2) = deta_dT(1)
  END IF
  RETURN
END IF
capped = .TRUE.
eta_phys = eta_cap
IF(dT > 0.d0)THEN
  eta_phys = spitzer_fac*C_sp/dT**1.5d0
  IF(eta_phys < eta_cap)THEN
    capped = .FALSE.
  ELSE
    eta_phys = eta_cap
  END IF
END IF
!---Isotropic, stored as magnetic diffusivity (eta_physical/mu0)
eta(1) = eta_phys/mu0 ! in-plane
eta(2) = eta_phys/mu0 ! out-of-plane (toroidal)
!---Temperature derivative d(eta)/dT (for the resistivity Jacobian); zero where capped
IF(PRESENT(deta_dT))THEN
  IF(capped)THEN
    deta_dT = 0.d0
  ELSE
    deta_phys_dT = -1.5d0*eta_phys/dT
    deta_dT(1) = deta_phys_dT/mu0
    deta_dT(2) = deta_phys_dT/mu0
  END IF
END IF
end subroutine spitzer_eta
!---------------------------------------------------------------------------
!> Open-field-line cross-field conductivity (kappa_sol): sets kappa_perp outside the LCFS to kappa_sol (lower or
!! higher than the region value kappa_reg), keeping the field-aligned conductivity chi_par_mult*kappa_reg. Returns the
!! local chi = kappa_perp/n and the local parallel/perpendicular ratio. No-op when kappa_sol <= 0, kappa_sol = kappa_reg
!! or psiN is undefined.
!---------------------------------------------------------------------------
PURE SUBROUTINE kappa_sol_adjust(sim, psi, kappa_reg, n, chi, par_mult)
CLASS(oft_xmhd_2d_sim), INTENT(in) :: sim
REAL(r8), INTENT(in) :: psi, kappa_reg, n
REAL(r8), INTENT(inout) :: chi, par_mult
REAL(r8) :: dpb, psiN, f, kap
IF (sim%kappa_sol <= 0.d0 .OR. kappa_reg == sim%kappa_sol) RETURN
dpb = sim%psi_norm_bounds(2) - sim%psi_norm_bounds(1)
IF (ABS(dpb) <= 1.d-12*MAX(ABS(sim%psi_norm_bounds(2)), 1.d-30)) RETURN
psiN = (sim%psi_norm_bounds(2) - psi)/dpb
f = 0.5d0*(1.d0 + TANH((psiN - sim%kappa_sol_psiN0)/sim%kappa_sol_dpsiN))
kap = kappa_reg + (sim%kappa_sol - kappa_reg)*f
chi = kap/n
par_mult = par_mult*kappa_reg/kap
END SUBROUTINE kappa_sol_adjust
!---------------------------------------------------------------------------
!> Anisotropic thermal diffusivity tensor chi_perp*I + (chi_par-chi_perp)*bb^T,
!! where b is the local unit vector along the magnetic field B. Reduces to the
!! isotropic tensor chi_perp*I when aniso=.FALSE. or B is (near) zero.
!---------------------------------------------------------------------------
PURE FUNCTION chi_tensor(chi_perp, chi_par_mult, aniso, B) RESULT(kappa)
REAL(r8), INTENT(in) :: chi_perp     !< Cross-field (perpendicular) thermal diffusivity
REAL(r8), INTENT(in) :: chi_par_mult !< Ratio of field-aligned to cross-field thermal diffusivity
LOGICAL, INTENT(in) :: aniso         !< Enable anisotropic conduction
REAL(r8), INTENT(in) :: B(3)         !< Local magnetic field vector
REAL(r8) :: kappa(3,3)
REAL(r8) :: bhat(3), Bmag
INTEGER(i4) :: k
kappa = 0.d0
DO k=1,3
  kappa(k,k) = chi_perp
END DO
IF (.NOT.aniso) RETURN
Bmag = SQRT(DOT_PRODUCT(B,B))
IF (Bmag < 1.d-10) RETURN
bhat = B/Bmag
DO k=1,3
  kappa(:,k) = kappa(:,k) + chi_perp*(chi_par_mult-1.d0)*bhat*bhat(k)
END DO
END FUNCTION chi_tensor
!---------------------------------------------------------------------------
!> Freeze the temperature and density used to evaluate the Spitzer resistivity,
!! taking the snapshots from the temperature (field 5) and density (field 1) of `u`.
!!
!! Call this once per timestep, on the solution at the start of the step and
!! before the RHS and Jacobian are built. The poloidal-flux equation is written
!! in eta-weighted form (the whole equation is divided by eta, to match the
!! TokaMaker convention), so the mass term carries a factor 1/eta. The residual
!! is evaluated twice per step, at u^n with dt=0 (RHS) and at u^(n+1) with dt>0
!! (LHS), which means a state-dependent eta would give
!!   psi^(n+1)/eta^(n+1) - psi^n/eta^n
!! instead of a clean time difference, i.e. a spurious jump of psi by the
!! relative change in eta over the step. Since eta only weights the equation,
!! freezing it removes this without altering the solution being sought; the
!! resistive coefficient is then lagged by one step, which is first-order in dt
!! like the rest of the time advance.
!!
!! The density must be frozen along with the temperature: eta depends on n
!! through the Coulomb logarithm, and n evolves (diffusion, compression), so
!! an unfrozen n gives the same spurious psi jump, psi*d(eta)/eta. Because it
!! scales with the absolute psi rather than with eta, it can far exceed the
!! physical resistive change.
!!
!! Only used when Spitzer resistivity is active and T is evolved (with the
!! T_func closure, eta follows the prescribed T and no snapshot is needed).
!---------------------------------------------------------------------------
subroutine xmhd_2d_freeze_eta_temp(self,u)
class(oft_xmhd_2d_sim), intent(inout) :: self !< Simulation object
class(oft_vector), intent(inout) :: u !< Solution whose temperature (field 5) and density (field 1) are captured
real(r8), pointer, dimension(:) :: t_vals
DEBUG_STACK_PUSH
IF(self%use_spitzer.AND.(.NOT.self%incomp).AND.(.NOT.ASSOCIATED(self%T_func)))THEN
  IF(.NOT.ASSOCIATED(self%T_eta).OR.(.NOT.ASSOCIATED(self%n_eta))) &
    CALL oft_abort("Temperature/density snapshot not allocated","xmhd_2d_freeze_eta_temp",__FILE__)
  NULLIFY(t_vals)
  CALL u%get_local(t_vals,5)
  CALL self%T_eta%restore_local(t_vals)
  DEALLOCATE(t_vals)
  NULLIFY(t_vals)
  CALL u%get_local(t_vals,1)
  CALL self%n_eta%restore_local(t_vals)
  DEALLOCATE(t_vals)
  NULLIFY(t_vals)
  CALL u%get_local(t_vals,6)
  CALL self%psi_n%restore_local(t_vals) ! psi^n for eta_implicit
  DEALLOCATE(t_vals)
  self%T_eta_valid=.TRUE.
END IF
DEBUG_STACK_POP
end subroutine xmhd_2d_freeze_eta_temp
!---------------------------------------------------------------------------
!> Freeze the current density used for Ohmic heating (option `ohmic`), from `u`.
!!
!! The poloidal current J_pol = grad(F) x grad(phi)/mu0 only needs the gradient of
!! F (field 7), so F is simply copied. The toroidal current needs second derivatives
!! of psi, which the Lagrange basis does not provide across cells, so
!! q = Delta*psi/R (cylindrical; lap(psi) in slab geometry) is projected onto the
!! Lagrange space with the mass matrix,
!!   int v q dA = - int grad(v).grad(psi)/R dA   (cylindrical; no 1/R otherwise),
!! over all cells (so the projection is not truncated at the MHD-region boundary;
!! the dropped boundary term only matters at the outer edge of the mesh), with psi
!! the total flux (field 6 plus psi_vac). Then mu0*J_phi = -q.
!!
!! Call once per timestep, next to `xmhd_2d_freeze_eta_temp`: the heating term in
!! the temperature equation then uses this frozen current (explicit source, no
!! Jacobian contribution). Also records the total Ohmic power `ohm_power` over the
!! MHD region (Spitzer eta from the T and n of `u` when `use_spitzer`, else the
!! region eta).
!---------------------------------------------------------------------------
subroutine xmhd_2d_freeze_ohmic(self,u)
class(oft_xmhd_2d_sim), intent(inout) :: self !< Simulation object
class(oft_vector), intent(inout) :: u !< Solution whose psi (field 6) and F (field 7) are captured
type(oft_quad_type), pointer :: quad
CLASS(oft_vector), POINTER :: rhs
REAL(r8), POINTER, DIMENSION(:) :: psi_w, pvac_w, by_w, T_w, n_w, q_w, rhs_w
INTEGER(i4) :: i, m, jr
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: cell_dofs
REAL(r8) :: jac_mat(3,4), jac_det, det, coords(3), Rfac, dpsi(2), dby(2), q, T, n, eta(2), power
REAL(r8), ALLOCATABLE, DIMENSION(:) :: basis_vals
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: basis_grads
LOGICAL :: curved
DEBUG_STACK_PUSH
IF((.NOT.self%ohmic).OR.self%incomp.OR.ASSOCIATED(self%T_func))THEN
  DEBUG_STACK_POP
  RETURN
END IF
!---Storage, mass matrix and its solver (once)
IF(.NOT.ASSOCIATED(self%ohm_q))THEN
  CALL oft_blagrange%vec_create(self%ohm_q)
  CALL oft_blagrange%vec_create(self%ohm_by)
  NULLIFY(self%ohm_mop)
  CALL oft_blag_getmop(oft_blagrange,self%ohm_mop)
  CALL create_cg_solver(self%ohm_minv)
  self%ohm_minv%A=>self%ohm_mop
  self%ohm_minv%its=-2
  CALL create_diag_pre(self%ohm_minv%pre)
END IF
quad=>oft_blagrange%quad
NULLIFY(psi_w, pvac_w, by_w, T_w, n_w, q_w, rhs, rhs_w)
CALL u%get_local(psi_w,6)
CALL self%psi_vac%get_local(pvac_w)
CALL u%get_local(by_w,7)
CALL u%get_local(T_w,5)
CALL u%get_local(n_w,1)
psi_w = psi_w + pvac_w
ALLOCATE(rhs_w(oft_blagrange%ne), cell_dofs(oft_blagrange%nce), &
         basis_vals(oft_blagrange%nce), basis_grads(3,oft_blagrange%nce))
!---Projection right-hand side, -int grad(v).grad(psi)/R dA over all cells
rhs_w = 0.d0
DO i=1,mesh%nc
  curved=cell_is_curved(mesh,i)
  CALL oft_blagrange%ncdofs(i,cell_dofs)
  DO m=1,quad%np
    IF(curved.OR.(m==1))CALL mesh%jacobian(i,quad%pts(:,m),jac_mat,jac_det)
    det = jac_det*quad%wts(m)
    DO jr=1,oft_blagrange%nce
      CALL oft_blag_geval(oft_blagrange,i,jr,quad%pts(:,m),basis_grads(:,jr),jac_mat)
    END DO
    Rfac = 1.d0
    IF(self%cyl_flag)THEN
      coords = mesh%log2phys(i,quad%pts(:,m))
      Rfac = 1.d0/(coords(1)+gs_epsilon)
    END IF
    dpsi = 0.d0
    DO jr=1,oft_blagrange%nce
      dpsi = dpsi + psi_w(cell_dofs(jr))*basis_grads(1:2,jr)
    END DO
    DO jr=1,oft_blagrange%nce
      rhs_w(cell_dofs(jr)) = rhs_w(cell_dofs(jr)) - DOT_PRODUCT(basis_grads(1:2,jr),dpsi)*Rfac*det
    END DO
  END DO
END DO
CALL oft_blagrange%vec_create(rhs)
CALL rhs%set(0.d0)
CALL rhs%restore_local(rhs_w,add=.TRUE.) ! sums the partial cell contributions at DOFs shared between MPI ranks
CALL self%ohm_q%set(0.d0)
CALL self%ohm_minv%apply(self%ohm_q,rhs)
CALL rhs%delete
DEALLOCATE(rhs)
CALL self%ohm_by%restore_local(by_w)
self%ohm_valid = .TRUE.
!---Diagnostic: total Ohmic power over the MHD (non-ignored) region
CALL self%ohm_q%get_local(q_w)
power = 0.d0
DO i=1,mesh%nc
  IF(self%ignore_rmask(mesh%reg(i)))CYCLE
  curved=cell_is_curved(mesh,i)
  CALL oft_blagrange%ncdofs(i,cell_dofs)
  eta = self%eta(mesh%reg(i),:)
  DO m=1,quad%np
    IF(curved.OR.(m==1))CALL mesh%jacobian(i,quad%pts(:,m),jac_mat,jac_det)
    det = jac_det*quad%wts(m)
    DO jr=1,oft_blagrange%nce
      CALL oft_blag_eval(oft_blagrange,i,jr,quad%pts(:,m),basis_vals(jr))
      CALL oft_blag_geval(oft_blagrange,i,jr,quad%pts(:,m),basis_grads(:,jr),jac_mat)
    END DO
    q = 0.d0; dby = 0.d0; T = 0.d0; n = 0.d0
    DO jr=1,oft_blagrange%nce
      q = q + q_w(cell_dofs(jr))*basis_vals(jr)
      dby = dby + by_w(cell_dofs(jr))*basis_grads(1:2,jr)
      T = T + T_w(cell_dofs(jr))*basis_vals(jr)
      n = n + n_w(cell_dofs(jr))*basis_vals(jr)
    END DO
    IF(self%use_spitzer)CALL spitzer_eta(n*self%den_scale, MAX(T,self%T_floor), eta)
    IF(self%cyl_flag)THEN
      coords = mesh%log2phys(i,quad%pts(:,m))
      power = power + (eta(1)*DOT_PRODUCT(dby,dby)/(coords(1)+gs_epsilon)**2 + eta(2)*q**2)/mu0 &
        *2.d0*pi*coords(1)*det
    ELSE
      power = power + (eta(1)*DOT_PRODUCT(dby,dby) + eta(2)*q**2)/mu0*det
    END IF
  END DO
END DO
self%ohm_power = oft_mpi_sum(power)
DEALLOCATE(psi_w, pvac_w, by_w, T_w, n_w, q_w, rhs_w, cell_dofs, basis_vals, basis_grads)
DEBUG_STACK_POP
end subroutine xmhd_2d_freeze_ohmic
!---------------------------------------------------------------------------
!> Compute the approximate Jacobian matrix for the nonlinear function being solved
!---------------------------------------------------------------------------
!------------------------------------------------------------------------------
!> Free-slip wall (slip_bc DOFs): replace the normal component of the poloidal momentum residual by the
!! normal velocity (so the Newton solve enforces v.n = 0) and keep the tangential component, as xmhd.F90's
!! vbc='norm' (lag_vbc_tensor): r <- (I - n n^T) r + n (n.v). Called before the Dirichlet velocity BCs.
!------------------------------------------------------------------------------
subroutine xmhd_2d_slip_res(sim,vR,vZ,rR,rZ)
class(oft_xmhd_2d_sim), intent(in) :: sim
real(r8), intent(in) :: vR(:), vZ(:)
real(r8), intent(inout) :: rR(:), rZ(:)
integer(i4) :: j
real(r8) :: rn, vn
DO j=1,SIZE(sim%slip_bc)
  IF(.NOT.sim%slip_bc(j))CYCLE
  rn = sim%slip_n(1,j)*rR(j) + sim%slip_n(2,j)*rZ(j)
  vn = sim%slip_n(1,j)*vR(j) + sim%slip_n(2,j)*vZ(j)
  rR(j) = rR(j) + sim%slip_n(1,j)*(vn - rn)
  rZ(j) = rZ(j) + sim%slip_n(2,j)*(vn - rn)
END DO
end subroutine xmhd_2d_slip_res
subroutine build_approx_jacobian(self,a)
class(oft_xmhd_2d_sim), intent(inout) :: self
class(oft_vector), intent(inout) :: a !< Solution for computing jacobian
LOGICAL :: cyl_flag, linear, incomp, eta_lag, eta_impl, use_kappa, use_nu_n
INTEGER(i4) :: i
REAL(r8) :: k_boltz=elec_charge
REAL(r8) :: m_i = proton_mass
REAL(r8) :: chi, eta(2), nu, nu1, nu2, D_diff, gamma, B_0(3), diag_vals(7), dt_fac
REAL(r8) :: T_visc, visc_fac, psiN_visc, par_mult
LOGICAL :: hyp_on
LOGICAL :: ohm_impl !< ohmic_eta_implicit active: d(heating)/dT in the (T,T) block
REAL(r8), POINTER, DIMENSION(:) :: ohm_q_weights, ohm_by_weights
REAL(r8), POINTER, DIMENSION(:) :: n_weights,T_weights, psi_weights, by_weights, vtmp
REAL(r8), POINTER, DIMENSION(:,:) :: vel_weights
REAL(r8), POINTER, DIMENSION(:) :: psi_vac_weights, T_eta_weights, n_eta_weights, psi_n_weights
REAL(r8) :: convect_fac !< Zeroes the convective derivative term's Jacobian contributions below when drop_convection=.TRUE.
REAL(r8) :: pres_fac !< Enables the Jacobian of the pressure-conserving density diffusion term when evolve_pressure=.TRUE.
integer(KIND=omp_lock_kind), allocatable, dimension(:) :: tlocks
class(oft_vector), pointer :: tmp
type(oft_quad_type), pointer :: quad
quad=>oft_blagrange%quad
CALL self%jacobian%zero
NULLIFY(n_weights,vel_weights, T_weights, &
         psi_weights, by_weights, vtmp)
!---Get weights from solution vector
CALL a%get_local(n_weights,1)
ALLOCATE(vel_weights(3,oft_blagrange%ne))
vtmp => vel_weights(1, :)
CALL a%get_local(vtmp ,2)
vtmp => vel_weights(2, :)
CALL a%get_local(vtmp ,3)
vtmp => vel_weights(3, :)
CALL a%get_local(vtmp, 4)
CALL a%get_local(T_weights,5)
CALL a%get_local(psi_weights,6)
CALL a%get_local(by_weights,7)
!---Get vacuum poloidal flux offset (added to the psi field reconstruction)
NULLIFY(psi_vac_weights)
CALL self%psi_vac%get_local(psi_vac_weights)
!---

B_0 = self%B_0
cyl_flag = self%cyl_flag
linear = self%linear
incomp = self%incomp
dt_fac = self%jac_dt
use_kappa = ALLOCATED(self%kappa)
use_nu_n = ALLOCATED(self%nu_n)
hyp_on = (self%w_ind(1) > 0)
convect_fac = MERGE(0.d0, 1.d0, self%drop_convection)
pres_fac = MERGE(1.d0, 0.d0, self%evolve_pressure)
!---Match the resistivity used by nlfun_apply (frozen snapshot when T is evolved)
NULLIFY(T_eta_weights, n_eta_weights)
eta_lag = self%use_spitzer .AND. (.NOT.incomp) .AND. (.NOT.ASSOCIATED(self%T_func)) &
          .AND. self%T_eta_valid
IF(eta_lag)CALL self%T_eta%get_local(T_eta_weights)
IF(eta_lag)CALL self%n_eta%get_local(n_eta_weights)
eta_impl = eta_lag .AND. self%eta_implicit
NULLIFY(psi_n_weights)
IF(eta_impl)CALL self%psi_n%get_local(psi_n_weights)
!---Heating-only implicit eta (ohmic_eta_implicit): frozen current for d(heating)/dT, as nlfun_apply
NULLIFY(ohm_q_weights, ohm_by_weights)
ohm_impl = self%ohmic .AND. self%ohm_valid .AND. eta_lag .AND. (.NOT.eta_impl) .AND. self%ohmic_eta_implicit
IF(ohm_impl)CALL self%ohm_q%get_local(ohm_q_weights)
IF(ohm_impl)CALL self%ohm_by%get_local(ohm_by_weights)
!--Setup thread locks
ALLOCATE(tlocks(self%fe_rep%nfields))
DO i=1,self%fe_rep%nfields
  call omp_init_lock(tlocks(i))
END DO
!!$omp parallel
BLOCK
LOGICAL :: curved
INTEGER(i4) :: k, l, m, ik, jr, jc
INTEGER(i4), POINTER, DIMENSION(:) :: cell_dofs, cell_dofs_p
REAL(r8) :: n,vel(3),T,psi,by,dT(3),dn(3),dpsi(3),dby(3),dvel(3,3),div_vel
REAL(r8) :: jac_mat(3,4),jac_det,int_factor,btmp(3),tmp1(3),tmp2(3),tmp3(3),coords(3),kappa_T(3,3)
REAL(r8) :: dT_dpsi, deta_dT(2), r_geo, d6_eta, d7_eta, T_eta_val, n_eta_val, psi_dt
REAL(r8) :: sink_term, dsink_dT, visc_row(3), xrad, qrad
REAL(r8) :: q_ohm, dby_ohm(3), n_ohm, eta_ohm(2), deta_ohm(2), dheat_dT
REAL(r8) :: nu4q, rfac, Tm, sm, dsm, qpf
REAL(r8), ALLOCATABLE, DIMENSION(:) :: basis_vals, basis_vals_p,n_weights_loc,T_weights_loc
REAL(r8), ALLOCATABLE, DIMENSION(:) :: psi_weights_loc,by_weights_loc,res_loc,T_eta_loc,n_eta_loc,psi_n_loc
REAL(r8), ALLOCATABLE, DIMENSION(:) :: ohm_q_loc, ohm_by_loc
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: vel_weights_loc,basis_grads, basis_grads_p
TYPE(oft_1d_int), ALLOCATABLE, DIMENSION(:) :: iloc
type(oft_local_mat), allocatable, dimension(:,:) :: jac_loc
!$omp parallel private(ik, k, l, m,jr,jc,curved,coords,cell_dofs,cell_dofs_p,basis_vals,basis_vals_p,basis_grads,basis_grads_p,T_weights_loc, &
!$omp n_weights_loc,psi_weights_loc, by_weights_loc,vel_weights_loc,res_loc,jac_mat, &
!$omp jac_det,int_factor,T,n,psi,by,vel,dT,dn,dpsi,dby,dvel,div_vel,btmp,tmp1,tmp2,tmp3,kappa_T, iloc, jac_loc, &
!$omp dT_dpsi,deta_dT,r_geo,d6_eta,d7_eta,T_eta_loc,T_eta_val,n_eta_loc,n_eta_val, sink_term, dsink_dT, psi_n_loc, psi_dt, xrad, qrad, &
!$omp ohm_q_loc, ohm_by_loc, q_ohm, dby_ohm, n_ohm, eta_ohm, deta_ohm, dheat_dT, &
!$omp nu4q, rfac, Tm, sm, dsm, qpf, &
!$omp chi, par_mult, m_i, eta, nu, nu1, nu2, visc_row, T_visc, visc_fac, psiN_visc, gamma, D_diff) reduction(+:diag_vals)
ALLOCATE(basis_vals(oft_blagrange%nce),basis_grads(3,oft_blagrange%nce))
IF (incomp) ALLOCATE(basis_vals_p(oft_blagrange_p%nce),basis_grads_p(3,oft_blagrange_p%nce))
ALLOCATE(vel_weights_loc(3, oft_blagrange%nce),&
        n_weights_loc(oft_blagrange%nce), psi_weights_loc(oft_blagrange%nce),&
        by_weights_loc(oft_blagrange%nce))
IF (incomp) THEN
  ALLOCATE(T_weights_loc(oft_blagrange_p%nce))
ELSE
  ALLOCATE(T_weights_loc(oft_blagrange%nce))
END IF
ALLOCATE(cell_dofs(oft_blagrange%nce))
IF (incomp) ALLOCATE(cell_dofs_p(oft_blagrange_p%nce))
IF (eta_lag) ALLOCATE(T_eta_loc(oft_blagrange%nce), n_eta_loc(oft_blagrange%nce))
IF (eta_impl) ALLOCATE(psi_n_loc(oft_blagrange%nce))
IF (ohm_impl) ALLOCATE(ohm_q_loc(oft_blagrange%nce), ohm_by_loc(oft_blagrange%nce))
ALLOCATE(jac_loc(self%fe_rep%nfields,self%fe_rep%nfields))
ALLOCATE(iloc(self%fe_rep%nfields))
DO ik=1,self%fe_rep%nfields
   iloc(ik)%v=>cell_dofs
END DO
IF (incomp) iloc(5)%v => cell_dofs_p
IF (ALLOCATED(self%jac_mask)) THEN
  CALL self%fe_rep%mat_setup_local(jac_loc,self%jac_mask)
ELSE
  CALL self%fe_rep%mat_setup_local(jac_loc)
END IF
! Unordered: atomic adds (vectors) and row locks (matrix); summation order varies in the last digits.
! Dynamic chunks: the cells a loop skips (other regions) are clustered in the cell numbering, so
! static blocks leave threads idle
!$omp do schedule(dynamic,64)
DO i=1,mesh%nc
  IF(self%ignore_rmask(mesh%reg(i)))CYCLE ! Skip cells in ignored regions
  curved=cell_is_curved(mesh,i) ! Straight cell test
  call oft_blagrange%ncdofs(i,cell_dofs) ! Get global index of local DOFs
  IF (incomp) call oft_blagrange_p%ncdofs(i,cell_dofs_p) ! Get global index of local DOFs for pressure
  CALL self%fe_rep%mat_zero_local(jac_loc) ! Zero local (cell) contribution to matrix
  IF (incomp) THEN
    T_weights_loc = T_weights(cell_dofs_p)
  ELSE
    T_weights_loc = T_weights(cell_dofs)
  END IF
  vel_weights_loc = vel_weights(:, cell_dofs)
  n_weights_loc = n_weights(cell_dofs)
  psi_weights_loc = psi_weights(cell_dofs) + psi_vac_weights(cell_dofs)
  by_weights_loc = by_weights(cell_dofs)
  IF (eta_lag) T_eta_loc = T_eta_weights(cell_dofs)
  IF (eta_lag) n_eta_loc = n_eta_weights(cell_dofs)
  IF (eta_impl) psi_n_loc = psi_n_weights(cell_dofs) + psi_vac_weights(cell_dofs)
  IF (ohm_impl) ohm_q_loc = ohm_q_weights(cell_dofs)
  IF (ohm_impl) ohm_by_loc = ohm_by_weights(cell_dofs)

  !Set material properties
  chi = self%chi(mesh%reg(i))
  m_i = self%m_i(mesh%reg(i))
  eta = self%eta(mesh%reg(i), :)
  nu = self%nu(mesh%reg(i))
  nu1 = nu/(1.d0+self%nu2_ratio)
  nu2 = nu1*self%nu2_ratio
  gamma = self%gamma(mesh%reg(i))
  D_diff = self%D_diff(mesh%reg(i))

!---------------------------------------------------------------------------
! Quadrature Loop
!---------------------------------------------------------------------------
  DO m=1,quad%np
    if(curved.OR.(m==1))call mesh%jacobian(i,quad%pts(:,m),jac_mat,jac_det) ! Evaluate spatial jacobian
    !---Evaluate value and gradients of basis functions at current point
    IF (incomp) THEN
      DO jr=1,oft_blagrange_p%nce ! Loop over degrees of freedom
        CALL oft_blag_eval(oft_blagrange_p,i,jr,quad%pts(:,m),basis_vals_p(jr))
        CALL oft_blag_geval(oft_blagrange_p,i,jr,quad%pts(:,m),basis_grads_p(:,jr),jac_mat)
      END DO
    END IF
    DO jr=1,oft_blagrange%nce ! Loop over degrees of freedom
      CALL oft_blag_eval(oft_blagrange,i,jr,quad%pts(:,m),basis_vals(jr))
      CALL oft_blag_geval(oft_blagrange,i,jr,quad%pts(:,m),basis_grads(:,jr),jac_mat)
    END DO
    !--Extract spatial coordinates at current point
    coords = mesh%log2phys(i,quad%pts(:,m))
    basis_grads(3, :) = basis_grads(2,:)
    basis_grads(2,:) = 0.d0
    IF (incomp) THEN
       basis_grads_p(3, :) = basis_grads_p(2,:)
       basis_grads_p(2,:) = 0.d0
    END IF
    int_factor = jac_det*quad%wts(m)
    !---Reconstruct values of solution fields
    n = 0.d0; dn = 0.d0; vel = 0.d0; dvel = 0.d0
    T = 0.d0; dT = 0.d0; psi = 0.d0; dpsi=0.d0
    by = 0.d0; dby = 0.d0
    IF (incomp) THEN
      DO jr=1,oft_blagrange_p%nce ! Loop over degrees of freedom
        T = T + T_weights_loc(jr)*basis_vals_p(jr)
        dT = dT + T_weights_loc(jr)*basis_grads_p(:,jr)
      END DO
    ELSE
       DO jr=1,oft_blagrange%nce ! Loop over degrees of freedom
        T = T + T_weights_loc(jr)*basis_vals(jr)
        dT = dT + T_weights_loc(jr)*basis_grads(:,jr)
      END DO
    END IF
    DO jr=1,oft_blagrange%nce
      vel = vel + vel_weights_loc(:, jr)*basis_vals(jr)
      n = n + n_weights_loc(jr)*basis_vals(jr)
      psi = psi + psi_weights_loc(jr)*basis_vals(jr)
      by = by + by_weights_loc(jr)*basis_vals(jr)
      dvel(:, 1) = dvel(:, 1) + vel_weights_loc(:, jr)*basis_grads(1, jr)
      dvel(:, 2) = 0.d0
      dvel(:, 3) = dvel(:, 3) + vel_weights_loc(:, jr)*basis_grads(3, jr)
      dn = dn + n_weights_loc(jr)*basis_grads(:,jr)
      dpsi = dpsi + psi_weights_loc(jr)*basis_grads(:,jr)
      dby = dby + by_weights_loc(jr)*basis_grads(:,jr)
    END DO
    n = n * self%den_scale
    dn = dn * self%den_scale
    !---Prescribed-temperature closure and Spitzer resistivity (compressible only),
    !   matching nlfun_apply so the preconditioner uses the same T and eta.
    !   Also grab dT/dpsi and d(eta)/dT so the induction/By Jacobian can include
    !   the dependence of psi and By on psi THROUGH the resistivity eta=eta(T(psi)).
    dT_dpsi = 0.d0; deta_dT = 0.d0
    IF ((.NOT.incomp) .AND. ASSOCIATED(self%T_func)) THEN
      CALL self%T_func(coords, n, dn, psi, dpsi, by, dby, T, dT, dT_dpsi=dT_dpsi)
    END IF
    !---Temperature sink term, matching nlfun_apply (see there for details)
    sink_term = 0.d0; dsink_dT = 0.d0
    IF ((.NOT.incomp) .AND. (self%tau_sink>0.d0) .AND. ASSOCIATED(self%sink_func)) THEN
      IF (self%sink_func(coords, psi)) THEN
        sink_term = (T-self%T_sink)/(self%tau_sink*(gamma-1.d0))
        dsink_dT = 1.d0/(self%tau_sink*(gamma-1.d0))
      END IF
    END IF
    !---One-sided radiation-like sink, matching nlfun_apply
    IF ((.NOT.incomp) .AND. (self%rad_tau>0.d0)) THEN
      xrad = T - self%rad_T0; qrad = SQRT(xrad*xrad + self%rad_dT**2)
      sink_term = sink_term + 0.5d0*(xrad + qrad)/(self%rad_tau*(gamma-1.d0))
      dsink_dT = dsink_dT + 0.5d0*(1.d0 + xrad/qrad)/(self%rad_tau*(gamma-1.d0))
    END IF
    !---Temperature floor, matching nlfun_apply: coefficients use max(T,T_floor); the per-cell
    !   source is explicit (constant within a step), so it adds nothing to the Jacobian
    IF ((.NOT.incomp) .AND. (.NOT.ASSOCIATED(self%T_func)) .AND. (self%T_floor>0.d0)) T = MAX(T, self%T_floor)
    psi_dt = psi
    IF (eta_impl) psi_dt = psi - DOT_PRODUCT(psi_n_loc, basis_vals)
    IF ((.NOT.incomp) .AND. self%use_spitzer) THEN
      IF (eta_lag .AND. (.NOT.eta_impl)) THEN
        !---eta is frozen over the step, so it contributes no Jacobian sensitivity
        T_eta_val = 0.d0; n_eta_val = 0.d0
        DO jr=1,oft_blagrange%nce
          T_eta_val = T_eta_val + T_eta_loc(jr)*basis_vals(jr)
          n_eta_val = n_eta_val + n_eta_loc(jr)*basis_vals(jr)
        END DO
        CALL spitzer_eta(n_eta_val*self%den_scale, T_eta_val, eta)
      ELSE
        CALL spitzer_eta(n, T, eta, deta_dT=deta_dT)
      END IF
    END IF
    ! deta_dT = 0.d0
    !---ohmic_eta_implicit: d(heating)/dT = d(eta)/dT*J^2/(mu0 n k) with the frozen J and n (as nlfun_apply)
    dheat_dT = 0.d0
    IF (ohm_impl) THEN
      q_ohm = 0.d0; dby_ohm = 0.d0
      DO jr=1,oft_blagrange%nce
        q_ohm = q_ohm + ohm_q_loc(jr)*basis_vals(jr)
        dby_ohm = dby_ohm + ohm_by_loc(jr)*basis_grads(:,jr)
      END DO
      n_ohm = n_eta_val*self%den_scale
      CALL spitzer_eta(n, T, eta_ohm, deta_dT=deta_ohm)
      IF (cyl_flag) THEN
        dheat_dT = (deta_ohm(1)*DOT_PRODUCT(dby_ohm,dby_ohm)/(coords(1)+gs_epsilon)**2 + deta_ohm(2)*q_ohm**2)/mu0
      ELSE
        dheat_dT = (deta_ohm(1)*DOT_PRODUCT(dby_ohm,dby_ohm) + deta_ohm(2)*q_ohm**2)/mu0
      END IF
      dheat_dT = dheat_dT/(n_ohm*k_boltz)
    END IF
    div_vel = dvel(1,1) + dvel(3,3)
    btmp = cross_product(dpsi, [0.d0,1.d0,0.d0]) + by*[0.d0,1.d0,0.d0] + B_0
    IF(cyl_flag)THEN
      div_vel = dvel(1,1) +vel(1)/(coords(1)+gs_epsilon) + dvel(3,3)
      btmp = cross_product(dpsi/(coords(1)+gs_epsilon), [0.d0,1.d0,0.d0]) + by*[0.d0,1.d0,0.d0]/(coords(1)+gs_epsilon) + B_0
    END IF
    IF (use_kappa) chi = self%kappa(mesh%reg(i))/n !< Fixed conductivity kappa=chi*n
    IF (use_nu_n) THEN !< Fixed dynamic viscosity: nu=nu_n/n
      nu = self%nu_n(mesh%reg(i))/n
      nu1 = nu/(1.d0+self%nu2_ratio)
      nu2 = nu1*self%nu2_ratio
    END IF
    IF (self%visc_sol_mult /= 1.d0) THEN !< Cold-plasma (SOL) viscosity boost, matching nlfun_apply
      IF (eta_lag) THEN
        T_visc = 0.d0
        DO jr=1,oft_blagrange%nce
          T_visc = T_visc + T_eta_loc(jr)*basis_vals(jr)
        END DO
      ELSE
        T_visc = T
      END IF
      IF (self%visc_sol_on_psi) THEN
        psiN_visc = (self%psi_norm_bounds(2)-psi)/(self%psi_norm_bounds(2)-self%psi_norm_bounds(1))
        visc_fac = 1.d0 + (self%visc_sol_mult-1.d0)*0.5d0* &
          (1.d0 + TANH((psiN_visc-self%visc_sol_psiN0)/self%visc_sol_dpsiN))
      ELSE
        visc_fac = 1.d0 + (self%visc_sol_mult-1.d0)*0.5d0* &
          (1.d0 - TANH((T_visc-self%visc_sol_T0)/self%visc_sol_dT))
      END IF
      IF (.NOT.use_nu_n) nu = self%nu(mesh%reg(i))
      nu1 = nu*visc_fac/(1.d0+self%nu2_ratio)
      nu2 = nu1*self%nu2_ratio
    END IF
    par_mult = self%chi_par_mult
    IF (use_kappa) CALL kappa_sol_adjust(self, psi, self%kappa(mesh%reg(i)), n, chi, par_mult)
    kappa_T = chi_tensor(chi, par_mult, self%chi_aniso, btmp)
    !---Momentum-only pressure floor (p_floor_T), as nlfun_apply; dsm = d(sm)/dT
    Tm = T; sm = 1.d0; dsm = 0.d0
    IF (self%p_floor_T > 0.d0) THEN
      qpf = SQRT((T-self%p_floor_T)**2 + self%p_floor_dT**2)
      Tm = 0.5d0*(T + self%p_floor_T + qpf)
      sm = 0.5d0*(1.d0 + (T-self%p_floor_T)/qpf)
      dsm = 0.5d0*self%p_floor_dT**2/qpf**3
    END IF
    diag_vals = diag_vals + [n, vel(1), vel(2), vel(3), T, psi, by]*int_factor
    !---Compute local matrix contributions
    ! p, vel
    IF (incomp) THEN
      DO jr=1,oft_blagrange_p%nce
        DO jc=1,oft_blagrange%nce
          !p, vel
          IF (cyl_flag) THEN
            DO l=1,3
              jac_loc(5,l+1)%m(jr,jc) = jac_loc(5,l+1)%m(jr,jc) &
              + basis_vals_p(jr)*basis_grads(l,jc)*int_factor*coords(1)
            END DO
            jac_loc(5,2)%m(jr,jc) = jac_loc(5,2)%m(jr,jc) &
            + basis_vals_p(jr)*basis_vals(jc)*int_factor
          ELSE
            DO l=1,3
              jac_loc(5,l+1)%m(jr,jc) = jac_loc(5,l+1)%m(jr,jc) &
              + basis_vals_p(jr)*basis_grads(l,jc)*int_factor
            END DO
          END IF
        END DO
      END DO
      ! vel, p
      DO jr=1,oft_blagrange%nce
        DO jc=1,oft_blagrange_p%nce
          IF (cyl_flag) THEN
            DO k=1,3
              jac_loc(k+1,5)%m(jr,jc) = jac_loc(k+1,5)%m(jr,jc) &
              -dt_fac*basis_vals_p(jc)*basis_grads(k,jr)*int_factor*coords(1)/(m_i*n)
            END DO
            jac_loc(2,5)%m(jr,jc) = jac_loc(2,5)%m(jr,jc) &
            - dt_fac*basis_vals_p(jc)*basis_vals(jr)*int_factor/(m_i*n)
          ELSE
            DO k=1,3
              jac_loc(k+1,5)%m(jr,jc) = jac_loc(k+1,5)%m(jr,jc) &
              - dt_fac*basis_vals_p(jc)*basis_grads(k,jr)*int_factor/(m_i*n)
            END DO
          END IF
        END DO
      END DO
    END IF
    DO jr=1,oft_blagrange%nce
      DO jc=1,oft_blagrange%nce
        ! Diffusion
        ! --n, n
        IF(cyl_flag)THEN
          jac_loc(1, 1)%m(jr,jc) = jac_loc(1, 1)%m(jr, jc) &
          + basis_vals(jr)*basis_vals(jc)*int_factor*coords(1) &
          + dt_fac*basis_vals(jr)*DOT_PRODUCT(basis_grads(:, jc), vel)*int_factor*coords(1) & !delta_n*div(u)
          + dt_fac*basis_vals(jr)*basis_vals(jc)*div_vel*int_factor*coords(1) & ! u dot grad(delta_n)
          + dt_fac*D_diff*DOT_PRODUCT(basis_grads(:, jr),basis_grads(:, jc))*int_factor*coords(1)
        ELSE
          jac_loc(1, 1)%m(jr,jc) = jac_loc(1, 1)%m(jr, jc) &
          + basis_vals(jr)*basis_vals(jc)*int_factor &
          + dt_fac*basis_vals(jr)*DOT_PRODUCT(basis_grads(:, jc), vel)*int_factor & !delta_n*div(u)
          + dt_fac*basis_vals(jr)*basis_vals(jc)*div_vel*int_factor & ! u dot grad(delta_n)
          + dt_fac*D_diff*DOT_PRODUCT(basis_grads(:, jr),basis_grads(:, jc))*int_factor
        END IF
        ! --n, vel
        IF(cyl_flag)THEN
          DO l=1,3
            jac_loc(1, l+1)%m(jr,jc) = jac_loc(1, l+1)%m(jr, jc) &
            + basis_vals(jr)*dt_fac*n*basis_grads(l, jc)*int_factor*coords(1) & ! n*div(delta_u) = n*SUM(basis_grads)?
            + basis_vals(jr)*dt_fac*basis_vals(jc)*dn(l)*int_factor*coords(1) ! u dot grad(n)
          END DO
          jac_loc(1,2)%m(jr,jc) = jac_loc(1,2)%m(jr,jc) &
          + basis_vals(jr)*dt_fac*n*basis_vals(jc)*int_factor
        ELSE
          DO l=1,3
            jac_loc(1, l+1)%m(jr,jc) = jac_loc(1, l+1)%m(jr, jc) &
            + basis_vals(jr)*dt_fac*n*basis_grads(l, jc)*int_factor & ! n*div(delta_u) = n*SUM(basis_grads)?
            + basis_vals(jr)*dt_fac*basis_vals(jc)*dn(l)*int_factor ! u dot grad(n)
          END DO
        END IF
        !--Momentum
        !--vel,n
        IF(cyl_flag)THEN
          DO l=1,3
            jac_loc(l+1,1)%m(jr,jc) = jac_loc(l+1,1)%m(jr,jc) &
            ! grad T terms
            + dt_fac*basis_vals(jr)*2.d0*k_boltz*basis_vals(jc)*sm*dT(l)*int_factor*coords(1)/(m_i*n) & !
            + dt_fac*basis_vals(jr)*2.d0*k_boltz*Tm*basis_grads(l,jc)*int_factor*coords(1)/(m_i*n) &
            - dt_fac*basis_vals(jr)*2.d0*k_boltz*basis_vals(jc)*n*sm*dT(l)*int_factor*coords(1)/(m_i*n**2.d0) &
            - dt_fac*basis_vals(jr)*2.d0*k_boltz*basis_vals(jc)*dn(l)*Tm*int_factor*coords(1)/(m_i*n**2.d0) &
            ! dyadic b terms
            - dt_fac*basis_vals(jc)*DOT_PRODUCT(basis_grads(:,jr), btmp)*btmp(l)*int_factor*coords(1)/(mu0*m_i*n**2.d0) &
            - dt_fac*basis_vals(jr)*DOT_PRODUCT(basis_grads(:,jc), btmp)*btmp(l)*int_factor*coords(1)/(mu0*m_i*n**2.d0) &
            + dt_fac*basis_vals(jr)*2.d0*basis_vals(jc)*DOT_PRODUCT(dn, btmp)*btmp(l)*int_factor*coords(1)/(mu0*m_i*n**3.d0) &
            + dt_fac*basis_vals(jc)*basis_grads(l,jr)*DOT_PRODUCT(btmp, btmp)*int_factor*coords(1)/(2.d0*mu0*m_i*n**2.d0) &
            + dt_fac*basis_vals(jr)*basis_grads(l,jc)*DOT_PRODUCT(btmp, btmp)*int_factor*coords(1)/(2.d0*mu0*m_i*n**2.d0) &
            - dt_fac*basis_vals(jr)*basis_vals(jc)*dn(l)*DOT_PRODUCT(btmp, btmp)*int_factor*coords(1)/(mu0*m_i*n**3.d0) &
            ! velocity dissipation terms (from -nu1*phi*(grad(n).grad(v_l))/n; the nu1*grad(phi).grad(v_l)
            ! term is independent of n)
            - dt_fac*nu1*basis_vals(jr)*DOT_PRODUCT(basis_grads(:,jc), dvel(l, :))*int_factor*coords(1)/n &
            + dt_fac*nu1*basis_vals(jr)*basis_vals(jc)*DOT_PRODUCT(dn, dvel(l, :))*int_factor*coords(1)/n**2 &
            ! bulk viscosity (grad(div v)) n-dependence; l=2 (phi) vanishes automatically
            - dt_fac*nu2*basis_vals(jr)*basis_grads(l,jc)*div_vel*int_factor*coords(1)/n &
            + dt_fac*nu2*basis_vals(jr)*basis_vals(jc)*div_vel*dn(l)*int_factor*coords(1)/n**2
          END DO
          ! hoop terms (the nu1*v/R terms are independent of n)
          jac_loc(2,1)%m(jr,jc) = jac_loc(2,1)%m(jr,jc) &
          - dt_fac*basis_vals(jr)*basis_vals(jc)*(btmp(2)**2-btmp(1)**2-btmp(3)**2)*int_factor/(2.d0*mu0*m_i*n**2)
          jac_loc(3,1)%m(jr,jc) = jac_loc(3,1)%m(jr,jc) &
          + dt_fac*basis_vals(jr)*basis_vals(jc)*(btmp(1)*btmp(2))*int_factor/(mu0*m_i*n**2)
          ! fixed dynamic viscosity (nu=nu_n/n): d(nu)/dn = -nu/n scales the whole viscous residual,
          ! including the nu1*v/R hoop terms
          IF (use_nu_n) THEN
            DO k=1,3
              visc_row(k) = nu1*DOT_PRODUCT(basis_grads(:,jr),dvel(k,:))*coords(1) &
                - nu1*basis_vals(jr)*DOT_PRODUCT(dn,dvel(k,:))*coords(1)/n
            END DO
            visc_row(1) = visc_row(1) + nu2*basis_grads(1,jr)*div_vel*coords(1) &
              - nu2*basis_vals(jr)*div_vel*dn(1)*coords(1)/n + nu2*basis_vals(jr)*div_vel &
              + nu1*basis_vals(jr)*vel(1)/(coords(1)+gs_epsilon)
            visc_row(2) = visc_row(2) + nu1*basis_vals(jr)*vel(2)/(coords(1)+gs_epsilon)
            visc_row(3) = visc_row(3) + nu2*basis_grads(3,jr)*div_vel*coords(1) &
              - nu2*basis_vals(jr)*div_vel*dn(3)*coords(1)/n
            DO k=1,3
              jac_loc(k+1,1)%m(jr,jc) = jac_loc(k+1,1)%m(jr,jc) &
              - dt_fac*basis_vals(jc)*visc_row(k)*int_factor/n
            END DO
          END IF
        ELSE
          IF(linear)THEN
            DO l=1,3
              jac_loc(l+1,1)%m(jr,jc) = jac_loc(l+1,1)%m(jr,jc) &
              + dt_fac*basis_vals(jr)*2.d0*k_boltz*basis_vals(jc)*dT(l)*int_factor/(m_i*n) & !
              + dt_fac*basis_vals(jr)*2.d0*k_boltz*T*basis_grads(l,jc)*int_factor/(m_i*n) &
              + basis_vals(jr)*basis_vals(jc)*dt_fac*DOT_PRODUCT(vel,dvel(l,:))*int_factor/n
            END DO
          ELSE
            DO l=1,3
              jac_loc(l+1,1)%m(jr,jc) = jac_loc(l+1,1)%m(jr,jc) &
              ! grad T terms
              + dt_fac*basis_vals(jr)*2.d0*k_boltz*basis_vals(jc)*sm*dT(l)*int_factor/(m_i*n) & !
              + dt_fac*basis_vals(jr)*2.d0*k_boltz*Tm*basis_grads(l,jc)*int_factor/(m_i*n) &
              - dt_fac*basis_vals(jr)*2.d0*k_boltz*basis_vals(jc)*n*sm*dT(l)*int_factor/(m_i*n**2.d0) &
              - dt_fac*basis_vals(jr)*2.d0*k_boltz*basis_vals(jc)*dn(l)*Tm*int_factor/(m_i*n**2.d0) &
              ! dyadic b terms
              - dt_fac*basis_vals(jc)*DOT_PRODUCT(basis_grads(:,jr), btmp)*btmp(l)*int_factor/(mu0*m_i*n**2.d0) &
              - dt_fac*basis_vals(jr)*DOT_PRODUCT(basis_grads(:,jc), btmp)*btmp(l)*int_factor/(mu0*m_i*n**2.d0) &
              + dt_fac*basis_vals(jr)*2.d0*basis_vals(jc)*DOT_PRODUCT(dn, btmp)*btmp(l)*int_factor/(mu0*m_i*n**3.d0) &
              + dt_fac*basis_vals(jc)*basis_grads(l,jr)*DOT_PRODUCT(btmp, btmp)*int_factor/(2.d0*mu0*m_i*n**2.d0) &
              + dt_fac*basis_vals(jr)*basis_grads(l,jc)*DOT_PRODUCT(btmp, btmp)*int_factor/(2.d0*mu0*m_i*n**2.d0) &
              - dt_fac*basis_vals(jr)*basis_vals(jc)*dn(l)*DOT_PRODUCT(btmp, btmp)*int_factor/(mu0*m_i*n**3.d0) &
              ! velocity dissipation terms (from -nu1*phi*(grad(n).grad(v_l))/n; the nu1*grad(phi).grad(v_l)
              ! term is independent of n)
              - dt_fac*nu1*basis_vals(jr)*DOT_PRODUCT(basis_grads(:,jc), dvel(l, :))*int_factor/n &
              + dt_fac*nu1*basis_vals(jr)*basis_vals(jc)*DOT_PRODUCT(dn, dvel(l, :))*int_factor/n**2 &
              ! bulk viscosity (grad(div v)) n-dependence; l=2 (phi) vanishes automatically
              - dt_fac*nu2*basis_vals(jr)*basis_grads(l,jc)*div_vel*int_factor/n &
              + dt_fac*nu2*basis_vals(jr)*basis_vals(jc)*div_vel*dn(l)*int_factor/n**2
            END DO
            ! fixed dynamic viscosity (nu=nu_n/n): d(nu)/dn = -nu/n scales the whole viscous residual
            IF (use_nu_n) THEN
              DO k=1,3
                visc_row(k) = nu1*DOT_PRODUCT(basis_grads(:,jr),dvel(k,:)) &
                  - nu1*basis_vals(jr)*DOT_PRODUCT(dn,dvel(k,:))/n
              END DO
              visc_row(1) = visc_row(1) + nu2*basis_grads(1,jr)*div_vel - nu2*basis_vals(jr)*div_vel*dn(1)/n
              visc_row(3) = visc_row(3) + nu2*basis_grads(3,jr)*div_vel - nu2*basis_vals(jr)*div_vel*dn(3)/n
              DO k=1,3
                jac_loc(k+1,1)%m(jr,jc) = jac_loc(k+1,1)%m(jr,jc) &
                - dt_fac*basis_vals(jc)*visc_row(k)*int_factor/n
              END DO
            END IF
          END IF
        END IF
        !--vel, vel
        IF(cyl_flag)THEN
          DO k=1,3
            jac_loc(k+1,k+1)%m(jr,jc)= jac_loc(k+1,k+1)%m(jr,jc) &
              + basis_vals(jr)*basis_vals(jc)*int_factor*coords(1) &
              + MERGE(dt_fac*self%drag_rate, 0.d0, k /= 2)*basis_vals(jr)*basis_vals(jc)*int_factor*coords(1) &
              + convect_fac*dt_fac*basis_vals(jr)*DOT_PRODUCT(vel, basis_grads(:,jc))*int_factor*coords(1) &
              + dt_fac*nu1*DOT_PRODUCT(basis_grads(:,jr), basis_grads(:,jc))*int_factor*coords(1) &
              - dt_fac*nu1*basis_vals(jr)*DOT_PRODUCT(dn, basis_grads(:,jc))*int_factor*coords(1)/n
            DO l=1,3
              jac_loc(k+1,l+1)%m(jr,jc)= jac_loc(k+1,l+1)%m(jr,jc) &
              + convect_fac*dt_fac*basis_vals(jr)*basis_vals(jc)*dvel(k, l)*int_factor*coords(1) &
              ! bulk viscosity (grad(div v)): d(div v)/d(vel_l), plain part; k=2/l=2 (phi) vanish automatically
              + dt_fac*nu2*basis_grads(k,jr)*basis_grads(l,jc)*int_factor*coords(1) &
              - dt_fac*nu2*basis_vals(jr)*dn(k)*basis_grads(l,jc)*int_factor*coords(1)/n
            END DO
          END DO
          jac_loc(2,2)%m(jr,jc)= jac_loc(2,2)%m(jr,jc) &
          + dt_fac*nu1*basis_vals(jr)*basis_vals(jc)*int_factor/(coords(1)+gs_epsilon) &
          ! bulk viscosity: extra 1/R piece of d(div v)/d(vel_R) (from vel(1)/R term in div_vel)
          + dt_fac*nu2*basis_vals(jc)*basis_grads(1,jr)*int_factor*coords(1)/(coords(1)+gs_epsilon) &
          - dt_fac*nu2*basis_vals(jc)*basis_vals(jr)*dn(1)*int_factor*coords(1)/(n*(coords(1)+gs_epsilon)) &
          ! bulk viscosity: d(R-only IBP correction)/d(vel_R)
          + dt_fac*nu2*basis_vals(jr)*basis_grads(1,jc)*int_factor &
          + dt_fac*nu2*basis_vals(jr)*basis_vals(jc)*int_factor/(coords(1)+gs_epsilon)
          jac_loc(2,3)%m(jr,jc)= jac_loc(2,3)%m(jr,jc) &
          -convect_fac*dt_fac*basis_vals(jr)*2.d0*vel(2)*basis_vals(jc)*int_factor
          jac_loc(2,4)%m(jr,jc)= jac_loc(2,4)%m(jr,jc) &
          ! bulk viscosity: d(R-only IBP correction)/d(vel_Z)
          + dt_fac*nu2*basis_vals(jr)*basis_grads(3,jc)*int_factor
          jac_loc(3,2)%m(jr,jc)= jac_loc(3,2)%m(jr,jc) &
          + convect_fac*dt_fac*basis_vals(jr)*basis_vals(jc)*vel(2)*int_factor
          jac_loc(3,3)%m(jr,jc)= jac_loc(3,3)%m(jr,jc) &
          + convect_fac*dt_fac*basis_vals(jr)*basis_vals(jc)*vel(1)*int_factor &
          + dt_fac*nu1*basis_vals(jr)*basis_vals(jc)*int_factor/(coords(1)+gs_epsilon)
          jac_loc(4,2)%m(jr,jc)= jac_loc(4,2)%m(jr,jc) &
          ! bulk viscosity: extra 1/R piece of d(div v)/d(vel_R), Z-momentum row
          + dt_fac*nu2*basis_vals(jc)*basis_grads(3,jr)*int_factor*coords(1)/(coords(1)+gs_epsilon) &
          - dt_fac*nu2*basis_vals(jc)*basis_vals(jr)*dn(3)*int_factor*coords(1)/(n*(coords(1)+gs_epsilon))
        ELSE
          DO k=1,3
            jac_loc(k+1,k+1)%m(jr,jc)= jac_loc(k+1,k+1)%m(jr,jc) &
              + basis_vals(jr)*basis_vals(jc)*int_factor &
              + MERGE(dt_fac*self%drag_rate, 0.d0, k /= 2)*basis_vals(jr)*basis_vals(jc)*int_factor &
              + convect_fac*dt_fac*basis_vals(jr)*DOT_PRODUCT(vel, basis_grads(:,jc))*int_factor &
              + dt_fac*nu1*DOT_PRODUCT(basis_grads(:,jr), basis_grads(:,jc))*int_factor &
              - dt_fac*nu1*basis_vals(jr)*DOT_PRODUCT(dn, basis_grads(:,jc))*int_factor/n
            DO l=1,3
              jac_loc(k+1,l+1)%m(jr,jc)= jac_loc(k+1,l+1)%m(jr,jc) &
              + convect_fac*dt_fac*basis_vals(jr)*basis_vals(jc)*dvel(k, l)*int_factor &
              ! bulk viscosity (grad(div v)); k=2/l=2 (phi) vanish automatically
              + dt_fac*nu2*basis_grads(k,jr)*basis_grads(l,jc)*int_factor &
              - dt_fac*nu2*basis_vals(jr)*dn(k)*basis_grads(l,jc)*int_factor/n
            END DO
          END DO
        END IF
        ! --vel, T
        IF (.NOT. incomp) THEN
          IF (cyl_flag) THEN
            DO l=1,3
              jac_loc(l+1,5)%m(jr,jc) = jac_loc(l+1,5)%m(jr,jc) &
              + dt_fac*basis_vals(jr)*2*k_boltz*sm*dn(l)*basis_vals(jc)*int_factor*coords(1)/(m_i*n) &
              + dt_fac*basis_vals(jr)*2*k_boltz*sm*basis_grads(l,jc)*int_factor*coords(1)/(m_i) &
              + dt_fac*basis_vals(jr)*2*k_boltz*dsm*dT(l)*basis_vals(jc)*int_factor*coords(1)/(m_i) 
            END DO
          ELSE
            DO l=1,3
              jac_loc(l+1,5)%m(jr,jc) = jac_loc(l+1,5)%m(jr,jc) &
              + dt_fac*basis_vals(jr)*2*k_boltz*sm*dn(l)*basis_vals(jc)*int_factor/(m_i*n) &
              + dt_fac*basis_vals(jr)*2*k_boltz*sm*basis_grads(l,jc)*int_factor/(m_i) &
              + dt_fac*basis_vals(jr)*2*k_boltz*dsm*dT(l)*basis_vals(jc)*int_factor/(m_i) 
            END DO
          END IF
        END IF
        ! --vel, psi
        IF(cyl_flag)THEN
          tmp2 = cross_product(basis_grads(:,jc), [0.d0,1.d0/(coords(1)+gs_epsilon),0.d0]) ! this is 'dB'
          DO l=1,3
            jac_loc(l+1,6)%m(jr,jc) = jac_loc(l+1,6)%m(jr,jc) &
            + dt_fac*DOT_PRODUCT(basis_grads(:,jr), tmp2)*btmp(l)*int_factor*coords(1)/(m_i*n*mu0) &
            + dt_fac*DOT_PRODUCT(basis_grads(:,jr), btmp)*tmp2(l)*int_factor*coords(1)/(m_i*n*mu0) &
            - dt_fac*basis_grads(l,jr)*DOT_PRODUCT(tmp2, btmp)*int_factor*coords(1)/(m_i*n*mu0) &
            - dt_fac*basis_vals(jr)*DOT_PRODUCT(dn, tmp2)*btmp(l)*int_factor*coords(1)/(m_i*n**2*mu0) &
            - dt_fac*basis_vals(jr)*DOT_PRODUCT(dn, btmp)*tmp2(l)*int_factor*coords(1)/(m_i*n**2*mu0) &
            + dt_fac*basis_vals(jr)*dn(l)*DOT_PRODUCT(tmp2, btmp)*int_factor*coords(1)/(m_i*n**2*mu0)
          END DO
          jac_loc(2,6)%m(jr,jc) = jac_loc(2,6)%m(jr,jc) &
          + dt_fac*basis_vals(jr)*(btmp(2)*tmp2(2)-btmp(1)*tmp2(1)-btmp(3)*tmp2(3))*int_factor/(m_i*n*mu0)
          jac_loc(3,6)%m(jr,jc) = jac_loc(3,6)%m(jr,jc) &
          - dt_fac*basis_vals(jr)*(btmp(1)*tmp2(2)+btmp(2)*tmp2(1))*int_factor/(m_i*n*mu0)
        ELSE
          tmp2 = cross_product(basis_grads(:,jc), [0.d0,1.d0,0.d0])
          DO l=1,3
            jac_loc(l+1,6)%m(jr,jc) = jac_loc(l+1,6)%m(jr,jc) &
            + dt_fac*DOT_PRODUCT(basis_grads(:,jr), tmp2)*btmp(l)*int_factor/(m_i*n*mu0) &
            + dt_fac*DOT_PRODUCT(basis_grads(:,jr), btmp)*tmp2(l)*int_factor/(m_i*n*mu0) &
            - dt_fac*basis_grads(l,jr)*DOT_PRODUCT(tmp2, btmp)*int_factor/(m_i*n*mu0) &
            - dt_fac*basis_vals(jr)*DOT_PRODUCT(dn, tmp2)*btmp(l)*int_factor/(m_i*n**2*mu0) &
            - dt_fac*basis_vals(jr)*DOT_PRODUCT(dn, btmp)*tmp2(l)*int_factor/(m_i*n**2*mu0) &
            + dt_fac*basis_vals(jr)*dn(l)*DOT_PRODUCT(tmp2, btmp)*int_factor/(m_i*n**2*mu0)
          END DO
        END IF
        ! --vel, by
        IF(cyl_flag)THEN
          tmp2 = [0.d0,basis_vals(jc)/(coords(1)+gs_epsilon),0.d0]! this is 'B_y'
          DO l=1,3
            jac_loc(l+1,7)%m(jr,jc) = jac_loc(l+1,7)%m(jr,jc) &
            + dt_fac*DOT_PRODUCT(basis_grads(:,jr),tmp2)*btmp(l)*int_factor*coords(1)/(m_i*n*mu0) &
            + dt_fac*DOT_PRODUCT(basis_grads(:,jr), btmp)*tmp2(l)*int_factor*coords(1)/(m_i*n*mu0) &
            - dt_fac*basis_grads(l,jr)*DOT_PRODUCT(tmp2, btmp)*int_factor*coords(1)/(m_i*n*mu0) &
            - dt_fac*basis_vals(jr)*DOT_PRODUCT(dn, tmp2)*btmp(l)*int_factor*coords(1)/(m_i*n**2*mu0) &
            - dt_fac*basis_vals(jr)*DOT_PRODUCT(dn, btmp)*tmp2(l)*int_factor*coords(1)/(m_i*n**2*mu0) &
            + dt_fac*basis_vals(jr)*dn(l)*DOT_PRODUCT(tmp2, btmp)*int_factor*coords(1)/(m_i*n**2*mu0)
          END DO
          jac_loc(2,7)%m(jr,jc) = jac_loc(2,7)%m(jr,jc) &
          + dt_fac*basis_vals(jr)*(btmp(2)*tmp2(2)-btmp(1)*tmp2(1)-btmp(3)*tmp2(3))*int_factor/(m_i*n*mu0)
          jac_loc(3,7)%m(jr,jc) = jac_loc(3,7)%m(jr,jc) &
          - dt_fac*basis_vals(jr)*(btmp(1)*tmp2(2)+btmp(2)*tmp2(1))*int_factor/(m_i*n*mu0)
        ELSE
          tmp2 = [0.d0,basis_vals(jc),0.d0]
          DO l=1,3
            jac_loc(l+1,7)%m(jr,jc) = jac_loc(l+1,7)%m(jr,jc) &
            + dt_fac*DOT_PRODUCT(basis_grads(:,jr),tmp2)*btmp(l)*int_factor/(m_i*n*mu0) &
            + dt_fac*DOT_PRODUCT(basis_grads(:,jr), btmp)*tmp2(l)*int_factor/(m_i*n*mu0) &
            - dt_fac*basis_grads(l,jr)*DOT_PRODUCT(tmp2, btmp)*int_factor/(m_i*n*mu0) &
            - dt_fac*basis_vals(jr)*DOT_PRODUCT(dn, tmp2)*btmp(l)*int_factor/(m_i*n**2*mu0) &
            - dt_fac*basis_vals(jr)*DOT_PRODUCT(dn, btmp)*tmp2(l)*int_factor/(m_i*n**2*mu0) &
            + dt_fac*basis_vals(jr)*dn(l)*DOT_PRODUCT(tmp2, btmp)*int_factor/(m_i*n**2*mu0)
          END DO
        END IF
        ! Temperature
        IF (.NOT. incomp) THEN
          ! T, n
          IF (cyl_flag) THEN
            jac_loc(5, 1)%m(jr,jc) = jac_loc(5, 1)%m(jr, jc) &
              - dt_fac*basis_vals(jr)*DOT_PRODUCT(basis_grads(:, jc), MATMUL(kappa_T,dT))*int_factor*coords(1)/n & ! grad(delta_n)
              + dt_fac*basis_vals(jr)*basis_vals(jc)*DOT_PRODUCT(dn, MATMUL(kappa_T,dT))*int_factor*coords(1)/(n**2) ! delta_n
          ELSE
            IF (linear) THEN
              jac_loc(5, 1)%m(jr,jc) = jac_loc(5, 1)%m(jr, jc) &
              + dt_fac*basis_vals(jr)*basis_vals(jc)*DOT_PRODUCT(vel, dT)*int_factor/(n*(gamma-1))&
              + dt_fac*basis_vals(jr)*basis_vals(jc)*k_boltz*T*div_vel*int_factor/n &
              - dt_fac*basis_vals(jc)*DOT_PRODUCT(basis_grads(:, jr), MATMUL(kappa_T,dT))*int_factor/n &
              - dt_fac*basis_vals(jr)*basis_vals(jc)*DOT_PRODUCT(dn, MATMUL(kappa_T,dT))*int_factor/(n**2)
            ELSE
              jac_loc(5, 1)%m(jr,jc) = jac_loc(5, 1)%m(jr, jc) &
              - dt_fac*basis_vals(jr)*DOT_PRODUCT(basis_grads(:, jc), MATMUL(kappa_T,dT))*int_factor/n & ! grad(delta_n)
              + dt_fac*basis_vals(jr)*basis_vals(jc)*DOT_PRODUCT(dn, MATMUL(kappa_T,dT))*int_factor/(n**2) ! delta_n
            END IF
          END IF
          ! T, n: dependence of chi=kappa/n on n when kappa is fixed
          IF (use_kappa) THEN
            IF (cyl_flag) THEN
              jac_loc(5, 1)%m(jr,jc) = jac_loc(5, 1)%m(jr, jc) &
                - dt_fac*basis_vals(jc)*DOT_PRODUCT(basis_grads(:, jr), MATMUL(kappa_T,dT))*int_factor*coords(1)/n &
                + dt_fac*basis_vals(jr)*basis_vals(jc)*DOT_PRODUCT(dn, MATMUL(kappa_T,dT))*int_factor*coords(1)/(n**2)
            ELSE
              jac_loc(5, 1)%m(jr,jc) = jac_loc(5, 1)%m(jr, jc) &
                - dt_fac*basis_vals(jc)*DOT_PRODUCT(basis_grads(:, jr), MATMUL(kappa_T,dT))*int_factor/n &
                + dt_fac*basis_vals(jr)*basis_vals(jc)*DOT_PRODUCT(dn, MATMUL(kappa_T,dT))*int_factor/(n**2)
            END IF
          END IF
          ! T, n: pressure-conserving density diffusion term (evolve_pressure)
          IF (cyl_flag) THEN
            jac_loc(5, 1)%m(jr,jc) = jac_loc(5, 1)%m(jr, jc) &
              - pres_fac*dt_fac*D_diff*T*DOT_PRODUCT(basis_grads(:,jc),basis_grads(:,jr))*int_factor*coords(1)/(n*(gamma-1)) &
              + pres_fac*dt_fac*D_diff*T*basis_vals(jc)*DOT_PRODUCT(dn,basis_grads(:,jr))*int_factor*coords(1)/(n**2*(gamma-1)) &
              - pres_fac*dt_fac*D_diff*basis_vals(jr)*DOT_PRODUCT(dT,basis_grads(:,jc))*int_factor*coords(1)/(n*(gamma-1)) &
              + pres_fac*dt_fac*D_diff*basis_vals(jr)*basis_vals(jc)*DOT_PRODUCT(dT,dn)*int_factor*coords(1)/(n**2*(gamma-1)) &
              + pres_fac*dt_fac*D_diff*basis_vals(jr)*2.d0*T*DOT_PRODUCT(dn,basis_grads(:,jc))*int_factor*coords(1)/(n**2*(gamma-1)) &
              - pres_fac*dt_fac*D_diff*basis_vals(jr)*basis_vals(jc)*2.d0*T*DOT_PRODUCT(dn,dn)*int_factor*coords(1)/(n**3*(gamma-1))
          ELSE
            jac_loc(5, 1)%m(jr,jc) = jac_loc(5, 1)%m(jr, jc) &
              - pres_fac*dt_fac*D_diff*T*DOT_PRODUCT(basis_grads(:,jc),basis_grads(:,jr))*int_factor/(n*(gamma-1)) &
              + pres_fac*dt_fac*D_diff*T*basis_vals(jc)*DOT_PRODUCT(dn,basis_grads(:,jr))*int_factor/(n**2*(gamma-1)) &
              - pres_fac*dt_fac*D_diff*basis_vals(jr)*DOT_PRODUCT(dT,basis_grads(:,jc))*int_factor/(n*(gamma-1)) &
              + pres_fac*dt_fac*D_diff*basis_vals(jr)*basis_vals(jc)*DOT_PRODUCT(dT,dn)*int_factor/(n**2*(gamma-1)) &
              + pres_fac*dt_fac*D_diff*basis_vals(jr)*2.d0*T*DOT_PRODUCT(dn,basis_grads(:,jc))*int_factor/(n**2*(gamma-1)) &
              - pres_fac*dt_fac*D_diff*basis_vals(jr)*basis_vals(jc)*2.d0*T*DOT_PRODUCT(dn,dn)*int_factor/(n**3*(gamma-1))
          END IF
          ! T, vel
          IF (cyl_flag) THEN
            DO l=1,3
              jac_loc(5, l+1)%m(jr,jc) = jac_loc(5, l+1)%m(jr, jc) &  
              + basis_vals(jr) * dt_fac*basis_vals(jc)*dT(l)*int_factor*coords(1)/(gamma-1) & ! delta_u dot Delta_T
              + basis_vals(jr) * dt_fac*T*basis_grads(l, jc)*int_factor*coords(1) ! div(delta u) = SUM(basis_grads)?
            END DO
            jac_loc(5, 2)%m(jr,jc) = jac_loc(5, 2)%m(jr, jc) &
              + basis_vals(jr)*dt_fac*T*basis_vals(jc)*int_factor 
          ELSE
            DO l=1,3
              jac_loc(5, l+1)%m(jr,jc) = jac_loc(5, l+1)%m(jr, jc) &  
              + basis_vals(jr) * dt_fac*basis_vals(jc)*dT(l)*int_factor/(gamma-1) & ! delta_u dot Delta_T
              + basis_vals(jr) * dt_fac*T*basis_grads(l, jc)*int_factor ! div(delta u) = SUM(basis_grads)?
            END DO
          END IF
          ! T, T
          IF(cyl_flag) THEN
            jac_loc(5, 5)%m(jr,jc) = jac_loc(5,5)%m(jr, jc) &  
            + basis_vals(jr) * basis_vals(jc)*int_factor*coords(1)/(gamma-1) &! delta_T
            + basis_vals(jr) * dt_fac*DOT_PRODUCT(vel, basis_grads(:, jc))*int_factor*coords(1)/(gamma-1) & ! nabla(dT)
            + basis_vals(jr) * dt_fac*basis_vals(jc)*div_vel*int_factor*coords(1) & ! dT != nabla(dT)
            + dt_fac * DOT_PRODUCT(MATMUL(kappa_T,basis_grads(:, jc)),basis_grads(:, jr))*int_factor*coords(1) & ! dT_Chi
            - dt_fac*basis_vals(jr)*DOT_PRODUCT(dn, MATMUL(kappa_T,basis_grads(:, jc)))*int_factor*coords(1)/n &
            + basis_vals(jr) * dt_fac*basis_vals(jc)*dsink_dT*int_factor*coords(1) & ! d(sink_term)/dT
            - basis_vals(jr) * dt_fac*basis_vals(jc)*dheat_dT*int_factor*coords(1) & ! -d(Ohmic heating)/dT (ohmic_eta_implicit)
            - pres_fac*dt_fac*D_diff*basis_vals(jc)*DOT_PRODUCT(dn,basis_grads(:,jr))*int_factor*coords(1)/(n*(gamma-1)) & ! evolve_pressure
            - pres_fac*dt_fac*D_diff*basis_vals(jr)*DOT_PRODUCT(basis_grads(:,jc),dn)*int_factor*coords(1)/(n*(gamma-1)) &
            + pres_fac*dt_fac*D_diff*basis_vals(jr)*basis_vals(jc)*DOT_PRODUCT(dn,dn)*int_factor*coords(1)/(n**2*(gamma-1))
          ELSE
            jac_loc(5, 5)%m(jr,jc) = jac_loc(5,5)%m(jr, jc) &
            + basis_vals(jr) * basis_vals(jc)*int_factor/(gamma-1) &! delta_T
            + basis_vals(jr) * dt_fac*DOT_PRODUCT(vel, basis_grads(:, jc))*int_factor/(gamma-1) & ! nabla(dT)
            + basis_vals(jr) * dt_fac*basis_vals(jc)*div_vel*int_factor & ! dT != nabla(dT)
            + dt_fac * DOT_PRODUCT(MATMUL(kappa_T,basis_grads(:, jc)),basis_grads(:, jr))*int_factor & ! dT_Chi
            - dt_fac*basis_vals(jr)*DOT_PRODUCT(dn, MATMUL(kappa_T,basis_grads(:, jc)))*int_factor/n &
            + basis_vals(jr) * dt_fac*basis_vals(jc)*dsink_dT*int_factor & ! d(sink_term)/dT
            - basis_vals(jr) * dt_fac*basis_vals(jc)*dheat_dT*int_factor & ! -d(Ohmic heating)/dT (ohmic_eta_implicit)
            - pres_fac*dt_fac*D_diff*basis_vals(jc)*DOT_PRODUCT(dn,basis_grads(:,jr))*int_factor/(n*(gamma-1)) & ! evolve_pressure
            - pres_fac*dt_fac*D_diff*basis_vals(jr)*DOT_PRODUCT(basis_grads(:,jc),dn)*int_factor/(n*(gamma-1)) &
            + pres_fac*dt_fac*D_diff*basis_vals(jr)*basis_vals(jc)*DOT_PRODUCT(dn,dn)*int_factor/(n**2*(gamma-1))
          END IF
        END IF
        ! Induction
        !--psi, vel
        IF(cyl_flag)THEN
          DO l=1,3
            jac_loc(6,l+1)%m(jr,jc) = jac_loc(6,l+1)%m(jr,jc) &
            + basis_vals(jr)*dt_fac*basis_vals(jc)*dpsi(l)*int_factor/(eta(2)*(coords(1)+gs_epsilon))
            tmp2 = [0.d0, 0.d0,0.d0]
            tmp2(l) = 1.d0
            tmp3 = cross_product(B_0, tmp2)
            jac_loc(6,l+1)%m(jr,jc) = jac_loc(6,l+1)%m(jr,jc) &
            + basis_vals(jr)*dt_fac*basis_vals(jc)*tmp3(2)*int_factor/(eta(2)*(coords(1)+gs_epsilon))
          END DO
        ELSE
          DO l=1,3
            jac_loc(6,l+1)%m(jr,jc) = jac_loc(6,l+1)%m(jr,jc) &
            + basis_vals(jr)*dt_fac*basis_vals(jc)*dpsi(l)*int_factor/eta(2)
            tmp2 = [0.d0, 0.d0,0.d0]
            tmp2(l) = 1.d0
            tmp3 = cross_product(B_0, tmp2)
            jac_loc(6,l+1)%m(jr,jc) = jac_loc(6,l+1)%m(jr,jc) &
            + basis_vals(jr)*dt_fac*basis_vals(jc)*tmp3(2)*int_factor/eta(2)
          END DO
        END IF
        !--psi, psi
        IF(cyl_flag)THEN
          jac_loc(6, 6)%m(jr,jc) = jac_loc(6, 6)%m(jr,jc) &
          + basis_vals(jr)*basis_vals(jc)*int_factor/(eta(2)*(coords(1)+gs_epsilon))&
          + dt_fac*basis_vals(jr)*DOT_PRODUCT(vel,basis_grads(:,jc))*int_factor/(eta(2)*(coords(1)+gs_epsilon)) &
          + dt_fac*DOT_PRODUCT(basis_grads(:,jr),basis_grads(:,jc))*int_factor/(coords(1)+gs_epsilon)
        ELSE
          jac_loc(6, 6)%m(jr,jc) = jac_loc(6, 6)%m(jr,jc) &
          + basis_vals(jr)*basis_vals(jc)*int_factor/eta(2) &
          + dt_fac*basis_vals(jr)*DOT_PRODUCT(vel,basis_grads(:,jc))*int_factor/eta(2) &
          + dt_fac*DOT_PRODUCT(basis_grads(:,jr),basis_grads(:,jc))*int_factor
        END IF
        !--by, vel
        tmp2 = cross_product(dpsi,basis_grads(:,jc))
        IF(cyl_flag)THEN
          DO l=1,3
            jac_loc(7,l+1)%m(jr,jc) = jac_loc(7, l+1)%m(jr,jc) &
            + basis_vals(jr)*dt_fac*basis_vals(jc)*dby(l)*int_factor/(coords(1)+gs_epsilon) &
            + basis_vals(jr)*dt_fac*by*basis_grads(l,jc)*int_factor/(coords(1)+gs_epsilon)
          END DO
          jac_loc(7,2)%m(jr,jc) = jac_loc(7, 2)%m(jr,jc) &
          - basis_vals(jr)*dt_fac*by*basis_vals(jc)*int_factor/(coords(1)+gs_epsilon)**2
          jac_loc(7,3)%m(jr,jc) = jac_loc(7, 3)%m(jr,jc) &
          + basis_vals(jr)*dt_fac*tmp2(2)*int_factor/(coords(1)+gs_epsilon) &
          - basis_vals(jr)*dt_fac*basis_vals(jc)*dpsi(3)*int_factor/(coords(1)+gs_epsilon)**2
        ELSE
          DO l=1,3
            jac_loc(7,l+1)%m(jr,jc) = jac_loc(7, l+1)%m(jr,jc) &
            + basis_vals(jr)*dt_fac*basis_vals(jc)*dby(l)*int_factor &
            + basis_vals(jr)*dt_fac*by*basis_grads(l,jc)*int_factor
            IF(l==2)THEN
              jac_loc(7,l+1)%m(jr,jc) = jac_loc(7, l+1)%m(jr,jc) &
              + basis_vals(jr)*dt_fac*tmp2(l)*int_factor
            END IF
          END DO
        END IF
        !-- by, psi
        tmp2 = cross_product(basis_grads(:,jc),dvel(2,:))
        IF(cyl_flag)THEN
          jac_loc(7, 6)%m(jr,jc) = jac_loc(7, 6)%m(jr,jc) &
          + basis_vals(jr)*dt_fac*tmp2(2)*int_factor/(coords(1)+gs_epsilon) &
          - basis_vals(jr)*dt_fac*vel(2)*basis_grads(3,jc)*int_factor/(coords(1)+gs_epsilon)**2
        ELSE
          jac_loc(7, 6)%m(jr,jc) = jac_loc(7, 6)%m(jr,jc) &
          + basis_vals(jr)*dt_fac*tmp2(2)*int_factor
        END IF
        !-- by, by
        IF(cyl_flag)THEN
          jac_loc(7, 7)%m(jr,jc) = jac_loc(7, 7)%m(jr,jc) &
          + basis_vals(jr)*basis_vals(jc)*int_factor/(coords(1)+gs_epsilon) &
          + dt_fac*basis_vals(jr)*dvel(1,1)*basis_vals(jc)*int_factor/(coords(1)+gs_epsilon) &
          + dt_fac*basis_vals(jr)*dvel(3,3)*basis_vals(jc)*int_factor/(coords(1)+gs_epsilon) &
          - dt_fac*basis_vals(jr)*vel(1)*basis_vals(jc)*int_factor/(coords(1)+gs_epsilon)**2 &
          + dt_fac*basis_vals(jr)*DOT_PRODUCT(vel, basis_grads(:,jc))*int_factor/(coords(1)+gs_epsilon) &
          + dt_fac*eta(1)*DOT_PRODUCT(basis_grads(:,jr), basis_grads(:,jc))*int_factor/(coords(1)+gs_epsilon)
        ELSE
          jac_loc(7, 7)%m(jr,jc) = jac_loc(7, 7)%m(jr,jc) &
          + basis_vals(jr)*basis_vals(jc)*int_factor &
          + basis_vals(jr)*dt_fac*DOT_PRODUCT(basis_grads(:,jc),vel)*int_factor &
          + basis_vals(jr)*dt_fac*basis_vals(jc)*div_vel*int_factor &
          + dt_fac*eta(1)*DOT_PRODUCT(basis_grads(:,jr),basis_grads(:,jc))*int_factor
        END IF
        !-- Resistivity sensitivity: eta = eta(T(psi)) makes the psi(6) and By(7)
        !   residuals depend on psi through eta, i.e. d(res)/d(psi_col) gets a term
        !   d(res)/d(eta) * d(eta)/dT * dT/dpsi * basis_vals(jc).  This goes into the
        !   (6,6) and (7,6) blocks and is otherwise missing from the approx. Jacobian.
        IF ((.NOT.incomp) .AND. self%use_spitzer .AND. ASSOCIATED(self%T_func))THEN
          tmp1 = cross_product(B_0, vel)   ! B_0 x vel, appears in the psi eta-term
          IF(cyl_flag)THEN
            r_geo = coords(1) + gs_epsilon
            ! d(res6)/d(eta2) = -(eta2-dependent part of res6 at row jr)/eta2
            d6_eta = -( basis_vals(jr)*psi &
                        + dt_fac*basis_vals(jr)*(DOT_PRODUCT(vel,dpsi) + tmp1(2)) ) &
                     *int_factor/(eta(2)**2 * r_geo)
            ! d(res7)/d(eta1) = (eta1-dependent part of res7 at row jr)/eta1
            d7_eta = dt_fac*DOT_PRODUCT(basis_grads(:,jr), dby)*int_factor/r_geo
          ELSE
            d6_eta = -( basis_vals(jr)*psi &
                        + dt_fac*basis_vals(jr)*(DOT_PRODUCT(vel,dpsi) + tmp1(2)) ) &
                     *int_factor/(eta(2)**2)
            d7_eta = dt_fac*DOT_PRODUCT(basis_grads(:,jr), dby)*int_factor
          END IF
          jac_loc(6, 6)%m(jr,jc) = jac_loc(6, 6)%m(jr,jc) &
            + d6_eta*deta_dT(2)*dT_dpsi*basis_vals(jc)
          jac_loc(7, 6)%m(jr,jc) = jac_loc(7, 6)%m(jr,jc) &
            + d7_eta*deta_dT(1)*dT_dpsi*basis_vals(jc)
        END IF
        !-- Implicit Spitzer eta(T) with evolved T (eta_implicit): the psi(6) and F(7) residuals
        !   depend on T through eta, d(res)/d(T_col) = d(res)/d(eta)*d(eta)/dT*basis_vals(jc),
        !   with the psi time derivative taken against psi^n (psi_dt), as in nlfun_apply
        IF (eta_impl .AND. self%eta_implicit_jac) THEN
          tmp1 = cross_product(B_0, vel)
          r_geo = 1.d0
          IF(cyl_flag) r_geo = coords(1) + gs_epsilon
          d6_eta = -( basis_vals(jr)*psi_dt &
                      + dt_fac*basis_vals(jr)*(DOT_PRODUCT(vel,dpsi) + tmp1(2)) ) &
                   *int_factor/(eta(2)**2 * r_geo)
          d7_eta = dt_fac*DOT_PRODUCT(basis_grads(:,jr), dby)*int_factor/r_geo
          jac_loc(6, 5)%m(jr,jc) = jac_loc(6, 5)%m(jr,jc) + d6_eta*deta_dT(2)*basis_vals(jc)
          jac_loc(7, 5)%m(jr,jc) = jac_loc(7, 5)%m(jr,jc) + d7_eta*deta_dT(1)*basis_vals(jc)
        END IF
      END DO
    END DO
    !---Hyperviscosity blocks (exact; the n-dependence of the hyperviscous term is left out of this approximate Jacobian)
    IF (hyp_on) THEN
      nu4q = self%nu4(mesh%reg(i))
      IF (ALLOCATED(self%nu4_n)) nu4q = self%nu4_n(mesh%reg(i))/n
      rfac = 1.d0
      IF (cyl_flag) rfac = coords(1)
      DO jr=1,oft_blagrange%nce
        DO jc=1,oft_blagrange%nce
          DO k=1,3
            l = self%w_ind(k)
            IF(l==0)CYCLE
            jac_loc(k+1,l)%m(jr,jc) = jac_loc(k+1,l)%m(jr,jc) &
              - dt_fac*nu4q*self%w_scale*(DOT_PRODUCT(basis_grads(:,jr),basis_grads(:,jc)) &
              - basis_vals(jr)*DOT_PRODUCT(dn,basis_grads(:,jc))/n)*int_factor*rfac
            jac_loc(l,k+1)%m(jr,jc) = jac_loc(l,k+1)%m(jr,jc) &
              + DOT_PRODUCT(basis_grads(:,jr),basis_grads(:,jc))*int_factor*rfac/self%w_scale
            jac_loc(l,l)%m(jr,jc) = jac_loc(l,l)%m(jr,jc) + basis_vals(jr)*basis_vals(jc)*int_factor*rfac
            IF (cyl_flag.AND.(k<3)) THEN
              jac_loc(k+1,l)%m(jr,jc) = jac_loc(k+1,l)%m(jr,jc) &
                - dt_fac*nu4q*self%w_scale*basis_vals(jr)*basis_vals(jc)*int_factor/(coords(1)+gs_epsilon)
              jac_loc(l,k+1)%m(jr,jc) = jac_loc(l,k+1)%m(jr,jc) &
                + basis_vals(jr)*basis_vals(jc)*int_factor/((coords(1)+gs_epsilon)*self%w_scale)
            END IF
          END DO
        END DO
      END DO
    END IF
  END DO
  DO jr = 1,7
    jac_loc(1, jr)%m = jac_loc(1, jr)%m / self%den_scale
    jac_loc(jr, 1)%m = jac_loc(jr, 1)%m * self%den_scale
  END DO
  !---Apply Boundary Conditions
  IF (incomp) THEN
    CALL self%fe_rep%mat_zero_local_rows(jac_loc,self%T_bc(cell_dofs_p),5)
  ELSE
    CALL self%fe_rep%mat_zero_local_rows(jac_loc,self%T_bc(cell_dofs),5)
  END IF
  CALL self%fe_rep%mat_zero_local_rows(jac_loc,self%n_bc(cell_dofs),1)
  CALL self%fe_rep%mat_zero_local_rows(jac_loc,self%velx_bc(cell_dofs), 2)
  CALL self%fe_rep%mat_zero_local_rows(jac_loc,self%vely_bc(cell_dofs), 3)
  CALL self%fe_rep%mat_zero_local_rows(jac_loc,self%velz_bc(cell_dofs), 4)
  IF(ASSOCIATED(self%slip_bc))THEN   ! free-slip rows: project the (R,Z) momentum rows by (I - n n^T); n n^T is added on the diagonal below
    BLOCK
    INTEGER(i4) :: jr_s, mf_s
    REAL(r8) :: nR_s, nZ_s
    REAL(r8), ALLOCATABLE :: rn_s(:)
    DO jr_s=1,SIZE(cell_dofs)
      IF(.NOT.self%slip_bc(cell_dofs(jr_s)))CYCLE
      nR_s = self%slip_n(1,cell_dofs(jr_s)); nZ_s = self%slip_n(2,cell_dofs(jr_s))
      DO mf_s=1,self%fe_rep%nfields
        IF(.NOT.(ASSOCIATED(jac_loc(2,mf_s)%m).AND.ASSOCIATED(jac_loc(4,mf_s)%m)))CYCLE
        rn_s = nR_s*jac_loc(2,mf_s)%m(jr_s,:) + nZ_s*jac_loc(4,mf_s)%m(jr_s,:)
        jac_loc(2,mf_s)%m(jr_s,:) = jac_loc(2,mf_s)%m(jr_s,:) - nR_s*rn_s
        jac_loc(4,mf_s)%m(jr_s,:) = jac_loc(4,mf_s)%m(jr_s,:) - nZ_s*rn_s
      END DO
    END DO
    END BLOCK
  END IF
  CALL self%fe_rep%mat_zero_local_rows(jac_loc,self%psi_bc(cell_dofs),6)
  CALL self%fe_rep%mat_zero_local_rows(jac_loc,self%by_bc(cell_dofs), 7)
  IF (hyp_on) THEN
    IF(self%w_ind(1)>0)CALL self%fe_rep%mat_zero_local_rows(jac_loc,self%velx_bc(cell_dofs),self%w_ind(1))
    IF(self%w_ind(2)>0)CALL self%fe_rep%mat_zero_local_rows(jac_loc,self%vely_bc(cell_dofs),self%w_ind(2))
    IF(self%w_ind(3)>0)CALL self%fe_rep%mat_zero_local_rows(jac_loc,self%velz_bc(cell_dofs),self%w_ind(3))
  END IF
  !----Add local contributions to matrix
  CALL self%fe_rep%mat_add_local(self%jacobian,jac_loc,iloc,tlocks)
END DO
!---Cleanup thread-local storage
CALL self%fe_rep%mat_destroy_local(jac_loc)
DEALLOCATE(basis_vals,basis_grads,T_weights_loc,vel_weights_loc, &
          n_weights_loc, psi_weights_loc, by_weights_loc, cell_dofs,jac_loc,iloc)
IF (eta_lag) DEALLOCATE(T_eta_loc, n_eta_loc)
IF (eta_impl) DEALLOCATE(psi_n_loc)
IF (ohm_impl) DEALLOCATE(ohm_q_loc, ohm_by_loc)
IF (incomp) DEALLOCATE(basis_vals_p, basis_grads_p, cell_dofs_p)
!$omp end parallel
END BLOCK
!--Destroy thread locks
DO i=1,self%fe_rep%nfields
  CALL omp_destroy_lock(tlocks(i))
END DO
DEALLOCATE(tlocks)
IF(ASSOCIATED(ohm_q_weights))DEALLOCATE(ohm_q_weights)
IF(ASSOCIATED(ohm_by_weights))DEALLOCATE(ohm_by_weights)
IF(oft_debug_print(2))write(*,'(4X,A)')'Setting BCs'
CALL fem_dirichlet_diag(oft_blagrange,self%jacobian,self%n_bc,1)
CALL fem_dirichlet_diag(oft_blagrange,self%jacobian,self%velx_bc,2)
CALL fem_dirichlet_diag(oft_blagrange,self%jacobian,self%vely_bc,3)
CALL fem_dirichlet_diag(oft_blagrange,self%jacobian,self%velz_bc,4)
IF (self%incomp) THEN
  CALL fem_dirichlet_diag(oft_blagrange_p,self%jacobian,self%T_bc,5)
ELSE
  CALL fem_dirichlet_diag(oft_blagrange,self%jacobian,self%T_bc,5)
END IF
CALL fem_dirichlet_diag(oft_blagrange,self%jacobian,self%psi_bc,6)
CALL fem_dirichlet_diag(oft_blagrange,self%jacobian,self%by_bc,7)
IF(self%w_ind(1)>0)CALL fem_dirichlet_diag(oft_blagrange,self%jacobian,self%velx_bc,self%w_ind(1))
IF(self%w_ind(2)>0)CALL fem_dirichlet_diag(oft_blagrange,self%jacobian,self%vely_bc,self%w_ind(2))
IF(self%w_ind(3)>0)CALL fem_dirichlet_diag(oft_blagrange,self%jacobian,self%velz_bc,self%w_ind(3))
IF(ASSOCIATED(self%slip_bc))THEN   ! free-slip rows: d(n.v)/dv = n^T in the (R,Z) velocity blocks
  BLOCK
  INTEGER(i4) :: js(1), j_s
  REAL(r8) :: dv(1,1)
  DO j_s=1,oft_blagrange%ne
    IF(.NOT.self%slip_bc(j_s))CYCLE
    js = j_s
    dv = self%slip_n(1,j_s)**2;                CALL self%jacobian%add_values(js,js,dv,1,1,2,2)
    dv = self%slip_n(1,j_s)*self%slip_n(2,j_s); CALL self%jacobian%add_values(js,js,dv,1,1,2,4)
                                                CALL self%jacobian%add_values(js,js,dv,1,1,4,2)
    dv = self%slip_n(2,j_s)**2;                CALL self%jacobian%add_values(js,js,dv,1,1,4,4)
  END DO
  END BLOCK
END IF
!
call self%fe_rep%vec_create(tmp)
call self%jacobian%assemble(tmp)
call tmp%delete
DEALLOCATE(tmp,n_weights,vel_weights, T_weights, &
          by_weights, psi_weights)
DEALLOCATE(psi_vac_weights)
IF(ASSOCIATED(T_eta_weights))DEALLOCATE(T_eta_weights)
IF(ASSOCIATED(n_eta_weights))DEALLOCATE(n_eta_weights)
IF(ASSOCIATED(psi_n_weights))DEALLOCATE(psi_n_weights)
end subroutine build_approx_jacobian

!---------------------------------------------------------------------------
!> Update matrix-free Jacobian on all levels with new solution
!---------------------------------------------------------------------------
subroutine mfnk_update(uin)
class(oft_vector), target, intent(inout) :: uin !< Current field
IF(oft_debug_print(1))write(*,*)'Updating 2D MUG MF-Jacobian'
CALL current_sim%mf_mat%update(uin)
END SUBROUTINE mfnk_update
!---------------------------------------------------------------------------
!> Update Jacobian matrices on all levels with new solution
!---------------------------------------------------------------------------
subroutine update_jacobian(uin)
class(oft_vector), target, intent(inout) :: uin !< Current solution
IF(oft_debug_print(1))write(*,*)'Updating 2D MUG approximate Jacobian'
CALL build_approx_jacobian(current_sim,uin)
END SUBROUTINE update_jacobian
!---------------------------------------------------------------------------
!> Setup composite FE representation and ML environment
!---------------------------------------------------------------------------
subroutine setup(self,mg_mesh_in, order, fe_rep_in)
class(oft_xmhd_2d_sim), intent(inout), target :: self
CLASS(multigrid_mesh), TARGET, intent(in) :: mg_mesh_in
integer(i4), intent(in) :: order
CLASS(oft_scalar_bfem), TARGET,optional, intent(in) :: fe_rep_in
integer(i4) :: i,j, ierr,io_unit, cond_ind, coil_ind, type, order_p
LOGICAL, ALLOCATABLE :: vert_flag(:),edge_flag(:), boundary_flag(:)
INTEGER(i4), POINTER, DIMENSION(:) :: cell_dofs

mg_mesh=>mg_mesh_in
mesh=>mg_mesh_in%smesh

IF(ASSOCIATED(self%fe_rep))CALL oft_abort("Setup can only be called once","setup",__FILE__)
IF(ASSOCIATED(oft_blagrange))CALL oft_abort("FE space already built","setup",__FILE__)

!---Look for XML defintion elements
IF(ASSOCIATED(oft_env%xml))THEN
  CALL xml_get_element(oft_env%xml,"xmhd2d",self%xml_root,ierr)
  IF(ierr==0)THEN
    !---Look for pre node
    CALL xml_get_element(self%xml_root,"pre",self%xml_pre_def,ierr)
  END IF
END IF

!---Setup FE representation
IF (PRESENT(fe_rep_in)) THEN
  IF(oft_debug_print(1))WRITE(*,'(2X,A)')'Using user-provided FE representation'
  oft_blagrange => fe_rep_in
ELSE
  IF(oft_debug_print(1))WRITE(*,'(2X,A)')'Building lagrange FE space'
  CALL oft_lag_setup(mg_mesh,order,ML_blag_obj=ML_oft_blagrange,minlev=-1)
  IF(.NOT.oft_2D_lagrange_cast(oft_blagrange,ML_oft_blagrange%current_level))CALL oft_abort("Invalid lagrange FE object","setup",__FILE__)
END IF

IF (self%incomp) THEN
  order_p = order-1
  IF(oft_debug_print(1))WRITE(*,'(2X,A)')'Building pressure lagrange FE space'
  CALL oft_lag_setup(mg_mesh,order_p, ML_blag_obj=ML_oft_blagrange_p,minlev=-1)
  IF(.NOT.oft_2D_lagrange_cast(oft_blagrange_p,ML_oft_blagrange_p%current_level))CALL oft_abort("Invalid lagrange FE object","setup",__FILE__)
END IF

!---Build composite FE definition for solution field
IF(oft_debug_print(1))WRITE(*,'(2X,A)')'Creating FE type'
ALLOCATE(self%fe_rep)
self%fe_rep%nfields=7
IF(self%hyper_visc)THEN
  self%w_ind = 0
  self%w_ind(1) = 8
  IF(self%hyper_visc_pol)THEN
    self%w_ind(3) = 9
  ELSE
    self%w_ind(2) = 9; self%w_ind(3) = 10
  END IF
  self%fe_rep%nfields = MAXVAL(self%w_ind)
  ALLOCATE(self%jac_mask(self%fe_rep%nfields,self%fe_rep%nfields))
  self%jac_mask = 0
  self%jac_mask(1:7,1:7) = 1
  BLOCK
  INTEGER(i4) :: k
  DO k=1,3
    IF(self%w_ind(k)==0)CYCLE
    self%jac_mask(k+1,self%w_ind(k)) = 1
    self%jac_mask(self%w_ind(k),k+1) = 1
    self%jac_mask(self%w_ind(k),self%w_ind(k)) = 1
  END DO
  END BLOCK
END IF
ALLOCATE(self%fe_rep%fields(self%fe_rep%nfields))
ALLOCATE(self%fe_rep%field_tags(self%fe_rep%nfields))
self%fe_rep%fields(1)%fe=>oft_blagrange
self%fe_rep%field_tags(1)='n'
self%fe_rep%fields(2)%fe=>oft_blagrange
self%fe_rep%field_tags(2)='velx'
self%fe_rep%fields(3)%fe=>oft_blagrange
self%fe_rep%field_tags(3)='vely'
self%fe_rep%fields(4)%fe=>oft_blagrange
self%fe_rep%field_tags(4)='velz'
IF(self%incomp)THEN
  self%fe_rep%fields(5)%fe=>oft_blagrange_p
  self%fe_rep%fields(5)%fe%type = 2
  self%fe_rep%field_tags(5)='p'
ELSE
  self%fe_rep%fields(5)%fe=>oft_blagrange
  self%fe_rep%field_tags(5)='T'
END IF
self%fe_rep%fields(6)%fe=>oft_blagrange
self%fe_rep%field_tags(6)='psi'
self%fe_rep%fields(7)%fe=>oft_blagrange
self%fe_rep%field_tags(7)='by'
IF(self%hyper_visc)THEN
  BLOCK
  CHARACTER(LEN=4), PARAMETER :: wtags(3) = ['W_R ','W_ph','W_Z ']
  INTEGER(i4) :: k
  DO k=1,3
    IF(self%w_ind(k)==0)CYCLE
    self%fe_rep%fields(self%w_ind(k))%fe=>oft_blagrange
    self%fe_rep%field_tags(self%w_ind(k))=wtags(k)
  END DO
  END BLOCK
  self%w_scale = (REAL(order,8)/mesh%hrms)**2
  IF(oft_env%head_proc)WRITE(*,'(A,I3,A,ES11.3)')' Hyperviscosity: auxiliary fields',COUNT(self%w_ind>0), &
    ', w_scale (order/hrms)^2 =',self%w_scale
END IF
!---Create solution vector
CALL self%fe_rep%vec_create(self%u)
CALL self%fe_rep%vec_create(self%u0)
!---Create vacuum poloidal flux offset for the psi field (initialized to zero)
CALL oft_blagrange%vec_create(self%psi_vac)
CALL self%psi_vac%set(0.d0)
!---Create the temperature/density snapshots used for Spitzer resistivity when T is evolved
!   (marked invalid until xmhd_2d_freeze_eta_temp is called with a solution)
IF(.NOT.self%incomp)THEN
  CALL oft_blagrange%vec_create(self%T_eta)
  CALL self%T_eta%set(0.d0)
  CALL oft_blagrange%vec_create(self%n_eta)
  CALL self%n_eta%set(0.d0)
  CALL oft_blagrange%vec_create(self%psi_n)
  CALL self%psi_n%set(0.d0)
  self%T_eta_valid=.FALSE.
END IF
!---Create Jacobian matrix
IF(ALLOCATED(self%jac_mask))THEN
  CALL self%fe_rep%mat_create(self%jacobian,mask=self%jac_mask)
ELSE
  CALL self%fe_rep%mat_create(self%jacobian)
END IF

!-- Set material properties not already set
IF (.NOT. ALLOCATED(self%nu)) THEN
  ALLOCATE(self%nu(mesh%nreg))
  self%nu = -1.d0
END IF
IF (.NOT. ALLOCATED(self%D_diff)) THEN
  ALLOCATE(self%D_diff(mesh%nreg))
  self%D_diff = -1.d0
END IF
IF (.NOT. ALLOCATED(self%nu4)) THEN
  ALLOCATE(self%nu4(mesh%nreg))
  self%nu4 = 0.d0
END IF
IF (.NOT. ALLOCATED(self%chi)) THEN
  ALLOCATE(self%chi(mesh%nreg))
  self%chi = -1.d0
END IF
IF (.NOT. ALLOCATED(self%m_i)) THEN
  ALLOCATE(self%m_i(mesh%nreg))
  self%m_i = proton_mass
END IF
IF (.NOT. ALLOCATED(self%eta)) THEN
  ALLOCATE(self%eta(mesh%nreg, 2))
  self%eta = -1.d0
END IF
IF (.NOT. ALLOCATED(self%gamma)) THEN
  ALLOCATE(self%gamma(mesh%nreg))
  self%gamma = -1.d0
END IF
IF (.NOT. ALLOCATED(self%ignore_rmask)) THEN
  ALLOCATE(self%ignore_rmask(mesh%nreg))
  self%ignore_rmask = .FALSE.
END IF
! Set boundary conditions not alreadys set
CALL self%setup_bc()

!---------------------------------------------------------------------------
! Allocate nonlinear function object
!---------------------------------------------------------------------------
ALLOCATE(self%nlfun)
self%nlfun%parent_sim=>self
end subroutine setup

!---------------------------------------------------------------------------
!> Set any boundary conditions not already set with default values
!> Note that default BCs on pressure 
!---------------------------------------------------------------------------
subroutine setup_bc(self)
class(oft_xmhd_2d_sim), intent(inout) :: self
IF(.NOT.ASSOCIATED(self%n_bc))THEN
  !If incompressible, freeze unused density field
  IF(self%incomp)THEN
    ALLOCATE(self%n_bc(oft_blagrange%ne))
    self%n_bc=.FALSE.
  ELSE
    self%n_bc=>oft_blagrange%global%gbe
  END IF
END IF
IF(.NOT.ASSOCIATED(self%velx_bc))self%velx_bc=>oft_blagrange%global%gbe
IF(.NOT.ASSOCIATED(self%vely_bc))self%vely_bc=>oft_blagrange%global%gbe
IF(.NOT.ASSOCIATED(self%velz_bc))self%velz_bc=>oft_blagrange%global%gbe
IF (self%incomp) THEN
  !Default pressure BC is freezing one node to fix gauge
  IF(.NOT.ASSOCIATED(self%T_bc))THEN
    ALLOCATE(self%T_bc(oft_blagrange_p%ne))
    self%T_bc = .FALSE.
    self%T_bc(1) = .TRUE.
  END IF
ELSE
  IF(.NOT.ASSOCIATED(self%T_bc))self%T_bc=>oft_blagrange%global%gbe
END IF
IF(.NOT.ASSOCIATED(self%psi_bc))self%psi_bc=>oft_blagrange%global%gbe
IF(.NOT.ASSOCIATED(self%by_bc))self%by_bc=>oft_blagrange%global%gbe
end subroutine setup_bc

!---------------------------------------------------------------------------
!> Save xMHD solution state to a restart file
!---------------------------------------------------------------------------
subroutine rst_save(self,u,t,dt,filename,path)
class(oft_xmhd_2d_sim), intent(inout) :: self
class(oft_vector), pointer, intent(inout) :: u !< Solution to save
real(r8), intent(in) :: t !< Current solution time
real(r8), intent(in) :: dt !< Current timestep
real(r8), pointer :: psi_tmp(:), psi_vac_tmp(:)
character(LEN=*), intent(in) :: filename !< Name of restart file
character(LEN=*), intent(in) :: path !< Path to store solution vector in file
DEBUG_STACK_PUSH
NULLIFY(psi_tmp, psi_vac_tmp)
CALL u%get_local(psi_tmp, 6)
CALL self%psi_vac%get_local(psi_vac_tmp)
psi_tmp = psi_tmp + psi_vac_tmp
CALL u%restore_local(psi_tmp,6)
CALL self%fe_rep%vec_save(u,filename,path)
IF(oft_env%head_proc)THEN
  CALL hdf5_write(t,filename,'t')
  CALL hdf5_write(dt,filename,'dt')
END IF
NULLIFY(psi_tmp, psi_vac_tmp)
DEBUG_STACK_POP
end subroutine rst_save

!---------------------------------------------------------------------------
!> Plot the current solution state using XDMF/HDF5 output
!! Runtime options are set in the main input file using the group `xmhd_plot_options`.
!! **Option group:** `xmhd_plot_options`
!! |  Option    |  Description  | Type [dim] |
!! |------------|---------------|------------|
!! | `rst_start=0`      | First restart file to read | int |
!! | `rst_end=2000`     | Last restart file to read | int |
!------------------------------------------------------------------------------
!---------------------------------------------------------------------------
subroutine xmhd_2d_plot(self)
class(oft_xmhd_2d_sim), intent(inout) :: self
class(oft_vector), pointer :: ux,uy,uz,v_lag
type(oft_lag_bginterp) :: grad_psi
class(oft_matrix), pointer :: lmop => NULL()
real(r8), pointer :: plot_vals(:),plot_vec(:,:),plot_u0(:)
!---Solver objects
CLASS(oft_solver), POINTER :: lminv => NULL()
class(oft_vector), pointer :: u,v,up, u0
class(oft_matrix), pointer :: lap_mat => NULL()
INTEGER(i4):: rst_start=0
INTEGER(i4):: rst_end=2000
INTEGER(i4) :: rst_cur, rst_tmp, ierr, io_stat, io_unit
CHARACTER(LEN=OFT_PATH_SLEN) :: file_tmp
LOGICAL :: rst_exist
real(r8) :: t
TYPE(xdmf_plot_file) :: xdmf_plot, xdmf_plot_p
character(LEN=XMHD_RST_LEN) :: rst_char
namelist/xmhd_plot_options/rst_start,rst_end
!---------------------------------------------------------------------------
! Read plotting options
!---------------------------------------------------------------------------
open(NEWUNIT=io_unit,FILE=oft_env%ifile)
read(io_unit,xmhd_plot_options,IOSTAT=ierr)
close(io_unit)
!---------------------------------------------------------------------------
! Create solver fields
!---------------------------------------------------------------------------
call self%fe_rep%vec_create(u)
call self%fe_rep%vec_create(up)
call self%fe_rep%vec_create(v)
call self%fe_rep%vec_create(u0)
!---
call oft_blagrange%vec_create(grad_psi%u)
call oft_blagrange%vec_create(ux)
call oft_blagrange%vec_create(uy)
call oft_blagrange%vec_create(uz)
call oft_blagrange%vec_create(v_lag)
NULLIFY(lmop)
call oft_blag_getmop(oft_blagrange,lmop)
CALL create_cg_solver(lminv)
lminv%A=>lmop
lminv%its=-2
CALL create_diag_pre(lminv%pre)
ALLOCATE(plot_vec(3,v_lag%n))
NULLIFY(plot_vals,plot_u0)
CALL grad_psi%setup(oft_blagrange)

!---------------------------------------------------------------------------
! Pass 1: main fields (n, V, psi, B, and T if compressible) on the full-order mesh
!---------------------------------------------------------------------------
CALL xdmf_plot%setup("xmhd_2d", "all/")
CALL mesh%setup_io(xdmf_plot,oft_blagrange%order)

!---------------------------------------------------------------------------
! If linear, extract equilibrium fields
!---------------------------------------------------------------------------
IF(self%linear)THEN
  file_tmp='xmhd2d_eq.rst'
  rst_exist=oft_file_exist(TRIM(file_tmp))
  CALL oft_mpi_barrier(ierr)
  IF(.NOT.rst_exist)THEN
    CALL oft_abort('Equilibrium restart file does not exist.','xmhd_plot',__FILE__)
  ELSE
    CALL hdf5_read(t,file_tmp,'t')
    CALL self%rst_load(u0,file_tmp, 'U')
  END IF
END IF

!---------------------------------------------------------------------------
! Loop through rst files
!---------------------------------------------------------------------------
100 FORMAT (I XMHD_RST_LEN.XMHD_RST_LEN)
rst_cur = rst_start
DO
  IF(rst_cur > rst_end) EXIT
  ! Determine file name
  WRITE(rst_char,100)rst_cur
  READ(rst_char,100,IOSTAT=io_stat)rst_tmp
  IF((io_stat/=0).OR.(rst_tmp/=rst_cur))CALL oft_abort("Step count exceeds format width", "xmhd_plot", __FILE__)
  file_tmp='xmhd2d_'//rst_char//'.rst'
  !Read file
  rst_exist=oft_file_exist(TRIM(file_tmp))
  CALL oft_mpi_barrier(ierr)
  IF(.NOT.rst_exist)THEN
    EXIT !CALL oft_abort('Restart file does not exist.','xmhd_plot',__FILE__)
  ELSE
    CALL hdf5_read(t,file_tmp,'t')
    CALL self%rst_load(u,file_tmp, 'U')
  END IF
  IF(self%linear)THEN
    CALL u%add(1.d0, 1.d0, u0)
  END IF
  !Plot data
  CALL xdmf_plot%add_timestep(t)

  !Plot density
  CALL u%get_local(plot_vals,1)
  plot_vals = plot_vals*self%den_scale
  CALL mesh%save_vertex_scalar(plot_vals,xdmf_plot,'n')
  !Plot velocity
  CALL u%get_local(plot_vals,2)
  plot_vec(1,:)=plot_vals
  CALL u%get_local(plot_vals,3)
  plot_vec(3,:)=plot_vals
  CALL u%get_local(plot_vals,4)
  plot_vec(2,:)=plot_vals
  CALL mesh%save_vertex_vector(plot_vec,xdmf_plot,'V')
  !Plot temperature (compressible only)
  IF(.NOT.self%incomp)THEN
    NULLIFY(plot_vals)
    CALL u%get_local(plot_vals,5)
    CALL mesh%save_vertex_scalar(plot_vals,xdmf_plot,'T')
  END IF
  !Plot psi
  NULLIFY(plot_vals)
  CALL u%get_local(plot_vals,6)
  CALL mesh%save_vertex_scalar(plot_vals,xdmf_plot,'psi')
  !Plot B
  CALL grad_psi%u%restore_local(plot_vals)
  CALL grad_psi%setup(oft_blagrange)
  CALL oft_blag_vproject(oft_blagrange,grad_psi,ux,uy,uz)
  CALL v_lag%set(0.d0)
  CALL lminv%apply(v_lag,ux)
  CALL ux%add(0.d0,1.d0,v_lag)
  CALL v_lag%set(0.d0)
  CALL lminv%apply(v_lag,uy)
  CALL uy%add(0.d0,1.d0,v_lag)
  CALL uy%get_local(plot_vals)
  plot_vec(1,:)=-plot_vals
  CALL ux%get_local(plot_vals)
  plot_vec(2,:)=plot_vals
  CALL u%get_local(plot_vals,7)
  plot_vec(3,:)=plot_vals
  IF(self%cyl_flag)THEN
    CALL mesh%save_vertex_vector(plot_vec,xdmf_plot,'B*R')
  ELSE
    CALL mesh%save_vertex_vector(plot_vec,xdmf_plot,'B')
  END IF

  !Move to next file
  rst_cur = rst_cur + self%rst_freq
END DO
!---------------------------------------------------------------------------
! Pass 2: incompressible pressure (order-1)
!---------------------------------------------------------------------------
IF(self%incomp)THEN
  CALL xdmf_plot_p%setup("xmhd_2d_p", "pressure/")
  CALL mesh%setup_io(xdmf_plot_p,oft_blagrange%order-1)
  rst_cur = rst_start
  DO
    IF(rst_cur > rst_end) EXIT
    WRITE(rst_char,100)rst_cur
    file_tmp='xmhd2d_'//rst_char//'.rst'
    rst_exist=oft_file_exist(TRIM(file_tmp))
    CALL oft_mpi_barrier(ierr)
    IF(.NOT.rst_exist) EXIT
    CALL hdf5_read(t,file_tmp,'t')
    CALL self%rst_load(u,file_tmp,'U')
    IF(self%linear)CALL u%add(1.d0, 1.d0, u0)
    CALL xdmf_plot_p%add_timestep(t)
    NULLIFY(plot_vals)
    CALL u%get_local(plot_vals,5)
    CALL mesh%save_vertex_scalar(plot_vals,xdmf_plot_p,'p')
    rst_cur = rst_cur + self%rst_freq
  END DO
END IF
CALL u%delete
CALL up%delete
CALL v%delete
CALL u0%delete
CALL ux%delete
CALL uy%delete
CALL uz%delete
DEALLOCATE(u,up,v,u0,ux,uy,uz)
IF(ASSOCIATED(plot_vals))DEALLOCATE(plot_vals)
IF(ASSOCIATED(plot_vec))DEALLOCATE(plot_vec)
IF(ASSOCIATED(plot_u0))DEALLOCATE(plot_u0)
end subroutine xmhd_2d_plot
!---------------------------------------------------------------------------
!> Load xMHD solution state from a restart file
!---------------------------------------------------------------------------
subroutine rst_load(self,u,filename,path,t,dt)
class(oft_xmhd_2d_sim), intent(inout) :: self
class(oft_vector), pointer, intent(inout) :: u !< Solution to load
character(LEN=*), intent(in) :: filename !< Name of restart file
character(LEN=*), intent(in) :: path !< Path to store solution vector in file
real(r8), optional, intent(out) :: t !< Time of loaded solution
real(r8), optional, intent(out) :: dt !< Timestep at loaded time
DEBUG_STACK_PUSH
IF((self%w_ind(1) > 0).AND.(.NOT.hdf5_field_exist(filename,TRIM(path)//'_'//TRIM(self%fe_rep%field_tags(self%w_ind(1))))))THEN
  !---Restart file written without hyperviscosity: no W fields. They follow the physical fields (indices 8..),
  !   which are read first, and are left at 0 (Newton solves them on the first iteration). err_flag is only set
  !   by vec_load on a failure, so it is checked here only after the dataset test above
  BLOCK
  INTEGER(i4) :: ierr
  CALL u%set(0.d0)
  ierr = 0
  CALL self%fe_rep%vec_load(u,filename,path,err_flag=ierr)
  IF(ierr /= -self%w_ind(1))CALL oft_abort('Error reading restart file','rst_load',__FILE__)
  IF(oft_env%head_proc)WRITE(*,'(2A)')' rst_load: no hyperviscosity fields in restart file, starting them from 0'
  END BLOCK
ELSE
  CALL self%fe_rep%vec_load(u,filename,path)
END IF
IF(PRESENT(t))CALL hdf5_read(t,filename,'t')
IF(PRESENT(dt))CALL hdf5_read(dt,filename,'dt')
DEBUG_STACK_POP
end subroutine rst_load

END MODULE xmhd_2d