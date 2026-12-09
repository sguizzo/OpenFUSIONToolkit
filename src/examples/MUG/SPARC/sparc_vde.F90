! sparc_vde: SPARC 2D hot VDE with MUG (oft_mugtok_td), from the equilibrium (or a restart) through the
! kappa_perp kick, the VDE, a second thermal quench and the current quench, in one run:
!   phase 0  settle     t < t_kick_start: dt 1e-6, kick viscosity/mass, VDE kappa_perp
!   phase 1  kick       t_kick_start <= t < t_kick_start + t_kick_dur: kappa_perp_kick
!   phase 2  VDE        until t_tq_start (no quench if t_tq_start <= 0)
!   phase 3  TQ         t_tq_start <= t < t_tq_start + t_tq_dur: kappa_perp_tq, short steps
!   phase 4  CQ         afterwards
! Per-phase options are named <quantity>_kick, _vde, _tq, _cq; a _tq or _cq value < 0 (the default)
! means "same as the previous phase" (tq -> vde, cq -> tq), so a run that does not set them keeps the VDE
! values through the quench. Within the VDE the hyperviscosity can be raised at given times (t_hyper_switch). Coils are fixed at the equilibrium values; v_phi is pinned to 0.
! Options: group &sparc_vde_options in oft.in (an unknown entry aborts).
#include "local.h"
PROGRAM sparc_vde
USE oft_base
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct_surf
USE oft_mesh_native, ONLY: mesh_filename => filename
USE mhd_utils, ONLY: elec_charge, proton_mass, mu0
USE oft_io, ONLY: hdf5_field_get_sizes, hdf5_read, hdf5_get_group_members
USE oft_gs, ONLY: flux_func, gs_equil, gs_update_bounds, compute_bcmat, gs_setup_walls, gs_factory
USE oft_gs_util, ONLY: gs_profile_load
USE oft_lag_basis, ONLY: oft_lag_setup, oft_scalar_bfem, oft_2D_lagrange_cast
USE fem_base, ONLY: oft_ml_fem_type
USE oft_lu, ONLY: oft_lusolver
USE mugtok_td
USE mug_dt_control, ONLY: mug_dt_controller
USE mug_driver_init, ONLY: mug_set_nT_profiles
USE xmhd_2d, ONLY: spitzer_fac_2d => spitzer_fac, spitzer_T_off_2d => spitzer_T_off, xmhd_2d_freeze_eta_temp
IMPLICIT NONE
INTEGER(i4) :: io_unit, ierr, i
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_ml_fem_type), TARGET :: ML_blagrange
CLASS(oft_scalar_bfem), POINTER :: blagrange
TYPE(gs_equil), TARGET :: equil
TYPE(gs_factory), TARGET :: machine
TYPE(oft_mugtok_td) :: b_sim
TYPE(mug_dt_controller) :: dtc !< Adaptive dt controller (mug_dt_control)
CLASS(flux_func), POINTER :: n_prof => NULL(), T_prof => NULL()
INTEGER(i4) :: order, ndims, nl_its, l_its, nretry
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: dim_sizes, coil_nturns_file
REAL(r8), ALLOCATABLE, DIMENSION(:) :: psi_eq, coil_currs_fixed
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: eta_reg !< Resistivity [in-plane, out-of-plane] by region, in units of mu0
LOGICAL, ALLOCATABLE, DIMENSION(:) :: mhd_flag
CHARACTER(LEN=80), ALLOCATABLE, DIMENSION(:) :: coil_names, cond_names
INTEGER(i4) :: reg_id_tmp, coil_id_tmp, nturns_tmp, cond_id_tmp
REAL(r8) :: eta_tmp, n_scale, p_axis_eq, p_axis_nT
CHARACTER(LEN=OFT_PATH_SLEN) :: filename_eq
CHARACTER(LEN=25) :: tmp_str
LOGICAL :: success
!---Time stepping state
REAL(r8) :: t = 0.d0, dt = 1.d-6
REAL(r8) :: dt_rst = -1.d0 !< dt read from the restart file
INTEGER(i4) :: phase = -1, phase_prev = -1 !< Current/previous phase (0 settle, 1 kick, 2 VDE, 3 TQ, 4 CQ)
REAL(r8) :: dt_stop_ref = 0.d0 !< dt at entry to the current phase: reference for the dt_min_frac stop
REAL(r8) :: dt_grow_cap = 0.d0 !< Largest dt the non-adaptive dt recovery (dt_grow_steps) grows back to in this phase
REAL(r8) :: dt_kick_last = 0.d0 !< dt in use when the kick ends (with dt_adapt_kick: first VDE dt)
LOGICAL :: dt_clipped = .FALSE. !< This step's dt was shortened to end on the kick end (dt_adapt_kick)
LOGICAL :: dt_adapt_on = .FALSE. !< Adaptive dt active in the current phase
LOGICAL :: dyn_visc = .FALSE. !< Dynamic viscosity (mu_vde > 0)
INTEGER(i4) :: n_clean = 0, n_grow
INTEGER(i4) :: nsw = 0, nsw_prev = -1 !< Number of hyperviscosity switches in effect (now / at the last coefficient update)
!------------------------------------------------------------------------------
! Options (&sparc_vde_options)
!------------------------------------------------------------------------------
!---Run control
INTEGER(i4) :: rst_start = 0 !< If > 0, resume from mugtok_NNNNN.rst (NNNNN = rst_start, in the case folder)
INTEGER(i4) :: nstep_total = 100000 !< Last step index of the run
LOGICAL :: plot_only = .FALSE. !< Set up, convert the mugtok_*.rst files in the folder to XDMF output, and stop
REAL(r8) :: dt_min_frac = 0.125d0 !< Stop the run once retries cut dt below dt_min_frac times the dt at phase entry (<= 0: off)
!---Equilibrium, profiles
REAL(r8) :: F0_vac = 22.49d0 !< Vacuum F0 = R*B_phi [T m] outside the plasma (SPARC)
REAL(r8) :: m_i_plasma = 2.d0*proton_mass !< Physical (un-enhanced) plasma ion mass [kg]
REAL(r8) :: n_offset = 6.3907395d19 !< Density outside the plasma [m^-3] (> 0); n = n_offset + n_scale*nhat inside (n_scale from the axis pressure balance)
REAL(r8) :: T_scale = 1.9568088d4 !< Temperature scale [eV]: T = T_offset + T_scale*That inside the plasma
REAL(r8) :: T_offset = 7.8d0 !< Temperature outside the plasma [eV]
!---Phase timing
REAL(r8) :: t_kick_start = 1.d-6 !< Start of the kappa_perp kick [s] (phase 0 lets the system settle before)
REAL(r8) :: t_kick_dur = 6.5d-4 !< Duration of the kick [s] (0: no kick)
REAL(r8) :: t_tq_start = -1.d0 !< Start of the second thermal quench [s]; <= 0: no quench (the VDE runs to the end)
REAL(r8) :: t_tq_dur = 2.d-5 !< Length of the short-step thermal-quench phase [s]; the current quench follows
!---Per-phase plasma parameters (_tq, _cq < 0: as the previous phase)
REAL(r8) :: visc_kick = 500.d0 !< Shear kinematic viscosity [m^2/s] in the settle and kick phases
REAL(r8) :: visc_vde = 200.d0 !< ... in the VDE
REAL(r8) :: visc_tq = -1.d0 !< ... in the thermal quench
REAL(r8) :: visc_cq = -1.d0 !< ... in the current quench
!---visc_bulk_*: for comparisons with M3D-C1 (its amuc compressional viscosity)
REAL(r8) :: visc_bulk_kick = 0.d0 !< Bulk (compressional) kinematic viscosity [m^2/s] (xmhd_2d nu_bulk; 0 = off)
REAL(r8) :: visc_bulk_vde = 0.d0, visc_bulk_tq = -1.d0, visc_bulk_cq = -1.d0
REAL(r8) :: visc_hyper_kick = 0.d0 !< Hyperviscosity nu4 [m^4/s] (xmhd_2d nu4); > 0 in any phase creates the W fields
REAL(r8) :: visc_hyper_vde = 0.d0, visc_hyper_tq = -1.d0, visc_hyper_cq = -1.d0
REAL(r8) :: t_hyper_switch(4) = 0.d0 !< VDE hyperviscosity switches: from t >= t_hyper_switch(k) [s] the VDE value is visc_hyper_switch(k)
  !! (mu_hyper_switch(k) with dynamic viscosity); 0 = unused, used entries ascending. core02p2 chain: 64 ms (2e-2), 81.8 ms (2.0)
REAL(r8) :: visc_hyper_switch(4) = 0.d0 !< Kinematic nu4 [m^4/s] from t_hyper_switch(k)
REAL(r8) :: mu_hyper_switch(4) = 0.d0 !< Dynamic hyperviscosity [kg m/s] from t_hyper_switch(k) (with mu_vde > 0)
REAL(r8) :: mu_vde = -1.d0 !< If > 0: dynamic viscosities are used instead of visc_* (xmhd_2d mu, mu_bulk, mu4; nu = mu/(m_i n), as M3D-C1 amu): dynamic shear viscosity [kg/(m s)] in the VDE
REAL(r8) :: mu_kick = -1.d0 !< ... in the settle and kick phases (< 0: mu_vde)
REAL(r8) :: mu_tq = -1.d0, mu_cq = -1.d0
REAL(r8) :: mu_bulk_kick = 0.d0, mu_bulk_vde = 0.d0, mu_bulk_tq = -1.d0, mu_bulk_cq = -1.d0 !< Dynamic bulk viscosity [kg/(m s)]
REAL(r8) :: mu_hyper_kick = 0.d0, mu_hyper_vde = 0.d0, mu_hyper_tq = -1.d0, mu_hyper_cq = -1.d0 !< Dynamic hyperviscosity [kg m/s]
REAL(r8) :: mass_scale_kick = 500.d0 !< Plasma ion mass enhancement in the settle and kick phases (core02p2 chain before 2026-12-09: 5000)
REAL(r8) :: mass_scale_vde = 500.d0, mass_scale_tq = -1.d0, mass_scale_cq = -1.d0
REAL(r8) :: kappa_perp_kick = 1.542d22 !< Cross-field thermal conductivity kappa=chi*n [1/(m s)] during the kick
REAL(r8) :: kappa_perp_vde = 1.542d20 !< ... in the settle phase and the VDE
REAL(r8) :: kappa_perp_tq = 3.084d25 !< ... in the thermal quench (M3D-C1: 0.2 normalized)
REAL(r8) :: kappa_perp_cq = -1.d0 !< ... in the current quench
REAL(r8) :: kappa_par = 1.542d26 !< Field-aligned conductivity [1/(m s)], fixed for the whole run (cond_par_ratio = kappa_par/kappa_perp)
!---Per-phase time steps
REAL(r8) :: dt_kick = 1.d-5 !< Kick dt [s] (with dt_adapt_kick: the starting dt, at most dt_max_kick)
REAL(r8) :: dt_max_kick = 1.d-4 !< With dt_adapt_kick: dt cap during the kick [s]
REAL(r8) :: dt_vde = 5.d-4 !< VDE dt [s]: first VDE step on a fresh start, and the cap
REAL(r8) :: dt_tq = 5.d-7 !< Thermal-quench dt [s] (with dt_adapt_tq: the starting dt)
REAL(r8) :: dt_max_tq = -1.d0 !< With dt_adapt_tq: dt cap in the thermal quench [s]; <= 0: dt_cq
REAL(r8) :: dt_cq = 2.5d-4 !< Current-quench dt cap [s]; the CQ starts at the thermal quench's last dt and grows toward it
LOGICAL :: dt_adapt_kick = .FALSE. !< Adaptive dt (mug_dt_control) during the kick; the last kick step ends on the kick end
LOGICAL :: dt_adapt_vde = .FALSE., dt_adapt_tq = .FALSE., dt_adapt_cq = .FALSE. !< Adaptive dt in the VDE / thermal / current quench
INTEGER(i4) :: lin_its_target = 20 !< Adaptive dt: target GMRES iterations per step
INTEGER(i4) :: dt_hist = 5 !< Adaptive dt: steps in the dt/GMRES history
INTEGER(i4) :: dt_grow_steps = 0 !< Without adaptive dt: double dt (up to the phase cap) after this many steps without a retry; 0: off,
  !! except in the current quench, which uses 3 (its dt starts at the thermal-quench dt and must grow to dt_cq)
!---Resistivity, heating, floors
REAL(r8) :: spitzer_T_off = 7.5d0 !< Spitzer temperature offset [eV] (xmhd_2d spitzer_T_off; 7.5 = M3D-C1)
REAL(r8) :: spitzer_fac = 1.d0 !< Factor on the Spitzer coefficient (1 = perpendicular, 0.511 = parallel as M3D-C1)
REAL(r8) :: eta_plate_pol = 6.93d-7 !< Poloidal resistivity [Ohm*m] of the PLATE_* conductors (toroidal: file value)
INTEGER(i4) :: pol_mult_regs(32) = 0 !< Conductor regions whose poloidal resistivity is multiplied by pol_mult (0 = unused)
REAL(r8) :: pol_mult(32) = 1.d0 !< Factors on the poloidal eta of pol_mult_regs
INTEGER(i4) :: gap_regs(32) = 0 !< Non-conductor regions that get the poloidal resistivity eta_gap_pol (F equation only)
REAL(r8) :: eta_gap_pol = -1.d0 !< Poloidal resistivity [Ohm*m] of gap_regs (<= 0: mugtok_td's vacuum fallback); M3D-C1: 1.94e-3
REAL(r8) :: eta_vac_pol = -1.d0 !< Poloidal resistivity [Ohm*m] of the other non-plasma, non-conductor regions (<= 0: fallback)
LOGICAL :: ohmic_heating = .FALSE. !< Ohmic heating eta*J^2 in the temperature equation (creates the J_phi field)
INTEGER(i4) :: ohmic_start_phase = 0 !< With ohmic_heating: heating from this phase on (0 = whole run, 3 = from the thermal quench, as the core02p2 chain)
LOGICAL :: ohmic_eta_implicit = .FALSE. !< eta in the Ohmic heating from the iterate's T (psi and F keep the lagged eta)
REAL(r8) :: T_floor = -1.d0 !< Temperature floor [eV] (xmhd.F90 scheme; <= 0: off)
!---Solver
REAL(r8) :: lin_tol = 1.d-7 !< Absolute GMRES tolerance
REAL(r8) :: lin_rtol = 1.d-14 !< Relative GMRES tolerance (whichever is met first)
REAL(r8) :: nl_tol = 1.d-6 !< Absolute Newton tolerance on |F|
REAL(r8) :: mf_b0 = 1.d-3 !< Relative finite-difference step of the matrix-free Jacobian
INTEGER(i4) :: pre_freq = 1 !< VDE phase: rebuild the preconditioner every pre_freq steps (the other phases rebuild every step)
CHARACTER(LEN=7) :: lu_package = '' !< LU package of the preconditioner ('mumps', 'umfpack', 'super', ...); empty: OFT's default
LOGICAL :: newton_backtrack = .FALSE. !< Backtracking in the Newton solver
LOGICAL :: lu_reduce_pinned = .FALSE. !< Leave the pinned DOFs (diagonal-only rows) out of the LU factorization (exact; mugtok_td lu_reduce_pinned)
NAMELIST/sparc_vde_options/rst_start,nstep_total,plot_only,dt_min_frac, &
  F0_vac,m_i_plasma,n_offset,T_scale,T_offset, &
  t_kick_start,t_kick_dur,t_tq_start,t_tq_dur, &
  visc_kick,visc_vde,visc_tq,visc_cq,visc_bulk_kick,visc_bulk_vde,visc_bulk_tq,visc_bulk_cq, &
  visc_hyper_kick,visc_hyper_vde,visc_hyper_tq,visc_hyper_cq,t_hyper_switch,visc_hyper_switch,mu_hyper_switch, &
  mu_kick,mu_vde,mu_tq,mu_cq,mu_bulk_kick,mu_bulk_vde,mu_bulk_tq,mu_bulk_cq, &
  mu_hyper_kick,mu_hyper_vde,mu_hyper_tq,mu_hyper_cq, &
  mass_scale_kick,mass_scale_vde,mass_scale_tq,mass_scale_cq, &
  kappa_perp_kick,kappa_perp_vde,kappa_perp_tq,kappa_perp_cq,kappa_par, &
  dt_kick,dt_max_kick,dt_vde,dt_tq,dt_max_tq,dt_cq, &
  dt_adapt_kick,dt_adapt_vde,dt_adapt_tq,dt_adapt_cq,lin_its_target,dt_hist,dt_grow_steps, &
  spitzer_T_off,spitzer_fac,eta_plate_pol,pol_mult_regs,pol_mult,gap_regs,eta_gap_pol,eta_vac_pol, &
  ohmic_heating,ohmic_start_phase,ohmic_eta_implicit,T_floor, &
  lin_tol,lin_rtol,nl_tol,mf_b0,pre_freq,lu_package,newton_backtrack,lu_reduce_pinned
!------------------------------------------------------------------------------
! Initialize environment and read options
!------------------------------------------------------------------------------
CALL oft_init
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,sparc_vde_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr>0)CALL oft_abort('Error reading sparc_vde_options (unknown or malformed entry)','sparc_vde',__FILE__)
dyn_visc = (mu_vde > 0.d0)
DO i=2,SIZE(t_hyper_switch)
  IF(t_hyper_switch(i) > 0.d0 .AND. t_hyper_switch(i) <= t_hyper_switch(i-1)) &
    CALL oft_abort('t_hyper_switch: used entries must be > 0, ascending and first','sparc_vde',__FILE__)
END DO
IF(dyn_visc .AND. (mu_kick < 0.d0)) mu_kick = mu_vde
!------------------------------------------------------------------------------
! Mesh and Lagrange space at the equilibrium's element order
!------------------------------------------------------------------------------
CALL multigrid_construct_surf(mg_mesh)
filename_eq = mesh_filename
IF(TRIM(filename_eq)=='none')CALL oft_abort('No mesh/equilibrium file in "native_mesh_options"','sparc_vde',__FILE__)
CALL hdf5_read(order,TRIM(filename_eq),"tokamaker/FE_ORDER",success)
IF(.NOT.success)CALL oft_abort('No "tokamaker/FE_ORDER" in the equilibrium file','sparc_vde',__FILE__)
WRITE(*,'(A,I2)')' Element order (tokamaker/FE_ORDER):',order
CALL oft_lag_setup(mg_mesh,order,ML_blag_obj=ML_blagrange,minlev=-1)
IF(.NOT.oft_2D_lagrange_cast(blagrange,ML_blagrange%current_level))CALL oft_abort("Invalid lagrange FE object","sparc_vde",__FILE__)
!------------------------------------------------------------------------------
! Device (coils, conductors) and equilibrium from the TokaMaker file
!------------------------------------------------------------------------------
CALL hdf5_field_get_sizes(TRIM(filename_eq),"tokamaker/PSI",ndims,dim_sizes)
IF(dim_sizes(1) /= blagrange%ne)CALL oft_abort('tokamaker/PSI size does not match the FE_ORDER Lagrange space','sparc_vde',__FILE__)
ALLOCATE(psi_eq(dim_sizes(1)))
CALL hdf5_read(psi_eq,TRIM(filename_eq),"tokamaker/PSI",success)
CALL hdf5_get_group_members(TRIM(filename_eq),"tokamaker/coil_dict",coil_names)
CALL hdf5_get_group_members(TRIM(filename_eq),"tokamaker/cond_dict",cond_names)
CALL machine%setup(ML_blagrange)
machine%save_visit = .FALSE.
! coil_id/cond_id are 0-based indices into "tokamaker/coil_currents" and fix the ordering
machine%ncoil_regs = SIZE(coil_names)
machine%ncoils = machine%ncoil_regs
ALLOCATE(machine%coil_regions(machine%ncoil_regs), coil_nturns_file(machine%ncoil_regs))
DO i=1,SIZE(coil_names)
  CALL hdf5_read(coil_id_tmp,TRIM(filename_eq),"tokamaker/coil_dict/"//TRIM(coil_names(i))//"/coil_id",success)
  CALL hdf5_read(reg_id_tmp,TRIM(filename_eq),"tokamaker/coil_dict/"//TRIM(coil_names(i))//"/reg_id",success)
  CALL hdf5_read(nturns_tmp,TRIM(filename_eq),"tokamaker/coil_dict/"//TRIM(coil_names(i))//"/nturns",success)
  machine%coil_regions(coil_id_tmp+1)%id = reg_id_tmp
  coil_nturns_file(coil_id_tmp+1) = nturns_tmp
END DO
machine%ncond_regs = SIZE(cond_names)
ALLOCATE(machine%cond_regions(machine%ncond_regs))
DO i=1,SIZE(cond_names)
  CALL hdf5_read(cond_id_tmp,TRIM(filename_eq),"tokamaker/cond_dict/"//TRIM(cond_names(i))//"/cond_id",success)
  CALL hdf5_read(reg_id_tmp,TRIM(filename_eq),"tokamaker/cond_dict/"//TRIM(cond_names(i))//"/reg_id",success)
  CALL hdf5_read(eta_tmp,TRIM(filename_eq),"tokamaker/cond_dict/"//TRIM(cond_names(i))//"/eta",success)
  machine%cond_regions(cond_id_tmp+1)%id = reg_id_tmp
  machine%cond_regions(cond_id_tmp+1)%eta = eta_tmp/mu0
END DO
CALL gs_setup_walls(machine)
ALLOCATE(machine%coil_nturns(machine%fe_rep%mesh%nreg,machine%ncoils))
machine%coil_nturns = 0.d0
DO i=1,machine%ncoils
  machine%coil_nturns(machine%coil_regions(i)%id,i) = coil_nturns_file(i)
END DO
machine%free = .TRUE.
CALL machine%init()
CALL compute_bcmat(machine)
ALLOCATE(machine%coil_vcont(machine%ncoils))
machine%coil_vcont = 0.d0
CALL equil%new(machine)
CALL equil%psi%restore_local(psi_eq)
CALL gs_update_bounds(equil)
! "pnorm"/"alam" are the (deprecated) TokaMaker names for p_scale/ffp_scale
CALL hdf5_read(equil%p_scale,TRIM(filename_eq),"tokamaker/pnorm",success)
CALL hdf5_read(equil%ffp_scale,TRIM(filename_eq),"tokamaker/alam",success)
tmp_str = 'tokamaker_f.prof'
CALL gs_profile_load(tmp_str,equil%I)
tmp_str = 'tokamaker_p.prof'
CALL gs_profile_load(tmp_str,equil%P)
equil%I%plasma_bounds = equil%plasma_bounds
equil%P%plasma_bounds = equil%plasma_bounds
equil%vcontrol_val = 0.d0
ALLOCATE(equil%coil_currs(machine%ncoil_regs))
CALL hdf5_read(equil%coil_currs,TRIM(filename_eq),"tokamaker/coil_currents",success)
equil%coil_currs = equil%coil_currs*mu0
equil%mode = 0
equil%I%f_offset = ABS(F0_vac)
equil%device => machine
WRITE(*,'(A,ES12.4,A)')' Vacuum F0 = R*B_phi (F0_vac) =',ABS(F0_vac),' T m'
!------------------------------------------------------------------------------
! Resistivity by region: TokaMaker conductor values, PLATE_* poloidal eta, pol_mult, gaps, vacuum
!------------------------------------------------------------------------------
ALLOCATE(eta_reg(machine%mesh%nreg,2))
eta_reg = -1.d0
DO i=1,machine%ncond_regs
  eta_reg(machine%cond_regions(i)%id,:) = machine%cond_regions(i)%eta
END DO
DO i=1,SIZE(cond_names)
  IF(INDEX(TRIM(cond_names(i)),'PLATE_')/=1)CYCLE
  CALL hdf5_read(reg_id_tmp,TRIM(filename_eq),"tokamaker/cond_dict/"//TRIM(cond_names(i))//"/reg_id",success)
  eta_reg(reg_id_tmp,1) = eta_plate_pol/mu0
  WRITE(*,'(2A,I4,2(A,ES12.4))')' ',TRIM(cond_names(i)),reg_id_tmp, &
    '  eta_pol [Ohm*m] = ',eta_reg(reg_id_tmp,1)*mu0,'  eta_tor [Ohm*m] = ',eta_reg(reg_id_tmp,2)*mu0
END DO
DO i=1,SIZE(pol_mult_regs)
  IF(pol_mult_regs(i) <= 1 .OR. pol_mult_regs(i) > machine%mesh%nreg)CYCLE
  IF(eta_reg(pol_mult_regs(i),1) <= 0.d0) CALL oft_abort('pol_mult_regs lists a non-conductor region','sparc_vde',__FILE__)
  eta_reg(pol_mult_regs(i),1) = eta_reg(pol_mult_regs(i),1)*pol_mult(i)
  WRITE(*,'(A,I4,A,ES10.3,A,ES12.4,A)')' Region',pol_mult_regs(i),': poloidal eta x',pol_mult(i),' =',eta_reg(pol_mult_regs(i),1)*mu0,' Ohm*m'
END DO
IF(eta_gap_pol > 0.d0)THEN
  DO i=1,SIZE(gap_regs)
    IF(gap_regs(i) <= 1 .OR. gap_regs(i) > machine%mesh%nreg)CYCLE
    IF(eta_reg(gap_regs(i),1) > 0.d0) CALL oft_abort('gap_regs lists a conductor region','sparc_vde',__FILE__)
    eta_reg(gap_regs(i),1) = eta_gap_pol/mu0
    WRITE(*,'(A,I4,A,ES12.4,A)')' Gap region',gap_regs(i),': poloidal eta =',eta_gap_pol,' Ohm*m (toroidal: vacuum)'
  END DO
END IF
IF(eta_vac_pol > 0.d0)THEN
  DO i=2,machine%mesh%nreg
    IF(eta_reg(i,1) <= 0.d0) eta_reg(i,1) = eta_vac_pol/mu0
  END DO
END IF
!------------------------------------------------------------------------------
! MUG setup: region 1 (the plasma) as compressible MHD, the rest by TokaMaker
!------------------------------------------------------------------------------
ALLOCATE(mhd_flag(machine%mesh%nreg))
mhd_flag = .FALSE.
mhd_flag(1) = .TRUE.
spitzer_fac_2d = spitzer_fac
spitzer_T_off_2d = spitzer_T_off
b_sim%hyper_visc = ANY([visc_hyper_kick, visc_hyper_vde, visc_hyper_tq, visc_hyper_cq] > 0.d0) .OR. &
  ANY(visc_hyper_switch > 0.d0 .AND. t_hyper_switch > 0.d0) .OR. (dyn_visc .AND. &
  (ANY([mu_hyper_kick, mu_hyper_vde, mu_hyper_tq, mu_hyper_cq] > 0.d0) .OR. ANY(mu_hyper_switch > 0.d0 .AND. t_hyper_switch > 0.d0)))
b_sim%ohmic = ohmic_heating
b_sim%save_rst = .NOT.plot_only ! plot-only: do not overwrite mugtok_00000.rst
b_sim%rst_freq = 1
b_sim%lin_rtol = lin_rtol
b_sim%lu_reduce_pinned = lu_reduce_pinned
CALL b_sim%setup_mhd(equil, dt, lin_tol, nl_tol, mhd_flag, toroidal_flow=.FALSE.)
b_sim%mug%eta = eta_reg
b_sim%mug%D_diff(1) = 1.542d0 ! density diffusivity [m^2/s] in the plasma
b_sim%mug%T_floor = T_floor
b_sim%mug%ohmic_eta_implicit = ohmic_eta_implicit
IF(dyn_visc)THEN
  ALLOCATE(b_sim%mug%mu(machine%mesh%nreg), b_sim%mug%mu_bulk(machine%mesh%nreg))
  b_sim%mug%mu = 0.d0; b_sim%mug%mu_bulk = 0.d0
  IF(b_sim%hyper_visc)THEN
    ALLOCATE(b_sim%mug%mu4(machine%mesh%nreg))
    b_sim%mug%mu4 = 0.d0
  END IF
END IF
b_sim%mfmat%b0 = mf_b0
b_sim%nksolver%backtrack = newton_backtrack
SELECT TYPE(lu_pre => b_sim%lu)
  TYPE IS(oft_lusolver)
    IF(LEN_TRIM(lu_package)>0)lu_pre%package = lu_package
    WRITE(*,'(2A,L2)')' Preconditioner: full LU, package ',TRIM(lu_pre%package),'; pinned DOFs left out:',lu_reduce_pinned
END SELECT
!---Initial n and T from tokamaker_n.prof / tokamaker_t.prof (normalized to 1 on axis); n_scale such that
!   2*k*n*T on axis matches the equilibrium pressure. den_scale = n_scale (restart files store n/den_scale)
tmp_str = 'tokamaker_n.prof'
CALL gs_profile_load(tmp_str,n_prof)
tmp_str = 'tokamaker_t.prof'
CALL gs_profile_load(tmp_str,T_prof)
n_prof%plasma_bounds = equil%plasma_bounds
T_prof%plasma_bounds = equil%plasma_bounds
p_axis_eq = equil%p_scale*equil%P%f(equil%plasma_bounds(2))/mu0
n_scale = (p_axis_eq/(2.d0*elec_charge*(T_offset+T_scale*T_prof%fp(equil%plasma_bounds(2)))) - n_offset) &
  /n_prof%fp(equil%plasma_bounds(2))
b_sim%mug%den_scale = n_scale
CALL mug_set_nT_profiles(b_sim, n_prof, T_prof, n_scale, n_offset, T_scale, T_offset)
CALL xmhd_2d_freeze_eta_temp(b_sim%mug, b_sim%u)
p_axis_nT = 2.d0*elec_charge*(n_offset+n_scale*n_prof%fp(equil%plasma_bounds(2)))*(T_offset+T_scale*T_prof%fp(equil%plasma_bounds(2)))
WRITE(*,'(A,ES14.6,A,ES12.4,A,ES12.4)')' n_scale [m^-3] =',n_scale,'   axis pressure [Pa]: equilibrium',p_axis_eq,'  2knT',p_axis_nT
!---Fixed coil currents (step() overwrites equil%coil_currs, so pass a separate copy)
ALLOCATE(coil_currs_fixed(machine%ncoil_regs))
coil_currs_fixed = equil%coil_currs
dtc%its_target = lin_its_target
dtc%nhist_max = dt_hist
IF(dyn_visc)THEN
  WRITE(*,'(A,4ES11.3)')' Shear mu [kg/(m s)] kick/vde/tq/cq: ',(pval(mu_kick,mu_vde,mu_tq,mu_cq,i),i=1,4)
  WRITE(*,'(A,4ES11.3)')' Bulk mu  [kg/(m s)] kick/vde/tq/cq: ',(pval(mu_bulk_kick,mu_bulk_vde,mu_bulk_tq,mu_bulk_cq,i),i=1,4)
ELSE
  WRITE(*,'(A,4ES11.3)')' Shear viscosity kick/vde/tq/cq: ',(pval(visc_kick,visc_vde,visc_tq,visc_cq,i),i=1,4)
END IF
WRITE(*,'(A,4ES11.3)')' Mass scale       kick/vde/tq/cq: ',(pval(mass_scale_kick,mass_scale_vde,mass_scale_tq,mass_scale_cq,i),i=1,4)
WRITE(*,'(A,4ES11.3)')' kappa_perp       kick/vde/tq/cq: ',(pval(kappa_perp_kick,kappa_perp_vde,kappa_perp_tq,kappa_perp_cq,i),i=1,4)
WRITE(*,'(A,L2,A,L2,A,L2,A,I2,A,ES11.3)')' Dynamic viscosity:',dyn_visc,'  hyperviscosity:',b_sim%hyper_visc, &
  '  Ohmic heating:',ohmic_heating,' from phase',ohmic_start_phase,'  kappa_par:',kappa_par
DO i=1,SIZE(t_hyper_switch)
  IF(t_hyper_switch(i) <= 0.d0)EXIT
  WRITE(*,'(A,ES12.4,A,ES12.4,A,ES12.4)')' VDE hyperviscosity switch at t =',t_hyper_switch(i),' s: nu4 =', &
    visc_hyper_switch(i),'  mu4 =',mu_hyper_switch(i)
END DO
IF(t_tq_start > 0.d0)THEN
  WRITE(*,'(A,ES12.4,A,ES12.4,A)')' Thermal quench from t =',t_tq_start,' s for',t_tq_dur,' s, then the current quench'
ELSE
  WRITE(*,'(A)')' No thermal quench (t_tq_start <= 0): kick and VDE only'
END IF
!------------------------------------------------------------------------------
! Plot-only mode, restart
!------------------------------------------------------------------------------
IF(plot_only)THEN
  CALL b_sim%plot()
  CALL oft_finalize()
END IF
IF(rst_start > 0)THEN
  CALL b_sim%restart(rst_start, t, dt_rst)
  WRITE(*,'(A,I6,A,ES14.6,A,ES12.4)')' Resuming from restart file ',rst_start,'  t = ',t,'  dt = ',dt_rst
END IF
!------------------------------------------------------------------------------
! Time loop
!------------------------------------------------------------------------------
DO i=rst_start+1,nstep_total
  !---Phase from the simulation time (the last adaptive kick step ends exactly on the kick end:
  !   a relative tolerance keeps round-off in t from adding a sliver step)
  IF(t < t_kick_start)THEN
    phase = 0
  ELSE IF(t < t_kick_start+t_kick_dur-MERGE(1.d-9*t_kick_dur,0.d0,dt_adapt_kick))THEN
    phase = 1
  ELSE IF((t_tq_start <= 0.d0) .OR. (t < t_tq_start*(1.d0-1.d-12)))THEN
    phase = 2
  ELSE IF(t < t_tq_start+t_tq_dur)THEN
    phase = 3
  ELSE
    phase = 4
  END IF
  nsw = 0
  IF(phase >= 2) nsw = COUNT(t_hyper_switch > 0.d0 .AND. t >= t_hyper_switch*(1.d0-1.d-12))
  !---Hyperviscosity switch within a phase: new coefficients and preconditioner, dt and controller kept
  IF(phase == phase_prev .AND. nsw /= nsw_prev)THEN
    CALL set_phase_coefs(phase)
    nsw_prev = nsw
    b_sim%pre_force_update = .TRUE.
    WRITE(*,'(A,ES12.4,A,ES12.4)')' Hyperviscosity switch at t =',t,': nu4(1) =',b_sim%mug%nu4(1)
  END IF
  !---Phase entry: coefficients, dt, controller. Within a phase dt is left as step() returns it (retries)
  IF(phase /= phase_prev)THEN
    CALL set_phase_coefs(phase)
    IF(phase_prev == 1) dt_kick_last = dt
    SELECT CASE(phase)
    CASE(0) ! settle
      dt = 1.d-6
      dt_grow_cap = dt
      b_sim%pre_freq = 1
      dt_adapt_on = .FALSE.
    CASE(1) ! kick
      dt = dt_kick
      IF(dt_adapt_kick) dt = MIN(dt, dt_max_kick)
      dt_grow_cap = dt_kick
      dtc%dt_max = dt_max_kick
      b_sim%pre_freq = 1
      dt_adapt_on = dt_adapt_kick
    CASE(2) ! VDE
      dt = dt_vde
      IF((dt_adapt_kick .OR. dt_adapt_vde) .AND. phase_prev == 1) dt = dt_kick_last ! adaptive: ramp on from the kick's last dt
      dt_grow_cap = dt_vde
      dtc%dt_max = dt_vde
      b_sim%pre_freq = pre_freq
      dt_adapt_on = dt_adapt_vde
    CASE(3) ! thermal quench
      dt = dt_tq
      dt_grow_cap = dt_tq
      dtc%dt_max = MERGE(dt_max_tq, dt_cq, dt_max_tq > 0.d0)
      b_sim%pre_freq = 1
      dt_adapt_on = dt_adapt_tq
    CASE(4) ! current quench
      dt = MIN(dt, dt_cq)
      dt_grow_cap = dt_cq
      dtc%dt_max = dt_cq
      b_sim%pre_freq = 1
      dt_adapt_on = dt_adapt_cq
    END SELECT
    IF(phase_prev < 0 .AND. rst_start > 0) dt = dt_rst ! resuming: keep the restart file's dt
    dt_stop_ref = dt
    phase_prev = phase
    nsw_prev = nsw
    n_clean = 0
    CALL dtc%reset()
    b_sim%pre_force_update = .TRUE. ! coefficients changed: rebuild the preconditioner
    WRITE(*,'(A,I2,A,ES12.4,A,ES12.4,A,ES12.4)')' Entering phase',phase,' at t =',t,': kappa_perp =', &
      b_sim%mug%kappa(1),', dt =',dt
  END IF
  !---Adaptive kick: never step past the kick end; split a last step that would leave a sliver
  dt_clipped = .FALSE.
  IF(phase == 1 .AND. dt_adapt_kick)THEN
    dt_clipped = (dt >= t_kick_start+t_kick_dur-t) .OR. (t_kick_start+t_kick_dur-t < 1.5d0*dt)
    IF(dt >= t_kick_start+t_kick_dur-t)THEN
      dt = t_kick_start+t_kick_dur-t
    ELSE IF(t_kick_start+t_kick_dur-t < 1.5d0*dt)THEN
      dt = 0.5d0*(t_kick_start+t_kick_dur-t)
    END IF
  END IF
  WRITE(*,*)"Step: ",i,"  t = ",t,"  kick_phase = ",phase,"  kappa(1) = ",b_sim%mug%kappa(1), &
    "  kappa_par = ",b_sim%mug%kappa(1)*b_sim%mug%cond_par_ratio, &
    "  mass_scale = ",b_sim%mug%m_i(1)/m_i_plasma,"  evolve_pressure = ",b_sim%mug%evolve_pressure
  IF(dyn_visc)THEN
    IF(ALLOCATED(b_sim%mug%mu4))THEN
      WRITE(*,*)"  mu(1) = ",b_sim%mug%mu(1),"  mu_bulk(1) = ",b_sim%mug%mu_bulk(1),"  mu4(1) = ",b_sim%mug%mu4(1)
    ELSE
      WRITE(*,*)"  mu(1) = ",b_sim%mug%mu(1),"  mu_bulk(1) = ",b_sim%mug%mu_bulk(1)
    END IF
  ELSE
    WRITE(*,*)"  nu(1) = ",b_sim%mug%nu(1),"  nu_bulk(1) = ",b_sim%mug%nu_bulk(1),"  nu4(1) = ",b_sim%mug%nu4(1)
  END IF
  WRITE(*,*)"opoint: ",b_sim%tkmr%gs_equil%o_point
  WRITE(*,*)"diverted: ",b_sim%tkmr%gs_equil%diverted
  CALL b_sim%step(coil_currs_fixed, t, dt, nl_its, l_its, nretry)
  IF(nretry < 0)THEN ! every Newton attempt failed: time and solution unchanged (no restart written for this step)
    WRITE(*,'(A,ES14.6,A,ES12.4,A,I7)')' Stopping: all Newton attempts failed at t = ',t,' (dt =',dt,') at step ',i
    EXIT
  END IF
  IF(dt_min_frac > 0.d0 .AND. dt < dt_min_frac*dt_stop_ref*(1.d0-1.d-8) .AND. .NOT.(dt_clipped .AND. nretry == 0))THEN
    WRITE(*,'(A,ES12.4,A,ES12.4,A,I2,A,I7)')' Stopping: dt = ',dt,' is below dt_min_frac*(dt at phase entry) = ', &
      dt_min_frac*dt_stop_ref,' (phase',phase,') at step ',i
    EXIT
  END IF
  !---Next dt: adaptive controller, or (without it) doubling back toward the phase cap after clean steps
  IF(nretry == 0)THEN
    n_clean = n_clean + 1
  ELSE
    n_clean = 0
  END IF
  n_grow = dt_grow_steps
  IF(phase == 4 .AND. n_grow <= 0) n_grow = 3
  IF(dt_adapt_on)THEN
    dt = dtc%next_dt(dt, l_its, nretry, b_sim%pre_rebuilt)
    WRITE(*,'(A,ES11.4)')'  dt_next =',dt
  ELSE IF(phase /= 3 .AND. n_grow > 0 .AND. n_clean >= n_grow .AND. dt < dt_grow_cap*(1.d0-1.d-8))THEN
    dt = MIN(2.d0*dt, dt_grow_cap)
    n_clean = 0
    WRITE(*,'(A,ES12.4,A,I4,A)')' dt grown to ',dt,' after ',n_grow,' clean steps'
  END IF
END DO
CALL b_sim%plot()
CALL oft_finalize()
CONTAINS
!---------------------------------------------------------------------------
!> Per-phase value: phases 0-1 the kick value, 2 the VDE value, 3 the TQ value (< 0: VDE), 4 the CQ value
!! (< 0: as phase 3)
!---------------------------------------------------------------------------
REAL(r8) FUNCTION pval(v_kick, v_vde, v_tq, v_cq, ph)
REAL(r8), INTENT(in) :: v_kick, v_vde, v_tq, v_cq
INTEGER(i4), INTENT(in) :: ph
SELECT CASE(ph)
CASE(0,1)
  pval = v_kick
CASE(2)
  pval = v_vde
CASE(3)
  pval = MERGE(v_tq, v_vde, v_tq >= 0.d0)
CASE DEFAULT
  IF(v_cq >= 0.d0)THEN
    pval = v_cq
  ELSE
    pval = MERGE(v_tq, v_vde, v_tq >= 0.d0)
  END IF
END SELECT
END FUNCTION pval
!---------------------------------------------------------------------------
!> Set the plasma (region 1) coefficients of phase ph: viscosities (kinematic, or dynamic with mu_vde > 0),
!! ion mass, kappa_perp (the settle phase uses the VDE value), kappa_par fixed, pressure-conserving density
!! diffusion after the kick, Ohmic heating from ohmic_start_phase
!---------------------------------------------------------------------------
SUBROUTINE set_phase_coefs(ph)
INTEGER(i4), INTENT(in) :: ph
b_sim%mug%nu(1) = pval(visc_kick, visc_vde, visc_tq, visc_cq, ph)
b_sim%mug%nu_bulk(1) = pval(visc_bulk_kick, visc_bulk_vde, visc_bulk_tq, visc_bulk_cq, ph)
b_sim%mug%nu4(1) = pval(visc_hyper_kick, hyp_vde(visc_hyper_vde, visc_hyper_switch), visc_hyper_tq, visc_hyper_cq, ph)
IF(dyn_visc)THEN
  b_sim%mug%mu(1) = pval(mu_kick, mu_vde, mu_tq, mu_cq, ph)
  b_sim%mug%mu_bulk(1) = pval(mu_bulk_kick, mu_bulk_vde, mu_bulk_tq, mu_bulk_cq, ph)
  IF(ALLOCATED(b_sim%mug%mu4)) b_sim%mug%mu4(1) = pval(mu_hyper_kick, hyp_vde(mu_hyper_vde, mu_hyper_switch), &
    mu_hyper_tq, mu_hyper_cq, ph)
END IF
b_sim%mug%m_i(1) = m_i_plasma*pval(mass_scale_kick, mass_scale_vde, mass_scale_tq, mass_scale_cq, ph)
IF(ph == 0)THEN
  b_sim%mug%kappa(1) = kappa_perp_vde
ELSE
  b_sim%mug%kappa(1) = pval(kappa_perp_kick, kappa_perp_vde, kappa_perp_tq, kappa_perp_cq, ph)
END IF
b_sim%mug%cond_par_ratio = kappa_par/b_sim%mug%kappa(1)
b_sim%mug%evolve_pressure = (ph >= 2)
b_sim%mug%ohmic = ohmic_heating .AND. (ph >= ohmic_start_phase)
END SUBROUTINE set_phase_coefs
!---------------------------------------------------------------------------
!> VDE hyperviscosity with the nsw switches in effect (the TQ/CQ fall back to it)
!---------------------------------------------------------------------------
REAL(r8) FUNCTION hyp_vde(v_vde, v_switch)
REAL(r8), INTENT(in) :: v_vde, v_switch(:)
hyp_vde = v_vde
IF(nsw > 0) hyp_vde = v_switch(nsw)
END FUNCTION hyp_vde
END PROGRAM sparc_vde
