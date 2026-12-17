! sparc_vde: SPARC 2D hot VDE with MUG (oft_mugtok_td), from the equilibrium (or a restart) through the
! kappa_perp kick, the VDE, a second thermal quench and the current quench, in one run:
!   phase 0  settle     t < t_kick_start: dt 1e-6, kick viscosity/mass, VDE kappa_perp
!   phase 1  kick       t_kick_start <= t < t_kick_start + t_kick_dur: kappa_perp_kick
!   phase 2  VDE        until the thermal quench starts (at t_tq_start, or when the magnetic axis reaches z_tq)
!   phase 3  TQ         for t_tq_dur from the TQ start: kappa_perp_tq, short steps
!   phase 4  CQ         afterwards
! Per-phase options are named <quantity>_kick, _vde, _tq, _cq; a _tq or _cq value < 0 (the default)
! means "same as the previous phase" (tq -> vde, cq -> tq), so a run that does not set them keeps the VDE
! values through the quench. Within the VDE the hyperviscosity can be raised at given times (t_hyper_switch) or
! axis heights (z_hyper_switch). Steps are shortened to end exactly on time-triggered events (kick end, switch
! times, TQ start and end); axis triggers act at the start of the first step after the axis passes the height.
! Coils are fixed at the equilibrium values; v_phi is pinned to 0.
! Options: group &sparc_vde_options in oft.in (an unknown entry aborts).
#include "local.h"
PROGRAM sparc_vde
USE oft_base
USE multigrid, ONLY: multigrid_mesh
USE mhd_utils, ONLY: proton_mass, mu0
USE oft_gs, ONLY: gs_equil, gs_factory
USE fem_base, ONLY: oft_ml_fem_type
USE oft_lu, ONLY: oft_lusolver
USE mugtok_td
USE mug_dt_control, ONLY: mug_dt_controller
USE mug_driver_init, ONLY: mug_load_tokamaker, mug_eta_regions, mug_init_nT, mug_axis_z
USE xmhd_2d, ONLY: spitzer_fac_2d => spitzer_fac, spitzer_T_off_2d => spitzer_T_off
IMPLICIT NONE
INTEGER(i4) :: io_unit, ierr, i, k
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_ml_fem_type), TARGET :: ML_blagrange
TYPE(gs_equil), TARGET :: equil
TYPE(gs_factory), TARGET :: machine
TYPE(oft_mugtok_td) :: b_sim
TYPE(mug_dt_controller) :: dtc !< Adaptive dt controller (mug_dt_control)
INTEGER(i4) :: nl_its, l_its, nretry
REAL(r8), ALLOCATABLE, DIMENSION(:) :: coil_currs_fixed
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: eta_reg !< Resistivity [in-plane, out-of-plane] by region, in units of mu0
LOGICAL, ALLOCATABLE, DIMENSION(:) :: mhd_flag
CHARACTER(LEN=80), ALLOCATABLE, DIMENSION(:) :: cond_names
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: cond_reg
REAL(r8) :: n_scale
!---Time stepping state
REAL(r8) :: t = 0.d0, dt = 1.d-6
REAL(r8) :: dt_rst = -1.d0 !< dt read from the restart file
INTEGER(i4) :: phase = -1, phase_prev = -1 !< Current/previous phase (0 settle, 1 kick, 2 VDE, 3 TQ, 4 CQ)
REAL(r8) :: dt_stop_ref = 0.d0 !< dt at entry to the current phase: reference for the dt_min_frac stop
REAL(r8) :: dt_grow_cap = 0.d0 !< Largest dt the non-adaptive dt recovery (dt_grow_steps) grows back to in this phase
REAL(r8) :: dt_kick_last = 0.d0 !< dt in use when the kick ends (with dt_adapt_kick: first VDE dt)
LOGICAL :: dt_clipped = .FALSE. !< This step's dt was shortened to end on a time-triggered event
REAL(r8) :: dt_req = 0.d0 !< dt before the event clipping (restored after a clean clipped step)
REAL(r8) :: t_ev !< Next time-triggered event
REAL(r8) :: z_ax !< Magnetic-axis height [m]
LOGICAL :: tq_on = .FALSE. !< The thermal quench has started
REAL(r8) :: t_tq_begin = -1.d0 !< Time the thermal quench started [s]
LOGICAL :: sw_on(4) = .FALSE. !< Hyperviscosity switches reached (latched)
LOGICAL :: dt_adapt_on = .FALSE. !< Adaptive dt active in the current phase
LOGICAL :: dyn_visc = .FALSE. !< Dynamic viscosity (mu_vde > 0)
INTEGER(i4) :: n_clean = 0, n_grow
INTEGER(i4) :: nsw = 0, nsw_prev = -1 !< Highest hyperviscosity switch in effect (now / at the last coefficient update)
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
REAL(r8) :: t_tq_start = -1.d0 !< Start of the second thermal quench [s] (> 0: time trigger; on a restart after an axis-triggered TQ, set
  !! it to the TQ start time the run printed)
REAL(r8) :: z_tq = -1.d0 !< With t_tq_start <= 0: start the thermal quench when the magnetic-axis height reaches z_tq [m]
  !! (upward VDE; core02p2 chain: 0.525). Both <= 0: no quench (the VDE runs to the end)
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
REAL(r8) :: t_hyper_switch(4) = 0.d0 !< VDE hyperviscosity switches: switch k is reached at t >= t_hyper_switch(k) [s] or, if that is 0, when
  !! the axis height reaches z_hyper_switch(k) [m]; from then the VDE value is visc_hyper_switch(k) (mu_hyper_switch(k) with
  !! dynamic viscosity). Used entries first, in order; 0 = unused. core02p2 chain: Z 0.15 m (2e-2), Z 0.50 m (2.0)
REAL(r8) :: z_hyper_switch(4) = 0.d0 !< Axis-height triggers of the switches [m] (used where t_hyper_switch(k) is 0)
REAL(r8) :: visc_hyper_switch(4) = 0.d0 !< Kinematic nu4 [m^4/s] from switch k
REAL(r8) :: mu_hyper_switch(4) = 0.d0 !< Dynamic hyperviscosity [kg m/s] from switch k (with mu_vde > 0)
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
LOGICAL :: dt_adapt_kick = .TRUE. !< Adaptive dt (mug_dt_control) during the kick, from dt_kick up to dt_max_kick; the last kick step ends on the
  !! kick end. .FALSE.: fixed dt_kick (the core02p2 chain before 2026-12-10)
LOGICAL :: dt_adapt_vde = .FALSE., dt_adapt_tq = .FALSE., dt_adapt_cq = .FALSE. !< Adaptive dt in the VDE / thermal / current quench
INTEGER(i4) :: lin_its_target = 20 !< Adaptive dt: target GMRES iterations per step
INTEGER(i4) :: dt_hist = 5 !< Adaptive dt: steps in the dt/GMRES history
INTEGER(i4) :: dt_grow_steps = 0 !< Without adaptive dt: double dt (up to the phase cap) after this many steps without a retry; 0: off,
  !! except in the current quench, which uses 3 (its dt starts at the thermal-quench dt and must grow to dt_cq)
!---Resistivity, heating, floors
REAL(r8) :: spitzer_T_off = 7.5d0 !< Spitzer temperature offset [eV] (xmhd_2d spitzer_T_off; 7.5 = M3D-C1)
REAL(r8) :: spitzer_fac = 1.d0 !< Factor on the Spitzer coefficient (1 = perpendicular, 0.511 = parallel as M3D-C1) in the settle, kick and VDE phases
REAL(r8) :: spitzer_fac_tq = -1.d0, spitzer_fac_cq = -1.d0 !< ... in the thermal / current quench (< 0: previous phase; the core02p2 chain: 1 in the VDE, 0.511 from the TQ)
REAL(r8) :: eta_plate_pol = 6.93d-7 !< Poloidal resistivity [Ohm*m] of the PLATE_* conductors (toroidal: file value)
INTEGER(i4) :: pol_mult_regs(32) = 0 !< Conductor regions whose poloidal resistivity is multiplied by pol_mult (0 = unused)
REAL(r8) :: pol_mult(32) = 1.d0 !< Factors on the poloidal eta of pol_mult_regs
INTEGER(i4) :: gap_regs(32) = 0 !< Non-conductor regions that get the poloidal resistivity eta_gap_pol (F equation only)
REAL(r8) :: eta_gap_pol = -1.d0 !< Poloidal resistivity [Ohm*m] of gap_regs (<= 0: mugtok_td's vacuum fallback); M3D-C1: 1.94e-3
REAL(r8) :: eta_gap_pol_tq = -1.d0, eta_gap_pol_cq = -1.d0 !< ... in the thermal / current quench (< 0: previous phase); the core02p2 chain switched
  !! gap eta on before the TQ. Needs gap_regs; the value is set at every phase entry (and on restart)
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
CHARACTER(LEN=9) :: lu_package = '' !< LU package of the preconditioner ('mumps', 'strumpack', 'mkl', 'umfpack', ...); empty: OFT's default (mkl > umfpack > mumps > ... > strumpack)
CHARACTER(LEN=4) :: lu_compression = '' !< STRUMPACK only: compression of the factors ('blr', 'hss'; empty = none)
REAL(r8) :: lu_comp_rel_tol = -1.d0 !< STRUMPACK only: relative compression tolerance (<= 0: STRUMPACK default)
LOGICAL :: lu_verbose = .FALSE. !< STRUMPACK only: print its factorization/solve statistics and timing breakdown
LOGICAL :: newton_backtrack = .FALSE. !< Backtracking in the Newton solver
LOGICAL :: free_F_boundary = .FALSE. !< Natural (no-current) condition for F = R B_phi on the outer mesh boundary, which conserves the
  !! domain's toroidal flux, instead of the default fixed F (fixed TF current, M3D-C1 iconst_bz = 1); core02p2 chain stages 0-2: free
CHARACTER(LEN=OFT_PATH_SLEN) :: lu_dump_file = '' !< With lu_reduce_pinned: write the first reduced LU matrix to this Matrix Market file (benchmarks)
REAL(r8) :: vel_scale = 1.d0 !< Velocity scale [m/s] of the solver unknowns (xmhd_2d vel_scale, as 3D xmhd.F90's): v/vel_scale is solved for, so the momentum rows weigh 1/vel_scale in the absolute nl_tol; restarts and plots stay in m/s; 1 = off
LOGICAL :: lu_symm_pattern = .TRUE. !< With lu_reduce_pinned and lu_package = 'strumpack' (ignored otherwise): pad the reduced LU matrix to a symmetric pattern, so STRUMPACK skips re-symmetrizing it on every refactorization (mugtok_td lu_symm_pattern; exact)
INTEGER(i4) :: nl_noise_test = 0 !< DIAGNOSTIC: test the Newton residual for roundoff noise after each of the first nl_noise_test converged steps (mugtok_td nl_noise_test); 0 = off
LOGICAL :: lu_reduce_pinned = .TRUE. !< Leave the pinned DOFs (diagonal-only rows) out of the LU factorization (exact; mugtok_td lu_reduce_pinned; 2.2x faster factorization, half the memory on SPARC)
LOGICAL :: lu_matching = .FALSE. !< lu_package = 'strumpack': MC64 matching + scaling (.FALSE.: skipped, saves ~2.6 s serial per refactorization on SPARC; pivoting only within fronts. EXPERIMENTAL, check GMRES counts on hard states)
NAMELIST/sparc_vde_options/rst_start,nstep_total,plot_only,dt_min_frac, &
  F0_vac,m_i_plasma,n_offset,T_scale,T_offset, &
  t_kick_start,t_kick_dur,t_tq_start,z_tq,t_tq_dur, &
  visc_kick,visc_vde,visc_tq,visc_cq,visc_bulk_kick,visc_bulk_vde,visc_bulk_tq,visc_bulk_cq, &
  visc_hyper_kick,visc_hyper_vde,visc_hyper_tq,visc_hyper_cq,t_hyper_switch,z_hyper_switch,visc_hyper_switch,mu_hyper_switch, &
  mu_kick,mu_vde,mu_tq,mu_cq,mu_bulk_kick,mu_bulk_vde,mu_bulk_tq,mu_bulk_cq, &
  mu_hyper_kick,mu_hyper_vde,mu_hyper_tq,mu_hyper_cq, &
  mass_scale_kick,mass_scale_vde,mass_scale_tq,mass_scale_cq, &
  kappa_perp_kick,kappa_perp_vde,kappa_perp_tq,kappa_perp_cq,kappa_par, &
  dt_kick,dt_max_kick,dt_vde,dt_tq,dt_max_tq,dt_cq, &
  dt_adapt_kick,dt_adapt_vde,dt_adapt_tq,dt_adapt_cq,lin_its_target,dt_hist,dt_grow_steps, &
  spitzer_T_off,spitzer_fac,spitzer_fac_tq,spitzer_fac_cq,eta_plate_pol,pol_mult_regs,pol_mult,gap_regs,eta_gap_pol,eta_gap_pol_tq,eta_gap_pol_cq,eta_vac_pol, &
  ohmic_heating,ohmic_start_phase,ohmic_eta_implicit,T_floor, &
  lin_tol,lin_rtol,nl_tol,mf_b0,pre_freq,lu_package,lu_compression,lu_comp_rel_tol,lu_verbose,newton_backtrack,lu_reduce_pinned,lu_symm_pattern,lu_matching,free_F_boundary,vel_scale,lu_dump_file, &
  nl_noise_test
!------------------------------------------------------------------------------
! Initialize environment and read options
!------------------------------------------------------------------------------
CALL oft_init
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,sparc_vde_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr>0)CALL oft_abort('Error reading sparc_vde_options (unknown or malformed entry)','sparc_vde',__FILE__)
dyn_visc = (mu_vde > 0.d0)
DO i=1,SIZE(t_hyper_switch)
  IF((t_hyper_switch(i) > 0.d0) .AND. (z_hyper_switch(i) > 0.d0)) &
    CALL oft_abort('hyperviscosity switch with both t_hyper_switch and z_hyper_switch set','sparc_vde',__FILE__)
  IF(i > 1)THEN
    IF(sw_used(i) .AND. .NOT.sw_used(i-1)) &
      CALL oft_abort('hyperviscosity switches: used entries must come first','sparc_vde',__FILE__)
  END IF
END DO
IF(dyn_visc .AND. (mu_kick < 0.d0)) mu_kick = mu_vde
!------------------------------------------------------------------------------
! Mesh, device, equilibrium, resistivity by region (PLATE_* conductors: poloidal eta_plate_pol)
!------------------------------------------------------------------------------
CALL mug_load_tokamaker(mg_mesh, ML_blagrange, machine, equil, F0_vac, cond_names, cond_reg)
CALL mug_eta_regions(machine, cond_names, cond_reg, eta_reg, pol_mult_regs, pol_mult, gap_regs, eta_gap_pol, &
  eta_vac_pol, 'PLATE_', eta_plate_pol)
!------------------------------------------------------------------------------
! MUG setup: region 1 (the plasma) as compressible MHD, the rest by TokaMaker
!------------------------------------------------------------------------------
ALLOCATE(mhd_flag(machine%mesh%nreg))
mhd_flag = .FALSE.
mhd_flag(1) = .TRUE.
spitzer_fac_2d = spitzer_fac
spitzer_T_off_2d = spitzer_T_off
b_sim%hyper_visc = ANY([visc_hyper_kick, visc_hyper_vde, visc_hyper_tq, visc_hyper_cq] > 0.d0) .OR. &
  ANY(visc_hyper_switch > 0.d0 .AND. [(sw_used(k),k=1,4)]) .OR. (dyn_visc .AND. &
  (ANY([mu_hyper_kick, mu_hyper_vde, mu_hyper_tq, mu_hyper_cq] > 0.d0) .OR. ANY(mu_hyper_switch > 0.d0 .AND. [(sw_used(k),k=1,4)])))
b_sim%ohmic = ohmic_heating
b_sim%save_rst = .NOT.plot_only ! plot-only: do not overwrite mugtok_00000.rst
b_sim%rst_freq = 1
b_sim%lin_rtol = lin_rtol
b_sim%lu_reduce_pinned = lu_reduce_pinned
b_sim%lu_symm_pattern = lu_symm_pattern .AND. (TRIM(lu_package)=='strumpack') ! MUMPS gains nothing from the padding
b_sim%nl_noise_test = nl_noise_test
b_sim%lu_dump_file = lu_dump_file
CALL b_sim%setup_mhd(equil, dt, lin_tol, nl_tol, mhd_flag, toroidal_flow=.FALSE.)
b_sim%mug%eta = eta_reg
IF(vel_scale <= 0.d0)CALL oft_abort('vel_scale must be > 0','sparc_vde',__FILE__)
b_sim%mug%vel_scale = vel_scale
IF(free_F_boundary) b_sim%mug%by_bc = .FALSE. ! natural F condition on the outer boundary (setup pins F there)
WRITE(*,'(A,L2)')' F = R B_phi free on the outer boundary (free_F_boundary):',free_F_boundary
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
#ifdef HAVE_STRUMPACK
    IF(TRIM(lu_compression)=='blr') lu_pre%strumpack_struct%comp_type = 2
    IF(TRIM(lu_compression)=='hss') lu_pre%strumpack_struct%comp_type = 1
    IF(lu_comp_rel_tol > 0.d0) lu_pre%strumpack_struct%comp_rel_tol = lu_comp_rel_tol
    lu_pre%strumpack_struct%verbose = lu_verbose
    lu_pre%strumpack_struct%matching = lu_matching
#else
    IF(LEN_TRIM(lu_compression)>0) CALL oft_abort('lu_compression needs OFT built with STRUMPACK','driver',__FILE__)
#endif
    WRITE(*,'(2A,L2,A,L2,A,L2)')' Preconditioner: full LU, package ',TRIM(lu_pre%package),'; pinned DOFs left out:',lu_reduce_pinned, &
      '; symmetric pattern:',b_sim%lu_symm_pattern,'; STRUMPACK matching:',lu_matching
END SELECT
!---Initial n and T (n_scale from the axis pressure balance; den_scale = n_scale)
CALL mug_init_nT(b_sim, n_offset, T_scale, T_offset, n_scale)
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
WRITE(*,'(A,4ES11.3)')' spitzer_fac      kick/vde/tq/cq: ',(pval(spitzer_fac,spitzer_fac,spitzer_fac_tq,spitzer_fac_cq,i),i=1,4)
IF(ANY(gap_regs > 1)) WRITE(*,'(A,4ES11.3)')' gap eta_pol      kick/vde/tq/cq: ',(pval(eta_gap_pol,eta_gap_pol,eta_gap_pol_tq,eta_gap_pol_cq,i),i=1,4)
WRITE(*,'(A,4ES11.3)')' kappa_perp       kick/vde/tq/cq: ',(pval(kappa_perp_kick,kappa_perp_vde,kappa_perp_tq,kappa_perp_cq,i),i=1,4)
WRITE(*,'(A,L2,A,L2,A,L2,A,I2,A,ES11.3)')' Dynamic viscosity:',dyn_visc,'  hyperviscosity:',b_sim%hyper_visc, &
  '  Ohmic heating:',ohmic_heating,' from phase',ohmic_start_phase,'  kappa_par:',kappa_par
DO i=1,SIZE(t_hyper_switch)
  IF(.NOT.sw_used(i))EXIT
  IF(t_hyper_switch(i) > 0.d0)THEN
    WRITE(*,'(A,I2,A,ES12.4,A,ES12.4,A,ES12.4)')' VDE hyperviscosity switch',i,' at t =',t_hyper_switch(i),' s: nu4 =', &
      visc_hyper_switch(i),'  mu4 =',mu_hyper_switch(i)
  ELSE
    WRITE(*,'(A,I2,A,F8.4,A,ES12.4,A,ES12.4)')' VDE hyperviscosity switch',i,' at axis Z =',z_hyper_switch(i),' m: nu4 =', &
      visc_hyper_switch(i),'  mu4 =',mu_hyper_switch(i)
  END IF
END DO
IF(t_tq_start > 0.d0)THEN
  WRITE(*,'(A,ES12.4,A,ES12.4,A)')' Thermal quench from t =',t_tq_start,' s for',t_tq_dur,' s, then the current quench'
ELSE IF(z_tq > 0.d0)THEN
  WRITE(*,'(A,F8.4,A,ES12.4,A)')' Thermal quench when the axis reaches Z =',z_tq,' m, for',t_tq_dur,' s, then the current quench'
ELSE
  WRITE(*,'(A)')' No thermal quench (t_tq_start, z_tq <= 0): kick and VDE only'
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
  !---Phase from the simulation time and the axis height (time-triggered events are landed on exactly; the
  !   relative tolerances keep round-off in t from adding a sliver step)
  z_ax = mug_axis_z(b_sim)
  IF(t >= t_kick_start+t_kick_dur-1.d-9*MAX(t_kick_dur,1.d-12) .AND. .NOT.tq_on)THEN
    IF(t_tq_start > 0.d0)THEN
      IF(t >= t_tq_start*(1.d0-1.d-12))THEN
        tq_on = .TRUE.; t_tq_begin = t_tq_start
      END IF
    ELSE IF(z_tq > 0.d0)THEN
      IF(z_ax >= z_tq)THEN
        tq_on = .TRUE.; t_tq_begin = t
        WRITE(*,'(A,ES16.8,A,F8.4,A)')' Thermal quench triggered at t =',t,' s (axis Z =',z_ax, &
          ' m); to restart after this point set t_tq_start to this time'
      END IF
    END IF
  END IF
  IF(t < t_kick_start)THEN
    phase = 0
  ELSE IF(t < t_kick_start+t_kick_dur-1.d-9*t_kick_dur)THEN
    phase = 1
  ELSE IF(.NOT.tq_on)THEN
    phase = 2
  ELSE IF(t < (t_tq_begin+t_tq_dur)*(1.d0-1.d-12))THEN
    phase = 3
  ELSE
    phase = 4
  END IF
  !---Hyperviscosity switches (latched once reached; from the VDE on)
  IF(phase >= 2)THEN
    DO k=1,SIZE(sw_on)
      IF(.NOT.sw_used(k))EXIT
      IF(t_hyper_switch(k) > 0.d0)THEN
        IF(t >= t_hyper_switch(k)*(1.d0-1.d-12)) sw_on(k) = .TRUE.
      ELSE
        IF(z_ax >= z_hyper_switch(k)) sw_on(k) = .TRUE.
      END IF
    END DO
  END IF
  nsw = 0
  DO k=1,SIZE(sw_on)
    IF(sw_on(k)) nsw = k
  END DO
  !---Hyperviscosity switch within a phase: new coefficients and preconditioner, dt and controller kept
  IF(phase == phase_prev .AND. nsw /= nsw_prev)THEN
    CALL set_phase_coefs(phase)
    nsw_prev = nsw
    b_sim%pre_force_update = .TRUE.
    IF(dyn_visc .AND. ALLOCATED(b_sim%mug%mu4))THEN
      WRITE(*,'(A,I2,A,ES12.4,A,F8.4,A,ES12.4)')' Hyperviscosity switch',nsw,' at t =',t,' (axis Z =',z_ax,'): mu4(1) =',b_sim%mug%mu4(1)
    ELSE
      WRITE(*,'(A,I2,A,ES12.4,A,F8.4,A,ES12.4)')' Hyperviscosity switch',nsw,' at t =',t,' (axis Z =',z_ax,'): nu4(1) =',b_sim%mug%nu4(1)
    END IF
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
    !---Resuming: keep the restart file's dt, unless this first step starts the thermal quench (the restart sits on the
    !   TQ start, e.g. an axis trigger already met): then the TQ's own starting dt
    IF(phase_prev < 0 .AND. rst_start > 0)THEN
      IF(.NOT.((phase == 3) .AND. (ABS(t-t_tq_begin) <= 1.d-9*MAX(ABS(t),1.d-12)))) dt = dt_rst
    END IF
    dt_stop_ref = dt
    phase_prev = phase
    nsw_prev = nsw
    n_clean = 0
    CALL dtc%reset()
    b_sim%pre_force_update = .TRUE. ! coefficients changed: rebuild the preconditioner
    WRITE(*,'(A,I2,A,ES12.4,A,ES12.4,A,ES12.4)')' Entering phase',phase,' at t =',t,': kappa_perp =', &
      b_sim%mug%kappa(1),', dt =',dt
  END IF
  !---Land exactly on the next time-triggered event (kick start/end, switch times, TQ start/end): never step past
  !   it, and split a last step that would leave a sliver
  dt_req = dt
  t_ev = HUGE(1.d0)
  IF(t < t_kick_start*(1.d0-1.d-12)) t_ev = MIN(t_ev, t_kick_start)
  IF(phase == 1) t_ev = MIN(t_ev, t_kick_start+t_kick_dur)
  DO k=1,SIZE(t_hyper_switch)
    IF(t_hyper_switch(k) > t*(1.d0+1.d-12)) t_ev = MIN(t_ev, t_hyper_switch(k))
  END DO
  IF(.NOT.tq_on .AND. t_tq_start > t*(1.d0+1.d-12)) t_ev = MIN(t_ev, t_tq_start)
  IF(phase == 3) t_ev = MIN(t_ev, t_tq_begin+t_tq_dur)
  dt_clipped = .FALSE.
  IF(t_ev < HUGE(1.d0))THEN
    IF(dt >= (t_ev-t)*(1.d0-1.d-9))THEN ! (tolerance: an exact multiple of dt lands in one step despite round-off)
      dt = t_ev-t; dt_clipped = .TRUE.
    ELSE IF(t_ev-t < 1.5d0*dt)THEN
      dt = 0.5d0*(t_ev-t); dt_clipped = .TRUE.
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
  IF(dt_clipped .AND. nretry == 0)THEN
    dt = dt_req ! a step shortened only to land on an event: continue with the dt it would have used
  ELSE IF(dt_adapt_on)THEN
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
INTEGER(i4) :: k
REAL(r8) :: eta_gap_ph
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
spitzer_fac_2d = pval(spitzer_fac, spitzer_fac, spitzer_fac_tq, spitzer_fac_cq, ph) ! eta is recomputed from the lagged T every step
!---Gap poloidal eta by phase (mugtok_td reads mug%eta every residual; <= 0 keeps the setup value, i.e. eta_gap_pol or the fallback)
eta_gap_ph = pval(eta_gap_pol, eta_gap_pol, eta_gap_pol_tq, eta_gap_pol_cq, ph)
DO k=1,SIZE(gap_regs)
  IF(gap_regs(k) <= 1 .OR. gap_regs(k) > SIZE(eta_reg,1)) CYCLE
  IF(eta_gap_ph > 0.d0)THEN
    b_sim%mug%eta(gap_regs(k),1) = eta_gap_ph/mu0
  ELSE
    b_sim%mug%eta(gap_regs(k),1) = eta_reg(gap_regs(k),1)
  END IF
END DO
END SUBROUTINE set_phase_coefs
!---------------------------------------------------------------------------
!> Hyperviscosity switch k is used (time or axis-height trigger set)
!---------------------------------------------------------------------------
LOGICAL FUNCTION sw_used(k)
INTEGER(i4), INTENT(in) :: k
sw_used = (t_hyper_switch(k) > 0.d0) .OR. (z_hyper_switch(k) > 0.d0)
END FUNCTION sw_used
!---------------------------------------------------------------------------
!> VDE hyperviscosity with the switches in effect (the TQ/CQ fall back to it)
!---------------------------------------------------------------------------
REAL(r8) FUNCTION hyp_vde(v_vde, v_switch)
REAL(r8), INTENT(in) :: v_vde, v_switch(:)
hyp_vde = v_vde
IF(nsw > 0) hyp_vde = v_switch(nsw)
END FUNCTION hyp_vde
END PROGRAM sparc_vde
