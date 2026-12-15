! diiid_vde: DIII-D VDE with MUG (oft_mugtok_td) in one run, from the equilibrium (with the vertical seed built
! into it) or a restart, through the VDE, a thermal quench and the current quench:
!   phase 2  VDE   until the thermal quench starts (at t_tq_start, or when the magnetic axis reaches z_tq)
!   phase 3  TQ    for t_tq_dur from the TQ start: kappa_perp_tq, short steps
!   phase 4  CQ    afterwards
! (phase numbers as sparc_vde; there is no kick: the VDE starts from the seed.) Per-phase options are named
! <quantity>_vde, _tq, _cq; a _tq or _cq value < 0 (the default) means "same as the previous phase"
! (tq -> vde, cq -> tq). Ohmic heating and pressure-conserving density diffusion are switched per phase
! (ohmic_*, evolve_pressure_*). Within the VDE the hyperviscosity can be raised at given times
! (t_hyper_switch) or axis heights (z_hyper_switch). Steps are shortened to end exactly on time-triggered
! events (switch times, TQ start and end); axis triggers act at the start of the first step after the axis
! passes the height (or falls below it, vde_down). Coil currents: fixed at the equilibrium values, or prescribed in time (coil_file),
! or prescribed at matched vertical position (coil_file + coil_zmatch_file: the measured currents of the moment the measured plasma
! was as far down as the MUG axis is now).
! v_phi is pinned to 0. Defaults follow the v4 DIII-D #199373 chain; F0_vac, n_offset, T_scale and T_offset
! must be set (the case builder's mug_namelist_values.txt).
! Options: group &diiid_vde_options in oft.in (an unknown entry aborts).
#include "local.h"
PROGRAM diiid_vde
USE oft_base
USE multigrid, ONLY: multigrid_mesh
USE mhd_utils, ONLY: proton_mass
USE oft_gs, ONLY: gs_equil, gs_factory
USE fem_base, ONLY: oft_ml_fem_type
USE oft_lu, ONLY: oft_lusolver
USE mugtok_td
USE mug_dt_control, ONLY: mug_dt_controller
USE mug_driver_init, ONLY: mug_load_tokamaker, mug_eta_regions, mug_init_nT, mug_axis_z, mug_coil_table
USE xmhd_2d, ONLY: spitzer_fac_2d => spitzer_fac, spitzer_T_off_2d => spitzer_T_off
IMPLICIT NONE
INTEGER(i4) :: io_unit, ierr, i, k
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_ml_fem_type), TARGET :: ML_blagrange
TYPE(gs_equil), TARGET :: equil
TYPE(gs_factory), TARGET :: machine
TYPE(oft_mugtok_td) :: b_sim
TYPE(mug_dt_controller) :: dtc !< Adaptive dt controller (mug_dt_control)
TYPE(mug_coil_table) :: coils !< Prescribed coil currents (coil_file)
INTEGER(i4) :: nl_its, l_its, nretry
REAL(r8), ALLOCATABLE, DIMENSION(:) :: coil_currs !< Coil currents passed to each step [mu0*A/turn]
REAL(r8), ALLOCATABLE, DIMENSION(:) :: zm_t, zm_dz !< coil_zmatch_file table: coil_file time [s] and measured displacement [m]
REAL(r8) :: t_coil = -HUGE(1.d0) !< coil_zmatch_file: coil_file time in use (latched, never decreases)
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: eta_reg !< Resistivity [in-plane, out-of-plane] by region, in units of mu0
LOGICAL, ALLOCATABLE, DIMENSION(:) :: mhd_flag
CHARACTER(LEN=80), ALLOCATABLE, DIMENSION(:) :: cond_names
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: cond_reg
REAL(r8) :: n_scale
REAL(r8), POINTER, DIMENSION(:) :: f_chk => NULL() !< F (field 7) of a restart, for the sign check against F0_vac
!---Time stepping state
REAL(r8) :: t = 0.d0, dt = 1.d-5
REAL(r8) :: dt_rst = -1.d0 !< dt read from the restart file
INTEGER(i4) :: phase = -1, phase_prev = -1 !< Current/previous phase (2 VDE, 3 TQ, 4 CQ)
REAL(r8) :: dt_stop_ref = 0.d0 !< dt at entry to the current phase: reference for the dt_min_frac stop
REAL(r8) :: dt_grow_cap = 0.d0 !< Largest dt the non-adaptive dt recovery (dt_grow_steps) grows back to in this phase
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
! Options (&diiid_vde_options)
!------------------------------------------------------------------------------
!---Run control
INTEGER(i4) :: rst_start = 0 !< If > 0, resume from mugtok_NNNNN.rst (NNNNN = rst_start, in the case folder)
INTEGER(i4) :: nstep_total = 100000 !< Last step index of the run
LOGICAL :: plot_only = .FALSE. !< Set up, convert the mugtok_*.rst files in the folder to XDMF output, and stop
REAL(r8) :: dt_min_frac = 0.001953125d0 !< Stop the run once retries cut dt below dt_min_frac times the dt at phase entry (<= 0: off)
!---Equilibrium, profiles, coils (from the case builder; no defaults)
REAL(r8) :: F0_vac = 0.d0 !< Vacuum F0 = R*B_phi [T m] outside the plasma, SIGNED (the B_T direction; use the g-file's rcentr*bcentr, e.g. #93204: -3.018; 0 = unset)
REAL(r8) :: n_offset = -1.d0 !< Density outside the plasma [m^-3] (> 0); n = n_offset + n_scale*nhat inside (n_scale from the axis pressure balance)
REAL(r8) :: T_scale = -1.d0 !< Temperature scale [eV]: T = T_offset + T_scale*That inside the plasma
REAL(r8) :: T_offset = -1.d0 !< Temperature outside the plasma [eV]
REAL(r8) :: m_i_plasma = 2.d0*proton_mass !< Physical (un-enhanced) plasma ion mass [kg]
REAL(r8) :: D_diff = 1.542d0 !< Density diffusivity in the plasma [m^2/s]
CHARACTER(LEN=OFT_PATH_SLEN) :: coil_file = '' !< Prescribed coil currents vs time (mug_coil_table format: 'nt ncol', then 't I_1..I_ncol' in A/turn, coil_id order); each step uses t+dt; empty: fixed at the equilibrium values
CHARACTER(LEN=OFT_PATH_SLEN) :: coil_zmatch_file = '' !< With coil_file: apply its currents at matched vertical position instead of matched time.
  !! Table: first line 'n', then n lines 't_tab[s] dz[m]' = the measured vertical displacement dz (e.g. zpos minus its pre-VDE
  !! baseline) at coil_file time t_tab; dz monotone (non-strictly) along the table. Each step uses the coil_file currents at the t_tab
  !! where the measured dz equals the MUG displacement z_axis - coil_zmatch_z0 at the START of the step (one step lag; O-point, not
  !! the current centroid), latched so the coil time never runs backward. Displacements short of dz(1) use t_tab(1), beyond dz(n)
  !! t_tab(n). Empty: time-matched (t+dt)
REAL(r8) :: coil_zmatch_z0 = 0.d0 !< Undisplaced axis height [m] for coil_zmatch_file (the unseeded equilibrium O-point Z)
!---Thermal-quench trigger
REAL(r8) :: t_tq_start = -1.d0 !< Start of the thermal quench [s] (> 0: time trigger; on a restart after an axis-triggered TQ, set it to the
  !! TQ start time the run printed)
REAL(r8) :: z_tq = 0.d0 !< With t_tq_start <= 0 and z_tq /= 0: start the thermal quench when the magnetic-axis height reaches z_tq [m]
  !! (Z >= z_tq, or Z <= z_tq with vde_down). t_tq_start <= 0 and z_tq = 0: no quench (the VDE runs to the end)
LOGICAL :: vde_down = .FALSE. !< Downward VDE: the axis-height triggers (z_tq, z_hyper_switch) fire when Z <= the height (e.g. #68677)
REAL(r8) :: t_tq_dur = 5.d-4 !< Length of the thermal-quench phase [s]; the current quench follows
!---Per-phase plasma parameters (_tq, _cq < 0: as the previous phase)
REAL(r8) :: visc_vde = 1.85d0 !< Shear kinematic viscosity [m^2/s] in the VDE
REAL(r8) :: visc_tq = -1.d0 !< ... in the thermal quench
REAL(r8) :: visc_cq = -1.d0 !< ... in the current quench
REAL(r8) :: visc_bulk_vde = 0.d0 !< Bulk (compressional) kinematic viscosity [m^2/s] (xmhd_2d nu_bulk; 0 = off)
REAL(r8) :: visc_bulk_tq = -1.d0, visc_bulk_cq = -1.d0
REAL(r8) :: visc_hyper_vde = 2.5d-4 !< Hyperviscosity nu4 [m^4/s] in the VDE (xmhd_2d nu4); > 0 in any phase creates the W fields
REAL(r8) :: visc_hyper_tq = -1.d0, visc_hyper_cq = -1.d0
REAL(r8) :: t_hyper_switch(4) = 0.d0 !< VDE hyperviscosity switches: switch k is reached at t >= t_hyper_switch(k) [s] or, if that is 0, when
  !! the axis height reaches z_hyper_switch(k) [m]; from then the VDE value is visc_hyper_switch(k) (mu_hyper_switch(k) with
  !! dynamic viscosity). Used entries first, in order; 0 = unused. v4 chain: Z ~0.30 m (2e-2)
REAL(r8) :: z_hyper_switch(4) = 0.d0 !< Axis-height triggers of the switches [m] (used where t_hyper_switch(k) is 0; nonzero = used)
REAL(r8) :: visc_hyper_switch(4) = 0.d0 !< Kinematic nu4 [m^4/s] from switch k
REAL(r8) :: mu_hyper_switch(4) = 0.d0 !< Dynamic hyperviscosity [kg m/s] from switch k (with mu_vde > 0)
REAL(r8) :: mu_vde = -1.d0 !< If > 0: dynamic viscosities are used instead of visc_* (xmhd_2d mu, mu_bulk, mu4; nu = mu/(m_i n)):
  !! dynamic shear viscosity [kg/(m s)] in the VDE. Old visc_dynamic runs: mu = m_i_plasma*mass_scale*visc_nref*visc/3 (shear part)
REAL(r8) :: mu_tq = -1.d0, mu_cq = -1.d0
REAL(r8) :: mu_bulk_vde = 0.d0, mu_bulk_tq = -1.d0, mu_bulk_cq = -1.d0 !< Dynamic bulk viscosity [kg/(m s)]
REAL(r8) :: mu_hyper_vde = 0.d0, mu_hyper_tq = -1.d0, mu_hyper_cq = -1.d0 !< Dynamic hyperviscosity [kg m/s]
REAL(r8) :: mass_scale_vde = 5000.d0 !< Plasma ion mass enhancement in the VDE
REAL(r8) :: mass_scale_tq = -1.d0, mass_scale_cq = -1.d0
REAL(r8) :: kappa_perp_vde = 1.542d20 !< Cross-field thermal conductivity kappa=chi*n [1/(m s)] in the VDE
REAL(r8) :: kappa_perp_tq = 5.d24 !< ... in the thermal quench
REAL(r8) :: kappa_perp_cq = 1.542d20 !< ... in the current quench (v4 chain: back to the VDE value)
REAL(r8) :: kappa_par_vde = 1.542d24 !< Field-aligned conductivity [1/(m s)] in the VDE (cond_par_ratio = kappa_par/kappa_perp)
REAL(r8) :: kappa_par_tq = -1.d0, kappa_par_cq = -1.d0 !< ... in the thermal / current quench (#68677: 2.467e23 VDE, 1.542e26 from the TQ)
LOGICAL :: ohmic_vde = .FALSE. !< Ohmic heating eta*J^2 in the VDE (any ohmic_* creates the J_phi field)
LOGICAL :: ohmic_tq = .TRUE. !< ... in the thermal quench
LOGICAL :: ohmic_cq = .FALSE. !< ... in the current quench
LOGICAL :: evolve_pressure_vde = .TRUE. !< Pressure-conserving density diffusion (xmhd_2d evolve_pressure) in the VDE
LOGICAL :: evolve_pressure_tq = .TRUE. !< ... in the thermal quench
LOGICAL :: evolve_pressure_cq = .FALSE. !< ... in the current quench
!---Per-phase time steps
REAL(r8) :: dt_start = 1.d-5 !< First VDE dt on a fresh start [s] (a restart keeps the restart file's dt)
REAL(r8) :: dt_vde = 2.5d-4 !< VDE dt cap [s] (the adaptive dt grows toward it from dt_start). 1e-4 (the v4 stage-1 value) left the
  !! controller at 6-8 GMRES its per step, far below lin_its_target (2026-12-10); 2.5e-4 as the later DIII-D stages
REAL(r8) :: dt_tq = 1.d-6 !< Thermal-quench dt [s] (with dt_adapt_tq: the starting dt)
REAL(r8) :: dt_max_tq = 2.d-5 !< With dt_adapt_tq: dt cap in the thermal quench [s]; <= 0: dt_cq
REAL(r8) :: dt_cq = 2.5d-4 !< Current-quench dt cap [s]; the CQ starts at the thermal quench's last dt and grows toward it
LOGICAL :: dt_adapt_vde = .TRUE., dt_adapt_tq = .TRUE., dt_adapt_cq = .TRUE. !< Adaptive dt (mug_dt_control) per phase
INTEGER(i4) :: lin_its_target = 30 !< Adaptive dt: target GMRES iterations per step
INTEGER(i4) :: dt_hist = 5 !< Adaptive dt: steps in the dt/GMRES history
INTEGER(i4) :: dt_grow_steps = 0 !< Without adaptive dt: double dt (up to the phase cap) after this many steps without a retry; 0: off,
  !! except in the current quench, which uses 3 (its dt starts at the thermal-quench dt and must grow to dt_cq)
!---Resistivity, floors
REAL(r8) :: spitzer_T_off = 0.d0 !< Spitzer temperature offset [eV] (xmhd_2d spitzer_T_off)
REAL(r8) :: spitzer_fac = 0.511d0 !< Factor on the Spitzer coefficient (1 = perpendicular, 0.511 = parallel)
INTEGER(i4) :: pol_mult_regs(64) = 0 !< Conductor regions whose poloidal resistivity is multiplied by pol_mult (0 = unused)
REAL(r8) :: pol_mult(64) = 1.d0 !< Factors on the poloidal eta of pol_mult_regs
INTEGER(i4) :: gap_regs(32) = 0 !< Non-conductor regions that get the poloidal resistivity eta_gap_pol (F equation only)
REAL(r8) :: eta_gap_pol = -1.d0 !< Poloidal resistivity [Ohm*m] of gap_regs (<= 0: mugtok_td's vacuum fallback)
REAL(r8) :: eta_vac_pol = -1.d0 !< Poloidal resistivity [Ohm*m] of the other non-plasma, non-conductor regions (<= 0: fallback)
LOGICAL :: ohmic_eta_implicit = .TRUE. !< eta in the Ohmic heating from the iterate's T (psi and F keep the lagged eta)
REAL(r8) :: T_floor = -1.d0 !< Temperature floor [eV] (xmhd.F90 scheme; <= 0: off)
!---Solver
REAL(r8) :: lin_tol = 1.d-7 !< Absolute GMRES tolerance
REAL(r8) :: lin_rtol = 1.d-14 !< Relative GMRES tolerance (whichever is met first)
REAL(r8) :: nl_tol = 5.d-5 !< Absolute Newton tolerance on |F|
REAL(r8) :: mf_b0 = 1.d-3 !< Relative finite-difference step of the matrix-free Jacobian
INTEGER(i4) :: pre_freq = 1 !< VDE phase: rebuild the preconditioner every pre_freq steps (the other phases rebuild every step)
CHARACTER(LEN=9) :: lu_package = 'mumps' !< LU package of the preconditioner ('mumps', 'strumpack', 'mkl', 'umfpack', ...); empty: OFT's default (mkl > umfpack > mumps > ... > strumpack)
CHARACTER(LEN=4) :: lu_compression = '' !< STRUMPACK only: compression of the factors ('blr', 'hss'; empty = none)
REAL(r8) :: lu_comp_rel_tol = -1.d0 !< STRUMPACK only: relative compression tolerance (<= 0: STRUMPACK default)
LOGICAL :: lu_verbose = .FALSE. !< STRUMPACK only: print its factorization/solve statistics and timing breakdown
LOGICAL :: newton_backtrack = .FALSE. !< Backtracking in the Newton solver
LOGICAL :: free_F_boundary = .FALSE. !< Natural (no-current) condition for F = R B_phi on the outer mesh boundary, which conserves the
  !! domain's toroidal flux, instead of the default fixed F (fixed TF current, M3D-C1 iconst_bz = 1); core02p2 chain stages 0-2: free
REAL(r8) :: vel_scale = 1.d0 !< Velocity scale [m/s] of the solver unknowns (xmhd_2d vel_scale, as 3D xmhd.F90's): v/vel_scale is solved for, so the momentum rows weigh 1/vel_scale in the absolute nl_tol; restarts and plots stay in m/s; 1 = off
LOGICAL :: lu_symm_pattern = .TRUE. !< With lu_reduce_pinned and lu_package = 'strumpack' (ignored otherwise): pad the reduced LU matrix to a symmetric pattern, so STRUMPACK skips re-symmetrizing it on every refactorization (mugtok_td lu_symm_pattern; exact)
LOGICAL :: lu_reduce_pinned = .TRUE. !< Leave the pinned DOFs (diagonal-only rows) out of the LU factorization (exact; mugtok_td lu_reduce_pinned; 2.2x faster factorization, half the memory on SPARC)
LOGICAL :: lu_matching = .FALSE. !< lu_package = 'strumpack': MC64 matching + scaling (.FALSE.: skipped, saves ~2.6 s serial per refactorization on SPARC; pivoting only within fronts. EXPERIMENTAL, check GMRES counts on hard states)
NAMELIST/diiid_vde_options/rst_start,nstep_total,plot_only,dt_min_frac, &
  F0_vac,n_offset,T_scale,T_offset,m_i_plasma,D_diff,coil_file,coil_zmatch_file,coil_zmatch_z0, &
  t_tq_start,z_tq,vde_down,t_tq_dur, &
  visc_vde,visc_tq,visc_cq,visc_bulk_vde,visc_bulk_tq,visc_bulk_cq, &
  visc_hyper_vde,visc_hyper_tq,visc_hyper_cq,t_hyper_switch,z_hyper_switch,visc_hyper_switch,mu_hyper_switch, &
  mu_vde,mu_tq,mu_cq,mu_bulk_vde,mu_bulk_tq,mu_bulk_cq,mu_hyper_vde,mu_hyper_tq,mu_hyper_cq, &
  mass_scale_vde,mass_scale_tq,mass_scale_cq,kappa_perp_vde,kappa_perp_tq,kappa_perp_cq,kappa_par_vde,kappa_par_tq,kappa_par_cq, &
  ohmic_vde,ohmic_tq,ohmic_cq,evolve_pressure_vde,evolve_pressure_tq,evolve_pressure_cq, &
  dt_start,dt_vde,dt_tq,dt_max_tq,dt_cq,dt_adapt_vde,dt_adapt_tq,dt_adapt_cq,lin_its_target,dt_hist,dt_grow_steps, &
  spitzer_T_off,spitzer_fac,pol_mult_regs,pol_mult,gap_regs,eta_gap_pol,eta_vac_pol,ohmic_eta_implicit,T_floor, &
  lin_tol,lin_rtol,nl_tol,mf_b0,pre_freq,lu_package,lu_compression,lu_comp_rel_tol,lu_verbose,newton_backtrack,lu_reduce_pinned,lu_symm_pattern,lu_matching,free_F_boundary,vel_scale
!------------------------------------------------------------------------------
! Initialize environment and read options
!------------------------------------------------------------------------------
CALL oft_init
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,diiid_vde_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr>0)CALL oft_abort('Error reading diiid_vde_options (unknown or malformed entry)','diiid_vde',__FILE__)
IF((F0_vac == 0.d0).OR.(n_offset <= 0.d0).OR.(T_scale <= 0.d0).OR.(T_offset <= 0.d0)) &
  CALL oft_abort('Set F0_vac (signed, /= 0), n_offset, T_scale and T_offset (> 0) in diiid_vde_options','diiid_vde',__FILE__)
dyn_visc = (mu_vde > 0.d0)
DO i=1,SIZE(t_hyper_switch)
  IF((t_hyper_switch(i) > 0.d0) .AND. (z_hyper_switch(i) /= 0.d0)) &
    CALL oft_abort('hyperviscosity switch with both t_hyper_switch and z_hyper_switch set','diiid_vde',__FILE__)
  IF(i > 1)THEN
    IF(sw_used(i) .AND. .NOT.sw_used(i-1)) &
      CALL oft_abort('hyperviscosity switches: used entries must come first','diiid_vde',__FILE__)
  END IF
END DO
!------------------------------------------------------------------------------
! Mesh, device, equilibrium, resistivity by region
!------------------------------------------------------------------------------
CALL mug_load_tokamaker(mg_mesh, ML_blagrange, machine, equil, F0_vac, cond_names, cond_reg)
CALL mug_eta_regions(machine, cond_names, cond_reg, eta_reg, pol_mult_regs, pol_mult, gap_regs, eta_gap_pol, eta_vac_pol)
!------------------------------------------------------------------------------
! MUG setup: region 1 (the plasma) as compressible MHD, the rest by TokaMaker
!------------------------------------------------------------------------------
ALLOCATE(mhd_flag(machine%mesh%nreg))
mhd_flag = .FALSE.
mhd_flag(1) = .TRUE.
spitzer_fac_2d = spitzer_fac
spitzer_T_off_2d = spitzer_T_off
b_sim%hyper_visc = ANY([visc_hyper_vde, visc_hyper_tq, visc_hyper_cq] > 0.d0) .OR. &
  ANY(visc_hyper_switch > 0.d0 .AND. [(sw_used(k),k=1,4)]) .OR. (dyn_visc .AND. &
  (ANY([mu_hyper_vde, mu_hyper_tq, mu_hyper_cq] > 0.d0) .OR. ANY(mu_hyper_switch > 0.d0 .AND. [(sw_used(k),k=1,4)])))
b_sim%ohmic = ohmic_vde .OR. ohmic_tq .OR. ohmic_cq
b_sim%save_rst = .NOT.plot_only ! plot-only: do not overwrite mugtok_00000.rst
b_sim%rst_freq = 1
b_sim%lin_rtol = lin_rtol
b_sim%lu_reduce_pinned = lu_reduce_pinned
b_sim%lu_symm_pattern = lu_symm_pattern .AND. (TRIM(lu_package)=='strumpack') ! MUMPS gains nothing from the padding
CALL b_sim%setup_mhd(equil, dt, lin_tol, nl_tol, mhd_flag, toroidal_flow=.FALSE.)
b_sim%mug%eta = eta_reg
IF(vel_scale <= 0.d0)CALL oft_abort('vel_scale must be > 0','diiid_vde',__FILE__)
b_sim%mug%vel_scale = vel_scale
IF(free_F_boundary) b_sim%mug%by_bc = .FALSE. ! natural F condition on the outer boundary (setup pins F there)
WRITE(*,'(A,L2)')' F = R B_phi free on the outer boundary (free_F_boundary):',free_F_boundary
b_sim%mug%D_diff(1) = D_diff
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
!---Coil currents: equilibrium values, or the coil_file table (step() overwrites equil%coil_currs: keep a copy)
ALLOCATE(coil_currs(machine%ncoil_regs))
coil_currs = equil%coil_currs
IF(LEN_TRIM(coil_file) > 0)THEN
  CALL coils%read(coil_file, machine%ncoil_regs)
  IF(LEN_TRIM(coil_zmatch_file) > 0) CALL zmatch_read()
  IF(rst_start <= 0 .AND. .NOT.plot_only)THEN ! fresh start: begin from the table's t = 0 currents (as the old driver)
    IF(ALLOCATED(zm_t))THEN
      CALL zmatch_coils()
      WRITE(*,'(A,ES14.6)')' Coil currents set from coil_file at the matched coil time ',t_coil
    ELSE
      CALL coils%eval(0.d0, coil_currs)
      WRITE(*,'(A)')' Coil currents set from coil_file at t = 0'
    END IF
    CALL b_sim%set_coils(coil_currs)
  END IF
ELSE IF(LEN_TRIM(coil_zmatch_file) > 0)THEN
  CALL oft_abort('coil_zmatch_file needs coil_file','diiid_vde',__FILE__)
END IF
dtc%its_target = lin_its_target
dtc%nhist_max = dt_hist
IF(dyn_visc)THEN
  WRITE(*,'(A,3ES11.3)')' Shear mu [kg/(m s)] vde/tq/cq: ',(pval(mu_vde,mu_tq,mu_cq,i),i=2,4)
  WRITE(*,'(A,3ES11.3)')' Bulk mu  [kg/(m s)] vde/tq/cq: ',(pval(mu_bulk_vde,mu_bulk_tq,mu_bulk_cq,i),i=2,4)
ELSE
  WRITE(*,'(A,3ES11.3)')' Shear viscosity vde/tq/cq: ',(pval(visc_vde,visc_tq,visc_cq,i),i=2,4)
END IF
WRITE(*,'(A,3ES11.3)')' Mass scale       vde/tq/cq: ',(pval(mass_scale_vde,mass_scale_tq,mass_scale_cq,i),i=2,4)
WRITE(*,'(A,3ES11.3)')' kappa_perp       vde/tq/cq: ',(pval(kappa_perp_vde,kappa_perp_tq,kappa_perp_cq,i),i=2,4)
WRITE(*,'(A,3ES11.3)')' kappa_par        vde/tq/cq: ',(pval(kappa_par_vde,kappa_par_tq,kappa_par_cq,i),i=2,4)
WRITE(*,'(A,3L2,A,3L2,A,L2)')' Ohmic heating vde/tq/cq:',ohmic_vde,ohmic_tq,ohmic_cq, &
  '  evolve_pressure vde/tq/cq:',evolve_pressure_vde,evolve_pressure_tq,evolve_pressure_cq,'  downward VDE (vde_down):',vde_down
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
ELSE IF(z_tq /= 0.d0)THEN
  WRITE(*,'(A,F8.4,A,ES12.4,A)')' Thermal quench when the axis reaches Z =',z_tq,' m, for',t_tq_dur,' s, then the current quench'
ELSE
  WRITE(*,'(A)')' No thermal quench (t_tq_start <= 0, z_tq = 0): VDE only'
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
  !---The restart's F must have the sign of F0_vac (restarts written before 2026-12-14 have F > 0 whatever F0_vac was)
  CALL b_sim%u%get_local(f_chk, 7)
  IF(SUM(f_chk)*F0_vac < 0.d0) CALL oft_abort( &
    'Restart F has the opposite sign to F0_vac: keep the restart sign','diiid_vde',__FILE__)
  DEALLOCATE(f_chk)
  IF(coils%nt > 0)THEN
    IF(ALLOCATED(zm_t))THEN ! the latch restarts from the restart's axis position
      CALL zmatch_coils()
      WRITE(*,'(A,ES14.6)')' Coil currents set from coil_file at the matched coil time ',t_coil
    ELSE
      CALL coils%eval(t, coil_currs)
      WRITE(*,'(A,ES14.6)')' Coil currents set from coil_file at the restart time t = ',t
    END IF
    CALL b_sim%set_coils(coil_currs)
  END IF
  WRITE(*,'(A,I6,A,ES14.6,A,ES12.4)')' Resuming from restart file ',rst_start,'  t = ',t,'  dt = ',dt_rst
END IF
!------------------------------------------------------------------------------
! Time loop
!------------------------------------------------------------------------------
DO i=rst_start+1,nstep_total
  !---Phase from the simulation time and the axis height
  z_ax = mug_axis_z(b_sim)
  IF(.NOT.tq_on)THEN
    IF(t_tq_start > 0.d0)THEN
      IF(t >= t_tq_start*(1.d0-1.d-12))THEN
        tq_on = .TRUE.; t_tq_begin = t_tq_start
      END IF
    ELSE IF(z_tq /= 0.d0)THEN
      IF(axis_reached(z_tq))THEN
        tq_on = .TRUE.; t_tq_begin = t
        WRITE(*,'(A,ES16.8,A,F8.4,A)')' Thermal quench triggered at t =',t,' s (axis Z =',z_ax, &
          ' m); to restart after this point set t_tq_start to this time'
      END IF
    END IF
  END IF
  IF(.NOT.tq_on)THEN
    phase = 2
  ELSE IF(t < (t_tq_begin+t_tq_dur)*(1.d0-1.d-12))THEN
    phase = 3
  ELSE
    phase = 4
  END IF
  !---Hyperviscosity switches (latched once reached)
  DO k=1,SIZE(sw_on)
    IF(.NOT.sw_used(k))EXIT
    IF(t_hyper_switch(k) > 0.d0)THEN
      IF(t >= t_hyper_switch(k)*(1.d0-1.d-12)) sw_on(k) = .TRUE.
    ELSE
      IF(axis_reached(z_hyper_switch(k))) sw_on(k) = .TRUE.
    END IF
  END DO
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
    SELECT CASE(phase)
    CASE(2) ! VDE
      dt = dt_start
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
  !---Land exactly on the next time-triggered event (switch times, TQ start/end): never step past it, and split a
  !   last step that would leave a sliver
  dt_req = dt
  t_ev = HUGE(1.d0)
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
  IF(coils%nt > 0)THEN
    IF(ALLOCATED(zm_t))THEN ! matched position: from the axis at the start of the step
      CALL zmatch_coils()
      WRITE(*,'(A,ES14.6,A,F9.5)')' Coil time (matched position) ',t_coil,'  axis displacement [m] ',mug_axis_z(b_sim)-coil_zmatch_z0
    ELSE
      CALL coils%eval(t+dt, coil_currs) ! prescribed coils at the end of the step
    END IF
  END IF
  WRITE(*,*)"Step: ",i,"  t = ",t,"  kick_phase = ",phase,"  kappa(1) = ",b_sim%mug%kappa(1), &
    "  kappa_par = ",b_sim%mug%kappa(1)*b_sim%mug%cond_par_ratio, &
    "  mass_scale = ",b_sim%mug%m_i(1)/m_i_plasma,"  evolve_pressure = ",b_sim%mug%evolve_pressure, &
    "  ohmic = ",b_sim%mug%ohmic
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
  CALL b_sim%step(coil_currs, t, dt, nl_its, l_its, nretry)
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
!> Per-phase value: phase 2 the VDE value, 3 the TQ value (< 0: VDE), 4 the CQ value (< 0: as phase 3)
!---------------------------------------------------------------------------
REAL(r8) FUNCTION pval(v_vde, v_tq, v_cq, ph)
REAL(r8), INTENT(in) :: v_vde, v_tq, v_cq
INTEGER(i4), INTENT(in) :: ph
SELECT CASE(ph)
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
!! ion mass, kappa_perp and kappa_par, Ohmic heating and pressure-conserving density diffusion
!---------------------------------------------------------------------------
SUBROUTINE set_phase_coefs(ph)
INTEGER(i4), INTENT(in) :: ph
b_sim%mug%nu(1) = pval(visc_vde, visc_tq, visc_cq, ph)
b_sim%mug%nu_bulk(1) = pval(visc_bulk_vde, visc_bulk_tq, visc_bulk_cq, ph)
b_sim%mug%nu4(1) = pval(hyp_vde(visc_hyper_vde, visc_hyper_switch), visc_hyper_tq, visc_hyper_cq, ph)
IF(dyn_visc)THEN
  b_sim%mug%mu(1) = pval(mu_vde, mu_tq, mu_cq, ph)
  b_sim%mug%mu_bulk(1) = pval(mu_bulk_vde, mu_bulk_tq, mu_bulk_cq, ph)
  IF(ALLOCATED(b_sim%mug%mu4)) b_sim%mug%mu4(1) = pval(hyp_vde(mu_hyper_vde, mu_hyper_switch), mu_hyper_tq, mu_hyper_cq, ph)
END IF
b_sim%mug%m_i(1) = m_i_plasma*pval(mass_scale_vde, mass_scale_tq, mass_scale_cq, ph)
b_sim%mug%kappa(1) = pval(kappa_perp_vde, kappa_perp_tq, kappa_perp_cq, ph)
b_sim%mug%cond_par_ratio = pval(kappa_par_vde, kappa_par_tq, kappa_par_cq, ph)/b_sim%mug%kappa(1)
SELECT CASE(ph)
CASE(2)
  b_sim%mug%ohmic = ohmic_vde; b_sim%mug%evolve_pressure = evolve_pressure_vde
CASE(3)
  b_sim%mug%ohmic = ohmic_tq; b_sim%mug%evolve_pressure = evolve_pressure_tq
CASE DEFAULT
  b_sim%mug%ohmic = ohmic_cq; b_sim%mug%evolve_pressure = evolve_pressure_cq
END SELECT
END SUBROUTINE set_phase_coefs
!---------------------------------------------------------------------------
!> Hyperviscosity switch k is used (time or axis-height trigger set)
!---------------------------------------------------------------------------
LOGICAL FUNCTION sw_used(k)
INTEGER(i4), INTENT(in) :: k
sw_used = (t_hyper_switch(k) > 0.d0) .OR. (z_hyper_switch(k) /= 0.d0)
END FUNCTION sw_used
!---------------------------------------------------------------------------
!> The magnetic axis has reached height zt (from below, or from above with vde_down)
!---------------------------------------------------------------------------
LOGICAL FUNCTION axis_reached(zt)
REAL(r8), INTENT(in) :: zt
IF(vde_down)THEN
  axis_reached = (z_ax <= zt)
ELSE
  axis_reached = (z_ax >= zt)
END IF
END FUNCTION axis_reached
!---------------------------------------------------------------------------
!> Read coil_zmatch_file into zm_t, zm_dz (see coil_zmatch_file)
!---------------------------------------------------------------------------
SUBROUTINE zmatch_read()
INTEGER(i4) :: u, n, k
REAL(r8) :: sgn
OPEN(NEWUNIT=u, FILE=TRIM(coil_zmatch_file), STATUS='old', ACTION='read')
READ(u,*) n
IF(n < 2) CALL oft_abort('coil_zmatch_file: need at least 2 rows','diiid_vde',__FILE__)
ALLOCATE(zm_t(n), zm_dz(n))
DO k=1,n
  READ(u,*) zm_t(k), zm_dz(k)
END DO
CLOSE(u)
sgn = SIGN(1.d0, zm_dz(n)-zm_dz(1))
IF(zm_dz(n) == zm_dz(1) .OR. ANY(sgn*(zm_dz(2:n)-zm_dz(1:n-1)) < 0.d0) .OR. ANY(zm_t(2:n) < zm_t(1:n-1))) &
  CALL oft_abort('coil_zmatch_file: dz must be monotone and t_tab non-decreasing','diiid_vde',__FILE__)
WRITE(*,'(3A,I6,A,2F9.4,A,2ES12.4)')' Coil currents at matched position from ',TRIM(coil_zmatch_file),':',n, &
  ' rows, dz ',zm_dz(1),zm_dz(n),' m, coil time ',zm_t(1),zm_t(n)
END SUBROUTINE zmatch_read
!---------------------------------------------------------------------------
!> coil_zmatch_file: advance the latched coil time t_coil to the time the measured displacement equals the MUG axis
!! displacement, and evaluate coil_file there into coil_currs
!---------------------------------------------------------------------------
SUBROUTINE zmatch_coils()
INTEGER(i4) :: k, n
REAL(r8) :: sgn, q, tq
n = SIZE(zm_t)
sgn = SIGN(1.d0, zm_dz(n)-zm_dz(1))
q = sgn*(mug_axis_z(b_sim) - coil_zmatch_z0) ! along the table: sgn*zm_dz increases
IF(q <= sgn*zm_dz(1))THEN
  tq = zm_t(1)
ELSE IF(q >= sgn*zm_dz(n))THEN
  tq = zm_t(n)
ELSE
  DO k=1,n-1
    IF(q < sgn*zm_dz(k+1)) EXIT
  END DO
  tq = zm_t(k) + (zm_t(k+1)-zm_t(k))*(q-sgn*zm_dz(k))/(sgn*(zm_dz(k+1)-zm_dz(k)))
END IF
t_coil = MAX(t_coil, tq)
CALL coils%eval(t_coil, coil_currs)
END SUBROUTINE zmatch_coils
!---------------------------------------------------------------------------
!> VDE hyperviscosity with the switches in effect (the TQ/CQ fall back to it)
!---------------------------------------------------------------------------
REAL(r8) FUNCTION hyp_vde(v_vde, v_switch)
REAL(r8), INTENT(in) :: v_vde, v_switch(:)
hyp_vde = v_vde
IF(nsw > 0) hyp_vde = v_switch(nsw)
END FUNCTION hyp_vde
END PROGRAM diiid_vde
