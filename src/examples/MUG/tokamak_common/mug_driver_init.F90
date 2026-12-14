!---------------------------------------------------------------------------
!> @file mug_driver_init.F90
!
!> Setup helpers shared by the MUG tokamak drivers (sparc_vde, diiid_vde): device and equilibrium from the
!! TokaMaker file, resistivity by region, initial n and T (oft_mugtok_td only receives the initial fields; the
!! profile shapes, scales and offsets live here), the magnetic-axis height for triggers, and prescribed coil
!! currents from a table.
!---------------------------------------------------------------------------
#include "local.h"
MODULE mug_driver_init
USE oft_base
USE oft_mesh_type, ONLY: oft_bmesh
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct_surf
USE oft_mesh_native, ONLY: mesh_filename => filename
USE mhd_utils, ONLY: elec_charge, mu0
USE oft_io, ONLY: hdf5_field_get_sizes, hdf5_read, hdf5_get_group_members
USE fem_base, ONLY: oft_ml_fem_type
USE oft_lag_basis, ONLY: oft_scalar_bfem, oft_blag_npos, oft_lag_setup, oft_2D_lagrange_cast
USE oft_gs, ONLY: gs_equil, gs_test_bounds, flux_func, gs_update_bounds, compute_bcmat, gs_setup_walls, gs_factory
USE oft_gs_util, ONLY: gs_profile_load
USE mugtok_td, ONLY: oft_mugtok_td
USE xmhd_2d, ONLY: xmhd_2d_freeze_eta_temp
IMPLICIT NONE
PRIVATE
PUBLIC :: mug_set_nT_profiles, mug_load_tokamaker, mug_eta_regions, mug_init_nT, mug_axis_z
!---------------------------------------------------------------------------
!> Prescribed coil currents vs time from a text table: first line 'nt ncol' (ncol = number of coil regions), then
!! nt lines 't[s] I_1 .. I_ncol' (A/turn, coil_id order as tokamaker/coil_currents). Linear in t, end values held
!! outside the table; stored (and returned) in units of mu0*A/turn, like equil%coil_currs
!---------------------------------------------------------------------------
TYPE, PUBLIC :: mug_coil_table
  INTEGER(i4) :: nt = 0 !< Number of times (0 = no table)
  REAL(r8), ALLOCATABLE :: t(:) !< Times [s]
  REAL(r8), ALLOCATABLE :: I(:,:) !< Currents (ncol, nt) [mu0*A/turn]
CONTAINS
  !> Read the table
  PROCEDURE :: read => coil_table_read
  !> Currents at a time
  PROCEDURE :: eval => coil_table_eval
END TYPE mug_coil_table
CONTAINS
!---------------------------------------------------------------------------
!> Read the mesh (native_mesh_options), the Lagrange space at the file's element order, and the device (coils,
!! conductors with their TokaMaker resistivity) and equilibrium from the TokaMaker file (group "tokamaker"), plus the
!! tokamaker_f.prof / tokamaker_p.prof profiles. Coils are free-boundary (machine%free); F outside the plasma is
!! F0_vac, WITH its sign: the sign sets the toroidal-field direction relative to the plasma current and must match the
!! TokaMaker equilibrium (rcentr*bcentr of the g-file; e.g. DIII-D #93204: -3.018). Until 2026-12-14 this was ABS(F0_vac),
!! which reversed B_T for negative-F equilibria (only J_pol flips; poloidal halo currents then have the wrong sign).
!! Returns the conductor names and their region ids (cond_dict order)
!---------------------------------------------------------------------------
SUBROUTINE mug_load_tokamaker(mg_mesh, ML_blagrange, machine, equil, F0_vac, cond_names, cond_reg)
TYPE(multigrid_mesh), INTENT(inout) :: mg_mesh !< Mesh (constructed here)
TYPE(oft_ml_fem_type), TARGET, INTENT(inout) :: ML_blagrange !< Lagrange space (set up here)
TYPE(gs_factory), TARGET, INTENT(inout) :: machine !< Device
TYPE(gs_equil), TARGET, INTENT(inout) :: equil !< Equilibrium
REAL(r8), INTENT(in) :: F0_vac !< Vacuum F = R*B_phi [T m], signed (sets the B_T direction; must match the equilibrium)
CHARACTER(LEN=80), ALLOCATABLE, INTENT(out) :: cond_names(:) !< Conductor names (tokamaker/cond_dict)
INTEGER(i4), ALLOCATABLE, INTENT(out) :: cond_reg(:) !< Region id of each conductor name
CLASS(oft_scalar_bfem), POINTER :: blagrange
CHARACTER(LEN=OFT_PATH_SLEN) :: fname
CHARACTER(LEN=80), ALLOCATABLE :: coil_names(:)
CHARACTER(LEN=25) :: tmp_str
INTEGER(i4) :: order, ndims, i, reg_id, coil_id, nturns, cond_id
INTEGER(i4), ALLOCATABLE :: dim_sizes(:), coil_nturns_file(:)
REAL(r8) :: eta_tmp
REAL(r8), ALLOCATABLE :: psi_eq(:)
LOGICAL :: success
CALL multigrid_construct_surf(mg_mesh)
fname = mesh_filename
IF(TRIM(fname)=='none')CALL oft_abort('No mesh/equilibrium file in "native_mesh_options"','mug_load_tokamaker',__FILE__)
CALL hdf5_read(order,TRIM(fname),"tokamaker/FE_ORDER",success)
IF(.NOT.success)CALL oft_abort('No "tokamaker/FE_ORDER" in the equilibrium file','mug_load_tokamaker',__FILE__)
WRITE(*,'(A,I2)')' Element order (tokamaker/FE_ORDER):',order
CALL oft_lag_setup(mg_mesh,order,ML_blag_obj=ML_blagrange,minlev=-1)
IF(.NOT.oft_2D_lagrange_cast(blagrange,ML_blagrange%current_level)) &
  CALL oft_abort("Invalid lagrange FE object","mug_load_tokamaker",__FILE__)
CALL hdf5_field_get_sizes(TRIM(fname),"tokamaker/PSI",ndims,dim_sizes)
IF(dim_sizes(1) /= blagrange%ne) &
  CALL oft_abort('tokamaker/PSI size does not match the FE_ORDER Lagrange space','mug_load_tokamaker',__FILE__)
ALLOCATE(psi_eq(dim_sizes(1)))
CALL hdf5_read(psi_eq,TRIM(fname),"tokamaker/PSI",success)
CALL hdf5_get_group_members(TRIM(fname),"tokamaker/coil_dict",coil_names)
CALL hdf5_get_group_members(TRIM(fname),"tokamaker/cond_dict",cond_names)
CALL machine%setup(ML_blagrange)
machine%save_visit = .FALSE.
!---coil_id/cond_id are 0-based indices into "tokamaker/coil_currents" and fix the ordering
machine%ncoil_regs = SIZE(coil_names)
machine%ncoils = machine%ncoil_regs
ALLOCATE(machine%coil_regions(machine%ncoil_regs), coil_nturns_file(machine%ncoil_regs))
DO i=1,SIZE(coil_names)
  CALL hdf5_read(coil_id,TRIM(fname),"tokamaker/coil_dict/"//TRIM(coil_names(i))//"/coil_id",success)
  CALL hdf5_read(reg_id,TRIM(fname),"tokamaker/coil_dict/"//TRIM(coil_names(i))//"/reg_id",success)
  CALL hdf5_read(nturns,TRIM(fname),"tokamaker/coil_dict/"//TRIM(coil_names(i))//"/nturns",success)
  machine%coil_regions(coil_id+1)%id = reg_id
  coil_nturns_file(coil_id+1) = nturns
END DO
machine%ncond_regs = SIZE(cond_names)
ALLOCATE(machine%cond_regions(machine%ncond_regs), cond_reg(SIZE(cond_names)))
DO i=1,SIZE(cond_names)
  CALL hdf5_read(cond_id,TRIM(fname),"tokamaker/cond_dict/"//TRIM(cond_names(i))//"/cond_id",success)
  CALL hdf5_read(reg_id,TRIM(fname),"tokamaker/cond_dict/"//TRIM(cond_names(i))//"/reg_id",success)
  CALL hdf5_read(eta_tmp,TRIM(fname),"tokamaker/cond_dict/"//TRIM(cond_names(i))//"/eta",success)
  machine%cond_regions(cond_id+1)%id = reg_id
  machine%cond_regions(cond_id+1)%eta = eta_tmp/mu0
  cond_reg(i) = reg_id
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
!---"pnorm"/"alam" are the (deprecated) TokaMaker names for p_scale/ffp_scale
CALL hdf5_read(equil%p_scale,TRIM(fname),"tokamaker/pnorm",success)
CALL hdf5_read(equil%ffp_scale,TRIM(fname),"tokamaker/alam",success)
tmp_str = 'tokamaker_f.prof'
CALL gs_profile_load(tmp_str,equil%I)
tmp_str = 'tokamaker_p.prof'
CALL gs_profile_load(tmp_str,equil%P)
equil%I%plasma_bounds = equil%plasma_bounds
equil%P%plasma_bounds = equil%plasma_bounds
equil%vcontrol_val = 0.d0
ALLOCATE(equil%coil_currs(machine%ncoil_regs))
CALL hdf5_read(equil%coil_currs,TRIM(fname),"tokamaker/coil_currents",success)
equil%coil_currs = equil%coil_currs*mu0
equil%mode = 0
equil%I%f_offset = F0_vac
equil%device => machine
WRITE(*,'(A,ES12.4,A)')' Vacuum F0 = R*B_phi (F0_vac, signed) =',F0_vac,' T m'
DEALLOCATE(psi_eq, coil_nturns_file, coil_names, dim_sizes)
END SUBROUTINE mug_load_tokamaker
!---------------------------------------------------------------------------
!> Resistivity by region [in-plane (poloidal), out-of-plane (toroidal)] in units of mu0 (eta/mu0): the TokaMaker
!! conductor values; optionally a poloidal eta for conductors whose name starts with plate_prefix; factors on the
!! poloidal eta of pol_mult_regs; poloidal eta_gap_pol in the non-conductor gap_regs (F equation only); poloidal
!! eta_vac_pol in the other non-plasma, non-conductor regions. Unset (<= 0) leaves mugtok_td's vacuum fallback
!---------------------------------------------------------------------------
SUBROUTINE mug_eta_regions(machine, cond_names, cond_reg, eta_reg, pol_mult_regs, pol_mult, gap_regs, eta_gap_pol, &
  eta_vac_pol, plate_prefix, eta_plate_pol)
TYPE(gs_factory), INTENT(in) :: machine !< Device
CHARACTER(LEN=80), INTENT(in) :: cond_names(:) !< Conductor names
INTEGER(i4), INTENT(in) :: cond_reg(:) !< Region id of each conductor name
REAL(r8), ALLOCATABLE, INTENT(out) :: eta_reg(:,:) !< Resistivity by region [eta/mu0]
INTEGER(i4), INTENT(in) :: pol_mult_regs(:) !< Conductor regions whose poloidal eta is multiplied (0 = unused)
REAL(r8), INTENT(in) :: pol_mult(:) !< Factors for pol_mult_regs
INTEGER(i4), INTENT(in) :: gap_regs(:) !< Non-conductor regions with poloidal eta_gap_pol (0 = unused)
REAL(r8), INTENT(in) :: eta_gap_pol !< Poloidal eta of gap_regs [Ohm m] (<= 0: fallback)
REAL(r8), INTENT(in) :: eta_vac_pol !< Poloidal eta of the other non-conductor regions [Ohm m] (<= 0: fallback)
CHARACTER(LEN=*), OPTIONAL, INTENT(in) :: plate_prefix !< Conductor-name prefix of the plates
REAL(r8), OPTIONAL, INTENT(in) :: eta_plate_pol !< Poloidal eta of the plates [Ohm m]
INTEGER(i4) :: i
ALLOCATE(eta_reg(machine%mesh%nreg,2))
eta_reg = -1.d0
DO i=1,machine%ncond_regs
  eta_reg(machine%cond_regions(i)%id,:) = machine%cond_regions(i)%eta
END DO
IF(PRESENT(plate_prefix).AND.PRESENT(eta_plate_pol))THEN
  DO i=1,SIZE(cond_names)
    IF(INDEX(TRIM(cond_names(i)),plate_prefix)/=1)CYCLE
    eta_reg(cond_reg(i),1) = eta_plate_pol/mu0
    WRITE(*,'(2A,I4,2(A,ES12.4))')' ',TRIM(cond_names(i)),cond_reg(i), &
      '  eta_pol [Ohm*m] = ',eta_reg(cond_reg(i),1)*mu0,'  eta_tor [Ohm*m] = ',eta_reg(cond_reg(i),2)*mu0
  END DO
END IF
DO i=1,SIZE(pol_mult_regs)
  IF(pol_mult_regs(i) <= 1 .OR. pol_mult_regs(i) > machine%mesh%nreg)CYCLE
  IF(eta_reg(pol_mult_regs(i),1) <= 0.d0) CALL oft_abort('pol_mult_regs lists a non-conductor region','mug_eta_regions',__FILE__)
  eta_reg(pol_mult_regs(i),1) = eta_reg(pol_mult_regs(i),1)*pol_mult(i)
  WRITE(*,'(A,I4,A,ES10.3,A,ES12.4,A)')' Region',pol_mult_regs(i),': poloidal eta x',pol_mult(i),' =', &
    eta_reg(pol_mult_regs(i),1)*mu0,' Ohm*m'
END DO
IF(eta_gap_pol > 0.d0)THEN
  DO i=1,SIZE(gap_regs)
    IF(gap_regs(i) <= 1 .OR. gap_regs(i) > machine%mesh%nreg)CYCLE
    IF(eta_reg(gap_regs(i),1) > 0.d0) CALL oft_abort('gap_regs lists a conductor region','mug_eta_regions',__FILE__)
    eta_reg(gap_regs(i),1) = eta_gap_pol/mu0
    WRITE(*,'(A,I4,A,ES12.4,A)')' Gap region',gap_regs(i),': poloidal eta =',eta_gap_pol,' Ohm*m (toroidal: vacuum)'
  END DO
END IF
IF(eta_vac_pol > 0.d0)THEN
  DO i=2,machine%mesh%nreg
    IF(eta_reg(i,1) <= 0.d0) eta_reg(i,1) = eta_vac_pol/mu0
  END DO
END IF
END SUBROUTINE mug_eta_regions
!---------------------------------------------------------------------------
!> Initial n and T from tokamaker_n.prof / tokamaker_t.prof (normalized to 1 on axis): n_scale is set so that
!! 2*k*n*T on axis equals the equilibrium pressure, den_scale = n_scale (restart files store n/den_scale), then
!! the Spitzer temperature is refrozen. Call after setup_mhd (and before a restart is loaded)
!---------------------------------------------------------------------------
SUBROUTINE mug_init_nT(b_sim, n_offset, T_scale, T_offset, n_scale)
TYPE(oft_mugtok_td), INTENT(inout) :: b_sim !< Simulation object (after setup_mhd)
REAL(r8), INTENT(in) :: n_offset !< Density outside the plasma [m^-3]
REAL(r8), INTENT(in) :: T_scale !< Temperature scale [eV]
REAL(r8), INTENT(in) :: T_offset !< Temperature outside the plasma [eV]
REAL(r8), INTENT(out) :: n_scale !< Density scale [m^-3]
CLASS(flux_func), POINTER :: n_prof, T_prof
TYPE(gs_equil), POINTER :: eq
CHARACTER(LEN=25) :: tmp_str
REAL(r8) :: psi_ax, p_axis_eq, p_axis_nT
NULLIFY(n_prof, T_prof)
eq => b_sim%tkmr%gs_equil
tmp_str = 'tokamaker_n.prof'
CALL gs_profile_load(tmp_str,n_prof)
tmp_str = 'tokamaker_t.prof'
CALL gs_profile_load(tmp_str,T_prof)
n_prof%plasma_bounds = eq%plasma_bounds
T_prof%plasma_bounds = eq%plasma_bounds
psi_ax = eq%plasma_bounds(2)
p_axis_eq = eq%p_scale*eq%P%f(psi_ax)/mu0
n_scale = (p_axis_eq/(2.d0*elec_charge*(T_offset+T_scale*T_prof%fp(psi_ax))) - n_offset)/n_prof%fp(psi_ax)
b_sim%mug%den_scale = n_scale
CALL mug_set_nT_profiles(b_sim, n_prof, T_prof, n_scale, n_offset, T_scale, T_offset)
CALL xmhd_2d_freeze_eta_temp(b_sim%mug, b_sim%u)
p_axis_nT = 2.d0*elec_charge*(n_offset+n_scale*n_prof%fp(psi_ax))*(T_offset+T_scale*T_prof%fp(psi_ax))
WRITE(*,'(A,ES14.6,A,ES12.4,A,ES12.4)')' n_scale [m^-3] =',n_scale,'   axis pressure [Pa]: equilibrium',p_axis_eq, &
  '  2knT',p_axis_nT
END SUBROUTINE mug_init_nT
!---------------------------------------------------------------------------
!> Height Z [m] of the magnetic axis (O-point of the current equilibrium; mugtok_td refreshes it after each step)
!---------------------------------------------------------------------------
FUNCTION mug_axis_z(b_sim) RESULT(z)
TYPE(oft_mugtok_td), INTENT(in) :: b_sim
REAL(r8) :: z
z = b_sim%tkmr%gs_equil%o_point(2)
END FUNCTION mug_axis_z
!---------------------------------------------------------------------------
!> Read a coil-current table (see mug_coil_table); ncol must equal the number of coil regions
!---------------------------------------------------------------------------
SUBROUTINE coil_table_read(self, filename, ncol)
CLASS(mug_coil_table), INTENT(inout) :: self
CHARACTER(LEN=*), INTENT(in) :: filename !< Table file
INTEGER(i4), INTENT(in) :: ncol !< Number of coil regions
INTEGER(i4) :: io_unit, k, nc
OPEN(NEWUNIT=io_unit, FILE=TRIM(filename), STATUS='old', ACTION='read')
READ(io_unit,*) self%nt, nc
IF(nc /= ncol)CALL oft_abort('coil table: column count does not match the number of coil regions','coil_table_read',__FILE__)
ALLOCATE(self%t(self%nt), self%I(nc, self%nt))
DO k=1,self%nt
  READ(io_unit,*) self%t(k), self%I(:,k)
END DO
CLOSE(io_unit)
self%I = self%I*mu0
WRITE(*,'(3A,I6,A,ES12.4,A,ES12.4,A)')' Prescribed coil currents from ',TRIM(filename),':',self%nt, &
  ' times, t = ',self%t(1),' .. ',self%t(self%nt),' s'
END SUBROUTINE coil_table_read
!---------------------------------------------------------------------------
!> Coil currents at time tq (linear interpolation, end values held outside the table)
!---------------------------------------------------------------------------
SUBROUTINE coil_table_eval(self, tq, currs)
CLASS(mug_coil_table), INTENT(in) :: self
REAL(r8), INTENT(in) :: tq !< Time [s]
REAL(r8), INTENT(out) :: currs(:) !< Currents [mu0*A/turn]
INTEGER(i4) :: k
REAL(r8) :: w
IF(tq <= self%t(1))THEN
  currs = self%I(:,1); RETURN
END IF
IF(tq >= self%t(self%nt))THEN
  currs = self%I(:,self%nt); RETURN
END IF
DO k=1,self%nt-1
  IF(tq < self%t(k+1)) EXIT
END DO
w = (tq - self%t(k))/(self%t(k+1) - self%t(k))
currs = (1.d0 - w)*self%I(:,k) + w*self%I(:,k+1)
END SUBROUTINE coil_table_eval
!---------------------------------------------------------------------------
!> Write the initial density and temperature into fields 1 and 5 of b_sim%u from normalized flux-function
!! profiles (nhat, That = 1 on axis, evaluated via %fp as linterp values): inside the plasma (region-1 DOFs
!! within the plasma bounds) n = n_offset + n_scale*nhat(psihat) and T = T_offset + T_scale*That(psihat);
!! n = n_offset and T = T_offset everywhere else (including the DOFs pinned outside the MHD regions).
!! Field 1 holds n/den_scale, so set b_sim%mug%den_scale first. Call after setup_mhd (which sets the total
!! flux and the plasma bounds) and before loading a restart; then refreeze the Spitzer temperature
!! (xmhd_2d_freeze_eta_temp).
!---------------------------------------------------------------------------
SUBROUTINE mug_set_nT_profiles(b_sim, n_prof, T_prof, n_scale, n_offset, T_scale, T_offset)
TYPE(oft_mugtok_td), INTENT(inout) :: b_sim !< Simulation object (after setup_mhd)
CLASS(flux_func), INTENT(inout) :: n_prof !< Normalized density profile nhat(psihat)
CLASS(flux_func), INTENT(inout) :: T_prof !< Normalized temperature profile That(psihat)
REAL(r8), INTENT(in) :: n_scale !< Density scale [m^-3]
REAL(r8), INTENT(in) :: n_offset !< Density offset [m^-3] (outside the plasma), > 0
REAL(r8), INTENT(in) :: T_scale !< Temperature scale [eV]
REAL(r8), INTENT(in) :: T_offset !< Temperature offset [eV] (outside the plasma)
TYPE(gs_equil), POINTER :: eq
CLASS(oft_bmesh), POINTER :: mesh
CLASS(oft_scalar_bfem), POINTER :: lag
REAL(r8), POINTER, DIMENSION(:) :: n_vals, t_vals, eqpsi
INTEGER(i4), ALLOCATABLE :: cell_dofs(:)
REAL(r8) :: f_pos(3), coord(3), psi_dof, den
INTEGER(i4) :: ic, jd, gd
IF(n_offset <= 0.d0)CALL oft_abort('n_offset must be > 0 (the momentum and temperature equations divide by n)', &
  'mug_set_nT_profiles',__FILE__)
eq => b_sim%tkmr%gs_equil
mesh => eq%device%mesh
lag => eq%device%fe_rep
den = b_sim%mug%den_scale
n_prof%plasma_bounds = eq%plasma_bounds
T_prof%plasma_bounds = eq%plasma_bounds
NULLIFY(n_vals, t_vals, eqpsi)
CALL b_sim%u%get_local(n_vals, 1)
CALL b_sim%u%get_local(t_vals, 5)
CALL eq%psi%get_local(eqpsi) ! total poloidal flux (set by setup_mhd)
n_vals = n_offset/den
t_vals = T_offset
ALLOCATE(cell_dofs(lag%nce))
DO ic=1,mesh%nc
  IF(mesh%reg(ic) /= 1) CYCLE ! plasma region only
  CALL lag%ncdofs(ic, cell_dofs)
  DO jd=1,lag%nce
    gd = cell_dofs(jd)
    CALL oft_blag_npos(lag, ic, jd, f_pos)
    coord = mesh%log2phys(ic, f_pos)
    psi_dof = eqpsi(gd)
    IF(gs_test_bounds(eq, coord(1:2)) .AND. (psi_dof > eq%plasma_bounds(1)))THEN
      n_vals(gd) = (n_offset + n_scale*n_prof%fp(psi_dof))/den
      t_vals(gd) = T_offset + T_scale*T_prof%fp(psi_dof)
    END IF
  END DO
END DO
DEALLOCATE(cell_dofs)
CALL b_sim%u%restore_local(n_vals, 1)
CALL b_sim%u%restore_local(t_vals, 5)
DEALLOCATE(n_vals, t_vals, eqpsi)
END SUBROUTINE mug_set_nT_profiles
END MODULE mug_driver_init
