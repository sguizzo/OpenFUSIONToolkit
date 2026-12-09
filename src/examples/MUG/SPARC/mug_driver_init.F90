!---------------------------------------------------------------------------
!> @file mug_driver_init.F90
!
!> Initial-condition helpers shared by the MUG tokamak drivers (sparc_vde):
!! oft_mugtok_td only receives the initial fields; the profile shapes, scales and offsets live here.
!---------------------------------------------------------------------------
MODULE mug_driver_init
USE oft_base
USE oft_mesh_type, ONLY: oft_bmesh
USE oft_lag_basis, ONLY: oft_scalar_bfem, oft_blag_npos
USE oft_gs, ONLY: gs_equil, gs_test_bounds, flux_func
USE mugtok_td, ONLY: oft_mugtok_td
IMPLICIT NONE
PRIVATE
PUBLIC :: mug_set_nT_profiles
CONTAINS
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
