!---------------------------------------------------------------------------
!> @file mug_dt_control.F90
!
!> Adaptive timestep controller shared by the MUG tokamak drivers (sparc_vde),
!! moved out of oft_mugtok_td: oft_mugtok_td%step takes one step (with its own failure retries and
!! dt halving) and the driver chooses the next dt.
!!
!! After each accepted step, next_dt sets dt_next = its_target*sum(dt)/sum(GMRES its) over the last
!! nhist_max steps that started with a freshly rebuilt preconditioner (the xmhd.F90 scheme; steps with a
!! reused LU are left out, so the GMRES growth of an aging LU does not shrink dt). The change per step is
!! limited to [shrink_min, grow_max]*dt, capped at dt_max (> 0), with no growth right after a step that
!! needed retries (which also restarts the history). Call reset on a phase change.
!---------------------------------------------------------------------------
MODULE mug_dt_control
USE oft_base
IMPLICIT NONE
PRIVATE
!---------------------------------------------------------------------------
!> Adaptive dt controller state and settings
!---------------------------------------------------------------------------
TYPE, PUBLIC :: mug_dt_controller
  INTEGER(i4) :: its_target = 20 !< Target GMRES iterations per step
  INTEGER(i4) :: nhist_max = 5 !< Number of steps in the dt/GMRES history (at most 50)
  REAL(r8) :: dt_max = 0.d0 !< Largest dt [s] (0: no cap)
  REAL(r8) :: grow_max = 1.25d0 !< Largest dt increase factor per step
  REAL(r8) :: shrink_min = 0.5d0 !< Smallest dt decrease factor per step
  INTEGER(i4) :: nhist = 0 !< Steps in the history
  REAL(r8) :: hist_dt(50) = 0.d0 !< dt of the last nhist steps (most recent first)
  INTEGER(i4) :: hist_its(50) = 0 !< GMRES iterations of the last nhist steps (most recent first)
CONTAINS
  !> Clear the history (e.g. on a phase change)
  PROCEDURE :: reset => dtc_reset
  !> Record an accepted step and return the dt for the next one
  PROCEDURE :: next_dt => dtc_next_dt
END TYPE mug_dt_controller
CONTAINS
!---------------------------------------------------------------------------
!> Clear the history
!---------------------------------------------------------------------------
SUBROUTINE dtc_reset(self)
CLASS(mug_dt_controller), INTENT(inout) :: self
self%nhist = 0
END SUBROUTINE dtc_reset
!---------------------------------------------------------------------------
!> Record the accepted step (dt actually taken, its GMRES iterations, retries, and whether it started with a
!! freshly rebuilt preconditioner) and return the dt for the next step
!---------------------------------------------------------------------------
FUNCTION dtc_next_dt(self, dt, lin_its, nretry, fresh_pre) RESULT(dt_new)
CLASS(mug_dt_controller), INTENT(inout) :: self
REAL(r8), INTENT(in) :: dt !< dt of the accepted step [s] (after any retries)
INTEGER(i4), INTENT(in) :: lin_its !< GMRES iterations of the step
INTEGER(i4), INTENT(in) :: nretry !< Extra Newton attempts of the step (stale-LU retries and dt halvings)
LOGICAL, INTENT(in) :: fresh_pre !< The step started with a freshly rebuilt preconditioner (oft_mugtok_td%pre_rebuilt)
REAL(r8) :: dt_new
INTEGER(i4) :: nh
IF(nretry>0)self%nhist = 0 ! retries: restart the history from this step
nh = MAX(1,MIN(self%nhist_max,SIZE(self%hist_dt)))
IF(fresh_pre)THEN ! only steps with a fresh preconditioner enter the history
  self%hist_dt(2:nh) = self%hist_dt(1:nh-1)
  self%hist_its(2:nh) = self%hist_its(1:nh-1)
  self%hist_dt(1) = dt
  self%hist_its(1) = lin_its
  self%nhist = MIN(self%nhist+1,nh)
END IF
IF(self%nhist==0)THEN
  dt_new = dt
ELSE IF(SUM(self%hist_its(1:self%nhist))>0)THEN
  dt_new = REAL(self%its_target,8)*SUM(self%hist_dt(1:self%nhist))/REAL(SUM(self%hist_its(1:self%nhist)),8)
ELSE
  dt_new = self%grow_max*dt
END IF
dt_new = MAX(MIN(dt_new,self%grow_max*dt),self%shrink_min*dt)
IF(nretry>0)dt_new = MIN(dt_new,dt) ! no growth right after a failure
IF(self%dt_max>0.d0)dt_new = MIN(dt_new,self%dt_max)
END FUNCTION dtc_next_dt
END MODULE mug_dt_control
