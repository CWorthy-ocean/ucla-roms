module advection

  ! Tracer vertical advection adapted from CESR-lab/ucla-roms branch
  ! adv_module (src/advection.F).  Horizontal tracer fluxes stay in
  ! compute_horiz_tracer_fluxes.h (including upstream_ts_land_curv).
  ! Momentum advection is unchanged.
  !
  ! Default vertical scheme is thickness-aware U3: the LF-AM3 predictor
  ! uses thickness-aware C4 (centered, no dissipation), and the corrector
  ! uses thickness-aware U3. Each tracer can instead use thickness-aware C4
  ! in both steps, or the old parabolic-spline reconstruction: vscheme of
  ! tracer_adv_mod, from TRACER_ADVECTION_SETTINGS (and parabolic_splines in
  ! NUMERICS_SETTINGS).
  !
  ! Thickness-aware faces use a local parabola that matches the cell
  ! averages of three adjacent layers in physical z (layer thickness Hz),
  ! not uniform s-index spacing.  At interface k (between layers k and k+1):
  !   dlt(k) = (t(k+1)-t(k)) / (Hz(k)+Hz(k+1))
  !   tlin   = (Hz(k+1)*t(k) + Hz(k)*t(k+1)) / (Hz(k)+Hz(k+1))
  !   t+     = tlin - Hz(k)*Hz(k+1)*(dlt(k)-dlt(k-1))
  !                    / (Hz(k-1)+Hz(k)+Hz(k+1))     (We > 0)
  !   t-     = tlin - Hz(k)*Hz(k+1)*(dlt(k+1)-dlt(k))
  !                    / (Hz(k)+Hz(k+1)+Hz(k+2))     (We < 0)
  ! t+ is exact for the parabola through the averages of layers k-1,k,k+1
  ! and t- for layers k,k+1,k+2.  C4 uses (t+ + t-)/2; U3 uses the upwind
  ! face.  On a uniform grid these reduce to the classical (5,2,-1)/6
  ! upwind and (7,7,-1,-1)/12 centered stencils.
  !
  ! Boundary closures: dlt(0)=0 and dlt(nz)=0 (zero tracer gradient across
  ! the bottom and the free surface) with mirrored thicknesses Hz(0)=Hz(1)
  ! and Hz(nz+1)=Hz(nz).  On a uniform grid this reproduces the one-sided
  ! C4 closures of the previous compute_vert_tracer_fluxes.h at both ends:
  !   face(1)    = 0.5*t(1)  + 7/12*t(2)    - 1/12*t(3)
  !   face(nz-1) = 0.5*t(nz) + 7/12*t(nz-1) - 1/12*t(nz-2)
  !
  ! Index bounds: callers pass their tile bounds istr,iend together with a
  ! flux array dimensioned like PRIVATE_1D_SCRATCH_ARRAY (istr-2:iend+2),
  ! so nothing here assumes istr=1 or iend=nx.  Only Fz(istr:iend,0:nz)
  ! is set.
  !
  ! Pay attention!
  ! The t_vadv routines overwrite advective fluxes (Fz).

#include "set_global_definitions.h"

  use dimensions, only: nz
  use ocean_vars, only: Hz, We
  use tracers, only: t
  use scalars, only: nrhs
  use param, only: mynode
  use numerics_settings_mod, only: adv_isoneutral
  use tracer_adv_mod, only: vscheme, VSCHEME_C4, VSCHEME_SPLINE, first_thickness_aware

  implicit none

  private

  ! Thickness-only coefficients of the thickness-aware faces for the current
  ! row j: rH = 1/(Hz(k)+Hz(k+1)), cP = Hz(k)Hz(k+1)/(Hz(k-1)+Hz(k)+Hz(k+1)),
  ! cM = Hz(k)Hz(k+1)/(Hz(k)+Hz(k+1)+Hz(k+2)). The main callers (pre_step3d and
  ! step3d_t) loop tracers inside rows starting at itrc=1, so the coefficients
  ! are refilled on the call of the first tracer that uses them
  ! (first_thickness_aware: tracer 1 unless it uses splines) and reused by later tracers. The split-flux
  ! corrector of step3d_t instead visits all rows for one tracer at a time (a
  ! later tracer first, never itrc=1 on a new row), so the cache is also
  ! refreshed whenever the row differs from the cached one (last_j), and the
  ! split corrector and the row loop after it reset the cache first
  ! (t_vadv_reset_cache), so a tile with a single row, or a split itrc=1, never
  ! reuses coefficients of an earlier Hz.
  ! Not thread-safe: assumes one tile per MPI rank (no OpenMP tiling).
  real(kind=8), allocatable, dimension(:,:) :: rH, cP, cM
  integer(kind=4), save :: last_j = -huge(1)    ! row the coefficients belong to

  public :: init_advection
  public :: t_vadv_pre
  public :: t_vadv_cor
  public :: t_vadv_reset_cache

contains

!------------------------------------------------------------------------------
  subroutine t_vadv_reset_cache
    ! The next call refreshes the Hz-only coefficients whatever its row
    last_j = -huge(1)
  end subroutine t_vadv_reset_cache

!------------------------------------------------------------------------------
  subroutine init_advection

    if (mynode == 0) then
      if (adv_isoneutral) then
        write(*,*) 'Horizontal tracer advection: C4, with isoneutral hyperdiffusion (adv_isoneutral)'
      endif
    endif

  end subroutine init_advection

!------------------------------------------------------------------------------
  subroutine t_vadv_pre(Fz, istr, iend, j, itrc)

    integer(kind=4), intent(in)  :: istr, iend, j, itrc
    real(kind=8),    intent(out) :: Fz(istr-2:iend+2, 0:nz)

    if (vscheme(itrc) == VSCHEME_SPLINE) then
      call t_vadv_spline(Fz, istr, iend, j, itrc)
    else
      ! U3: leave the dissipative part of U3 for the corrector step
      call t_vadv_c4(Fz, istr, iend, j, itrc)
    endif

  end subroutine t_vadv_pre

!------------------------------------------------------------------------------
  subroutine t_vadv_cor(Fz, istr, iend, j, itrc)

    integer(kind=4), intent(in)  :: istr, iend, j, itrc
    real(kind=8),    intent(out) :: Fz(istr-2:iend+2, 0:nz)

    select case (vscheme(itrc))
    case (VSCHEME_SPLINE)
      call t_vadv_spline(Fz, istr, iend, j, itrc)
    case (VSCHEME_C4)
      ! C4 in the corrector too: no upwind (numerical) diffusion
      call t_vadv_c4(Fz, istr, iend, j, itrc)
    case default
      call t_vadv_up3(Fz, istr, iend, j, itrc)
    end select

  end subroutine t_vadv_cor

!------------------------------------------------------------------------------
  subroutine t_vadv_spline(Fz, istr, iend, j, itrc)

    integer(kind=4), intent(in)  :: istr, iend, j, itrc
    real(kind=8),    intent(out) :: Fz(istr-2:iend+2, 0:nz)
    integer(kind=4) :: i, k
    real(kind=8) :: cff
    real(kind=8) :: CF(istr:iend, 0:nz)

    do i=istr,iend
      CF(i,1)=1._8
      Fz(i,0)=2.0_8*t(i,j,1,nrhs,itrc)
    enddo
    do k=1,nz-1,+1    !--> recursive
      do i=istr,iend
        cff=1._8/(2._8*Hz(i,j,k)+Hz(i,j,k+1)*(2._8-CF(i,k)))
        CF(i,k+1)=cff*Hz(i,j,k)
        Fz(i,k)=cff*( 3._8*( Hz(i,j,k  )*t(i,j,k+1,nrhs,itrc) &
                           +Hz(i,j,k+1)*t(i,j,k  ,nrhs,itrc)) &
                                  -Hz(i,j,k+1)*Fz(i,k-1))
      enddo
    enddo
    do i=istr,iend
      Fz(i,nz)=(2._8*t(i,j,nz,nrhs,itrc)-Fz(i,nz-1))/(1._8-CF(i,nz))
    enddo
    do k=nz-1,0,-1    !<-- recursive
      do i=istr,iend
        Fz(i,k)=Fz(i,k)-CF(i,k+1)*Fz(i,k+1)
        Fz(i,k+1)=Fz(i,k+1)*We(i,j,k+1)  ! Convert interface value
      enddo                               ! into vertical flux
    enddo
    do i=istr,iend
      Fz(i,nz)=0._8                       ! Set top and bottom
      Fz(i,0)=0._8                        ! boundary conditions.
    enddo

  end subroutine t_vadv_spline

!------------------------------------------------------------------------------
  subroutine thickness_aware_ifaces(istr, iend, j, itrc, tplus, tminus)

    integer(kind=4), intent(in)  :: istr, iend, j, itrc
    real(kind=8),    intent(out) :: tplus(istr:iend,nz), tminus(istr:iend,nz)
    integer(kind=4) :: i, k
    real(kind=8) :: dlt(istr:iend,0:nz)
    real(kind=8) :: tlin, hk, hkp, hkm, hkp2

    if (.not. allocated(rH)) then
      allocate(rH(lbound(Hz,1):ubound(Hz,1), nz))
      allocate(cP(lbound(Hz,1):ubound(Hz,1), nz))
      allocate(cM(lbound(Hz,1):ubound(Hz,1), nz))
    endif

    if (itrc == first_thickness_aware .or. j /= last_j) then  ! new row: refresh Hz-only factors
      last_j = j
      do k=1,nz-1
        do i=istr,iend
          hk  = Hz(i,j,k)
          hkp = Hz(i,j,k+1)
          if (k >= 2) then
            hkm = Hz(i,j,k-1)
          else
            hkm = hk                      ! mirrored Hz(0)=Hz(1)
          endif
          if (k <= nz-2) then
            hkp2 = Hz(i,j,k+2)
          else
            hkp2 = hkp                    ! mirrored Hz(nz+1)=Hz(nz)
          endif
          rH(i,k) = 1._8/max(hk+hkp, 1.d-30)
          cP(i,k) = hk*hkp/max(hkm+hk+hkp, 1.d-30)
          cM(i,k) = hk*hkp/max(hk+hkp+hkp2, 1.d-30)
        enddo
      enddo
    endif

    do k=1,nz-1
      do i=istr,iend
        dlt(i,k) = (t(i,j,k+1,nrhs,itrc)-t(i,j,k,nrhs,itrc))*rH(i,k)
      enddo
    enddo
    do i=istr,iend
      dlt(i,0)  = 0._8                    ! zero gradient across the bottom
      dlt(i,nz) = 0._8                    ! and across the free surface
    enddo

    do k=1,nz-1
      do i=istr,iend
        tlin = (Hz(i,j,k+1)*t(i,j,k,nrhs,itrc) + Hz(i,j,k)*t(i,j,k+1,nrhs,itrc))&
               *rH(i,k)
        tplus(i,k)  = tlin - cP(i,k)*(dlt(i,k)-dlt(i,k-1))
        tminus(i,k) = tlin - cM(i,k)*(dlt(i,k+1)-dlt(i,k))
      enddo
    enddo

  end subroutine thickness_aware_ifaces

!------------------------------------------------------------------------------
  subroutine t_vadv_up3(Fz, istr, iend, j, itrc)

    integer(kind=4), intent(in)  :: istr, iend, j, itrc
    real(kind=8),    intent(out) :: Fz(istr-2:iend+2, 0:nz)
    integer(kind=4) :: i, k
    real(kind=8) :: tplus(istr:iend,nz), tminus(istr:iend,nz)

    call thickness_aware_ifaces(istr, iend, j, itrc, tplus, tminus)

    do k=1,nz-1
      do i=istr,iend
        Fz(i,k) = tplus(i,k)*max(We(i,j,k),0._8) &
                + tminus(i,k)*min(We(i,j,k),0._8)
      enddo
    enddo

    Fz(istr:iend,0 ) = 0._8
    Fz(istr:iend,nz) = 0._8

  end subroutine t_vadv_up3

!------------------------------------------------------------------------------
  subroutine t_vadv_c4(Fz, istr, iend, j, itrc)

    integer(kind=4), intent(in)  :: istr, iend, j, itrc
    real(kind=8),    intent(out) :: Fz(istr-2:iend+2, 0:nz)
    integer(kind=4) :: i, k
    real(kind=8) :: tplus(istr:iend,nz), tminus(istr:iend,nz)

    call thickness_aware_ifaces(istr, iend, j, itrc, tplus, tminus)

    do k=1,nz-1
      do i=istr,iend
        Fz(i,k) = 0.5_8*(tplus(i,k)+tminus(i,k))*We(i,j,k)
      enddo
    enddo

    Fz(istr:iend,0)  = 0._8
    Fz(istr:iend,nz) = 0._8

  end subroutine t_vadv_c4

end module advection
