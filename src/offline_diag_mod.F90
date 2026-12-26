module offline_diag_mod

  ! Bookkeeping for the OFFLINE driver's conservation diagnostics.
  !
  ! The tracer budget of the wet domain is
  !
  !   d(inventory)/dt = flux through the domain edges and through the faces
  !                     between wet and dry cells (open boundaries and rivers)
  !                   + surface flux (stflx)  + CDR releases
  !
  ! The only term the driver cannot form from its own arrays is the advective
  ! flux through the edge and river faces, which step3d_t computes (FX, FE) and
  ! then differences. step3d_t therefore calls offline_acc_bry_flux right after
  ! it forms FX and FE, and this module accumulates the net inflow here. It is a
  ! module of its own, not part of offline_step_mod, because offline_step_mod
  ! uses step3d_t.
  !
  ! Faces are owned by the rank holding the cell east (north) of them, plus the
  ! east (north) edge faces of the domain, so no face is counted twice under MPI.
  ! A face counts with sign (wet(east cell) - wet(west cell)), so a face between
  ! two wet cells counts zero and only edge and wet/dry faces remain.
  !
  ! The advective flux comes from step3d_t; the horizontal diffusive flux (t3dmix,
  ! TS_DIF2: tnu2 and the open-boundary sponge, which is not small where the
  ! tracer differs across the boundary) from t3dmix.  TS_DIF4 is not included.

#include "set_global_definitions.h"

  use open_boundary_mod, only: ew_periodic, ns_periodic
  use param, only: np_xi, np_eta, nt
  use dimensions, only: inode, jnode, nx, ny
  use grid, only: rmask
  use offline_substep_mod, only: in_inner_pass

  implicit none
  private

  ! faces that carry net inflow into the wet domain, u-type (i,j) and v-type
  integer(kind=4), public :: nfu = 0, nfv = 0
  integer(kind=4), public, allocatable :: fu_i(:), fu_j(:), fv_i(:), fv_j(:)
  real(kind=8),    public, allocatable :: fu_s(:), fv_s(:)     ! +1 / -1

  ! cumulative net advective inflow on this rank, [tracer unit * m3/s * k-sum],
  ! to be multiplied by dt at the point of use (the driver does this each step)
  real(kind=8), public, allocatable :: bflx(:)

  ! the step3d_t and t3dmix call sites accumulate only when the budget is printed
  ! (offline_diagnostics): no face lists, no per-level calls otherwise
  logical, public :: bry_flux_on = .false.

  public :: init_offline_diag, offline_acc_bry_flux

contains

!----------------------------------------------------------------------
  subroutine init_offline_diag( on )  ![
    ! Build the face lists from the (static) land mask, if the budget is wanted (on).
    implicit none
    logical, intent(in) :: on
    integer(kind=4) :: i, j, iface, nu, nv
    real(kind=8)    :: wet_w, wet_e

    bry_flux_on = on
    if (.not. on) return

    allocate( bflx(nt) ) ; bflx = 0._8

    do iface=1,2          ! pass 1 counts, pass 2 fills
      nu = 0 ; nv = 0
      do j=1,ny
        do i=1,nx+1
          if (i == nx+1 .and. .not.(EASTERN_EDGE)) cycle     ! owned by the next rank
          wet_e = 0._8 ; wet_w = 0._8
          if (i <= nx) wet_e = rmask(i,j)
          if (i == nx+1) wet_e = 0._8                        ! outside the domain
          if (i >= 2 .or. .not.(WESTERN_EDGE)) wet_w = rmask(i-1,j)
          if (wet_e /= wet_w) then
            nu = nu + 1
            if (iface == 2) then
              fu_i(nu) = i ; fu_j(nu) = j ; fu_s(nu) = wet_e - wet_w
            endif
          endif
        enddo
      enddo
      do j=1,ny+1
        do i=1,nx
          if (j == ny+1 .and. .not.(NORTHERN_EDGE)) cycle
          wet_e = 0._8 ; wet_w = 0._8
          if (j <= ny) wet_e = rmask(i,j)
          if (j >= 2 .or. .not.(SOUTHERN_EDGE)) wet_w = rmask(i,j-1)
          if (wet_e /= wet_w) then
            nv = nv + 1
            if (iface == 2) then
              fv_i(nv) = i ; fv_j(nv) = j ; fv_s(nv) = wet_e - wet_w
            endif
          endif
        enddo
      enddo
      if (iface == 1) then
        nfu = nu ; nfv = nv
        allocate( fu_i(nfu), fu_j(nfu), fu_s(nfu) )
        allocate( fv_i(nfv), fv_j(nfv), fv_s(nfv) )
      endif
    enddo

  end subroutine init_offline_diag  !]

!----------------------------------------------------------------------
  subroutine offline_acc_bry_flux( itrc, istr,iend,jstr,jend, FX,FE, scale )  ![
    ! Add the net inflow through the listed faces for tracer itrc at one level.
    ! FX(i,j) is the flux through the west face of cell (i,j) in +xi, FE(i,j)
    ! through its south face in +eta, as step3d_t forms them; scale = -1 for
    ! t3dmix, whose FX,FE are minus the flux in the +xi/+eta direction.
    ! FX,FE cover only the tile, so a face is counted by the tile that owns it:
    ! the one whose cells lie east (north) of it, or, on the eastern (northern)
    ! most tile of the rank, the face just beyond the last cell.
    implicit none
    integer(kind=4), intent(in) :: itrc, istr,iend,jstr,jend
    real(kind=8),    intent(in) :: FX(istr-2:iend+2,jstr-2:jend+2)
    real(kind=8),    intent(in) :: FE(istr-2:iend+2,jstr-2:jend+2)
    real(kind=8),    intent(in) :: scale
    integer(kind=4) :: iface
    integer(kind=4) :: i, j
    real(kind=8)    :: acc

    if (in_inner_pass()) return     ! the sub-steps of a zone leave the budget to the ordinary step that follows
    acc = 0._8
    do iface=1,nfu
      i = fu_i(iface) ; j = fu_j(iface)
      if (j < jstr .or. j > jend) cycle
      if (i < istr .or. i > iend+1) cycle
      if (i == iend+1 .and. iend /= nx) cycle     ! first face of the next tile
      acc = acc + fu_s(iface)*FX(i,j)
    enddo
    do iface=1,nfv
      i = fv_i(iface) ; j = fv_j(iface)
      if (i < istr .or. i > iend) cycle
      if (j < jstr .or. j > jend+1) cycle
      if (j == jend+1 .and. jend /= ny) cycle
      acc = acc + fv_s(iface)*FE(i,j)
    enddo
    bflx(itrc) = bflx(itrc) + scale*acc

  end subroutine offline_acc_bry_flux  !]

end module offline_diag_mod
