module set_nudgcof_mod
#include "set_global_definitions.h"
  use open_boundary_mod, only: obc_west, obc_east, obc_south, obc_north,&
  &  ew_periodic, ns_periodic
  implicit none
  private

  public :: set_nudgcof
contains

  subroutine set_nudgcof (tile)  ! Set up nudging-to-climatology

    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use private_scratch, only: a2d

    implicit none                  ! inverse time-scale coeffcients
    integer(kind=4) tile                   ! (units [1/sec])

# include "compute_tile_bounds.h"
    call set_nudgcof_tile (istr,iend,jstr,jend, A2d(1,1))
  end subroutine set_nudgcof

  subroutine set_nudgcof_tile (istr,iend,jstr,jend, wrk)
    use dimensions, only: inode, jnode
    use param, only: isw_corn, jsw_corn, llm, mmm, mynode,&
    &ieast, iwest, jnorth, jsouth
    use dimensions, only: npx, npy
    use mixing, only:  sponge_size, visc2_r,&
    &visc2_p, diff2
    use scalars, only: nt, pi, v_sponge, v_sponge_trc, sponge_profile

    implicit none
    integer(kind=4) istr,iend,jstr,jend
    real(kind=8) wrk(PRIVATE_2D_SCRATCH_ARRAY)
    integer(kind=4) i,j, isp , I1,I0,I2,J1,J0,J2, ibnd,itrc
    real(kind=8) cff,cff1,cff2,cff3, frac, Tau
    logical cosine

# include "compute_extended_bounds.h"

    cosine = sponge_profile == 'cosine'

!
! The following code segment is rather a generic code go setup
! constant-slope, "flat-top" roof shaped nudging and sponge bands
! along open boundaries, if any. Adopted from Pierrick Penven.
!
    sponge_size = 15                      ! number of interior points in sponge layer (excludes buffer)
    isp = sponge_size+1                   ! ROMS uses isp which includes buffer point

    if (mynode==0) write(*,'(/1x,A,I3,A)')&
    &'Sponge layer = ',sponge_size,' interior grid points.'

    ! Note that i+iSW_corn and
    do j=max(-1,jstrR-1),jendR            ! j+jSW_corn are indices on
      do i=max(-1,istrR-1),iendR          ! the physical grid (a.k.a.
        ibnd=isp                          ! absolute indices).
#  ifdef MPI
        if (obc_west) then
          ibnd=min(ibnd,         i+iSW_corn )
        endif
        if (obc_east) then
          ibnd=min(ibnd, LLm+1 -(i+iSW_corn))
        endif
        if (obc_south) then
          ibnd=min(ibnd,         j+jSW_corn )
        endif
        if (obc_north) then
          ibnd=min(ibnd, MMm+1 -(j+jSW_corn))
        endif
#  else
        if (obc_west) then
          ibnd=min(ibnd,      i)
        endif
        if (obc_east) then
          ibnd=min(ibnd, Lm+1-i)
        endif
        if (obc_south) then
          ibnd=min(ibnd,      j)
        endif
        if (obc_north) then
          ibnd=min(ibnd, Mm+1-j)
        endif
#  endif
        if (cosine) then   ! V_SPONGE_SETTINGS sponge_profile = 'cosine'
          wrk(i,j)=0.5_8 + 0.5_8*cos(pi*float(ibnd)/float(isp))
        else
          wrk(i,j)=float(isp-ibnd)/float(isp)  ! 1 on the boundary row, 0 from isp points in
        endif
      enddo
    enddo

    do j=jstrR,jendR
      do i=istrR,iendR
        visc2_r(i,j)=visc2_r(i,j)+v_sponge*wrk(i,j)
      enddo
    enddo

    do j=jstr,jendR        ! viscosity at psi points
      do i=istr,iendR
        visc2_p(i,j)=visc2_p(i,j)+0.25_8*v_sponge*( wrk(i,j)&
        &+wrk(i-1,j)+wrk(i,j-1)+wrk(i-1,j-1))
      enddo
    enddo

    do itrc=1,NT           ! diffusivity for the tracers
      do j=jstrR,jendR
        do i=istrR,iendR
          diff2(i,j,itrc)=diff2(i,j,itrc)+v_sponge_trc*wrk(i,j)
        enddo
      enddo
    enddo
  end subroutine set_nudgcof_tile
end module set_nudgcof_mod
