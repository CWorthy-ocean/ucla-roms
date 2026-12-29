module v3dbc_mod

#include "set_global_definitions.h"
  use open_boundary_mod, only: obc_west, obc_east, obc_south, obc_north, obc_m3_orlanski,&
  &  obc_rad_normal, obc_rad_npo, use_m3_boundary_data, obc_m3_rad_baroclinic,&
  &  ew_periodic, ns_periodic
  implicit none
  private
  public :: v3dbc_tile

contains

  subroutine v3dbc_tile (istr,iend,jstr,jend, grad)

! Set lateral boundary conditions for ETA-component velocity
! v(:,:,:,nnew)
    use param, only: ieast, iwest, jnorth, jsouth, np_xi, np_eta
    use dimensions, only: inode, jnode, nx
    use boundary, only: v_south, v_north, v_west, v_east
    use grid, only: pmask, pn, vmask, pm
    use ocean_vars, only: v, u
    use scalars, only: dt, nz, nnew, nrhs, nstp, gamma2
    use open_boundary_mod, only: ubind
    use sponge_tune, only:&
    &ub_south, ub_north, ub_west,&
    &ub_east, apply_sponge_tune

    implicit none
    integer(kind=4) istr,iend,jstr,jend, i,j,k
    real(kind=8) grad(PRIVATE_2D_SCRATCH_ARRAY), cx,cy, cext, cff,&
    &dtfwd, dft,dfx,dfy
    ! Depth means removed by the radiation of the normal component (0 without
    ! obc_m3_rad_baroclinic): side point at nstp, 1st inner point at nstp and nnew,
    ! 2nd inner point at nnew, boundary data
    real(kind=8) :: mb(0:nx+1), m1s(0:nx+1), m1n(0:nx+1), m2n(0:nx+1), md(0:nx+1)
    real(kind=8), parameter :: eps=1.D-33

# include "compute_auxiliary_bounds.h"

    if (PRED_STAGE) then    ! because predictor sub-step advances
      dtfwd=0.5_8*dt          ! u, v, t to "n+1/2", the forward step
    else                    ! employed here for upstream advection
      dtfwd=dt              ! in the vicinity of open boundary is
    endif                   ! actually a halfstep.

# define dt illegal

    if (SOUTHERN_EDGE) then
      if (obc_south) then
        if (obc_m3_orlanski) then
          mb=0._8 ; m1s=0._8 ; m1n=0._8 ; m2n=0._8 ; md=0._8
          if (obc_m3_rad_baroclinic) then
            do i=istr-1,iend+1
              mb(i) =depth_mean_v(i,jstr,v(i,jstr,1:nz,nstp))
              m1s(i)=depth_mean_v(i,jstr+1,v(i,jstr+1,1:nz,nstp))
              m1n(i)=depth_mean_v(i,jstr+1,v(i,jstr+1,1:nz,nnew))
              m2n(i)=depth_mean_v(i,jstr+2,v(i,jstr+2,1:nz,nnew))
            enddo
            if (use_m3_boundary_data) then
              do i=istr,iend
                md(i)=depth_mean_v(i,jstr,v_south(i,1:nz))
              enddo
            endif
          endif
          do k=1,nz                            ! Southern edge radiation
            do i=istr,iend+1                  ! ======== ==== =========
              grad(i,jstr  )=((v(i,jstr  ,k,nstp)-mb(i))-(v(i-1,jstr  ,k,nstp)-mb(i-1)))&
              &*pmask(i,jstr)
              grad(i,jstr+1)=((v(i,jstr+1,k,nstp)-m1s(i))-(v(i-1,jstr+1,k,nstp)-m1s(i-1)))&
              &*pmask(i,jstr+1)
            enddo
            do i=istr,iend
              dft=(v(i,jstr+1,k,nstp)-m1s(i))-(v(i,jstr+1,k,nnew)-m1n(i))
              dfx=(v(i,jstr+1,k,nnew)-m1n(i))-(v(i,jstr+2,k,nnew)-m2n(i))

              if (obc_rad_normal) then
                cy=0._8 ; cff=max(dfx*dfx, eps)
              else
                if (dft*(grad(i,jstr+1)+grad(i+1,jstr+1)) > 0._8) then
                  dfy=grad(i,jstr+1)
                else
                  dfy=grad(i+1,jstr+1)
                endif
                cff=max(dfx*dfx+dfy*dfy, eps)
                if (obc_rad_npo) then
                  cy=0._8
                else
                  cy=min(cff,max(dft*dfy,-cff))
                endif
              endif

              cx=dft*dfx
              if (cx < 0._8) then     !--> cancel, if inflow
                cx=0._8 ; cy=0._8
                if (use_m3_boundary_data) then
                  if (v_south(i,k) > 0._8) then
                    cext=v_south(i,k)
                  else
                    cext=ubind
                  endif
                  cext=cext * dtfwd * 0.5_8*(pn(i,jstr-1)+pn(i,jstr))
                endif
              else
                cext=0._8
              endif

              v(i,jstr,k,nnew)=( cff*(v(i,jstr,k,nstp)-mb(i))&
              &+cx*(v(i,jstr+1,k,nnew)-m1n(i))&
              &-max(cy,0._8)*grad(i  ,jstr)&
              &-min(cy,0._8)*grad(i+1,jstr)&
              &)/(cff+cx)
              if (use_m3_boundary_data) then
                if (apply_sponge_tune) cext = max(cext,min(ub_south(i),1.0_8))
                v(i,jstr,k,nnew)=(1._8-cext)*v(i,jstr,k,nnew)&
                &+cext*(v_south(i,k)-md(i))
              endif
              if (obc_m3_rad_baroclinic) v(i,jstr,k,nnew)=v(i,jstr,k,nnew)+mb(i)
              v(i,jstr,k,nnew)=v(i,jstr,k,nnew)*vmask(i,jstr)
            enddo
          enddo

        else
          do k=1,nz
            do i=istr,iend
              v(i,jstr,k,nnew)=v(i,jstr+1,k,nnew)&  ! gradient (default)
              &*vmask(i,jstr)
            enddo
          enddo
        endif
      else
        do k=1,nz                               ! Southern edge closed
          do i=istr,iend                       ! ======== ==== ======
            v(i,jstr,k,nnew)=0._8                ! (no-flux, default)
          enddo
        enddo
      endif
    endif         !<-- SOUTHERN_EDGE



    if (NORTHERN_EDGE) then
      if (obc_north) then
        if (obc_m3_orlanski) then
          mb=0._8 ; m1s=0._8 ; m1n=0._8 ; m2n=0._8 ; md=0._8
          if (obc_m3_rad_baroclinic) then
            do i=istr-1,iend+1
              mb(i) =depth_mean_v(i,jend+1,v(i,jend+1,1:nz,nstp))
              m1s(i)=depth_mean_v(i,jend,v(i,jend,1:nz,nstp))
              m1n(i)=depth_mean_v(i,jend,v(i,jend,1:nz,nnew))
              m2n(i)=depth_mean_v(i,jend-1,v(i,jend-1,1:nz,nnew))
            enddo
            if (use_m3_boundary_data) then
              do i=istr,iend
                md(i)=depth_mean_v(i,jend+1,v_north(i,1:nz))
              enddo
            endif
          endif
          do k=1,nz                            ! Northern edge radiation
            do i=istr,iend+1                  ! ======== ==== =========
              grad(i,jend  )=((v(i,jend  ,k,nstp)-m1s(i))-(v(i-1,jend  ,k,nstp)-m1s(i-1)))&
              &*pmask(i,jend)
              grad(i,jend+1)=((v(i,jend+1,k,nstp)-mb(i))-(v(i-1,jend+1,k,nstp)-mb(i-1)))&
              &*pmask(i,jend+1)
            enddo
            do i=istr,iend
              dft=(v(i,jend,k,nstp)-m1s(i))-(v(i,jend  ,k,nnew)-m1n(i))
              dfx=(v(i,jend,k,nnew)-m1n(i))-(v(i,jend-1,k,nnew)-m2n(i))

              if (obc_rad_normal) then
                cy=0._8 ; cff=max(dfx*dfx, eps)
              else
                if (dft*(grad(i,jend)+grad(i+1,jend)) > 0._8) then
                  dfy=grad(i,jend)
                else
                  dfy=grad(i+1,jend)
                endif
                cff=max(dfx*dfx+dfy*dfy, eps)
                if (obc_rad_npo) then
                  cy=0._8
                else
                  cy=min(cff, max(dft*dfy, -cff))
                endif
              endif

              cx=dft*dfx
              if (cx < 0._8) then     !--> cancel, if inflow
                cx=0._8 ; cy=0._8
                if (use_m3_boundary_data) then
                  if (v_north(i,k) < 0._8) then
                    cext=-v_north(i,k)
                  else
                    cext=ubind
                  endif
                  cext=cext * dtfwd * 0.5_8*(pn(i,jend)+pn(i,jend+1))
                endif
              else
                cext=0._8
              endif

              v(i,jend+1,k,nnew)=( cff*(v(i,jend+1,k,nstp)-mb(i))&
              &+cx*(v(i,jend,k,nnew)-m1n(i))&
              &-max(cy,0._8)*grad(i  ,jend+1)&
              &-min(cy,0._8)*grad(i+1,jend+1)&
              &)/(cff+cx)
              if (use_m3_boundary_data) then
                if (apply_sponge_tune) cext = max(cext,min(ub_north(i),1.0_8))
                v(i,jend+1,k,nnew)=(1._8-cext)*v(i,jend+1,k,nnew)&
                &+cext*(v_north(i,k)-md(i))
              endif
              if (obc_m3_rad_baroclinic) v(i,jend+1,k,nnew)=v(i,jend+1,k,nnew)+mb(i)
              v(i,jend+1,k,nnew)=v(i,jend+1,k,nnew)*vmask(i,jend+1)
            enddo
          enddo
        else
          do k=1,nz
            do i=istr,iend
              v(i,jend+1,k,nnew)=v(i,jend,k,nnew)&  ! gradient (default)
              &*vmask(i,jend+1)
            enddo
          enddo
        endif
      else
        do k=1,nz                               ! Northern edge closed
          do i=istr,iend                       ! ======== ==== ======
            v(i,jend+1,k,nnew)=0._8               ! (no-flux, default)
          enddo
        enddo
      endif
    endif     !<--  NORTHERN_EDGE



    if (WESTERN_EDGE) then
      if (obc_west) then
        if (obc_m3_orlanski) then
          do k=1,nz                             ! Western edge radiation
            do j=jstrV-1,jend                  ! ======= ==== =========
              grad(istr-1,j)=v(istr-1,j+1,k,nstp)-v(istr-1,j,k,nstp)
              grad(istr  ,j)=v(istr  ,j+1,k,nstp)-v(istr  ,j,k,nstp)
            enddo
            do j=jstrV,jend

              cx=-0.125_8*dtfwd*(u(istr,j,k,nrhs)+u(istr,j-1,k,nrhs))&
              &*( pm(istr-1,j)+pm(istr-1,j-1)&
              &+pm(istr,j)+pm(istr,j-1) )

              cy= 0.125_8*dtfwd*(v(istr-1,j,k,nrhs)+v(istr,j,k,nrhs))&
              &*( pn(istr-1,j)+pn(istr-1,j-1)&
              &+pn(istr,j)+pn(istr,j-1) )
              if (cx > 0._8) then
                cext=0._8
              else
                cext=-cx ; cx=0._8
              endif

              v(istr-1,j,k,nnew)=(1._8-cx)*( v(istr-1,j,k,nstp)&
              &-max(cy,0._8)*grad(istr-1,j-1)&
              &-min(cy,0._8)*grad(istr-1,j  )&
              &)&
              &+cx*(        v(istr,j,k,nstp)&
              &-max(cy,0._8)*grad(istr,j-1)&
              &-min(cy,0._8)*grad(istr,j  )&
              &)

              if (use_m3_boundary_data) then
                if (apply_sponge_tune) cext = max(cext,min(ub_west(j),1.0_8))
                v(istr-1,j,k,nnew)=(1._8-cext)*v(istr-1,j,k,nnew)&
                &+cext*v_west(j,k)
              endif
              v(istr-1,j,k,nnew)=v(istr-1,j,k,nnew)*vmask(istr-1,j)
            enddo
          enddo
        else
          do k=1,nz
            do j=jstrV,jend
              v(istr-1,j,k,nnew)=v(istr,j,k,nnew)&  ! gradient (default)
              &*vmask(istr-1,j)
            enddo
          enddo
        endif
      else
#    define J_RANGE jstr,jendR
        do k=1,nz                        ! Wall: free-slip (gamma2=+1)
          do j=J_RANGE                  ! =====   no-slip (gamma2=-1)
          v(istr-1,j,k,nnew)=gamma2*v(istr,j,k,nnew)&
          &*vmask(istr-1,j)
        enddo
      enddo
#   undef J_RANGE
      endif
  endif          !<-- WESTERN_EDGE

  if (EASTERN_EDGE) then
    if (obc_east) then
      if (obc_m3_orlanski) then
        do k=1,nz                             ! Eastern edge radiation
          do j=jstrV-1,jend                  ! ======= ==== =========
            grad(iend  ,j)=v(iend  ,j+1,k,nstp)-v(iend  ,j,k,nstp)
            grad(iend+1,j)=v(iend+1,j+1,k,nstp)-v(iend+1,j,k,nstp)
          enddo
          do j=jstrV,jend

            cx=0.125_8*dtfwd*(u(iend+1,j,k,nrhs)+u(iend+1,j-1,k,nrhs))&
            &*( pm(iend+1,j)+pm(iend+1,j-1)&
            &+pm(iend,j)+pm(iend,j-1) )

            cy=0.125_8*dtfwd*(v(iend,j,k,nrhs)+v(iend+1,j,k,nrhs))&
            &*( pn(iend+1,j)+pn(iend+1,j-1)&
            &+pn(iend,j)+pn(iend,j-1) )
            if (cx > 0._8) then
              cext=0._8
            else
              cext=-cx ; cx=0._8
            endif

            v(iend+1,j,k,nnew)=(1._8-cx)*(   v(iend+1,j,k,nstp)&
            &-max(cy,0._8)*grad(iend+1,j-1)&
            &-min(cy,0._8)*grad(iend+1,j  )&
            &)&
            &+cx*(         v(iend,j,k,nstp)&
            &-max(cy,0._8)*grad(iend,j-1)&
            &-min(cy,0._8)*grad(iend,j  )&
            &)

            if (use_m3_boundary_data) then
              if (apply_sponge_tune) cext = max(cext,min(ub_east(j),1.0_8))
              v(iend+1,j,k,nnew)=(1._8-cext)*v(iend+1,j,k,nnew)&
              &+cext*v_east(j,k)
            endif
            v(iend+1,j,k,nnew)=v(iend+1,j,k,nnew)*vmask(iend+1,j)
          enddo
        enddo
      else
        do k=1,nz
          do j=jstr,jend
            v(iend+1,j,k,nnew)=v(iend,j,k,nnew)&  ! gradient (default)
            &*vmask(iend+1,j)
          enddo
        enddo
      endif
    else
#    define J_RANGE jstr,jendR
      do k=1,nz                        ! Wall: free-slip (gamma2=+1)
        do j=J_RANGE                  ! ====    no-slip (gamma2=-1)
        v(iend+1,j,k,nnew)=gamma2*v(iend,j,k,nnew)&
        &*vmask(iend+1,j)
      enddo
    enddo
#   undef J_RANGE
    endif
endif     !<-- EASTERN_EDGE

 ! Corners between adjacent open boundaries
 ! ======= ======= ======== ==== ==========

if (obc_south .and. obc_west) then
  if (WESTERN_EDGE .and. SOUTHERN_EDGE) then
    do k=1,nz
      v(istr-1,jstr,k,nnew)=0.5_8*( v(istr-1,jstr+1,k,nnew)&
      &+v(istr  ,jstr  ,k,nnew))
    enddo
  endif
endif
if (obc_south .and. obc_east) then
  if (EASTERN_EDGE .and. SOUTHERN_EDGE) then
    do k=1,nz
      v(iend+1,jstr,k,nnew)=0.5_8*( v(iend+1,jstr+1,k,nnew)&
      &+v(iend  ,jstr  ,k,nnew))
    enddo
  endif
endif
if (obc_north .and. obc_west) then
  if (WESTERN_EDGE .and. NORTHERN_EDGE) then
    do k=1,nz
      v(istr-1,jend+1,k,nnew)=0.5_8*( v(istr-1,jend,k,nnew)&
      &+v(istr,jend+1,k,nnew))
    enddo
  endif
endif
if (obc_north .and. obc_east) then
  if (EASTERN_EDGE .and. NORTHERN_EDGE) then
    do k=1,nz
      v(iend+1,jend+1,k,nnew)=0.5_8*( v(iend+1,jend,k,nnew)&
      &+v(iend,jend+1,k,nnew))
    enddo
  endif
endif

end subroutine v3dbc_tile

  function depth_mean_v(i,j,f) result(fm)
    ! Depth mean of a profile f at the v point (i,j), with the layer thicknesses Hz
    use dimensions, only: nz
    use ocean_vars, only: Hz
    integer(kind=4), intent(in) :: i,j
    real(kind=8), intent(in) :: f(nz)
    real(kind=8) :: fm, dz, depth
    integer(kind=4) :: k
    fm=0._8 ; depth=0._8
    do k=1,nz
      dz=0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
      fm=fm+dz*f(k)
      depth=depth+dz
    enddo
    fm=fm/depth
  end function depth_mean_v
end module v3dbc_mod
