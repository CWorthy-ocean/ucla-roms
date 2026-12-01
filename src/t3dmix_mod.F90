module t3dmix_mod
#include "set_global_definitions.h"
  use open_boundary_mod, only: ew_periodic, ns_periodic
  implicit none
  private

  public :: t3dmix_s, t3dmix_gp
  ! (SL_OBC, sl_adv_mod's sl_tmix_dcap > 0) the largest diffusion number (set once), and with sl_diag the T content
  ! before t3dmix and the open-edge diffusive flux sum over the passes
  real(kind=8) :: tm_dn = -1._8, tm_c0 = 0._8, tm_bf = 0._8
contains

  subroutine t3dmix_s
    use param, only: ieast, iwest, jnorth, jsouth, nt, nsub_e, nsub_x
    use tracers, only: exchange_tracers, nt_step
    use scalars, only: nnew, nrhs
    use private_scratch, only: a2d
    use sl_adv_mod, only: sl_tmix_dcap, sl_tmix_on, sl_diag
    implicit none
    integer(kind=4),save:: tile=0
    integer(kind=4) itrc, ip, np

# include "compute_tile_bounds.h"
    ! (SL_OBC, sl_tmix_dcap > 0 with sl_adv: sl_tmix_on) the largest diffusion number once; np passes of dt/np, each
    ! from the previous pass's tracers (t3dmix mixes t(nrhs) into t(nnew): in place only when nrhs = nnew)
    np = 1
    if (sl_tmix_on) then
      if (tm_dn < 0._8) call tmix_dnmax(istr, iend, jstr, jend)
      if (nrhs == nnew) np = max(1, ceiling(tm_dn/sl_tmix_dcap - 1.d-12))
      if (sl_diag > 0) call tmix_diag(istr, iend, jstr, jend, 0, np)
    end if
    do ip = 1, np
      do itrc=1,nt_step
        call t3dmix_s_tile (istr,iend,jstr,jend, itrc, A2d(1,1),&
        &A2d(1,2), A2d(1,3), 1._8/dble(np))
      enddo
      call exchange_tracers(nnew, nt_step)   ! four tracers per MPI exchange
    enddo
    if (sl_tmix_on .and. sl_diag > 0) call tmix_diag(istr, iend, jstr, jend, 1, np)
  end subroutine t3dmix_s

  subroutine tmix_dnmax(istr, iend, jstr, jend)
    ! (SL_OBC) tm_dn = the global largest diff2 dt max(pm, pn)^2 over the wet cells and the tracers
    use grid, only: pm, pn, rmask
    use mixing, only: diff2
    use scalars, only: dt
    use tracers, only: nt_step
    use param, only: ocean_grid_comm, mynode
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    integer(kind=4) :: i, j, itrc, ierr
    real(kind=8) :: loc
    loc = 0._8
    do itrc = 1, nt_step
      do j = jstr, jend
        do i = istr, iend
          if (rmask(i,j) > 0.5_8) loc = max(loc, diff2(i,j,itrc)*dt*max(pm(i,j), pn(i,j))**2)
        enddo
      enddo
    enddo
    call mpi_allreduce(loc, tm_dn, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (mynode == 0) write(*,'(1x,A,ES12.5)') 'SL_TMIX: largest lateral tracer diffusion number'&
    &//' diff2 dt max(pm, pn)^2 =', tm_dn
  end subroutine tmix_dnmax

  subroutine tmix_diag(istr, iend, jstr, jend, stage, np)
    ! (SL_OBC, sl_diag > 0) stage 0: the T content sum V t(nnew) before t3dmix, the open-edge flux sum reset;
    ! stage 1: SL_TMIX line = step, passes, the largest diffusion number, the content change, the open-edge
    ! diffusive flux sum over the passes (both [K m3]), and (change - flux) / sum V |T| (flux form: rounding)
    use grid, only: pm, pn, rmask
    use ocean_vars, only: hz
    use tracers, only: t
    use scalars, only: nnew, iic
    use param, only: ocean_grid_comm, mynode, itemp
    use dimensions, only: nz
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend, stage, np
    integer(kind=4) :: i, j, k, ierr
    real(kind=8) :: loc(3), glob(3), v
    loc = 0._8
    do k = 1, nz
      do j = jstr, jend
        do i = istr, iend
          v = rmask(i,j)*hz(i,j,k)/(pm(i,j)*pn(i,j))
          loc(1) = loc(1) + v*t(i,j,k,nnew,itemp)
          loc(3) = loc(3) + v*abs(t(i,j,k,nnew,itemp))
        enddo
      enddo
    enddo
    if (stage == 0) then
      tm_c0 = loc(1) ; tm_bf = 0._8
      return
    end if
    loc(1) = loc(1) - tm_c0 ; loc(2) = tm_bf
    call mpi_allreduce(loc, glob, 3, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    if (mynode == 0) write(*,'(1x,A,I8,I4,ES11.4,3ES12.4)') 'SL_TMIX', iic, np, tm_dn, glob(1), glob(2),&
    &  (glob(1) - glob(2))/max(glob(3), 1.d-300)
  end subroutine tmix_diag

  subroutine t3dmix_s_tile (istr,iend,jstr,jend, itrc, FX,FE,LapT, fac)

! Computes horizontal mixing of tracers along S-surfaces.
    use grid, only: nz, umask, pmon_u, vmask, pnom_v, pn, pm
    use roms_mpi, only: exchange_xxx
    use dimensions, only: inode, jnode
    use param, only: ieast, iwest, jnorth, jsouth, np_xi, np_eta
    use mixing, only: diff2
    use ocean_vars, only: hz
    use scalars, only: dt, nnew, nrhs
    use tracers, only: t, wrt_t_dia
    use diagnostics, only:&
    &calc_diag, tmixx, tmixy, td,&
    &tdiag, diag_trc
    use roms_mpi, only: exchange_xxx
    use upscale_output, only: add_mixing_rates, do_upscale
    use sl_adv_mod, only: sl_tmix_on, sl_diag
    use param, only: itemp

    implicit none
    integer(kind=4) istr,iend,jstr,jend, itrc, i,j,k
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY) :: FX,FE, LapT
    real(kind=8), intent(in) :: fac   ! (SL_OBC) the pass's share of dt (sl_tmix_dcap > 0), else 1

# include "compute_auxiliary_bounds.h"

    do k=1,nz


! Add in horizontal Laplacian diffusion along constant S-surfaces.
!--------------------------------------------------------------------
! Compute XI- and ETA-components of diffusive tracer flux.

      do j=jstr,jend
        do i=istr,iend+1
          FX(i,j)=0.25_8*(diff2(i,j,itrc)+diff2(i-1,j,itrc))&
          &*pmon_u(i,j)*(Hz(i,j,k)+Hz(i-1,j,k))*(&
          &t(i,j,k,nrhs,itrc)-t(i-1,j,k,nrhs,itrc)&
          &)&
          &*umask(i,j)
        enddo
      enddo
      do j=jstr,jend+1
        do i=istr,iend
          FE(i,j)=0.25_8*(diff2(i,j,itrc)+diff2(i,j-1,itrc))&
          &*pnom_v(i,j)*(Hz(i,j,k)+Hz(i,j-1,k))*(&
          &t(i,j,k,nrhs,itrc)-t(i,j-1,k,nrhs,itrc)&
          &)&
          &*vmask(i,j)
        enddo
      enddo
      if (sl_tmix_on) then                 ! (SL_OBC) the diffusion-number limit: a sub-step of dt fac (flux form)
        do j=jstr,jend
          do i=istr,iend+1
            FX(i,j)=fac*FX(i,j)
          enddo
        enddo
        do j=jstr,jend+1
          do i=istr,iend
            FE(i,j)=fac*FE(i,j)
          enddo
        enddo
        if (sl_diag > 0 .and. itrc == itemp) then   ! the open-edge diffusive flux of T into the domain [K m3]
          ! (SL_PORT1: the edge macros test ew_periodic, ns_periodic on dev; were under EW_PERIODIC, NS_PERIODIC)
          if (WESTERN_EDGE) tm_bf = tm_bf - dt*sum(FX(istr,jstr:jend))
          if (EASTERN_EDGE) tm_bf = tm_bf + dt*sum(FX(iend+1,jstr:jend))
          if (SOUTHERN_EDGE) tm_bf = tm_bf - dt*sum(FE(istr:iend,jstr))
          if (NORTHERN_EDGE) tm_bf = tm_bf + dt*sum(FE(istr:iend,jend+1))
        end if
      end if
      if (diag_trc .and. wrt_t_dia(itrc) .and. calc_diag) then
        do j=jstr,jend
          do i=istr,iend+1
            Tdiag(i,j,k,tmixx,td(itrc)) =&
            &Tdiag(i,j,k,tmixx,td(itrc)) - FX(i,j)
          enddo
        enddo
        do j=jstr,jend+1
          do i=istr,iend
            Tdiag(i,j,k,tmixy,td(itrc)) =&
            &Tdiag(i,j,k,tmixy,td(itrc)) - FE(i,j)
          enddo
        enddo
      endif

! Add in horizontal diffusion of tracer [T m^3/s].

      do j=jstr,jend
        do i=istr,iend
          t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)+dt*pm(i,j)*pn(i,j)&
          &*(FX(i+1,j)-FX(i,j)+FE(i,j+1)-FE(i,j))&
          &/Hz(i,j,k)
        enddo
      enddo
      ! FX,FE here are minus the flux in the +xi/+eta direction
      if (do_upscale) call add_mixing_rates(itrc,k,FX,FE,istr,iend,jstr,jend,-1._8)

    enddo
  end subroutine t3dmix_s_tile

  subroutine t3dmix_gp
    use param, only: ieast, iwest, jnorth, jsouth, nt, nsub_e, nsub_x
    use tracers, only: exchange_tracers, nt_step
    use scalars, only: nnew
    use dimensions, only: inode, jnode
    use private_scratch, only: a2d, a3d
    implicit none
    integer(kind=4),save :: tile=0
    integer(kind=4) itrc

# include "compute_tile_bounds.h"
    do itrc=1,nt_step
      call t3dmix_gp_tile (istr,iend,jstr,jend, itrc, A3d(1,1),A2d(1,1),&
      &A2d(1,2), A2d(1,3),A2d(1,5),&
      &A2d(1,7), A2d(1,9), A2d(1,11), A2d(1,13))
    enddo
    call exchange_tracers(nnew, nt_step)   ! four tracers per MPI exchange
  end subroutine t3dmix_gp

  subroutine t3dmix_gp_tile (istr,iend,jstr,jend, itrc, LapT,FX,FE,&
  &FSC,dTdz, dTdx,dTde,dZdx,dZde)

    use param, only: ieast, iwest, jnorth, jsouth, np_xi, np_eta, nz
    use tracers, only: t, wrt_t_dia
    use dimensions, only: inode, jnode
    use diagnostics, only:&
    &calc_diag, tmixx, tmixy, td,&
    &tdiag, diag_trc
    use grid, only: nz, umask, pmon_u, vmask, pnom_v, pn, pm, dn_u, dm_v
    use mixing, only: diff2
    use ocean_vars, only: hz, z_r
    use scalars, only: dt, nnew, nrhs
    use roms_mpi, only: exchange_xxx
    implicit none
    integer(kind=4) istr,iend,jstr,jend, itrc, i,j,k,k1,k2
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY,0:nz) :: LapT
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY) :: FX,FE
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY,2) ::  FSC,dTdz,&
    &dTdx,dTde, dZdx,dZde
    real(kind=8) cff, cff1, cff2, cff3, cff4

# include "compute_auxiliary_bounds.h"

#  define SWITCH *

    !!! WARNING: RECURSIVE
! Compute horizontal (along geopotential     !!!   BLOCKING SEQUENCE
! surfaces) Laplacian diffusion terms.       !!!

    k2=1            ! vertical   dTdx,dTde(:,:,k2) k+1   rho-points
    do k=0,nz,+1     ! placement    dTdz,FSC(:,:,k2) k+1/2   W-points
      k1=k2         ! of scratch dTdx,dTde(:,:,k1) k     rho-points
      k2=3-k1       ! variables    dTdz,FSC(:,:,k1) k-1/2   W-points
      if (k<nz) then
        do j=jstr,jend
          do i=istr,iend+1
            cff=0.5_8*(pm(i,j)+pm(i-1,j)) SWITCH umask(i,j)
            dZdx(i,j,k2)=cff*(z_r(i,j,k+1) -z_r(i-1,j,k+1))
            dTdx(i,j,k2)=cff*(t(i,j,k+1,nrhs,itrc)&
            &-t(i-1,j,k+1,nrhs,itrc)&
            &)
          enddo
        enddo
        do j=jstr,jend+1
          do i=istr,iend
            cff=0.5_8*(pn(i,j)+pn(i,j-1)) SWITCH vmask(i,j)
            dZde(i,j,k2)=cff*(z_r(i,j,k+1) -z_r(i,j-1,k+1))
            dTde(i,j,k2)=cff*(t(i,j,k+1,nrhs,itrc)&
            &-t(i,j-1,k+1,nrhs,itrc)&
            &)
          enddo
        enddo
      endif

      if (k==0 .or. k==nz) then
        do j=jstr-1,jend+1
          do i=istr-1,iend+1
            dTdz(i,j,k2)=0.0_8     ! Set no-flux bottom or
            FSC(i,j,k2)=0.0_8       ! top boundary conditions.
          enddo
        enddo
      else
        do j=jstr-1,jend+1
          do i=istr-1,iend+1
            dTdz(i,j,k2)=(t(i,j,k+1,nrhs,itrc)-t(i,j,k,nrhs,itrc)&
            &)/(z_r(i,j,k+1)-z_r(i,j,k))
          enddo
        enddo
      endif

      if (k>0) then
        do j=jstr,jend
          do i=istr,iend+1
            FX(i,j)=0.25_8*(diff2(i,j,itrc)+diff2(i-1,j,itrc))&
            &*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)*(&
            &dTdx(i  ,j,k1)-0.5_8*(&
            &min(dZdx(i,j,k1),0._8)*(dTdz(i-1,j,k1)+dTdz(i,j,k2))&
            &+max(dZdx(i,j,k1),0._8)*(dTdz(i-1,j,k2)+dTdz(i,j,k1))&
            &))
          enddo
        enddo
        do j=jstr,jend+1
          do i=istr,iend
            FE(i,j)=0.25_8*(diff2(i,j,itrc)+diff2(i,j-1,itrc))&
            &*(Hz(i,j,k)+Hz(i,j-1,k))*dm_v(i,j)*(&
            &dTde(i,j,k1)-0.5_8*(&
            &min(dZde(i,j,k1),0._8)*(dTdz(i,j-1,k1)+dTdz(i,j,k2))&
            &+max(dZde(i,j,k1),0._8)*(dTdz(i,j-1,k2)+dTdz(i,j,k1))&
            &))
          enddo
        enddo
        if (k<nz) then
          do j=jstr,jend
            do i=istr,iend

              cff1=min(dZdx(i  ,j,k1),0._8)
              cff2=min(dZdx(i+1,j,k2),0._8)

              cff3=max(dZdx(i  ,j,k2),0._8)
              cff4=max(dZdx(i+1,j,k1),0._8)

              FSC(i,j,k2)=0.5_8*diff2(i,j,itrc)*(&
              &cff1*(cff1*dTdz(i,j,k2)-dTdx(i  ,j,k1))&
              &+cff2*(cff2*dTdz(i,j,k2)-dTdx(i+1,j,k2))&

              &+cff3*(cff3*dTdz(i,j,k2)-dTdx(i  ,j,k2))&
              &+cff4*(cff4*dTdz(i,j,k2)-dTdx(i+1,j,k1))&
              &)
              cff1=min(dZde(i,j  ,k1),0._8)
              cff2=min(dZde(i,j+1,k2),0._8)

              cff3=max(dZde(i,j  ,k2),0._8)
              cff4=max(dZde(i,j+1,k1),0._8)

              FSC(i,j,k2)=FSC(i,j,k2)+0.5_8*diff2(i,j,itrc)*(&
              &cff1*(cff1*dTdz(i,j,k2)-dTde(i,j  ,k1))&
              &+cff2*(cff2*dTdz(i,j,k2)-dTde(i,j+1,k2))&

              &+cff3*(cff3*dTdz(i,j,k2)-dTde(i,j  ,k2))&
              &+cff4*(cff4*dTdz(i,j,k2)-dTde(i,j+1,k1))&
              &)
            enddo
          enddo
        endif
        do j=jstr,jend
          do i=istr,iend
            t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)+dt*( pm(i,j)*&
            &pn(i,j)*( FX(i+1,j)-FX(i,j) +FE(i,j+1)-FE(i,j) )&
            &+FSC(i,j,k2)-FSC(i,j,k1)&
            &)/Hz(i,j,k)
          enddo
        enddo
      endif  ! <-- k>0
    enddo   ! --> k
  end subroutine t3dmix_gp_tile

end module t3dmix_mod
