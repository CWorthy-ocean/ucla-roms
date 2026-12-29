module step3d_uv_mod
#include "set_global_definitions.h"
  use open_boundary_mod, only: ew_periodic, ns_periodic
  implicit none
  private
# define UPSTREAM_UV
  public :: step3d_uv1
  public :: step3d_uv2

contains

  subroutine step3d_uv1(tile)
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use private_scratch, only: a3d, a2d
    implicit none
    integer(kind=4) tile

# include "compute_tile_bounds.h"
    call step3d_uv1_tile( istr,iend,jstr,jend,    A3d(1,1),A3d(1,2),&
    &A2d(1,1),A2d(1,2),A2d(1,3),A2d(1,4),&
    &A2d(1,1),A2d(1,2),A2d(1,3),A2d(1,4),&
    &A2d(1,5),A2d(1,6), A3d(1,5))
  end subroutine step3d_uv1

  subroutine step3d_uv1_tile( istr,iend,jstr,jend, ru,rv,&
  &WC,FC,CF,DC,&
  &UFx,UFe,VFx,VFe, wrk1,wrk2, rw)
    use dimensions, only: inode, jnode, i0,j0,i1,j1
    ! NHMG (nhmg = .true. only):
    use nhmg_settings_mod, only: nhmg_on
    use ocean_vars, only:&
    &nh_ubar, nh_vbar, nh_wcor, nhdu,&
    &nhdv, nhdw, w
    use nhmg, only:&
    &nhmg_solve,  iprec1, iprec2, halo
    use mg_namelist, only: surface_neumann
    use mg_grids, only: mggrid => grid
    use diagnostics, only: u_prev, v_prev, calc_diag, udiag,&
    &vdiag, icori, dxdyi_u, dxdyi_v, idiss, ipgr, iadv, ivmix,&
    &set_diags_u_4th_adv, set_diags_v_4th_adv, diag_uv
    use surf_flux, only: sustr, svstr
    use coupling, only: r_d, rufrc, rvfrc
    use grid, only:&
    &dmde,dndx, curv_uv_metric,&
    &nx,ny,nz, fomn, umask, vmask, pn, pm, dn_u,&
    &dm_u, dn_v, dm_v, dn_r, dm_r, pn_u, pm_v
    use mixing, only: akv
    use param, only:&
    &ieast, iwest, jnorth, jsouth,&
    &lm, mm, padd_e, padd_x, np_xi, np_eta
    use ocean_vars, only: u, v, hz, flxu, flxv, we, wi, z_w
    use scalars, only: nz, dt, nnew, nrhs, ntstart
    use roms_mpi, only: exchange_xxx
    use eos_vars, only: drde, drdx   ! adv_isoneutral only
    use numerics_settings_mod, only: adv_isoneutral, uv_adv, uv_cor
    use instant_output, only: wrt_instant
    implicit none
    integer(kind=4) istr,iend,jstr,jend, imin,imax,jmin,jmax, i,j,k
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY,nz) :: ru,rv
    real(kind=8), dimension(PRIVATE_1D_SCRATCH_ARRAY,0:nz) :: WC,FC,CF,DC
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY) :: UFx,UFe,VFx,VFe,&
    &wrk1,wrk2
    real(kind=8) cff
    real(kind=8), parameter ::  delta=0.1666666666666667_8& ! delta=0.125_8
# ifdef UPSTREAM_UV
    &, gamma=0.3333333333333333_8 ! gamma=0.25_8
# endif
    ! NHMG only:
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY,0:nz) :: rw
    real(kind=8)  Flxw,Uflxw,Vflxw

# include "compute_auxiliary_bounds.h"


    if (nhmg_on) then

# define FX UFx
# define FE VFe

      do k=1,nz
# include "compute_horiz_rhs_w_terms.h"
      enddo

# undef FE
# undef FX

      do j=jstr,jend

# include "compute_vert_rhs_w_terms.h"
        do i=istr,iend
          DC(i,0)=dt*pm(i,j)*pn(i,j)
        enddo
        do k=1,nz           !! w is dz*w after this
          do i=istr,iend
            w(i,j,k,nnew)=w(i,j,k,nnew) +DC(i,0)*rw(i,j,k)
          enddo
        enddo

      enddo
    endif  ! nhmg_on

    do k=1,nz
# include "compute_horiz_rhs_uv_terms.h"
    enddo

    if (diag_uv .and. calc_diag) then
      call set_diags_u_4th_adv
      call set_diags_v_4th_adv
    endif

    do j=jstr,jend

# include "compute_vert_rhs_uv_terms.h"

      if (diag_uv) then
        u_prev = u(1:nx,j,:,nnew)
        v_prev = v(1:nx,j,:,nnew)
      endif
      do i=istrU,iend
        DC(i,0)=dt*0.25_8*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))

        FC(i,nz-1)= 2._8*dt*(Akv(i,j,nz-1)+Akv(i-1,j,nz-1))&
        &/(  Hz(i,j,nz  )+Hz(i-1,j,nz  )&
        &+Hz(i,j,nz-1)+Hz(i-1,j,nz-1))

        WC(i,nz-1)= DC(i,0)*0.5_8*(Wi(i,j,nz-1)+Wi(i-1,j,nz-1))

        cff=1._8/( 0.5_8*(Hz(i,j,nz)+Hz(i-1,j,nz))&
        &+FC(i,nz-1)-min(WC(i,nz-1),0._8) )

        CF(i,nz-1)=cff*( FC(i,nz-1)+max(WC(i,nz-1),0._8) )

        DC(i,nz)=cff*( u(i,j,nz,nnew) +DC(i,0)*ru(i,j,nz)&
        &+dt*sustr(i,j)&
        &)
      enddo
      do k=nz-1,2,-1      !--> forward elimination
        do i=istrU,iend
          FC(i,k-1)= 2._8*dt*(Akv(i,j,k-1)+Akv(i-1,j,k-1))&
          &/(  Hz(i,j,k  )+Hz(i-1,j,k  )&
          &+Hz(i,j,k-1)+Hz(i-1,j,k-1))

          WC(i,k-1)= DC(i,0)*0.5_8*(Wi(i,j,k-1)+Wi(i-1,j,k-1))

          cff=1._8/( 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))&
          &+FC(i,k-1)-min(WC(i,k-1),0._8)&
          &+FC(i,k)+max(WC(i,k),0._8)&
          &-CF(i,k)*(FC(i,k)-min(WC(i,k),0._8))&
          &)
          CF(i,k-1)=cff*(   FC(i,k-1)+max(WC(i,k-1),0._8) )

          DC(i,k)=cff*( u(i,j,k,nnew) +DC(i,0)*ru(i,j,k)&
          &+DC(i,k+1)*(FC(i,k)-min(WC(i,k),0._8)) )
        enddo
      enddo
      do i=istrU,iend
        DC(i,1)=( u(i,j,1,nnew) +DC(i,0)*ru(i,j,1)&
        &+DC(i,2)*(FC(i,1)-min(WC(i,1),0._8))&
        &)/( 0.5_8*(Hz(i,j,1)+Hz(i-1,j,1))&
        &+0.5_8*dt*(r_D(i,j)+r_D(i-1,j))&
        &+FC(i,1)+max(WC(i,1),0._8)&
        &-CF(i,1)*(FC(i,1)-min(WC(i,1),0._8))&
        &)

        u(i,j,1,nnew)=DC(i,1) * 0.5_8*(Hz(i,j,1)+Hz(i-1,j,1))

        rufrc(i,j)=ru(i,j,1) +dm_u(i,j)*dn_u(i,j)*(&
        &sustr(i,j)&
        &-0.5_8*(r_D(i-1,j)+r_D(i,j))*DC(i,1) )
      enddo
      do k=2,nz,+1          !--> backsubstitution
        do i=istrU,iend
          DC(i,k)=DC(i,k) +CF(i,k-1)*DC(i,k-1)

          u(i,j,k,nnew)=DC(i,k) * 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))

          rufrc(i,j)=rufrc(i,j) +ru(i,j,k)
        enddo
      enddo
      if (diag_uv.and.calc_diag) then
        do k=1,nz
          do i=1,nx
            Udiag(i,j,k,idiss) = ru(i,j,k)*dxdyi_u(i,j)*umask(i,j)&
            &- Udiag(i,j,k,ipgr)&
            &- Udiag(i,j,k,icori)&
            &- Udiag(i,j,k,iadv)
            Udiag(i,j,k,ivmix) = (u(i,j,k,nnew)-u_prev(i,k))/dt -&
            &ru(i,j,k)*dxdyi_u(i,j)
          enddo
        enddo
      endif

      if (j >= jstrV) then
        do i=istr,iend
          DC(i,0)=dt*0.25_8*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))

          FC(i,nz-1)= 2._8*dt*(Akv(i,j,nz-1)+Akv(i,j-1,nz-1))&
          &/(  Hz(i,j,nz  )+Hz(i,j-1,nz  )&
          &+Hz(i,j,nz-1)+Hz(i,j-1,nz-1))

          WC(i,nz-1)= DC(i,0)*0.5_8*(Wi(i,j,nz-1)+Wi(i,j-1,nz-1))

          cff=1._8/( 0.5_8*(Hz(i,j,nz)+Hz(i,j-1,nz))&
          &+FC(i,nz-1)-min(WC(i,nz-1),0._8) )

          CF(i,nz-1)=cff*( FC(i,nz-1)+max(WC(i,nz-1),0._8) )

          DC(i,nz)=cff*( v(i,j,nz,nnew) +DC(i,0)*rv(i,j,nz)&
          &+dt*svstr(i,j)&
          &)
        enddo
        do k=nz-1,2,-1      !--> forward elimination
          do i=istr,iend
            FC(i,k-1)= 2._8*dt*(Akv(i,j,k-1)+Akv(i,j-1,k-1))&
            &/(  Hz(i,j,k  )+Hz(i,j-1,k  )&
            &+Hz(i,j,k-1)+Hz(i,j-1,k-1))

            WC(i,k-1)= DC(i,0)*0.5_8*(Wi(i,j,k-1)+Wi(i,j-1,k-1))

            cff=1._8/( 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))&
            &+FC(i,k-1)-min(WC(i,k-1),0._8)&
            &+FC(i,k)+max(WC(i,k),0._8)&
            &-CF(i,k)*(FC(i,k)-min(WC(i,k),0._8))&
            &)
            CF(i,k-1)=cff*( FC(i,k-1)+max(WC(i,k-1),0._8) )

            DC(i,k)=cff*( v(i,j,k,nnew) +DC(i,0)*rv(i,j,k)&
            &+DC(i,k+1)*(FC(i,k)-min(WC(i,k),0._8)) )
          enddo
        enddo
        do i=istr,iend
          DC(i,1)=( v(i,j,1,nnew) +DC(i,0)*rv(i,j,1)&
          &+DC(i,2)*(FC(i,1)-min(WC(i,1),0._8))&
          &)/( 0.5_8*(Hz(i,j,1)+Hz(i,j-1,1))&
          &+0.5_8*dt*(r_D(i,j)+r_D(i,j-1))&
          &+FC(i,1)+max(WC(i,1),0._8)&
          &-CF(i,1)*(FC(i,1)-min(WC(i,1),0._8))&
          &)
          v(i,j,1,nnew)=DC(i,1) * 0.5_8*(Hz(i,j,1)+Hz(i,j-1,1))
          rvfrc(i,j)=rv(i,j,1) +dm_v(i,j)*dn_v(i,j)*(&
          &svstr(i,j)&
          &-0.5_8*(r_D(i,j-1)+r_D(i,j))*DC(i,1) )
        enddo
        do k=2,nz,+1          !--> backsubstitution
          do i=istr,iend
            DC(i,k)=DC(i,k) +CF(i,k-1)*DC(i,k-1)

            v(i,j,k,nnew)=DC(i,k) * 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
            rvfrc(i,j)=rvfrc(i,j) + rv(i,j,k)
          enddo
        enddo

        if (diag_uv.and.calc_diag) then
          do k=1,nz
            do i=1,nx
              Vdiag(i,j,k,idiss) = rv(i,j,k)*dxdyi_v(i,j)*vmask(i,j)&
              &- Vdiag(i,j,k,ipgr)&
              &- Vdiag(i,j,k,icori)&
              &- Vdiag(i,j,k,iadv)
              Vdiag(i,j,k,ivmix) = (v(i,j,k,nnew)-v_prev(i,k))/dt -&
              &rv(i,j,k)*dxdyi_v(i,j)
            enddo
          enddo
        endif

      endif   !<-- j >= jstrV

    enddo  !<-- j
    !! velocities are in the form:  u*dz, v*dz, w*dz

    if (nhmg_on) then  ! ---- NHMG: non-hydrostatic projection

    if (WESTERN_EDGE) then
      do k=1,nz
        do j=jstr,jend
          u(istr,j,k,nnew) = u(istr,j,k,nnew)*&
          &0.5_8*(Hz(istr-1,j,k)+Hz(istr,j,k))
        enddo
      enddo
    endif
    if (EASTERN_EDGE) then
      do k=1,nz
        do j=jstr,jend
          u(iend+1,j,k,nnew) = u(iend+1,j,k,nnew)*&
          &0.5_8*(Hz(iend+1,j,k)+Hz(iend,j,k))
        enddo
      enddo
    endif
    if (SOUTHERN_EDGE) then
      do k=1,nz
        do i=istr,iend
          v(i,jstr,k,nnew) = v(i,jstr,k,nnew)*&
          &0.5_8*(Hz(i,jstr-1,k)+Hz(i,jstr,k))
        enddo
      enddo
    endif
    if (NORTHERN_EDGE) then
      do k=1,nz
        do i=istr,iend
          v(i,jend+1,k,nnew) = v(i,jend+1,k,nnew)*&
          &0.5_8*(Hz(i,jend+1,k)+Hz(i,jend,k))
        enddo
      enddo
    endif


    ! Translate to fluxes, different than in pre_step, we have dz*u
    ! instead of u

    do k=1,nz
      do j=jstr,jend
        do i=istr,iend+1
          u(i,j,k,nnew) = u(i,j,k,nnew)*dn_u(i,j)
        enddo
      enddo
      do j=jstr,jend+1
        do i=istr,iend
          v(i,j,k,nnew) = v(i,j,k,nnew)*dm_v(i,j)
        enddo
      enddo
      if (k==nz) then
        do j=Jstr,Jend
          do i=istr,iend
            w(i,j,k,nnew) = w(i,j,k,nnew)*dm_r(i,j)*dn_r(i,j)&
            &/(0.5_8*(            Hz(i,j,k)))
          enddo
        enddo
      else
        do j=Jstr,Jend
          do i=istr,iend
            w(i,j,k,nnew) = w(i,j,k,nnew)*dm_r(i,j)*dn_r(i,j)&
            &/(0.5_8*(Hz(i,j,k+1)+Hz(i,j,k)))
          enddo
        enddo
      endif
    enddo

    !! Todo: we should be able to avoid this. We only need u and v at the boundaries
    !! Todo: computational ranges for u and v need to be extended to Iend+1, Jend+1
    call exchange_xxx(u(:,:,:,nnew),v(:,:,:,nnew) )

    !! only do this for neumann nhmg conditions
    ! Compute a 'barotropic' correction to w such that it matches
    ! the current ubar,vbar divergence (see Molemaker et al., 2018)
    if (surface_neumann) then

      nh_ubar = 0._8
      nh_vbar = 0._8
      do k=1,nz
        do j=Jstr,Jend
          do i=Istr,Iend+1
            nh_ubar(i,j) = nh_ubar(i,j) + u(i,j,k,nnew)
          enddo
        enddo
        do j=Jstr,Jend+1
          do i=Istr,Iend
            nh_vbar(i,j) = nh_vbar(i,j) + v(i,j,k,nnew)
          enddo
        enddo
      enddo
      do j=Jstr,Jend
        do i=Istr,Iend
          nh_wcor(i,j) = w(i,j,nz,nnew) +&
          &(nh_ubar(i+1,j)-nh_ubar(i,j)+nh_vbar(i,j+1)-nh_vbar(i,j))
        enddo
      enddo
      do k=1,nz
        do j=Jstr,Jend
          do i=Istr,Iend
            w(i,j,k,nnew) = w(i,j,k,nnew) - nh_wcor(i,j)&
            &* (z_w(i,j,k)-z_w(i,j,0))&
            &/ (z_w(i,j,nz)-z_w(i,j,0))
          enddo
        enddo
      enddo
    endif

    call nhmg_solve(Lm,Mm,nz,halo,padd_X,padd_E,&
    &u(:,:,:,nnew),v(:,:,:,nnew),w(:,:,:,nnew) )


    ! At this point u,v,w are fluxes with the dimension of m^3/s
    do k=1,nz
      do j=jstr,jend
        do i=Istr,Iend
          u(i,j,k,nnew) = (u(i,j,k,nnew) + mggrid(1)%du(k,j,i) )*pn_u(i,j)

          rufrc(i,j) = rufrc(i,j) + dn_u(i,j)*mggrid(1)%du(k,j,i)/dt
          nhdu(i,j,k,iprec1) = mggrid(1)%du(k,j,i)/dt !stored as a trend
        enddo
      enddo

      do j=jstr,jend
        do i=Istr,Iend
          v(i,j,k,nnew) = (v(i,j,k,nnew) + mggrid(1)%dv(k,j,i) )*pm_v(i,j)

          rvfrc(i,j) = rvfrc(i,j) + dm_v(i,j)*mggrid(1)%dv(k,j,i)/dt
          nhdv(i,j,k,iprec1) = mggrid(1)%dv(k,j,i)/dt !stored as a trend
        enddo
      enddo

      if (k==nz) then
        do j=jstr,jend
          do i=Istr,Iend
            w(i,j,k,nnew) = (w(i,j,k,nnew) + mggrid(1)%dw(k+1,j,i) )&
            &* (pm(i,j)*pn(i,j))*(0.5_8*(            Hz(i,j,k)))

            nhdw(i,j,k,iprec1) = mggrid(1)%dw(k+1,j,i)/dt !stored as a trend
          enddo
        enddo
      else
        do j=jstr,jend
          do i=Istr,Iend
            w(i,j,k,nnew) = (w(i,j,k,nnew) + mggrid(1)%dw(k+1,j,i) )&
            &* (pm(i,j)*pn(i,j))*(0.5_8*(Hz(i,j,k+1)+Hz(i,j,k)))

            nhdw(i,j,k,iprec1) = mggrid(1)%dw(k+1,j,i)/dt !stored as a trend
          enddo
        enddo
      endif
    enddo

    iprec1 = 1+mod(iprec1,2)
    iprec2 = 1+mod(iprec2,2)

    endif  ! ---- nhmg_on


    !!!! JM not clear what this does either
# undef r_D
    !!!! JM not clear what this does !!!
    if (adv_isoneutral) call exchange_xxx(dRdx,dRde)

  end subroutine step3d_uv1_tile

  subroutine step3d_uv2(tile)
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use private_scratch, only: a2d
    implicit none
    integer(kind=4) tile

# include "compute_tile_bounds.h"
    call step3d_uv2_tile( istr,iend,jstr,jend, A2d(1,1), A2d(1,2),&
    &A2d(1,3), A2d(1,4))
  end subroutine step3d_uv2

  subroutine step3d_uv2_tile(istr,iend,jstr,jend, WC,FC,CF,DC)
    use river_frc, only:&
    &iriver, riv_depth, riv_uvel, riv_vvel,&
    &riv_uflx, riv_vol, riv_vflx, river_source,&
    &nriv_u, riv_u_i, riv_u_j, nriv_v, riv_v_i, riv_v_j
    use param, only: ieast, iwest, jnorth, jsouth, np_xi, np_eta
    use dimensions, only: inode, jnode

    use eos_vars, only: drdx, drde, idrz   ! adv_isoneutral only
    use numerics_settings_mod, only: adv_isoneutral

    use eos_vars, only: qp2, qp1, rho1   ! eos = 'nonlinear'
    use eos_vars, only: rho              ! eos = 'linear'
    use numerics_settings_mod, only: nonlin_eos

    use coupling, only: du_avg1, dv_avg1, du_avg2, dv_avg2
    use grid, only:&
    &nx,ny,nz, dn_u, umask, dm_v, vmask, dm_u, dn_v, f,&
    &dm_r, pn, pm, h
    use ocean_vars, only: w, z_r, wi   ! w: NHMG only
    use mixing, only: &
    &diff3u, diff3v,&   ! adv_isoneutral only
    &hbls,&             ! lmd_kpp only
    akv
    use diagnostics, only: diag_uv, calc_diag, udiag, vdiag, icoup
    use ocean_vars, only: u, ubar, v, vbar, hz, flxu, flxv, z_w
    use scalars, only: nz, knew, nnew, nstp, g, rho0, dt, lmd_kpp
    use roms_mpi, only: exchange_xxx
    use u3dbc_mod, only: u3dbc_tile
    use v3dbc_mod, only: v3dbc_tile
    use w3dbc_mod, only: w3dbc_tile
    use nhmg_settings_mod, only: nhmg_on

    implicit none
    integer(kind=4) istr,iend,jstr,jend, i,j,k, iface
    real(kind=8), dimension(PRIVATE_1D_SCRATCH_ARRAY,0:nz) :: WC,FC,CF,DC
    real(kind=8) cff !,dmax,div
    real(kind=8) ub,ut
    real(kind=8) :: uint,vint
    real(kind=8) :: huint,hvint

    ! adv_isoneutral only:
    real(kind=8) r0g, cfs
    real(kind=8), parameter :: epsil=1.D-33
! TEST ONLY: on this branch adv_isoneutral = .true. uses the split slope of
! Lemarie et al. (2012, Ocean Modelling 42, Eqs. 10-12): slope relative to
! the s-surface = (tilt of the s-surface, not limited) - (slope of the
! neutral surface relative to the horizontal, limited smoothly to
! SLOPE_MAX, reduced to 0 between 300 and 50 m depth). No ALPHA_MAX cap,
! no bottom taper; only the surface taper cfs is kept.
#  define SLOPE_MAX 0.01_8
#  define H_FULL_SLOPE 300._8
#  define H_GEOPOTENTIAL 50._8
#  define GAMMA 0.0833333333333_8

# include "compute_auxiliary_bounds.h"


    do j=jstr,jend



      ! The only thing we do is 'coupling'.
      ! Correcting the 3D flow to be in line with the 2D prediction

      do i=istrU,iend                          !--> coupling only
        CF(i,0)=0.5_8*(Hz(i,j,nz)+Hz(i-1,j,nz))
        DC(i,0)=u(i,j,nz,nnew)
        u(i,j,nz,nnew)=u(i,j,nz,nnew)/CF(i,0)
      enddo
      do k=nz-1,1,-1
        do i=istrU,iend
          cff=0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))
          CF(i,0)=CF(i,0) +cff
          DC(i,0)=DC(i,0) +u(i,j,k,nnew)
          u(i,j,k,nnew)=u(i,j,k,nnew)/cff
        enddo
      enddo
      do i=istrU,iend
        DC(i,0)=( DC(i,0)*dn_u(i,j)-DU_avg1(i,j)&  !<-- mismatch
        &)/(CF(i,0)*dn_u(i,j))
      enddo
      do k=1,nz
        do i=istrU,iend
          u(i,j,k,nnew)=(u(i,j,k,nnew)-DC(i,0))
          u(i,j,k,nnew)=u(i,j,k,nnew)*umask(i,j)
        enddo
      enddo
      if (diag_uv .and. calc_diag) then
        do k=1,nz
          do i=1,nx
            Udiag(i,j,k,icoup) = -DC(i,0)*umask(i,j)&
            &*0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))/dt
          enddo
        enddo
      endif


      if (j>=jstrV) then


        do i=istr,iend
          CF(i,0)=0.5_8*(Hz(i,j,nz)+Hz(i,j-1,nz))
          DC(i,0)=v(i,j,nz,nnew)
          v(i,j,nz,nnew)=v(i,j,nz,nnew)/CF(i,0)
        enddo
        do k=nz-1,1,-1
          do i=istr,iend
            cff=0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
            CF(i,0)=CF(i,0) +cff
            DC(i,0)=DC(i,0) +v(i,j,k,nnew)
            v(i,j,k,nnew)=v(i,j,k,nnew)/cff
          enddo
        enddo      !--> discard FC, keep DC,CF(:,0)
        do i=istr,iend
          DC(i,0)=( DC(i,0)*dm_v(i,j)-DV_avg1(i,j)&
          &)/(CF(i,0)*dm_v(i,j))
        enddo
        do k=1,nz
          do i=istr,iend
            v(i,j,k,nnew)=(v(i,j,k,nnew)-DC(i,0))
            v(i,j,k,nnew)=v(i,j,k,nnew)*vmask(i,j)
          enddo
        enddo       !--> discard DC,CF(:,0)
        if (diag_uv .and. calc_diag) then
          do k=1,nz
            do i=1,nx
              Vdiag(i,j,k,icoup) = -DC(i,0)*vmask(i,j)&
              &*0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))/dt
            enddo
          enddo
        endif

      endif  !<-- j>=jstrV

      if (nhmg_on) then  ! ---- NHMG: implicit vertical viscosity for w
      !!! JM fix this wrt to IMPLICIT BOTTOM STRESS
      do i=istr,iend
        DC(i,0) =dt*pm(i,j)*pn(i,j)
        FC(i,nz-1)= 0.5_8*dt*(Akv(i,j,nz)+Akv(i,j,nz-1))&
        &/Hz(i,j,nz)

        WC(i,nz-1)= DC(i,0)*0.5_8*(Wi(i,j,nz)+Wi(i,j,nz-1))

        cff=1._8/( 0.5_8*(Hz(i,j,nz)                )&
        &+FC(i,nz-1)-min(WC(i,nz-1),0._8) )

        CF(i,nz-1)=cff*(  FC(i,nz-1)+max(WC(i,nz-1),0._8) )

        DC(i,nz)=cff*w(i,j,nz,nnew)
      enddo

      do k=nz-1,2,-1      !--> forward elimination for w
        do i=istr,iend
          FC(i,k-1)= 0.5_8*dt*(Akv(i,j,k)+Akv(i,j,k-1))&!! flux coef between w(k) and w(k-1)
          &/Hz(i,j,k)

          WC(i,k-1)= DC(i,0)*0.5_8*(Wi(i,j,k)+Wi(i,j,k-1))

          cff=1._8/( 0.5_8*(Hz(i,j,k)+Hz(i,j,k-1))&
          &+FC(i,k-1)-min(WC(i,k-1),0._8)&
          &+FC(i,k  )+max(WC(i,k),0._8)&
          &-CF(i,k)*(FC(i,k)-min(WC(i,k),0._8))&
          &)
          CF(i,k-1)=cff*( FC(i,k-1)+max(WC(i,k-1),0._8) )

          DC(i,k)=cff*( w(i,j,k,nnew)&
          &+DC(i,k+1)*(FC(i,k)-min(WC(i,k),0._8)))
        enddo
      enddo
      !! change this you feel energetic. Instead of no-flux at the bottom we
      !! have w(0) = 0 (different BC for tri-diag system)
      do i=istr,iend
        w(i,j,1,nnew)=( w(i,j,k,nnew)  +DC(i,2)*(FC(i,1)-min(WC(i,1),0._8))&
        &)/( 0.5_8*(Hz(i,j,2)+Hz(i,j,1))&
        &+FC(i,1)+max(WC(i,1),0._8)&
        &-CF(i,1)*(FC(i,1)-min(WC(i,1),0._8))&
        &)
      enddo
      do k=2,nz,+1          !--> backsubstitution for w
        do i=istr,iend
          w(i,j,k,nnew)=DC(i,k) +CF(i,k-1)*w(i,j,k-1,nnew)
        enddo
      enddo
      !------- end computing of w(:,:,:,nnew) -----

      endif  ! ---- nhmg_on

    enddo      ! <-- j

! Set PHYSICAL lateral boundary conditions.

    call u3dbc_tile (istr,iend,jstr,jend, DC)
    call v3dbc_tile (istr,iend,jstr,jend, DC)


! Coupling 2D and 3D momentum equations:
!--------- -- --- -- -------- ----------
! Compute inaccurate vertical integral of 3D velocity field, and
! replace it with the one computed by barotropic mode. After that
! compute mass fluxes through grid box faces.
!
! Meaning of scratch variables below:
!
! DC(i,k) [where k=1,N]  height of grid box for U- or V-cell.
! DC(i,0) total depth of water column at horizontal U- or V-points.
! FC(i,0) vertically integrated mass flux, error, and correction for
!                       the new time step velocity u,v(:,:,:,nnew)
! CF(i,0) vertically integrated mass flux/error/correction for the
!             intermediate time step [n+1/2] mass fluxes FlxU,FlxV.
!
! This procedure also replaces instantaneous (with respect to the
! fast time step) vertically integrated (barotropic) velocities with
! their values based on fast-time-averaged mass fluxes. These are to
! be used as initial conditions for the barotropic mode at the new
! time step.
!
! Explanation of horizontal loop indices: in the case of periodic
! boundaries (in either direction) the coupling and computation of
! mass fluxes FlxU,FlxV is performed within the internal range of
! indices (excluding ghost zones), after that the ghost points for
! the newly computed arrays are exchanged; in the case of nonperiodic
! boundaries the coupling is done over the extended range of indices
! (that is including boundary points).

#  define IU_RANGE istr,iendR
#  define IV_RANGE istrR,iendR

#  define J_RANGE jstrR,jendR
    ! DevinD & JM: seems un-necessary to 2D-3D couple the interior when only
    ! the boundary has been update since the first 2D-3D correction above.
    ! We only add the boundary changes to the diagnostics and our budget still closes,
    ! as the interior correction is only in the order of e-17._8
    do j=J_RANGE                  !--> XI-component
    do i=IU_RANGE
    DC(i,nz)=0.5_8*(Hz(i,j,nz)+Hz(i-1,j,nz))*dn_u(i,j)
    DC(i,0)=DC(i,nz)
    FC(i,0)=DC(i,nz)*u(i,j,nz,nnew)
  enddo
  do k=nz-1,1,-1
    do i=IU_RANGE
    DC(i,k)=0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)
    DC(i,0)=DC(i,0)+DC(i,k)
    FC(i,0)=FC(i,0)+DC(i,k)*u(i,j,k,nnew)
  enddo
enddo
 ! FC(0) is int(dz*U)*dy, DC(0) is int(dz)*dy
do i=IU_RANGE
DC(i,0)=1._8/DC(i,0)  !!1/H
ubar(i,j,knew)=DC(i,0)*DU_avg1(i,j)  !! avg1 is at n+1?

FC(i,0)=DC(i,0)*(FC(i,0)-DU_avg1(i,j)) !! FC(0) is now correction velocity
!>
CF(i,0)=0._8   !<-- initialize vertical integral
enddo          !--> keep DC(:,0) for later

do k=nz,1,-1
  do i=IU_RANGE
  u(i,j,k,nnew)=(u(i,j,k,nnew)-FC(i,0))
  u(i,j,k,nnew)=u(i,j,k,nnew)*umask(i,j)
!--#define EPSIL 0.125
!--#define DELTA 0.75

#  define EPSIL 0.36_8
#  define DELTA 0.28_8

!>># define EPSIL 0.2105
!>># define DELTA 0.5790

  CF(i,k)=DELTA*FlxU(i,j,k) + EPSIL*DC(i,k)&
  &*(u(i,j,k,nstp)+u(i,j,k,nnew))
  CF(i,0)=CF(i,0)+CF(i,k)    !<-- vertical integration
enddo
enddo
do i=IU_RANGE
CF(i,0)=DC(i,0)*(CF(i,0)-DU_avg2(i,j))  !<-- mismatch
enddo

do k=1,nz,+1
  do i=IU_RANGE
  FlxU(i,j,k)=CF(i,k)-DC(i,k)*CF(i,0)   !<-- correction
enddo
enddo
if (adv_isoneutral) then
  do k=1,nz,+1
    do i=IU_RANGE
    diff3u(i,j,k)=sqrt(GAMMA*abs(u(i,j,k,nnew))*dm_u(i,j))&
    &*dm_u(i,j)
  enddo
enddo
endif

if (j >= jstr) then         !--> ETA-component
  do i=IV_RANGE
  DC(i,nz)=0.5_8*(Hz(i,j,nz)+Hz(i,j-1,nz))*dm_v(i,j)
  DC(i,0)=DC(i,nz)
  FC(i,0)=DC(i,nz)*v(i,j,nz,nnew)
enddo
do k=nz-1,1,-1
  do i=IV_RANGE
  DC(i,k)=0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*dm_v(i,j)
  DC(i,0)=DC(i,0)+DC(i,k)
  FC(i,0)=FC(i,0)+DC(i,k)*v(i,j,k,nnew)
enddo
enddo
do i=IV_RANGE
DC(i,0)=1._8/DC(i,0)
vbar(i,j,knew)=DC(i,0)*DV_avg1(i,j)

FC(i,0)=DC(i,0)*(FC(i,0)-DV_avg1(i,j))
CF(i,0)=0._8
enddo        !--> keep DC(:,0) for later
do k=nz,1,-1
  do i=IV_RANGE
  v(i,j,k,nnew)=(v(i,j,k,nnew)-FC(i,0))
  v(i,j,k,nnew)=v(i,j,k,nnew)*vmask(i,j)

! Daniel add, mask-1  again, remember to check with Yusuke
!# endif
  CF(i,k)=DELTA*FlxV(i,j,k) + EPSIL*DC(i,k)&
  &*(v(i,j,k,nstp)+v(i,j,k,nnew))
  CF(i,0)=CF(i,0)+CF(i,k)
enddo
enddo
do i=IV_RANGE
CF(i,0)=DC(i,0)*(CF(i,0)-DV_avg2(i,j))
enddo
do k=1,nz,+1
  do i=IV_RANGE
  FlxV(i,j,k)=CF(i,k)-DC(i,k)*CF(i,0)
enddo
enddo
if (adv_isoneutral) then
  do k=1,nz,+1
    do i=IV_RANGE
    diff3v(i,j,k)=sqrt(GAMMA*abs(v(i,j,k,nnew))*dn_v(i,j))&
    &*dn_v(i,j)
  enddo
enddo
endif
if (adv_isoneutral .and. j <= jend) then
! TEST ONLY, split slope: idRz = 1/dz (times the surface taper), so that
! FSC = idRz*dz in step3d_t_mod is the taper itself and dRdx, dRde (set
! after this loop) carry the slope relative to the s-surface in m/m.
! No cap, no bottom taper.
  do k=1,nz-1
    do i=istr,iend
      if (lmd_kpp) then   ! tests per point: adv_isoneutral only
        cfs=min(1._8, (z_w(i,j,nz)-z_w(i,j,k))/max( 50._8,&
        &hbls(i,j) ))
      else
        cfs=min(1._8, (z_w(i,j,nz)-z_w(i,j,k))/50._8)
      endif
      idRz(i,j,k)=cfs*(2._8-cfs)/(z_r(i,j,k+1)-z_r(i,j,k))
    enddo
  enddo
endif      !<-- adv_isoneutral .and. j <= jend
endif    !<-- j >= jstr
enddo    ! <-- j

! TEST ONLY, split slope: replace the along-s density differences that
! prsgrd left in dRdx, dRde (prsgrd itself never reads them) by the slope,
! relative to the s-surface, of the surface to diffuse along (iso_slope),
! from the z_r of idRz above and the density prsgrd used (rho_eos(nrhs)).
! Sign: as -drho/dx along s in prsgrd, so the switching triads need no change.
if (adv_isoneutral) then
  r0g=rho0/g
  do k=1,nz
    do j=jstr,jend
      do i=istr,iendR
        if (umask(i,j) > 0.5_8) then
          dRdx(i,j,k)=iso_slope(i,j, i-1,j, k, 0.5_8*(pm(i,j)+pm(i-1,j)))
        else
          dRdx(i,j,k)=0._8
        endif
      enddo
    enddo
    do j=jstr,jendR
      do i=istr,iend
        if (vmask(i,j) > 0.5_8) then
          dRde(i,j,k)=iso_slope(i,j, i,j-1, k, 0.5_8*(pn(i,j)+pn(i,j-1)))
        else
          dRde(i,j,k)=0._8
        endif
      enddo
    enddo
  enddo
  call exchange_xxx(dRdx,dRde)
endif

if (river_source) then
  do iface=1,nriv_u
    i = riv_u_i(iface); j = riv_u_j(iface)
    if (i < istr .or. i > iend .or. j < jstr .or. j > jend) cycle
    riv_depth = 0.5_8*( z_w(i-1,j,nz)-z_w(i-1,j,0)&
    &+z_w(i  ,j,nz)-z_w(i  ,j,0) )
    iriver = nint(riv_uflx(i,j)/10)
    riv_uvel = riv_vol(iriver)*(riv_uflx(i,j)-10*iriver)/&
    &( dn_u(i,j)*riv_depth)
    do k= 1,nz
      u(i,j,k,nnew) = riv_uvel
    enddo
  enddo
  do iface=1,nriv_v
    i = riv_v_i(iface); j = riv_v_j(iface)
    if (i < istr .or. i > iend .or. j < jstr .or. j > jend) cycle
    riv_depth = 0.5_8*( z_w(i,j-1,nz)-z_w(i,j-1,0)&
    &+z_w(i,j  ,nz)-z_w(i,j  ,0) )
    iriver = nint(riv_vflx(i,j)/10)
    riv_vvel = riv_vol(iriver)*(riv_vflx(i,j)-10*iriver)/&
    &( dm_v(i,j)*riv_depth)
    do k= 1,nz
      v(i,j,k,nnew) = riv_vvel
    enddo
  enddo
endif ! <-- river_source

# undef IU_RANGE
# undef IV_RANGE
# undef J_RANGE

! Exchange periodic boundaries and computational margins.

call exchange_xxx(FlxU,u(:,:,:,nnew),ubar(:,:,knew) )

call exchange_xxx(FlxV,v(:,:,:,nnew),vbar(:,:,knew) )

if (adv_isoneutral) call exchange_xxx(idRz,diff3u,diff3v)


if (nhmg_on) then  ! ---- NHMG
!--------------------------------------------------------------------
! Coupling w
!--------------------------------------------------------------------
!
 ! We've modified u and v, w needs to be made consistent
!      do j=istr,iend  ! BUG HERE
do j=jstr,jend  ! BUG HERE
  do k=1,nz
    do i=Istr,Iend
      DC(i,0)=pm(i,j)*pn(i,j)
      ! at this time, Huon and Hvom CANNOT used : they are
      ! defined at n+1/2 instead of n+1
      w(i,j,k,nnew)=w(i,j,k-1,nnew)&
      &- DC(i,0)*(&
      &+0.5_8*(Hz(i,j,k)+Hz(i+1,j,k))*dn_u(i+1,j)*u(i+1,j,k,nnew)&
      &-0.5_8*(Hz(i-1,j,k)+Hz(i,j,k))*dn_u(i,j)*u(i,j,k,nnew)&
      &+0.5_8*(Hz(i,j,k)+Hz(i,j+1,k))*dm_v(i,j+1)*v(i,j+1,k,nnew)&
      &-0.5_8*(Hz(i,j-1,k)+Hz(i,j,k))*dm_v(i,j)*v(i,j,k,nnew) )
    enddo
  enddo
enddo
!

!--------------------------------------------------------------------
! Update physical boundary values
!--------------------------------------------------------------------
call w3dbc_tile (Istr,Iend,Jstr,Jend, DC)

!--------------------------------------------------------------------
! Exchange periodic boundaries and computational margins.
!--------------------------------------------------------------------
call exchange_xxx(w(:,:,:,nnew))

endif  ! ---- nhmg_on

contains

  ! TEST ONLY, split slope (adv_isoneutral). Slope in m/m, relative to the
  ! s-surface, of the surface the biharmonic diffuses along, at the face
  ! between rho-points (i,j) and (i0,j0) on level k; dinv = 1/(face spacing).
  ! With rho* = rho(ad) - rho0 f^2 z/g (the f^2 floor of 0.18.0):
  !   Ss = dz/dx along s (s-surface tilt, not limited),
  !   Rx = -drho*/dx along s (what prsgrd stores in dRdx, unfiltered here),
  !   N2 = -drho*/dz >= rho0 f^2/g, mean of the 2 columns and of the w-levels
  !        above and below level k (one of them at k = 1 and k = nz),
  !   Sn = -(drho*/dx at constant z)/(drho*/dz) = Ss - Rx/N2, the neutral
  !        slope relative to the horizontal (Lemarie et al. 2012 S_z^rho),
  !   result = Ss - Smax*tanh(Sn/Smax): the unlimited Sn gives Rx/N2, the
  !        slope of 0.18.0 without its cap; Smax = SLOPE_MAX, reduced
  !        linearly to 0 (geopotential) from H_FULL_SLOPE to H_GEOPOTENTIAL.
  real(kind=8) function iso_slope(i,j, i0,j0, k, dinv)
    integer(kind=4), intent(in) :: i,j, i0,j0, k
    real(kind=8), intent(in) :: dinv
    integer(kind=4) kw
    real(kind=8) Ss, Rx, N2, Sn, smax, dpth, fc

    Ss=dinv*(z_r(i,j,k)-z_r(i0,j0,k))
    if (nonlin_eos) then
      dpth=-0.5_8*(z_r(i,j,k)+z_r(i0,j0,k))
      Rx=rho1(i,j,k)-rho1(i0,j0,k)+(qp1(i,j,k)-qp1(i0,j0,k))&
      &*dpth*(1._8-qp2*dpth)
    else
      Rx=rho(i,j,k)-rho(i0,j0,k)
    endif
    fc=0.5_8*(f(i,j)+f(i0,j0))
    Rx=-dinv*Rx +r0g*fc**2*Ss

    N2=0._8
    do kw=max(k-1,1),min(k,nz-1)
      N2=N2 +iso_n2(i,j,kw) +iso_n2(i0,j0,kw)
    enddo
    N2=N2/(2*(min(k,nz-1)-max(k-1,1)+1))

    Sn=(Ss*N2-Rx)/max(N2,epsil)
    smax=SLOPE_MAX*min(1._8, max(0._8, (0.5_8*(h(i,j)+h(i0,j0))&
    &-H_GEOPOTENTIAL)/(H_FULL_SLOPE-H_GEOPOTENTIAL) ))
    if (smax > 0._8) then
      iso_slope=Ss-smax*tanh(Sn/smax)
    else
      iso_slope=Ss
    endif
  end function iso_slope

  ! -drho*/dz at w-level kw (1..nz-1) of column (i,j), in kg/m^4: the
  ! adiabatic difference of 0.18.0's dRz, with the depth factor of prsgrd's
  ! adiabatic differences (1-qp2*dpth; 0.18.0's idRz had 1-2*qp2*dpth),
  ! floored at 0, divided by dz, plus rho0 f^2/g.
  real(kind=8) function iso_n2(i,j,kw)
    integer(kind=4), intent(in) :: i,j,kw
    real(kind=8) dR, dpth

    if (nonlin_eos) then
      dpth=-0.5_8*(z_r(i,j,kw+1)+z_r(i,j,kw))
      dR=rho1(i,j,kw)-rho1(i,j,kw+1)+(qp1(i,j,kw)-qp1(i,j,kw+1))&
      &*dpth*(1._8-qp2*dpth)
    else
      dR=rho(i,j,kw)-rho(i,j,kw+1)
    endif
    iso_n2=max(dR,0._8)/(z_r(i,j,kw+1)-z_r(i,j,kw)) +r0g*f(i,j)**2
  end function iso_n2

end subroutine step3d_uv2_tile


end module step3d_uv_mod
