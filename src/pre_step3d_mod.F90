module pre_step3d_mod
#include "set_global_definitions.h"
  use open_boundary_mod, only: obc_west, obc_east, obc_south, obc_north,&
  &  ew_periodic, ns_periodic
  implicit none
  private

  public :: pre_step3d
contains
  ! Note that arrays A2d(1,1:4) in
  subroutine pre_step3d (tile)  ! the call just below are repeated
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use private_scratch, only: a3d, a2d
    implicit none                 ! within the list of agruments to
    integer(kind=4) tile                  ! use the same memory for vertical
    ! and horizontal scratch arrays.

# include "compute_tile_bounds.h"
    call pre_step3d_tile (istr,iend,jstr,jend,   A3d(1,1),A3d(1,2),&
    &A3d(1,3),A3d(1,4), A2d(1,1),A2d(1,2),A2d(1,3),A2d(1,4),&
    &A2d(1,1),A2d(1,2),A2d(1,3),A2d(1,4),&
    &A2d(1,5),A2d(1,6), A3d(1,5))
  end subroutine pre_step3d

  subroutine pre_step3d_tile (istr,iend,jstr,jend, ru,rv, Hz_bak,&
  &Hz_fwd,   WC,FC,CF,DC,&
  &UFx,UFe,VFx,VFe, wrk1,wrk2, rw)
    use diagnostics, only: diag_uv
    use dimensions, only: inode, jnode, npx, npy
    use river_frc, only:&
    &iriver, riv_depth, riv_uvel, riv_vvel,&
    &riv_uflx, riv_vol, riv_trc, riv_vflx, river_source,&
    &nriv_u, riv_u_i, riv_u_j, nriv_v, riv_v_i, riv_v_j
    ! NHMG (nhmg = .true. only):
    use nhmg_settings_mod, only: nhmg_on
    use ocean_vars, only:&
    &nhdu, nhdv, nhdw,&
    &nh_ubar, nh_vbar, nh_wcor, w
    use nhmg, only: iprec1, iprec2, halo, nhmg_solve
    use mg_grids, only: mggrid => grid
    use mg_namelist, only: surface_neumann
    use surf_flux, only: sustr, svstr
    use tracers, only: iTandS, t, exchange_tracers, nt_step
    use advection, only: t_vadv_pre, t_vadv_cor
    use coupling, only: r_d
    use roms_mpi, only: exchange_xxx
    use grid, only:&
    &dmde, dndx, curv_uv_metric,&
    &nx,ny,&
    &pn, pm, umask, vmask, fomn, dn_u, dm_v, pn_u, pm_v
    use mixing, only: akt, akv
    use param, only:&
    &ieast, iwest, jnorth, jsouth, lm, mm, padd_e, padd_x,&
    &np_eta, np_xi, iSW_corn, jSW_corn
    use ocean_vars, only: wi, we, flxv, flxu, hz, z_w, u, v
    use scalars, only:&
    &nz, dt, forw_start, iic, nnew, nrhs, nstp, nt,&
    &rdrg, vonkar, zob, ntstart, AM3_crv, linear_drag
    use diagnostics, only: calc_diag, udiag, vdiag, icori,&
    &dxdyi_u, dxdyi_v
    use ext_copy_prv2shr_mod, only: ext_copy_prv2shr_2d_tile
    use sl_adv_mod, only: sl_adv, sl_uv_pred, sl_t_pred, sl_t_pred_add,&
    &sl_madv, sl_diag, sl_madv_stat, sl_madv_line,&   ! (SL_MADV) key sl_madv
    &sl_plim_on, sl_pfct_h, sl_pfct_v, sl_pfct_apply   ! (SL_PLIM) the bounded tracer predictor: A2 (with sl_adv)
    use t3dbc_mod, only: t3dbc_tile
    use u3dbc_mod, only: u3dbc_tile
    use v3dbc_mod, only: v3dbc_tile
    use imex_igw, only: imex_on, imex_solve_stage, imex_stage_pred,&
    &imex_predictor_transport, imex_obc_modal, imex_obc_faces
    use numerics_settings_mod, only: uv_adv, uv_cor

    implicit none
    integer(kind=4) istr,iend,jstr,jend, imin,imax,jmin,jmax, i,j,k, iface
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY,nz) :: ru,rv,Hz_bak,&
    &Hz_fwd
    real(kind=8), dimension(PRIVATE_1D_SCRATCH_ARRAY,0:nz) ::  WC,FC,CF,DC
    ! Factors of the implicit vertical solve for the current row, saved on
    ! the iTandS pass and reused for every later tracer (same Akt, Hz_fwd,
    ! Wi; only the right-hand side differs).
    real(kind=8), dimension(PRIVATE_1D_SCRATCH_ARRAY,0:nz) :: pd_piv,pd_cf,pd_a
    real(kind=8), dimension(PRIVATE_1D_SCRATCH_ARRAY)      :: pd_top
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY) :: UFx,UFe,VFx,VFe,&
    &wrk1,wrk2
    ! NHMG only:
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY,0:nz) :: rw
    real(kind=8)  Flxw,Uflxw,Vflxw
    real(kind=8)  div,dmax

    real(kind=8) dtau, cf_stp,cf_bak,  cff, FlxDiv
    real(kind=8), parameter :: epsil=1.D-33
    real(kind=8), parameter ::  delta=0.1666666666666667_8 !! delta=0.125_8
# ifdef UPSTREAM_UV
    real(kind=8), parameter :: gamma=0.3333333333333333_8 !! gamma=0.25_8
# endif
    integer(kind=4) indx, itrc, iAkt
    integer(kind=4) ipass, npass
    logical do_t, do_uv   ! this pass advances the tracers, the momentum
    ! (SL_MADV, tree fd6; SL_UPSTREAM.md sec. 5.2) key sl_madv 1: the momentum's implicit vertical advection in
    ! advective form (mpo); mE = WC(k-1) - WC(k) of the row; the SL_MADV line's statistics with sl_diag > 0 (mdg):
    ! mdx/mdc the largest Dm, the largest non-flux-form increment, the largest row-sum error (and the row's
    ! diagonal / Hz_f at it), mdn the face-levels with |Dm| > 0.5
    logical :: mpo, mdg
    real(kind=8) :: mE, mhf, mwu, mwd, mfu, mfd, mdx(3), mdc(3), mdn

# include "compute_auxiliary_bounds.h"
    mpo = sl_adv .and. sl_madv == 1
    mdg = mpo .and. sl_diag > 0
    mdx = (/ -huge(1._8), 0._8, 0._8 /) ; mdc = 0._8 ; mdn = 0._8

! Preliminary step: initialize computations of the new time step
! 3D primitive variables.
!
! Start computation of the auxiliary tracer field.
!------ ----------- -- --- --------- ------ ------
! After this stage the resultant t(:,:,:,nnew,:) is time-centered
! halfway between steps n and n+1. A high spatial order, centered,
! non-conservative, but constancy preserving scheme is applied to
! accomplish it.  The constancy preservation property is achieved
! by introducing an artificial continuity equation [a''la Easter,
! 1993], so that the actual advection scheme is still in the flux
! form, however the new-time-step grid box height "Hz_fwd" (see
! code segment just below) has no relation with the true grid-box
! heights determined from the updated free surface (not available
! at this stage yet), but is rather chosen to absorb the
! 3D-divergence of mass fluxes FlxU, FlxV, and W consistently with
! time-stepping algorithm of this preliminary step (recall that
! computation of "Hz_fwd" mimics time step for tracers themselves).
! Later in this code the "Hz_fwd"-field plays the role of new-step
! "Hz" in the updates for tracer and 3D momenta to n+1/2, and it
! does not participate in any further computation.  Hence, division
! by "Hz_fwd" during computation of t(:,:,:,nnew,:) below is merely
! a mechanism to ensure constancy preservation, at the expense of
! loosing conservation property.
!
! This is acceptable because t(:,:,:,n+1/2,:) fields will be used
! exclussively to compute the tracer fluxes during subsequent
! step3d_t operation, and the final values of t(i,j,k,n+1,itrc)
! alfer step3d_t will be computed in a flux-conservative manner.
! The overall time step will be both conservative and constancy
! preserving.

    indx=3-nstp

    if (FIRST_TIME_STEP) then       ! Coefficients for alternative-
      dtau=0.5_8*dt                   ! form LF-AM3 stepping algorithm,
      cf_stp=1._8                     ! see Fig. 8, Eqs. (2.38_8)-(2.39_8);
      cf_bak=0._8                     ! also Eq. (4.8_8) from SM2005;
    else                            ! Here "dtau" is the actual time
      dtau=dt*(1._8-AM3_crv)          ! increment of predictor substep;
      cf_stp=0.5_8 +AM3_crv
      cf_bak=0.5_8 -AM3_crv
    endif                           ! Construct artificial slow-time
! imex_igw (IMEX_IGW_SETTINGS): the code below runs twice. Pass 1 is the
! momentum predictor from the level-n transport; between the passes the
! predictor's elliptic correction is applied (imex_solve_stage) and the tracer
! transport Flx_pred replaces FlxU, FlxV, We, Wi (imex_predictor_transport);
! pass 2 is the tracer predictor, with Hz_bak, Hz_fwd rebuilt from it.
! Without it the code runs once and advances both.
    npass = 1
    if (imex_on) npass = 2
    do ipass=1,npass
    do_t = (.not. imex_on) .or. ipass == 2
    do_uv = (.not. imex_on) .or. ipass == 1
    ! continuity equation for pseudo-
    do k=1,nz                        ! compressible predictor substep,
      cff=0.5_8*dtau                  ! Eq. (4.7_8) from SM2005.
      do j=jstrV-1,jend
        do i=istrU-1,iend
          FlxDiv=cff*pm(i,j)*pn(i,j)*( FlxU(i+1,j,k)-FlxU(i,j,k)&
          &+FlxV(i,j+1,k)-FlxV(i,j,k)&
          &+We(i,j,k)+Wi(i,j,k) -We(i,j,k-1)-Wi(i,j,k-1)&
          &)
          Hz_bak(i,j,k)=Hz(i,j,k) +FlxDiv
          Hz_fwd(i,j,k)=Hz(i,j,k) -FlxDiv
        enddo
      enddo

      if (do_t) then
# define FX UFx
# define FE VFe
      ! Advance tracer fields
      do itrc=1,nt_step                    ! starting with applying
        ! horizontal fluxes. Also
# include "compute_horiz_tracer_fluxes.h"
!! river included in above include file
        ! (SL_PLIM, A2) the low-order fluxes in FX, FE, the antidiffusive rest kept; bounds before t(indx) is overwritten
        if (sl_plim_on) call sl_pfct_h(k, itrc, FX, FE, cf_stp, cf_bak, istr, iend, jstr, jend)
        ! swept-volume advection: the tracer predictor's change in the swept cells (added after the update)
        if (sl_adv) call sl_t_pred(k, itrc, FX, FE, Hz_bak, dtau, cf_stp, cf_bak, istr, iend, jstr, jend)
        ! INITIALIZE CORRECTOR
        do j=jstr,jend                     ! STEP by pre-multiplying
          do i=istr,iend
            t(i,j,k,nnew,itrc)=Hz_bak(i,j,k)*(&
            &cf_stp*t(i,j,k,nstp,itrc)&
            &+cf_bak*t(i,j,k,indx,itrc) )&
            &-dtau*pm(i,j)*pn(i,j)*( FX(i+1,j)-FX(i,j)&
            &+FE(i,j+1)-FE(i,j) )

            t(i,j,k,indx,itrc)=Hz(i,j,k)*t(i,j,k,nstp,itrc)
          enddo
        enddo                              ! tracer at "nstp" by Hz
        if (sl_adv) call sl_t_pred_add(k, itrc)
      enddo !<-- itrc                      ! also at "nstp" before
      ! it is owerwritten by

      if (nhmg_on) then
# include "compute_horiz_rhs_w_terms.h"
      endif

# undef FE                                /* ! barotropic mode. */
# undef FX
      endif  !<-- do_t

      if (do_uv) then
# include "compute_horiz_rhs_uv_terms.h"
      ! swept-volume advection: the predictor's momentum advection on the fully swept faces
      if (sl_adv) call sl_uv_pred(k, ru, rv, UFx, UFe, VFx, VFe, Hz_bak, dtau, cf_stp, cf_bak,&
      &                           istr, iend, jstr, jend)
      endif  !<-- do_uv

    enddo !<-- k


! Compute dynamic bottom drag coefficient.  Note that "rd" must be
! aliased to a horizontal array beyond #4 to avoid overlap with one
! of the vertical arrays used below.

# define rd wrk1
    if (do_uv) then
# include "compute_rd_bott_drag.h"
    endif

! ...continue computation of the auxiliary tracer field: compute its
! change due to vertical advection.  Vertical advective fluxes require
! interpolation of tracer values to the verical grid-box interfaces
! (W-points). This can be is done by either using parabolic spline
! interpolation or, more simple local cubic polynomial [with or without
! monotonicity constraint; linear interpolation is considered obsolete,
! but the code is retained for reference].

    ! (SL_PLIM, A2: sl_plim = 2) the explicit vertical stage of every row first, with the low-order fluxes (the rest
    ! kept); then the limiter, which needs the neighbouring rows and one exchange; the row loop below then skips
    ! that stage (SL_PFCT.md sec. 8.2; F3's pattern in step3d_t)
    if (do_t .and. sl_plim_on) then
      do j=jstr,jend
        do itrc=1,nt_step
# include "compute_vert_tracer_fluxes.h"
          call sl_pfct_v(j, itrc, FC, istr, iend)
          do k=1,nz
            do i=istr,iend   !! t(..) is Hz*T
              t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)&
              &-dtau*pm(i,j)*pn(i,j)*(FC(i,k)-FC(i,k-1))
            enddo
          enddo
        enddo
      enddo
      call sl_pfct_apply(Hz_fwd, dtau, istr, iend, jstr, jend)
    endif

    do j=jstr,jend  !! Start of the giant j-loop
      if (do_t) then

      do itrc=1,nt_step
        if (.not. sl_plim_on) then   ! (SL_PLIM, A2: done above)
# include "compute_vert_tracer_fluxes.h"

        do k=1,nz
          do i=istr,iend   !! t(..) is Hz*T
            t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)&
            &-dtau*pm(i,j)*pn(i,j)*(FC(i,k)-FC(i,k-1))
          enddo
        enddo            !--> discard FC
        endif  ! .not. sl_plim_on

        iAkt=min(itrc,iTandS)

        !! Hz*T(k) - dt*2*Ak(k  )*(T(k+1)-T(k  ))/(Hz(k+1)+Hz(k  ))
        !!         + dt*2*Ak(k-1)*(T(k  )-T(k-1))/(Hz(k  )+Hz(k-1)) =
        !!                                                  Hz*T(k)
        !! See numerical recipes p40
        !! b(1) = Hz(1) + dt*2*Ak(1)/(Hz(2)+Hz(1))
        !! c(1) =       - dt*2*Ak(1)/(Hz(2)+Hz(1))
        !! U(k) --> DC(k)
        if (itrc <= iTandS) then
        ! Factor and solve; on the iTandS pass save the factors for the
        ! tracers that follow, which use the same Akt.
        do i=istr,iend
          FC(i,1)=2._8*dtau*Akt(i,j,1,iAkt)/( Hz_fwd(i,j,2)& !!  dt*2*Ak(1)/(Hz(2)+Hz(1))
          &+Hz_fwd(i,j,1))
          DC(i,0)=dtau*pm(i,j)*pn(i,j)
          WC(i,1)=DC(i,0)*Wi(i,j,1)

          cff=1._8/(Hz_fwd(i,j,1) +FC(i,1)+max(WC(i,1),0._8))  !! 1._8/bet
          CF(i,1)=cff*(          FC(i,1)-min(WC(i,1),0._8))  !! c(1)/bet
          DC(i,1)=cff*t(i,j,1,nnew,itrc)                 !! u(1) = r(1)/bet
          if (itrc == iTandS) then
            pd_piv(i,1)=cff
            pd_cf (i,1)=CF(i,1)
            pd_a  (i,1)=FC(i,1)+max(WC(i,1),0._8)
          endif
        enddo

        do k=2,nz-1,+1
          do i=istr,iend
            FC(i,k)=2._8*dtau*Akt(i,j,k,iAkt)/( Hz_fwd(i,j,k+1)&
            &+Hz_fwd(i,j,k) )
            WC(i,k)=DC(i,0)*Wi(i,j,k)

            cff=1._8/( Hz_fwd(i,j,k) +FC(i,k)+max(WC(i,k),0._8)&  !!  1._8/((b(k) -a(k)*c(k-1))/bet)
            &+FC(i,k-1)-min(WC(i,k-1),0._8)&
            &-CF(i,k-1)*(FC(i,k-1)+max(WC(i,k-1),0._8))&
            &)
            CF(i,k)=cff*(FC(i,k)-min(WC(i,k),0._8))             !! c(k)/bet

            DC(i,k)=cff*( t(i,j,k,nnew,itrc) +DC(i,k-1)*(&     !!  u(k)=(r(k)-u(j-1)*a(j))/bet
            &FC(i,k-1)+max(WC(i,k-1),0._8) ))
            if (itrc == iTandS) then
              pd_piv(i,k)=cff
              pd_cf (i,k)=CF(i,k)
              pd_a  (i,k)=FC(i,k)+max(WC(i,k),0._8)
            endif
          enddo
        enddo  !--> discard DC(:,0)

        do i=istr,iend
          cff=Hz_fwd(i,j,nz) +FC(i,nz-1)-min(WC(i,nz-1),0._8)&
          &-CF(i,nz-1)*(FC(i,nz-1)+max(WC(i,nz-1),0._8))
          t(i,j,nz,nnew,itrc)=( t(i,j,nz,nnew,itrc) +DC(i,nz-1)*(&
          &FC(i,nz-1)+max(WC(i,nz-1),0._8) )&
          &)/cff
          if (itrc == iTandS) pd_top(i)=cff
        enddo

        do k=nz-1,1,-1
          do i=istr,iend
            t(i,j,k,nnew,itrc)=DC(i,k)+CF(i,k)*t(i,j,k+1,nnew,itrc)
          enddo
        enddo

        else   ! itrc > iTandS: reuse the salinity pass's factors
        do i=istr,iend
          DC(i,1)=pd_piv(i,1)*t(i,j,1,nnew,itrc)
        enddo
        do k=2,nz-1,+1
          do i=istr,iend
            DC(i,k)=pd_piv(i,k)*( t(i,j,k,nnew,itrc) +DC(i,k-1)*pd_a(i,k-1) )
          enddo
        enddo
        do i=istr,iend
          t(i,j,nz,nnew,itrc)=( t(i,j,nz,nnew,itrc) +DC(i,nz-1)*pd_a(i,nz-1)&
          &)/pd_top(i)
        enddo
        do k=nz-1,1,-1
          do i=istr,iend
            t(i,j,k,nnew,itrc)=DC(i,k)+pd_cf(i,k)*t(i,j,k+1,nnew,itrc)
          enddo
        enddo
        endif  ! itrc <= iTandS
      enddo   !<-- itrc  !--> discard DC,CF,FC
      endif  !<-- do_t

      if (do_uv) then




!                      ! At this moment arrays "ru", "rv" contain all
! Momentum equations:  ! terms of finite-volume r.h.s. for 3D momentum
!--------- ----------  ! equation EXCEPT the implicit part of vertical
!                      ! advection, vertical viscosity, bottom drag,
!                      ! and wind forcing at surface.
!                      ! ru,rv, and rw are volume integrated and [m4/s2]

# include "compute_vert_rhs_uv_terms.h"

      if (nhmg_on) then  ! ---- NHMG: w equation

# include "compute_vert_rhs_w_terms.h"

      do i=istr,iend
        DC(i,0) =dtau*pm(i,j)*pn(i,j)
      enddo
      !! w(indx),w(nstp) in m/s,
      !! w(0) is always zero
      do k=1,nz-1
        do i=istr,iend
          DC(i,k)=0.5_8*(Hz_bak(i,j,k+1)+Hz_bak(i,j,k))*(&
          &cf_stp*w(i,j,k,nstp)+cf_bak*w(i,j,k,indx) )&
          &+ DC(i,0)*rw(i,j,k)

          w(i,j,k,indx)=0.5_8*(Hz(i,j,k+1)+Hz(i,j,k))*w(i,j,k,nstp)
        enddo
      enddo
      k = nz
      !! here is the special volume weighting for w(N)
      !! Still, write out the volume integrated (dz*w) vertical mixing eq.
      !! Just to check :)
      do i=istr,iend
        DC(i,k)=0.5_8*(   Hz_bak(i,j,k))*(&
        &cf_stp*w(i,j,k,nstp)+cf_bak*w(i,j,k,indx) )&
        &+ DC(i,0)*rw(i,j,k)

        w(i,j,k,indx)=0.5_8*(  Hz(i,j,k))*w(i,j,k,nstp)
      enddo

      !! start of tri-diag solve
      !   FC(i,1)=0.5_8*dtau*(Akt(i,j,k+1)+Akt(i,j,k)/( Hz_fwd(i,j,k)
      do i=istr,iend
        FC(i,nz-1)= 0.5_8*dtau*(-Akv(i,j,nz)+Akv(i,j,nz-1))& ! see notes, exception for k=N
        &/Hz_fwd(i,j,nz)

        WC(i,nz-1)= DC(i,0)*0.5_8*(Wi(i,j,nz)+Wi(i,j,nz-1))

        cff = 0.5_8*Hz_fwd(i,j,nz) +FC(i,nz-1)-min(WC(i,nz-1),0._8)

        CF(i,nz-1)= ( FC(i,nz-1)+max(WC(i,nz-1),0._8) )/cff ! gam(n-1)=c(n)/bet

        DC(i,nz)=  DC(i,nz)/cff                          ! u(1) = r(1)/bet
      enddo

      do k=nz-1,2,-1      !--> forward elimination for w
        do i=istr,iend
          FC(i,k-1)= 0.5_8*dtau*(Akv(i,j,k)+Akv(i,j,k-1))&!! A(k-1)
          &/Hz_fwd(i,j,k)

          WC(i,k-1)= DC(i,0)*0.5_8*(Wi(i,j,k)+Wi(i,j,k-1))

          cff=1._8/( 0.5_8*(Hz_fwd(i,j,k)+Hz_fwd(i,j,k-1))&
          &+FC(i,k-1)-min(WC(i,k-1),0._8)&
          &+FC(i,k)+max(WC(i,k),0._8)&
          &-CF(i,k)*(FC(i,k)-min(WC(i,k),0._8))&
          &)
          CF(i,k-1)=cff*( FC(i,k-1)+max(WC(i,k-1),0._8) )

          DC(i,k)=cff*(DC(i,k)+DC(i,k+1)*(FC(i,k)-min(WC(i,k),0._8)))
        enddo
      enddo
      !! Use the fact that w(0) is always 0
      do i=istr,iend
        FC(i,0)= 0.5_8*dtau*(Akv(i,j,1)+Akv(i,j,0))&!! A(0)
        &/Hz_fwd(i,j,1)

        WC(i,0)= DC(i,0)*0.5_8*(Wi(i,j,1)+Wi(i,j,0))

        w(i,j,1,nnew)=( DC(i,1)  +DC(i,2)*(FC(i,1)-min(WC(i,1),0._8))&
        &)/( 0.5_8*(Hz_fwd(i,j,2)+Hz_fwd(i,j,1))&
        &+FC(i,0)-min(WC(i,0),0._8)&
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

      do i=istrU,iend
        DC(i,0)=dtau*0.25_8*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))
      enddo
      do k=1,nz
        do i=istrU,iend
          !! DC is dz*u
          DC(i,k)=0.5_8*(Hz_bak(i,j,k)+Hz_bak(i-1,j,k))*(&
          &cf_stp*u(i,j,k,nstp)+cf_bak*u(i,j,k,indx) )&
          &+DC(i,0)*ru(i,j,k)

          !! also dz*u
          u(i,j,k,indx)=0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*u(i,j,k,nstp)
        enddo
      enddo

      if (.not. mpo) then
      do i=istrU,iend
        FC(i,nz-1)= 2._8*dtau*(Akv(i,j,nz-1)+Akv(i-1,j,nz-1))&
        &/( Hz_fwd(i,j,nz  )+Hz_fwd(i-1,j,nz  )&
        &+Hz_fwd(i,j,nz-1)+Hz_fwd(i-1,j,nz-1))

        WC(i,nz-1)= DC(i,0)*0.5_8*(Wi(i,j,nz-1)+Wi(i-1,j,nz-1))

        cff=1._8/( 0.5_8*(Hz_fwd(i,j,nz)+Hz_fwd(i-1,j,nz))&
        &+FC(i,nz-1)-min(WC(i,nz-1),0._8) )

        CF(i,nz-1)=cff*(  FC(i,nz-1)+max(WC(i,nz-1),0._8) )

        DC(i,nz)=cff*( DC(i,nz)&
        &+dtau*sustr(i,j))
      enddo
      do k=nz-1,2,-1      !--> forward elimination
        do i=istrU,iend
          FC(i,k-1)= 2._8*dtau*(Akv(i,j,k-1)+Akv(i-1,j,k-1))&
          &/( Hz_fwd(i,j,k  )+Hz_fwd(i-1,j,k  )&
          &+Hz_fwd(i,j,k-1)+Hz_fwd(i-1,j,k-1))

          WC(i,k-1)= DC(i,0)*0.5_8*(Wi(i,j,k-1)+Wi(i-1,j,k-1))

          cff=1._8/( 0.5_8*(Hz_fwd(i,j,k)+Hz_fwd(i-1,j,k))&
          &+FC(i,k-1)-min(WC(i,k-1),0._8)&
          &+FC(i,k)+max(WC(i,k),0._8)&
          &-CF(i,k)*(FC(i,k)-min(WC(i,k),0._8))&
          &)
          CF(i,k-1)=cff*( FC(i,k-1)+max(WC(i,k-1),0._8) )

          DC(i,k)=cff*(DC(i,k)+DC(i,k+1)*(FC(i,k)-min(WC(i,k),0._8)))
        enddo
      enddo
      do i=istrU,iend
        u(i,j,1,nnew)=( DC(i,1)  +DC(i,2)*(FC(i,1)-min(WC(i,1),0._8))&
        &)/( 0.5_8*(Hz_fwd(i,j,1)+Hz_fwd(i-1,j,1))&
        &+0.5_8*dtau*(rd(i,j)+rd(i-1,j))&
        &+FC(i,1)+max(WC(i,1),0._8)&
        &-CF(i,1)*(FC(i,1)-min(WC(i,1),0._8))&
        &)
      enddo
      else   ! (SL_MADV) advective form: row k's diagonal + mE, right-hand side + mE u(nstp), mE = WC(k-1) - WC(k)
      do i=istrU,iend
        FC(i,nz-1)= 2._8*dtau*(Akv(i,j,nz-1)+Akv(i-1,j,nz-1))&
        &/( Hz_fwd(i,j,nz  )+Hz_fwd(i-1,j,nz  )&
        &+Hz_fwd(i,j,nz-1)+Hz_fwd(i-1,j,nz-1))

        WC(i,nz-1)= DC(i,0)*0.5_8*(Wi(i,j,nz-1)+Wi(i-1,j,nz-1))

        mE=WC(i,nz-1)
        cff=1._8/( 0.5_8*(Hz_fwd(i,j,nz)+Hz_fwd(i-1,j,nz))&
        &+FC(i,nz-1)-min(WC(i,nz-1),0._8) +mE )

        CF(i,nz-1)=cff*(  FC(i,nz-1)+max(WC(i,nz-1),0._8) )

        DC(i,nz)=cff*( DC(i,nz)&
        &+dtau*sustr(i,j) +mE*u(i,j,nz,nstp))
      enddo
      do k=nz-1,2,-1      !--> forward elimination
        do i=istrU,iend
          FC(i,k-1)= 2._8*dtau*(Akv(i,j,k-1)+Akv(i-1,j,k-1))&
          &/( Hz_fwd(i,j,k  )+Hz_fwd(i-1,j,k  )&
          &+Hz_fwd(i,j,k-1)+Hz_fwd(i-1,j,k-1))

          WC(i,k-1)= DC(i,0)*0.5_8*(Wi(i,j,k-1)+Wi(i-1,j,k-1))

          mE=WC(i,k-1)-WC(i,k)
          cff=1._8/( 0.5_8*(Hz_fwd(i,j,k)+Hz_fwd(i-1,j,k))&
          &+FC(i,k-1)-min(WC(i,k-1),0._8)&
          &+FC(i,k)+max(WC(i,k),0._8)&
          &-CF(i,k)*(FC(i,k)-min(WC(i,k),0._8))&
          &+mE )
          CF(i,k-1)=cff*( FC(i,k-1)+max(WC(i,k-1),0._8) )

          DC(i,k)=cff*(DC(i,k) +mE*u(i,j,k,nstp)&
          &+DC(i,k+1)*(FC(i,k)-min(WC(i,k),0._8)))
        enddo
      enddo
      do i=istrU,iend
        mE=-WC(i,1)
        u(i,j,1,nnew)=( DC(i,1) +mE*u(i,j,1,nstp)&
        &+DC(i,2)*(FC(i,1)-min(WC(i,1),0._8))&
        &)/( 0.5_8*(Hz_fwd(i,j,1)+Hz_fwd(i-1,j,1))&
        &+0.5_8*dtau*(rd(i,j)+rd(i-1,j))&
        &+FC(i,1)+max(WC(i,1),0._8)&
        &-CF(i,1)*(FC(i,1)-min(WC(i,1),0._8))&
        &+mE )
      enddo
      endif  ! (SL_MADV)
      do k=2,nz,+1          !--> backsubstitution
        do i=istrU,iend
          u(i,j,k,nnew)=DC(i,k) +CF(i,k-1)*u(i,j,k-1,nnew)
        enddo
      enddo
      if (mdg) then   ! (SL_MADV) the SL_MADV line's statistics of the u rows (reads only)
        do k=1,nz
          do i=istrU,iend
            if (umask(i,j) < 0.5_8) cycle
            mhf=0.5_8*(Hz_fwd(i,j,k)+Hz_fwd(i-1,j,k))
            mwu=0._8 ; mfu=0._8 ; mwd=0._8 ; mfd=0._8
            if (k < nz) then
              mwu=WC(i,k) ; mfu=FC(i,k)
            endif
            if (k > 1) then
              mwd=WC(i,k-1) ; mfd=FC(i,k-1)
            endif
            call sl_madv_stat(mdx, mdc, mdn, mhf, mwu, mfu, mwd, mfd, u(i,j,k,nstp), u(i,j,k,nnew),&
            &                 real(((i+iSW_corn)*1000+(j+jSW_corn))*100+k, 8), k)
          enddo
        enddo
      endif
      !------- end computing of u(:,:,:,nnew) -----

      if (j >= jstrV) then
        do i=istr,iend
          DC(i,0)=dtau*0.25_8*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))
        enddo
        do k=1,nz
          do i=istr,iend
            DC(i,k)=0.5_8*(Hz_bak(i,j,k)+Hz_bak(i,j-1,k))*(&
            &cf_stp*v(i,j,k,nstp)+cf_bak*v(i,j,k,indx) )&
            &+ DC(i,0)*rv(i,j,k)

            v(i,j,k,indx)=0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*v(i,j,k,nstp)
          enddo
        enddo
        if (.not. mpo) then
        do i=istr,iend
          FC(i,nz-1)= 2._8*dtau*(Akv(i,j,nz-1)+Akv(i,j-1,nz-1))&
          &/( Hz_fwd(i,j,nz  )+Hz_fwd(i,j-1,nz  )&
          &+Hz_fwd(i,j,nz-1)+Hz_fwd(i,j-1,nz-1))

          WC(i,nz-1)= DC(i,0)*0.5_8*(Wi(i,j,nz-1)+Wi(i,j-1,nz-1))

          cff=1._8/( 0.5_8*(Hz_fwd(i,j,nz)+Hz_fwd(i,j-1,nz))&
          &+FC(i,nz-1)-min(WC(i,nz-1),0._8) )

          CF(i,nz-1)=cff*(  FC(i,nz-1)+max(WC(i,nz-1),0._8) )

          DC(i,nz)=cff*( DC(i,nz)&
          &+dtau*svstr(i,j))
        enddo
        do k=nz-1,2,-1      !--> forward elimination
          do i=istr,iend
            FC(i,k-1)= 2._8*dtau*(Akv(i,j,k-1)+Akv(i,j-1,k-1))&
            &/( Hz_fwd(i,j,k  )+Hz_fwd(i,j-1,k  )&
            &+Hz_fwd(i,j,k-1)+Hz_fwd(i,j-1,k-1))

            WC(i,k-1)= DC(i,0)*0.5_8*(Wi(i,j,k-1)+Wi(i,j-1,k-1))

            cff=1._8/( 0.5_8*(Hz_fwd(i,j,k)+Hz_fwd(i,j-1,k))&
            &+FC(i,k-1)-min(WC(i,k-1),0._8)&
            &+FC(i,k)+max(WC(i,k),0._8)&
            &-CF(i,k)*(FC(i,k)-min(WC(i,k),0._8))&
            &)
            CF(i,k-1)=cff*( FC(i,k-1)+max(WC(i,k-1),0._8) )

            DC(i,k)=cff*(DC(i,k)+DC(i,k+1)*(FC(i,k)-min(WC(i,k),0._8)))
          enddo
        enddo
        do i=istr,iend
          v(i,j,1,nnew)=( DC(i,1)+DC(i,2)*(FC(i,1)-min(WC(i,1),0._8))&
          &)/( 0.5_8*(Hz_fwd(i,j,1)+Hz_fwd(i,j-1,1))&
          &+0.5_8*dtau*(rd(i,j)+rd(i,j-1))&
          &+FC(i,1)+max(WC(i,1),0._8)&
          &-CF(i,1)*(FC(i,1)-min(WC(i,1),0._8))&
          &)
        enddo
        else   ! (SL_MADV) advective form, as for u
        do i=istr,iend
          FC(i,nz-1)= 2._8*dtau*(Akv(i,j,nz-1)+Akv(i,j-1,nz-1))&
          &/( Hz_fwd(i,j,nz  )+Hz_fwd(i,j-1,nz  )&
          &+Hz_fwd(i,j,nz-1)+Hz_fwd(i,j-1,nz-1))

          WC(i,nz-1)= DC(i,0)*0.5_8*(Wi(i,j,nz-1)+Wi(i,j-1,nz-1))

          mE=WC(i,nz-1)
          cff=1._8/( 0.5_8*(Hz_fwd(i,j,nz)+Hz_fwd(i,j-1,nz))&
          &+FC(i,nz-1)-min(WC(i,nz-1),0._8) +mE )

          CF(i,nz-1)=cff*(  FC(i,nz-1)+max(WC(i,nz-1),0._8) )

          DC(i,nz)=cff*( DC(i,nz)&
          &+dtau*svstr(i,j) +mE*v(i,j,nz,nstp))
        enddo
        do k=nz-1,2,-1      !--> forward elimination
          do i=istr,iend
            FC(i,k-1)= 2._8*dtau*(Akv(i,j,k-1)+Akv(i,j-1,k-1))&
            &/( Hz_fwd(i,j,k  )+Hz_fwd(i,j-1,k  )&
            &+Hz_fwd(i,j,k-1)+Hz_fwd(i,j-1,k-1))

            WC(i,k-1)= DC(i,0)*0.5_8*(Wi(i,j,k-1)+Wi(i,j-1,k-1))

            mE=WC(i,k-1)-WC(i,k)
            cff=1._8/( 0.5_8*(Hz_fwd(i,j,k)+Hz_fwd(i,j-1,k))&
            &+FC(i,k-1)-min(WC(i,k-1),0._8)&
            &+FC(i,k)+max(WC(i,k),0._8)&
            &-CF(i,k)*(FC(i,k)-min(WC(i,k),0._8))&
            &+mE )
            CF(i,k-1)=cff*( FC(i,k-1)+max(WC(i,k-1),0._8) )

            DC(i,k)=cff*(DC(i,k) +mE*v(i,j,k,nstp)&
            &+DC(i,k+1)*(FC(i,k)-min(WC(i,k),0._8)))
          enddo
        enddo
        do i=istr,iend
          mE=-WC(i,1)
          v(i,j,1,nnew)=( DC(i,1) +mE*v(i,j,1,nstp)&
          &+DC(i,2)*(FC(i,1)-min(WC(i,1),0._8))&
          &)/( 0.5_8*(Hz_fwd(i,j,1)+Hz_fwd(i,j-1,1))&
          &+0.5_8*dtau*(rd(i,j)+rd(i,j-1))&
          &+FC(i,1)+max(WC(i,1),0._8)&
          &-CF(i,1)*(FC(i,1)-min(WC(i,1),0._8))&
          &+mE )
        enddo
        endif  ! (SL_MADV)
        do k=2,nz,+1          !--> backsubstitution
          do i=istr,iend
            v(i,j,k,nnew)=DC(i,k) +CF(i,k-1)*v(i,j,k-1,nnew)
          enddo
        enddo
        if (mdg) then   ! (SL_MADV) the SL_MADV line's statistics of the v rows (reads only)
          do k=1,nz
            do i=istr,iend
              if (vmask(i,j) < 0.5_8) cycle
              mhf=0.5_8*(Hz_fwd(i,j,k)+Hz_fwd(i,j-1,k))
              mwu=0._8 ; mfu=0._8 ; mwd=0._8 ; mfd=0._8
              if (k < nz) then
                mwu=WC(i,k) ; mfu=FC(i,k)
              endif
              if (k > 1) then
                mwd=WC(i,k-1) ; mfd=FC(i,k-1)
              endif
              call sl_madv_stat(mdx, mdc, mdn, mhf, mwu, mfu, mwd, mfd, v(i,j,k,nstp), v(i,j,k,nnew),&
              &                 1.e8_8+real(((i+iSW_corn)*1000+(j+jSW_corn))*100+k, 8), k)
            enddo
          enddo
        endif
      endif  !<-- j>=jstrV
      endif  !<-- do_uv
    enddo     !<-- j
# undef rd
    !! velocities are now in m/s

    if (do_uv) then
    if (imex_on .and. mdg) call sl_madv_line(1, mdx, mdc, mdn)   ! (SL_MADV) the predictor's SL_MADV line
    if (imex_on) call imex_solve_stage(imex_stage_pred, dtau, cf_bak)   ! elliptic correction of u*, v*
    if (river_source) then
      do iface=1,nriv_u
        i = riv_u_i(iface); j = riv_u_j(iface)
        if (i < istrU .or. i > iend .or. j < jstr .or. j > jend) cycle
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
        if (i < istr .or. i > iend .or. j < jstrV .or. j > jend) cycle
        riv_depth = 0.5_8*( z_w(i,j-1,nz)-z_w(i,j-1,0)&
        &+z_w(i,j  ,nz)-z_w(i,j  ,0) )
        iriver = nint(riv_vflx(i,j)/10)
        riv_vvel = riv_vol(iriver)*(riv_vflx(i,j)-10*iriver)/&
        &( dm_v(i,j)*riv_depth)
        do k= 1,nz
          v(i,j,k,nnew) = riv_vvel
        enddo
      enddo
    endif  ! <-- river_source

    call u3dbc_tile (istr,iend,jstr,jend, wrk1)
    call v3dbc_tile (istr,iend,jstr,jend, wrk1)
    if (imex_on) then
      if (imex_obc_modal) call imex_obc_faces(add_mean=.true.)   ! imex_obc_mode 'modal': normal open faces
      call imex_predictor_transport   ! Flx_pred -> FlxU, FlxV; We, Wi
    endif
    endif  !<-- do_uv
    enddo  !<-- ipass

! WARNING: Preliminary time step for 3D momentum equitions is not
! complete after this moment: the computed fields u,v(i,j,k,nnew)
! have wrong vertical integrals, which will be corrected later
! after computation of barotropic mode.


! Set PHYSICAL lateral boundary conditions for tracer fields.

    do itrc=1,nt_step
      call t3dbc_tile (istr,iend,jstr,jend, itrc, wrk1)
    enddo
    call exchange_tracers(nnew, nt_step)   ! four tracers per MPI exchange

    if (nhmg_on) then
!======================================================================
! Non-hydro projection of momentum
!======================================================================

!     if (iic.lt.-10) then ! should never happen, so always project twice
    if (iic.ge.(ntstart+2)) then ! Use AB2 extrapolation for the NH prsgrd
!       if  (mynode==0) print *, 'AB2 extrapolate'
      do k=1,nz
        do j=jstr,jend
          do i=istrU,iend
            u(i,j,k,nnew) = u(i,j,k,nnew)&
            &+ (1.5_8*nhdu(i,j,k,iprec2)-0.5_8*nhdu(i,j,k,iprec1))*dtau&
            &/(0.5_8*(Hz_fwd(i,j,k) + Hz_fwd(i-1,j,k))) * pn_u(i,j)
          enddo
        enddo

        do j=jstrV,jend
          do i=istr,iend
            v(i,j,k,nnew) = v(i,j,k,nnew)&
            &+ (1.5_8*nhdv(i,j,k,iprec2)-0.5_8*nhdv(i,j,k,iprec1))*dtau&
            &/(0.5_8*(Hz_fwd(i,j,k) + Hz_fwd(i,j-1,k))) * pm_v(i,j)
          enddo
        enddo

        do j=jstr,jend
          do i=istr,iend
            w(i,j,k,nnew) = w(i,j,k,nnew)&
            &+ (1.5_8*nhdw(i,j,k,iprec2)-0.5_8*nhdw(i,j,k,iprec1))*dtau&
            &* (pm(i,j)*pn(i,j))
          enddo
        enddo
      enddo

    else  !! instead of using AB2 to extrapolate the nh pressure gradient from corrector steps, we project here
      if (WESTERN_EDGE) then
        do k=1,nz
          do j=jstr,jend
            Hz_fwd(istr-1,j,k)=Hz_fwd(istr,j,k)
          enddo
        enddo
      endif
      if (EASTERN_EDGE) then
        do k=1,nz
          do j=jstr,jend
            Hz_fwd(iend+1,j,k)=Hz_fwd(iend,j,k)
          enddo
        enddo
      endif
      if (SOUTHERN_EDGE) then
        do k=1,nz
          do i=istr,iend
            Hz_fwd(i,jstr-1,k)=Hz_fwd(i,jstr,k)
          enddo
        enddo
      endif
      if (NORTHERN_EDGE) then
        do k=1,nz
          do i=istr,iend
            Hz_fwd(i,jend+1,k)=Hz_fwd(i,jend,k)
          enddo
        enddo
      endif

!    At the end of the tridiag solves, the velocities are in m/s
!    Multiply u,v,w to get back fluxes for use inside mg_solve
      do k=1,nz
        do j=jstr,jend
          do i=istr,iend
            u(i,j,k,nnew) = u(i,j,k,nnew)&
            &*(0.5_8*(Hz_fwd(i,j,k) + Hz_fwd(i-1,j,k)))/pn_u(i,j)
          enddo
        enddo
        do j=jstr,jend
          do i=istr,iend
            v(i,j,k,nnew) = v(i,j,k,nnew)&
            &*(0.5_8*(Hz_fwd(i,j,k) + Hz_fwd(i,j-1,k)))/pm_v(i,j)
          enddo
        enddo
        do j=jstr,jend
          do i=istr,iend
            w(i,j,k,nnew) = w(i,j,k,nnew)/(pm(i,j)*pn(i,j))
          enddo
        enddo
      enddo
      !! try to see if we could avoid this. NHMG only!
      call exchange_xxx(u(:,:,:,nnew),v(:,:,:,nnew))

      ! Compute a 'barotropic' correction to w such that it matches
      ! the current ubar,vbar divergence (see Molemaker et al., 2018)
      if (surface_neumann) then
!         print *,'neumann'
        nh_ubar = 0._8
        nh_vbar = 0._8
        do k=1,nz
          do j=jstr,jend
            do i=istr,iend+1
              nh_ubar(i,j) = nh_ubar(i,j) + u(i,j,k,nnew)
            enddo
          enddo
          do j=jstr,jend+1
            do i=istr,iend
              nh_vbar(i,j) = nh_vbar(i,j) + v(i,j,k,nnew)
            enddo
          enddo
        enddo

        do j=jstr,jend
          do i=istr,iend
            nh_wcor(i,j) = w(i,j,nz,nnew) +&
            &(nh_ubar(i+1,j)-nh_ubar(i,j)+nh_vbar(i,j+1)-nh_vbar(i,j))
          enddo
        enddo
        do k=1,nz
          do j=jstr,jend
            do i=istr,iend
              w(i,j,k,nnew) = w(i,j,k,nnew) - nh_wcor(i,j)&
              &* (z_w(i,j,k)-z_w(i,j,0))&
              &/ (z_w(i,j,nz)-z_w(i,j,0))
            enddo
          enddo
        enddo
      endif  ! surface_neumann !

      call nhmg_solve(Lm,Mm,nz,halo,padd_X,padd_E,&
      &u(:,:,:,nnew),v(:,:,:,nnew),w(:,:,:,nnew) )

      dmax = 0
      do k=1,nz
        do j=jstr,jend
          do i=istr,iend
            div= (u(i+1,j,k,nnew) + mggrid(1)%du(k,j,i+1))&
            &- (u(i  ,j,k,nnew) + mggrid(1)%du(k,j,i  ))&
            &+ (v(i,j+1,k,nnew) + mggrid(1)%dv(k,j+1,i))&
            &- (v(i,j  ,k,nnew) + mggrid(1)%dv(k,j  ,i))&
            &+ (w(i,j,k  ,nnew) + mggrid(1)%dw(k+1,j,i))&
            &- (w(i,j,k-1,nnew) + mggrid(1)%dw(k  ,j,i))
            dmax = max(dmax,abs(div))
          enddo
        enddo
      enddo

      ! add the non-hydro correction (du, dv, dw are in flux form)
      ! add the non-hydrostatic pressure gradient to rufrc, rvfrc
      ! Can't do to iend+1 because we dont have Hz_fwd(iend+1)
      do k=1,nz
        do j=jstr,jend
          do i=istr,iend
            u(i,j,k,nnew) = (u(i,j,k,nnew) + mggrid(1)%du(k,j,i))&
            &/(0.5_8*(Hz_fwd(i,j,k) + Hz_fwd(i-1,j,k)))* pn_u(i,j)
          enddo
        enddo

        do j=jstr,jend
          do i=istr,iend
            v(i,j,k,nnew) = (v(i,j,k,nnew) + mggrid(1)%dv(k,j,i))&
            &/(0.5_8*(Hz_fwd(i,j,k) + Hz_fwd(i,j-1,k)))* pm_v(i,j)
          enddo
        enddo

        do j=jstr,jend
          do i=istr,iend
            w(i,j,k,nnew) = (w(i,j,k,nnew) + mggrid(1)%dw(k+1,j,i))&
            &* (pm(i,j)*pn(i,j))
          enddo
        enddo
      enddo

    endif  !! AB2 or projection

!     ! velocities are now in m/s

    !! u and v are exchanged in set_depth (set_HUV1)
    !! for neatness, we could move this exchange there as well
    call exchange_xxx(w(:,:,:,nnew))

    endif  ! ---- nhmg_on


  end subroutine pre_step3d_tile

!------------------------------------------------------------------------------------------
end module pre_step3d_mod
