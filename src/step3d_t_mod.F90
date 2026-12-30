
module step3d_t_mod
#include "set_global_definitions.h"
  use open_boundary_mod, only: obc_west, obc_east, obc_south, obc_north,&
  &  ew_periodic, ns_periodic
  implicit none
  private

  public :: step3d_t
  ! TEST ONLY: limited explicit vertical flux of each split diagnostic tracer
  ! (diag_trc), allocated on first use
  real(kind=8), allocatable :: mono_fcd(:,:,:,:)
contains
! The corrector's horizontal tracer advection is third-order upstream
! (UPSTREAM_TS in compute_horiz_tracer_fluxes.h), or, with adv_isoneutral
! (NUMERICS_SETTINGS), fourth-order centred plus the isoneutral
! hyperdiffusion, which always uses the switching-triad and stabilizing
! algorithms.

  ! Note that arrays A2d(1,1:4) within
  subroutine step3d_t(tile,tstep)   ! the list of agruments in call below

    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use private_scratch, only: a2d, a3d
    use numerics_settings_mod, only: adv_isoneutral
    use tracer_adv_mod, only: scheme, SCHEME_DEFAULT

    implicit none               ! are repeated to use the same memory
    integer(kind=4) tile                ! for vertical and horizontal scratch
! arrays.
    integer(kind=4), intent(in) :: tstep ! the current time-step in the model run

# include "compute_tile_bounds.h"

    ! TEST ONLY (u3 fade): hard-wired on, without adv_isoneutral, whenever a
    ! tracer uses the default u3 horizontal scheme; no namelist key.
    if (.not. adv_isoneutral) then
      if (any(scheme == SCHEME_DEFAULT)) call u3_fade_factors(istr,iend,jstr,jend)
    endif

    call step3d_t_iso_tile( istr,iend,jstr,jend,&
    &A2d(1,1), A2d(1,2), A2d(1,3), A2d(1,4),&
    &A2d(1,1), A2d(1,2), A2d(1,3)&
    &, A2d(1,4), A2d(1,6), A2d(1,8), A2d(1,10)&
    &, A3d(1,1)&
    &, A3d(1,2)&
    &,   tstep&
    &)
  end subroutine step3d_t

  subroutine u3_fade_factors(istr,iend,jstr,jend)
! TEST ONLY (branch u3-fade-TEST, not for production): fade of the
! dissipative (upwind) part of the third-order upstream (u3) horizontal
! tracer flux where model levels cross density surfaces steeply.
!
! u3 = C4 + D, where D = (1/12)*(curv(i)-curv(i-1))*|FlxU| acts as a
! biharmonic diffusion along s-levels with coefficient B ~ |u| dx^3/12.
! Along a level that crosses S density levels per grid cell, the cross-
! density part of that along-s flux scales as B*S^2 (S in units of the mean
! per-level density step). So with D -> g*D and
!     g = max(GMIN, min(1, (S0/S)**2)),
! the cross-density flux is held at about B*S0^2 for S0 < S < S0/sqrt(GMIN)
! and is GMIN*B*S^2 beyond. For comparison, adv_isoneutral (rotation capped
! at ALPHA_MAX = 2 levels per cell) plus the iso-fade2 factor leaves about
! 0 for S < 2, B*(2/S)^2*(S-2)^2 for 2 < S < 8 and 0.0625*B*(S-2)^2 beyond.
! S0 = 1: B for 1 < S < 4.1, then 0.06*B*S^2. S0 = 2: 4*B for 2 < S < 8.2,
! then the same 0.06*B*S^2. For S > 4, S0 = 1 stays within 1.0-1.7 times
! rotation + fade2 (S0 = 2: up to 2.8 times); for 1 < S < 4 both leave more
! than the rotation (S0 = 1: B, S0 = 2: up to 4*B, rotation: 0-1*B). Large S
! is set by GMIN for either. Default S0 = 1, the closer of the two.
!
! S at a face = |along-s adiabatic density difference across the face| /
! (mean of max(rho(k)-rho(k+1),0) + rho0*f^2*dz/g over the two columns and
! the w-levels max(k-1,1)..min(k,nz-1)); the numerator is the elementary
! difference of prsgrd (rx, unsmoothed, no f^2 term), the denominator that
! of the iso-fade2 test (same EOS handling as the adv_isoneutral slopes in
! step3d_uv2). Not applied in the surface and bottom boundary layers, with
! the taper of the rotation: g_eff = 1 - tp*(1-g), tp = cfs*(2-cfs)*cfb*(2-cfb),
! cfs = min(1, depth/max(50 m, hbls)), cfb = min(1, height/max(50 m, hbbl)).
! Masked faces and the faces of physical (open or closed) boundaries keep
! g = 1 (set at allocation). Inputs are valid in the halo: rho1, qp1, rho,
! z_r, z_w (extended bounds), f, hbls, hbbl (exchanged).
    use mixing, only: u3fade_u, u3fade_v,&
    &hbls,&     ! lmd_kpp only
    &hbbl       ! lmd_bkpp only
    use eos_vars, only: qp2, qp1, rho1   ! eos = 'nonlinear'
    use eos_vars, only: rho              ! eos = 'linear'
    use numerics_settings_mod, only: nonlin_eos
    use grid, only: umask, vmask, f
    use ocean_vars, only: z_r, z_w
    use scalars, only: nz, g, rho0, lmd_kpp, lmd_bkpp
    use roms_mpi, only: exchange_xxx
    use dimensions, only: inode, jnode
    use param, only: np_eta, np_xi
    implicit none
    integer(kind=4), intent(in) :: istr,iend,jstr,jend
    real(kind=8), parameter :: U3F_S0=1._8     ! levels crossed per cell at full u3
    real(kind=8), parameter :: U3F_GMIN=0.06_8 ! floor of g (0.25**2, as iso-fade2)
    real(kind=8), parameter :: U3F_HMIN=50._8  ! minimum boundary-layer thickness [m]
    integer(kind=4) i,j,k, kw, kwa,kwb
    real(kind=8) r0g, dpth, dRz, dRs, num, den, gf, tp, cfs, cfb, hsl, hbl, cnt
    real(kind=8) dRzc(istr-1:iend+1,jstr-1:jend+1)   ! per-column stratification at level k

# include "compute_auxiliary_bounds.h"

    if (nz < 2) return   ! no stratification measure: plain u3
    r0g=rho0/g
    do k=1,nz
      kwa=max(k-1,1)
      kwb=min(k,nz-1)
      cnt=1._8/real(kwb-kwa+1,8)
      do j=jstrV-1,jend          ! columns of the u- and v-faces set below
        do i=istrU-1,iend
          dRzc(i,j)=0._8
          do kw=kwa,kwb
            if (nonlin_eos) then
              dpth=-0.5_8*(z_r(i,j,kw+1)+z_r(i,j,kw))
              dRz=rho1(i,j,kw)-rho1(i,j,kw+1)+(qp1(i,j,kw)-qp1(i,j,kw+1))&
              &*dpth*(1._8-2._8*qp2*dpth)
            else
              dRz=rho(i,j,kw)-rho(i,j,kw+1)
            endif
            dRzc(i,j)=dRzc(i,j)+max(dRz,0._8)+r0g*f(i,j)**2&
            &*(z_r(i,j,kw+1)-z_r(i,j,kw))
          enddo
          dRzc(i,j)=dRzc(i,j)*cnt
        enddo
      enddo

      do j=jstr,jend             ! u-faces; istr (west) and iend+1 (east)
        do i=istrU,iend          ! of a physical boundary keep 1
          gf=1._8
          if (umask(i,j) > 0.5_8) then
            if (nonlin_eos) then
              dpth=-0.5_8*(z_r(i,j,k)+z_r(i-1,j,k))
              dRs=rho1(i,j,k)-rho1(i-1,j,k)+(qp1(i,j,k)-qp1(i-1,j,k))&
              &*dpth*(1._8-qp2*dpth)
            else
              dRs=rho(i,j,k)-rho(i-1,j,k)
            endif
            num=(U3F_S0*0.5_8*(dRzc(i-1,j)+dRzc(i,j)))**2
            den=dRs**2
            if (den > num) then  ! S > S0; den > 0, no division by zero
              gf=max(U3F_GMIN, num/den)
              hsl=U3F_HMIN
              hbl=U3F_HMIN
              if (lmd_kpp)  hsl=max(U3F_HMIN, 0.5_8*(hbls(i-1,j)+hbls(i,j)))
              if (lmd_bkpp) hbl=max(U3F_HMIN, 0.5_8*(hbbl(i-1,j)+hbbl(i,j)))
              cfs=min(1._8, 0.5_8*(z_w(i-1,j,nz)+z_w(i,j,nz)&
              &-z_r(i-1,j,k)-z_r(i,j,k))/hsl)
              cfb=min(1._8, 0.5_8*(z_r(i-1,j,k)+z_r(i,j,k)&
              &-z_w(i-1,j,0)-z_w(i,j,0))/hbl)
              tp=cfs*(2._8-cfs)*cfb*(2._8-cfb)
              gf=1._8-tp*(1._8-gf)
            endif
          endif
          u3fade_u(i,j,k)=gf
        enddo
      enddo

      do j=jstrV,jend            ! v-faces; jstr (south) and jend+1 (north)
        do i=istr,iend           ! of a physical boundary keep 1
          gf=1._8
          if (vmask(i,j) > 0.5_8) then
            if (nonlin_eos) then
              dpth=-0.5_8*(z_r(i,j,k)+z_r(i,j-1,k))
              dRs=rho1(i,j,k)-rho1(i,j-1,k)+(qp1(i,j,k)-qp1(i,j-1,k))&
              &*dpth*(1._8-qp2*dpth)
            else
              dRs=rho(i,j,k)-rho(i,j-1,k)
            endif
            num=(U3F_S0*0.5_8*(dRzc(i,j-1)+dRzc(i,j)))**2
            den=dRs**2
            if (den > num) then
              gf=max(U3F_GMIN, num/den)
              hsl=U3F_HMIN
              hbl=U3F_HMIN
              if (lmd_kpp)  hsl=max(U3F_HMIN, 0.5_8*(hbls(i,j-1)+hbls(i,j)))
              if (lmd_bkpp) hbl=max(U3F_HMIN, 0.5_8*(hbbl(i,j-1)+hbbl(i,j)))
              cfs=min(1._8, 0.5_8*(z_w(i,j-1,nz)+z_w(i,j,nz)&
              &-z_r(i,j-1,k)-z_r(i,j,k))/hsl)
              cfb=min(1._8, 0.5_8*(z_r(i,j-1,k)+z_r(i,j,k)&
              &-z_w(i,j-1,0)-z_w(i,j,0))/hbl)
              tp=cfs*(2._8-cfs)*cfb*(2._8-cfb)
              gf=1._8-tp*(1._8-gf)
            endif
          endif
          u3fade_v(i,j,k)=gf
        enddo
      enddo
    enddo

    ! The fluxes use u-faces istr..iend+1 and v-faces jstr..jend+1: the
    ! eastern and northern ones of an interior subdomain come from the
    ! neighbour (one halo cell, no corners needed)
    call exchange_xxx(u3fade_u, u3fade_v, exch_bf=1, do_corn=.false.)
  end subroutine u3_fade_factors

  subroutine step3d_t_iso_tile( istr,iend,jstr,jend, WC,FC,CF,DC&
  &,  FX,FE, wrk1&
  &, FSC,dTdz,dTdx,dTde&
  &, LapT&
  &,  Akz&
  &, tstep&
  &)
  use pipe_frc, only: pidx, pipe_idx, pipe_trc,&
  &pipe_prf, pipe_flx, pipe_source
  use dimensions, only: inode, jnode, npx, npy
  use cdr_frc, only: cdr_nprf, cdr_icdr, cdr_iloc,&
  &cdr_jloc, cdr_flx, cdr_prf, cdr_flx_3d_ALK, cdr_flx_3d_DIC,&
  &ncdr, cdr_source, cdr_forcing_3d
  use river_frc, only: iriver, riv_depth, riv_uvel, riv_vvel, river_source,&
  &riv_uflx, riv_vol, riv_trc, riv_vflx,&
  &nriv_u, riv_u_i, riv_u_j, nriv_v, riv_v_i, riv_v_j
  use surf_flux, only: stflx, srflx
  use tracers, only: t, itands, wrt_t_dia, exchange_tracers
  use advection, only: t_vadv_pre, t_vadv_cor, t_vadv_reset_cache
  use tracer_adv_mod, only: split_flux, fx3, fe3, scheme, SCHEME_DEFAULT, SCHEME_HSIMT,&
  &any_hsimt, any_mpdata, any_split
  use tracer_adv_mod, only: fc3, fc3u, mono_limit, mono_slab, slab_now, any_slab   ! TEST ONLY
  use tracer_adv_schemes_mod, only: prepare_schemes_step, hsimt_hflux, upstream_hflux,&
  &apply_split_corrector
  use tracer_adv_schemes_mod, only: mono_save_content   ! TEST ONLY
  use tracer_adv_schemes_mod, only: mono_slab_prepare_step, mono_slab_vflux, mono_slab_ratio,&
  &mono_slab_exchange, mono_slab_apply, mono_slab_next_level, sw_fup, mono_slab_swept   ! TEST ONLY
#ifdef MARBL
  use marbl_driver, only: marbldrv_column_physics, iALK, iDIC,&
  &is_marbl_step, marbldrv_impose_constant_fe
#endif
  use grid, only: umask, vmask, pn, pm, rmask, nx, ny, nz, dn_u, dm_v
  use param, only: mynode, np_eta, np_xi, salinity, use_marbl
  use roms_mpi, only: exchange_xxx
  use timers, only: reg_tic, reg_toc, rg_marbl
  use mixing, only: &
       &ghat,&       ! lmd_nonlocal only
       &akt, &
       &swr_frac, &  ! lmd_kpp only
       &diff3u, diff3v, &   ! adv_isoneutral only
       & ieast, isalt, itemp, iwest, jnorth, jsouth
  use mixing, only: u3fade_u, u3fade_v   ! TEST ONLY (u3 fade), not adv_isoneutral
  use t3dbc_mod, only : t3dbc_tile
  use ocean_vars, only: flxu, flxv, z_w, hz, we, wi, z_r
  use scalars, only: nz, dt, nnew, nrhs, nt, nstp, diff_on, lmd_kpp, lmd_nonlocal
  use upscale_output, only:&
  &calc_forcing_rates, add_mixing_rates, do_upscale
  use eos_vars, only: drdx, drde, idrz   ! adv_isoneutral only
  use numerics_settings_mod, only: adv_isoneutral, upstream_ts_land_curv
  use diagnostics, only: calc_diag, tdiag, tmixx, tadvx, tadvy, diag_trc,&
  &tmixy, tadvy, tadvz, td, vflxd, zflx, tmixz, diag_t_adv_vc4, diag_t_adv_hc4
  use bulk_frc, only: tair
  use surf_flux, only: swflx, bulk_frc_on
  implicit none
  integer(kind=4) icdr, cidx, istr,iend,jstr,jend, imin,imax,jmin,jmax, i,j,k, iface!, td
  real(kind=8), dimension(PRIVATE_1D_SCRATCH_ARRAY,0:nz) :: WC,FC,CF,DC
  ! Factors of the implicit vertical solve for the current row, saved on the
  ! salinity pass (or temperature without salinity) and reused for every
  ! later tracer: they all use Akt(:,:,:,iTandS), Hz and Wi, so only the
  ! right-hand side differs.
  real(kind=8), dimension(PRIVATE_1D_SCRATCH_ARRAY,0:nz) :: td_piv,td_cf,td_a
  real(kind=8), dimension(PRIVATE_1D_SCRATCH_ARRAY)      :: td_top
  real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY)     :: FX,FE, wrk1
  ! adv_isoneutral only:
  real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY,2) :: FSC,  dTdz,&
  &dTdx, dTde
  real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY,nz) :: LapT
  real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY,0:nz) :: Akz
  real(kind=8) cff
  integer(kind=4) itrc, iAkt
  ! adv_isoneutral only:
  integer(kind=4) k1,k2
  real(kind=8) sumX,sumE
  integer(kind=4) idx,ide
  real(kind=8), dimension(0:4), parameter :: wgt=(/ 0._8, 1._8, 0.5_8,&
  &0.3333333333333333_8, 0.25_8 /)
  real(kind=8) cff2, cffX, s2_XLU,s2_XRU, s2_ELU,s2_ERU,&
  &cffE, s2_XLL,s2_XRL, s2_ELL,s2_ERL
  integer(kind=4), intent(in) :: tstep

# include "compute_auxiliary_bounds.h"

  if (WESTERN_EDGE) then
    imin=istr
  else
    imin=istr-1
  endif
  if (EASTERN_EDGE) then
    imax=iend
  else
    imax=iend+1
  endif
  if (SOUTHERN_EDGE) then
    jmin=jstr
  else
    jmin=jstr-1
  endif
  if (NORTHERN_EDGE) then
    jmax=jend
  else
    jmax=jend+1
  endif
#  define ntdf nstp
!--#  define ntdf nrhs

! Note that k-loop is recursive with adv_isoneutral, and "k1" and "k2"
! are alternating indices, 1-2-1-2-...
! etc, designed to mimic full 3D arrays, while using only two vertical
! slices. This applies to arrays  dTdx,dTde (both are at vertical RHO-
! points) and  FSC,dTdz (at vertical W-points). The index mapping
! rules for k1,k2 are as follows:
!   (i) k2 is always above k1;
!  (ii) arrays of W-type are computed ahead at k+1 --> k2
! (iii) arrays of RHO-type are computed at k -

!     if (mynode==1) then
!       write(60,*) 't:          ',t(10,10,20,nnew,1)
!     endif

  if (any_hsimt .or. any_mpdata) call prepare_schemes_step   ! explicit-transport Hz, Courant numbers
  if (any_slab) call mono_slab_prepare_step   ! TEST ONLY: levels with cells to limit

  do itrc=1,nt

    if (mono_limit(itrc) .and. split_flux(itrc)) call mono_save_content(itrc)   ! TEST ONLY: Hz(n)*t(n)

    if (adv_isoneutral) then
    k2=1
    do k=0,nz,+1       !--> recursive
      k1=k2
      k2=3-k1
      if (k > 0) then
# undef UPSTREAM_TS
# include "step3d_t_horiz_adv.h"
    endif !<-- k > 0

! Computation of the rotated (isoneutral) biharmonic operator expects
! the following five fields be defined at entry:
!
!         d rho |(ad)           d rho |(ad)           [ d rho|(ad)]^-1
!  dRdx = ------|        dRde = ------|        idRz = [ -----|    ]
!          d xi | s             d eta | s             [  d z |    ]
!
!                    diff3u               diff3v
!
!  WARNING: it is assumed here that diff3u and diff3v are the square
! roots of the hyperdiffusivities
!
!
!                     /  |       Schematic of variable placement on
!                   /    |       the vertical grid and explanation of
!                 /      |       meaning of alternating indices "k1"
!               /        |       and "k2" in the code below:
!             /          |
!           /            |
!         /        dTdx(i+1,j,k2)       ------------------
!       /                |             |                  |
!      |                 |             |                  |
!      |                 |             |                  |
!      |                 |             |                  |
!      |                /|       dTdx(i,j,k2)     dTdx(i+1,j,k2)  k+1
!      |              /  |             |                  |
! dTdx(i,j,k2)      /    |             |                  |
!      |          /      |             |                  |
!      |   dTdz(i,j,k2)  |             |                  |
!      |      /          |              -- dTdz(i,j,k2) --        k+1/2
!      |    /      dTdx(i+1,j,k1)      |                  |
!      |  /              |             |                  |
!      |/                |             |                  |
!      |                 |             |                  |
!      |                 |       dTdx(i,j,k1)     dTdx(i+1,j,k1)  k
!      |                 |             |                  |
!      |                /              |                  |
!      |              /                |                  |
! dTdx(i,j,k1)      /                  |                  |
!      |          /                     -- dTdz(i,j,k1) --        k-1/2
!      |    dTdz(i,j,k1)
!      |      /
!      |    /
!      |  /   Physical grid,                logical grid
!      |/   X-Z cross-section


!  Add in horizontal biharmonic diffusion along rotated surfaces.
!  The biharmonic operator is computed by applying the rotated
!  Laplacian operator twice.
!

! THE FIRST ROTATED LAPLACIAN OPERATOR:
!---- ----- ------- --------- ----------


! Initialize computation of FSC flux appearing due to projection of
! along-isopycnal fluxes onto vertical direction by setting first to
! just metric term FSC=1/[drho/dz]. This metric term will later be
! converted later to the actual flux.

    if (k == 0) then
      do j=jmin-1,jmax+1
        do i=imin-1,imax+1
          FSC(i,j,k2)=0._8
          dTdz(i,j,k2)=idRz(i,j,1)*( t(i,j,2,ntdf,itrc)&
          &- t(i,j,1,ntdf,itrc) )
        enddo
      enddo
    elseif (k < nz) then
      do j=jmin-1,jmax+1
        do i=imin-1,imax+1
          FSC(i,j,k2)=idRz(i,j,k)*(z_r (i,j,k+1)-z_r (i,j,k))
          dTdz(i,j,k2)=idRz(i,j,k)*( t(i,j,k+1,ntdf,itrc)&
          &- t(i,j,k,ntdf,itrc) )
        enddo
      enddo
    elseif (k == nz) then
      do j=jmin-1,jmax+1
        do i=imin-1,imax+1
          FSC(i,j,k2)=0._8
          dTdz(i,j,k2)=dTdz(i,j,k1)
        enddo
      enddo
    endif

! Note that dTdx,dTde are computed one-step-ahead along k-loop before
! they are used to compute FX,FE below.  This migh seem to be off, but
! it should be kept in mind that dTdx,dTde are needed for dual purpose:
! (i) to compute FX,FE, and eventually, to compute slope-contributions
! to FSC further below, where both slices of dTdx,dTde will be used
! simultaneously.

    if (k < nz) then
      do j=jmin,jmax
        do i=imin,imax+1
          dTdx(i,j,k2)=0.5_8*(pm(i,j)+pm(i-1,j))*(&
          &t(i,j,k+1,ntdf,itrc)-t(i-1,j,k+1,ntdf,itrc) )
          dTdx(i,j,k2)=dTdx(i,j,k2)*umask(i,j)
        enddo
      enddo

      do j=jmin,jmax+1
        do i=imin,imax
          dTde(i,j,k2)=0.5_8*(pn(i,j)+pn(i,j-1))*(&
          &t(i,j,k+1,ntdf,itrc)-t(i,j-1,k+1,ntdf,itrc) )
          dTde(i,j,k2)=dTde(i,j,k2)*vmask(i,j)
        enddo
      enddo
    endif  !<-- k < N

! Compute horizontal components of isopycnic diffusive flux

    if (k > 0) then
      do j=jmin,jmax
        do i=imin,imax+1
          FX(i,j)=diff3u(i,j,k)*0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))&
          &*dn_u(i,j)*(&
          &dTdx(i,j,k1)&
          &-0.5_8*( min(dRdx(i,j,k),0._8)*(dTdz(i-1,j,k1)+dTdz(i,j,k2))&
          &+max(dRdx(i,j,k),0._8)*(dTdz(i-1,j,k2)+dTdz(i,j,k1)) &
          &) )
        enddo
      enddo

      do j=jmin,jmax+1
        do i=imin,imax
          FE(i,j)=diff3v(i,j,k)*0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))&
          &*dm_v(i,j)*(&
          &dTde(i,j,k1)&
          &-0.5_8*(min(dRde(i,j,k),0._8)*(dTdz(i,j-1,k1)+dTdz(i,j,k2))&
          &+max(dRde(i,j,k),0._8)*(dTdz(i,j-1,k2)+dTdz(i,j,k1)))&
          &)
        enddo
      enddo  !--> keep dTdx,dTde

! Finalize computation of the vertical component FSC

      if (k < nz) then
        do j=jmin,jmax
          do i=imin,imax
            sumX=0._8 ; idx=0

            if (dRdx(i,j,k) < 0._8) then
              sumX=diff3u(i,j,k)*dRdx(i,j,k)*(&
              &dRdx(i,j,k)*dTdz(i,j,k2)-dTdx(i,j,k1) )
              idx=1
            endif

            if (dRdx(i,j,k+1) > 0._8) then
              sumX=sumX + diff3u(i,j,k+1)*dRdx(i,j,k+1)*(&
              &dRdx(i,j,k+1)*dTdz(i,j,k2)&
              &-dTdx(i,j,k2) )
              idx=idx+1
            endif

            if (dRdx(i+1,j,k+1) < 0._8) then
              sumX=sumX + diff3u(i+1,j,k+1)*dRdx(i+1,j,k+1)*(&
              &dRdx(i+1,j,k+1)*dTdz(i  ,j,k2)&
              &-dTdx(i+1,j,k2) )
              idx=idx+1
            endif

            if (dRdx(i+1,j,k) > 0._8) then
              sumX=sumX + diff3u(i+1,j,k)*dRdx(i+1,j,k)*(&
              &dRdx(i+1,j,k)*dTdz(i  ,j,k2)&
              &-dTdx(i+1,j,k1) )
              idx=idx+1
            endif

            sumE=0._8 ; ide=0

            if (dRde(i,j,k) < 0._8) then
              sumE=diff3v(i,j,k)*dRde(i,j,k)*(&
              &dRde(i,j,k)*dTdz(i,j,k2)&
              &-dTde(i,j,k1) )
              ide=1
            endif

            if (dRde(i,j,k+1) > 0._8) then
              sumE=sumE + diff3v(i,j,k+1)*dRde(i,j,k+1)*(&
              &dRde(i,j,k+1)*dTdz(i,j,k2)&
              &-dTde(i,j,k2) )
              ide=ide+1
            endif

            if (dRde(i,j+1,k+1) <  0._8) then
              sumE=sumE + diff3v(i,j+1,k+1)*dRde(i,j+1,k+1)*(&
              &dRde(i,j+1,k+1)*dTdz(i,j  ,k2)&
              &-dTde(i,j+1,k2) )
              ide=ide+1
            endif

            if (dRde(i,j+1,k) > 0._8) then
              sumE=sumE + diff3v(i,j+1,k)*dRde(i,j+1,k)*(&
              &dRde(i,j+1,k)*dTdz(i,j  ,k2)&
              &-dTde(i,j+1,k1) )
              ide=ide+1
            endif

            FSC(i,j,k2)=FSC(i,j,k2)*(sumX*wgt(idx)+sumE*wgt(ide))
          enddo
        enddo
      endif     !<--   k < N
      do j=jmin,jmax
        do i=imin,imax
          LapT(i,j,k)=( pm(i,j)*pn(i,j)*( FX(i+1,j)-FX(i,j)&
          &+FE(i,j+1)-FE(i,j)&
          &)+FSC(i,j,k2)-FSC(i,j,k1) )/Hz(i,j,k)
        enddo
      enddo
    endif   ! <-- k > 0
  enddo   ! --> k


! Apply lateral boundary conditions to the Laplacian (for the cases
! other than periodic: closed or gradient.

  if (WESTERN_EDGE) then
    do k=1,nz
      do j=jmin,jmax
        if (.not.obc_west) then
          LapT(istr-1,j,k)=0._8
        else
          LapT(istr-1,j,k)=LapT(istr,j,k)
        endif
      enddo
    enddo
  endif
  if (EASTERN_EDGE) then
    do k=1,nz
      do j=jmin,jmax
        if (.not.obc_east) then
          LapT(iend+1,j,k)=0._8
        else
          LapT(iend+1,j,k)=LapT(iend,j,k)
        endif
      enddo
    enddo
  endif
  if (SOUTHERN_EDGE) then
    do k=1,nz
      do i=imin,imax
        if (.not.obc_south) then
          LapT(i,jstr-1,k)=0._8
        else
          LapT(i,jstr-1,k)=LapT(i,jstr,k)
        endif
      enddo
    enddo
  endif
  if (NORTHERN_EDGE) then
    do k=1,nz
      do i=imin,imax
        if (.not.obc_north) then
          LapT(i,jend+1,k)=0._8
        else
          LapT(i,jend+1,k)=LapT(i,jend,k)
        endif
      enddo
    enddo
  endif

! The second rotated Laplacian operator:
!---- ------ ------- --------- ----------

  k2=1
  do k=0,nz,+1
    k1=k2
    k2=3-k1

    if (k == 0) then
      do j=jstr-1,jend+1
        do i=istr-1,iend+1
          FSC(i,j,k2)=0._8
          dTdz(i,j,k2)=idRz(i,j,1)*(LapT(i,j,2)-LapT(i,j,1))
        enddo
      enddo
    elseif (k < nz) then
      do j=jstr-1,jend+1
        do i=istr-1,iend+1
          FSC(i,j,k2)= idRz(i,j,k)*(z_r (i,j,k+1)-z_r (i,j,k))
          dTdz(i,j,k2)=idRz(i,j,k)*(LapT(i,j,k+1)-LapT(i,j,k))
        enddo
      enddo
    elseif (k == nz) then
      do j=jmin-1,jmax+1
        do i=imin-1,imax+1
          FSC(i,j,k2)=0._8
          dTdz(i,j,k2)=dTdz(i,j,k1)
        enddo
      enddo
    endif

    if (k < nz) then
      do j=jstr,jend
        do i=istr,iend+1
          dTdx(i,j,k2)=0.5_8*(pm(i,j)+pm(i-1,j))*( LapT(i,j,k+1)&
          &-LapT(i-1,j,k+1))
          dTdx(i,j,k2)=dTdx(i,j,k2)*umask(i,j)
        enddo
      enddo
      do j=jstr,jend+1
        do i=istr,iend
          dTde(i,j,k2)=0.5_8*(pn(i,j)+pn(i,j-1))*( LapT(i,j,k+1)&
          &-LapT(i,j-1,k+1))
          dTde(i,j,k2)=dTde(i,j,k2)*vmask(i,j)
        enddo
      enddo
    endif

    if (k > 0) then
      do j=jstr,jend
        do i=istr,iend+1
          FX(i,j)=-diff3u(i,j,k)*0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))&
          &*dn_u(i,j)*(&
          &dTdx(i,j,k1)&
          &-0.5_8*(min(dRdx(i,j,k),0._8)*(dTdz(i-1,j,k1)+dTdz(i,j,k2))&
          &+max(dRdx(i,j,k),0._8)*(dTdz(i-1,j,k2)+dTdz(i,j,k1)))&
          &)
        enddo
      enddo

      do j=jstr,jend+1
        do i=istr,iend
          FE(i,j)=-diff3v(i,j,k)*0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))&
          &*dm_v(i,j)*(&
          &dTde(i,j,k1)&
          &-0.5_8*(min(dRde(i,j,k),0._8)*(dTdz(i,j-1,k1)+dTdz(i,j,k2))&
          &+max(dRde(i,j,k),0._8)*(dTdz(i,j-1,k2)+dTdz(i,j,k1)))&
          &)
        enddo
      enddo

      if (k < nz) then    ! Compute the vertical component...
        do j=jstr,jend
          do i=istr,iend


            s2_XLL=(FSC(i,j,k2)*dRdx(i,j,  k  ))**2
            s2_XLU=(FSC(i,j,k2)*dRdx(i,j,  k+1))**2
            s2_XRU=(FSC(i,j,k2)*dRdx(i+1,j,k+1))**2
            s2_XRL=(FSC(i,j,k2)*dRdx(i+1,j,k  ))**2

            s2_ELL=(FSC(i,j,k2)*dRde(i,j  ,k  ))**2
            s2_ELU=(FSC(i,j,k2)*dRde(i,j  ,k+1))**2
            s2_ERU=(FSC(i,j,k2)*dRde(i,j+1,k+1))**2
            s2_ERL=(FSC(i,j,k2)*dRde(i,j+1,k  ))**2

!**               cff=1._8/(z_r(i,j,k+1)-z_r(i,j,k))
            cff=2._8/(Hz(i,j,k+1)+Hz(i,j,k))

            cff2=cff**2
            cffX=pm(i,j)**2
            cffE=pn(i,j)**2

            Akz(i,j,k) = 15._8*(  max( diff3u(i  ,j,k  )*s2_XLL,&
            &diff3u(i+1,j,k  )*s2_XRL,&
            &diff3u(i  ,j,k+1)*s2_XLU,&
            &diff3u(i+1,j,k+1)*s2_XRU)&

            &+max( diff3v(i,j  ,k  )*s2_ELL,&
            &diff3v(i,j+1,k  )*s2_ERL,&
            &diff3v(i,j  ,k+1)*s2_ELU,&
            &diff3v(i,j+1,k+1)*s2_ERU)&
            &)*(&
            &max( diff3u(i  ,j,k  )*(cffX + cff2*s2_XLL),&
            &diff3u(i  ,j,k+1)*(cffX + cff2*s2_XLU),&
            &diff3u(i+1,j,k+1)*(cffX + cff2*s2_XRU),&
            &diff3u(i+1,j,k  )*(cffX + cff2*s2_XRL))&

            &+max( diff3v(i,j  ,k  )*(cffE + cff2*s2_ELL),&
            &diff3v(i,j  ,k+1)*(cffE + cff2*s2_ELU),&
            &diff3v(i,j+1,k+1)*(cffE + cff2*s2_ERU),&
            &diff3v(i,j+1,k  )*(cffE + cff2*s2_ERL))&
            &)



            sumX=0._8 ; idx=0

            if (dRdx(i,j,k) < 0._8) then
              sumX=diff3u(i,j,k)*dRdx(i,j,k)*(&
              &dRdx(i,j,k)*dTdz(i,j,k2)&
              &-dTdx(i,j,k1) )
              idx=1
            endif

            if (dRdx(i,j,k+1) > 0._8) then
              sumX=sumX + diff3u(i,j,k+1)*dRdx(i,j,k+1)*(&
              &dRdx(i,j,k+1)*dTdz(i,j,k2)&
              &-dTdx(i,j,k2) )
              idx=idx+1
            endif

            if (dRdx(i+1,j,k+1) < 0._8) then
              sumX=sumX + diff3u(i+1,j,k+1)*dRdx(i+1,j,k+1)*(&
              &dRdx(i+1,j,k+1)*dTdz(i  ,j,k2)&
              &-dTdx(i+1,j,k2) )
              idx=idx+1
            endif

            if (dRdx(i+1,j,k  ) > 0._8) then
              sumX=sumX + diff3u(i+1,j,k)*dRdx(i+1,j,k)*(&
              &dRdx(i+1,j,k)*dTdz(i  ,j,k2)&
              &-dTdx(i+1,j,k1) )
              idx=idx+1
            endif
            sumE=0._8 ; ide=0

            if (dRde(i,j,k) < 0._8) then
              sumE=diff3v(i,j,k)*dRde(i,j,k)*(&
              &dRde(i,j,k)*dTdz(i,j,k2)&
              &-dTde(i,j,k1) )
              ide=1
            endif

            if (dRde(i,j,k+1) > 0._8) then
              sumE=sumE + diff3v(i,j,k+1)*dRde(i,j,k+1)*(&
              &dRde(i,j,k+1)*dTdz(i,j,k2)&
              &-dTde(i,j,k2) )
              ide=ide+1
            endif

            if (dRde(i,j+1,k+1) < 0._8) then
              sumE=sumE + diff3v(i,j+1,k+1)*dRde(i,j+1,k+1)*(&
              &dRde(i,j+1,k+1)*dTdz(i,j  ,k2)&
              &-dTde(i,j+1,k2) )
              ide=ide+1
            endif

            if (dRde(i,j+1,k  ) > 0._8) then
              sumE=sumE + diff3v(i,j+1,k)*dRde(i,j+1,k)*(&
              &dRde(i,j+1,k)*dTdz(i,j  ,k2)&
              &-dTde(i,j+1,k1) )
              ide=ide+1
            endif


            FSC(i,j,k2)=-FSC(i,j,k2)*(sumX*wgt(idx)+sumE*wgt(ide))&
            &-cff*Akz(i,j,k)*( t(i,j,k+1,ntdf,itrc)&
            &-t(i,j,k,ntdf,itrc))

          enddo
        enddo
      endif    !<-- k < N
      do j=jstr,jend
        do i=istr,iend
          t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc) +dt*( pm(i,j)&
          &*pn(i,j)*(FX(i+1,j)-FX(i,j) +FE(i,j+1)-FE(i,j))&
          &+FSC(i,j,k2)-FSC(i,j,k1) )
        enddo
      enddo
      ! FX,FE here are minus the flux in the +xi/+eta direction
      if (do_upscale) call add_mixing_rates(itrc,k,FX,FE,istr,iend,jstr,jend,-1._8)

      if (diag_trc .and. wrt_t_dia(itrc) .and. calc_diag) then
        do j=1,ny
          do i=1,nx+1
            Tdiag(i,j,k,tmixx,td(itrc)) = -FX(i,j)
          enddo
        enddo
        do j=1,ny+1
          do i=1,nx
            Tdiag(i,j,k,tmixy,td(itrc)) = -FE(i,j)
          enddo
        enddo
        do j=1,ny
          do i=1,nx
            Tdiag(i,j,k,tmixz,td(itrc)) = -FSC(i,j,k2)/(pm(i,j)*pn(i,j))
          enddo
        enddo
      endif

    endif   !<-- k > 0
  enddo      !<-- k

    else   ! third-order upstream horizontal advection
    ! TEST ONLY, slab form of the monotone limiter (tracer_adv_schemes_mod):
    ! vertical high-order fluxes into fc3, sweep A (R of each level from the
    ! fluxes of the unchanged flux code), R exchange; slab_now false sends the
    ! tracer down the native path below for this step.
    slab_now(itrc) = .false.
    if (mono_slab(itrc)) then
      if (mono_slab_swept(itrc)) then
        call mono_slab_vflux(itrc, istr, iend, jstr, jend, FC)
        do k=1,nz
# define UPSTREAM_TS
# include "compute_horiz_tracer_fluxes.h"
# undef UPSTREAM_TS
          call mono_slab_ratio(k, itrc, FX, FE)
        enddo
      endif
      call mono_slab_exchange(itrc, istr, iend, jstr, jend, FC)
    endif
    if (.not. slab_now(itrc)) then
    do k=1,nz
# define UPSTREAM_TS
# include "step3d_t_horiz_adv.h"
# undef UPSTREAM_TS
    enddo
    endif
    endif   !<-- adv_isoneutral



! Compute and apply vertical advective fluxes.

  if (diag_trc .and. wrt_t_dia(itrc) .and. calc_diag) then
    call diag_t_adv_vc4(itrc )
  endif

  if (cdr_source) then

# ifdef MARBL
    if (cdr_forcing_3d) then          ! ALK/DIC fields: MARBL only (see cdr_frc)
      if (itrc == iALK) then
        do k=1,nz
          do j=1,ny
            do i=1,nx
              t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)&
              &+dt*pm(i,j)*pn(i,j)*cdr_flx_3d_ALK(i,j,k)
            enddo
          enddo
        enddo
      else if (itrc == iDIC) then
        do k=1,nz
          do j=1,ny
            do i=1,nx
              t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)&
              &+dt*pm(i,j)*pn(i,j)*cdr_flx_3d_DIC(i,j,k)
            enddo
          enddo
        enddo
      endif

    else ! cdr_forcing_3d
# endif
      ! Loop over cdr release locations in this subdomain
      ! The global sum over all cdr_prf for each tracer should be 1.
      ! cdr_flux unit is [C/s]
      do cidx=1,cdr_nprf
        icdr = cdr_icdr(cidx)
        i = cdr_iloc(cidx)
        j = cdr_jloc(cidx)
        if (icdr==0) then
          print *, "LOST AT LOCATION",mynode,i,j,cidx,cdr_nprf
        end if
        do k=1,nz
          t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)&
          &+dt*pm(i,j)*pn(i,j)*&
          &cdr_prf(cidx,itrc,k)*cdr_flx(icdr,itrc)
        enddo
      enddo
# ifdef MARBL
    endif ! cdr_forcing_3d
# endif

  endif ! cdr_source

! Split-flux tracers (tracer_adv_mod): the horizontal fluxes were stored above
! instead of applied. The tracer is finished here: vertical fluxes, optional
! limiter, then the divergences (see apply_split_corrector). The vertical
! fluxes are then not applied in the row loop below. The cost scales
! with the number of split tracers. The work is in a separate routine so that
! this loop, and with it the arithmetic of the default tracers, compiles
! exactly as without split tracers.
  if (split_flux(itrc)) call apply_split_corrector(itrc, istr, iend, jstr, jend, FC)
  ! TEST ONLY: sweep B of the slab form, after the sources as the split
  ! corrector: fluxes recomputed by the same code, scaled, applied together
  ! with the explicit vertical fluxes. Diagnostics as for the split form:
  ! advx, advy = C4 (diag_t_adv_hc4), mixx, mixy = limited - C4, advz =
  ! unlimited explicit vertical flux, limited one in mono_fcd.
  if (slab_now(itrc)) then
    if (diag_trc .and. wrt_t_dia(itrc) .and. calc_diag) then
      if (.not. allocated(mono_fcd)) then
        allocate(mono_fcd(1:nx,1:ny,0:nz,size(Tdiag,5))); mono_fcd = 0._8
      endif
      do j=1,ny
        do i=1,nx
          mono_fcd(i,j,0,td(itrc)) = fc3(i,j,0)
        enddo
      enddo
    endif
    do k=1,nz
# define UPSTREAM_TS
# include "compute_horiz_tracer_fluxes.h"
# undef UPSTREAM_TS
      call mono_slab_apply(k, itrc, FX, FE)
      if (diag_trc .and. wrt_t_dia(itrc) .and. calc_diag) then
        call diag_t_adv_hc4(k,itrc)
        do j=1,ny
          do i=1,nx+1
            Tdiag(i,j,k,tmixx,td(itrc)) = FX(i,j) - Tdiag(i,j,k,tadvx,td(itrc))
          enddo
        enddo
        do j=1,ny+1
          do i=1,nx
            Tdiag(i,j,k,tmixy,td(itrc)) = FE(i,j) - Tdiag(i,j,k,tadvy,td(itrc))
          enddo
        enddo
        do j=1,ny
          do i=1,nx
            Tdiag(i,j,k,tadvz,td(itrc)) = fc3(i,j,k)
            mono_fcd(i,j,k,td(itrc)) = sw_fup(i,j)
          enddo
        enddo
      endif
      call mono_slab_next_level
    enddo
  endif
  ! TEST ONLY: tendency diagnostics of a split (monotone-limited) tracer,
  ! recorded here because fx3, fe3, fc3 are overwritten by the next split
  ! tracer before the row loop below. advx, advy keep the unlimited flux the
  ! horizontal advection recorded (C4: diag_t_adv_hc4 with u3, FX with
  ! adv_isoneutral); the limiter's change of the horizontal flux goes to
  ! mixx, mixy (u3: mix = faded upwind part + limiter change = limited - C4;
  ! adv_isoneutral: mix = -diffusion flux + limiter change). advz is the
  ! unlimited explicit vertical flux (fc3u), the limiter's change of it ends
  ! up in mixz (mixz = total vertical - advz in the row loop); the limited
  ! vertical flux (fc3) is kept in mono_fcd for the row loop's bookkeeping.
  if (split_flux(itrc) .and. diag_trc .and. wrt_t_dia(itrc) .and. calc_diag) then
    if (.not. allocated(mono_fcd)) then
      allocate(mono_fcd(1:nx,1:ny,0:nz,size(Tdiag,5))); mono_fcd = 0._8
    endif
    do k=0,nz
      do j=1,ny
        do i=1,nx
          mono_fcd(i,j,k,td(itrc)) = fc3(i,j,k)
        enddo
      enddo
    enddo
    do k=1,nz
      do j=1,ny
        do i=1,nx
          Tdiag(i,j,k,tadvz,td(itrc)) = fc3u(i,j,k)
        enddo
      enddo
      if (adv_isoneutral) then
        do j=1,ny
          do i=1,nx+1
            Tdiag(i,j,k,tmixx,td(itrc)) = Tdiag(i,j,k,tmixx,td(itrc))&
            &+ fx3(i,j,k) - Tdiag(i,j,k,tadvx,td(itrc))
          enddo
        enddo
        do j=1,ny+1
          do i=1,nx
            Tdiag(i,j,k,tmixy,td(itrc)) = Tdiag(i,j,k,tmixy,td(itrc))&
            &+ fe3(i,j,k) - Tdiag(i,j,k,tadvy,td(itrc))
          enddo
        enddo
      else
        do j=1,ny
          do i=1,nx+1
            Tdiag(i,j,k,tmixx,td(itrc)) = fx3(i,j,k) - Tdiag(i,j,k,tadvx,td(itrc))
          enddo
        enddo
        do j=1,ny+1
          do i=1,nx
            Tdiag(i,j,k,tmixy,td(itrc)) = fe3(i,j,k) - Tdiag(i,j,k,tadvy,td(itrc))
          enddo
        enddo
      endif
    enddo
  endif

enddo     !<-- itrc (horizontal advection and sources)

  if (any_split .or. any_slab) call t_vadv_reset_cache   ! the split corrector used the cache

! Vertical advection, surface fluxes and implicit vertical mixing. The tracer
! loop sits inside the row loop so the row's Hz, Akt, Wi and We stay in cache
! across tracers, and the per-row vertical-advection coefficients and
! implicit-solve factors are computed once and reused by later tracers.
  do j=jstr,jend
  do itrc=1,nt

    if (.not. (split_flux(itrc) .or. slab_now(itrc))) then   ! split tracers: fluxes done above
# include "compute_vert_tracer_fluxes.h"
    endif

    if (diag_trc .and. wrt_t_dia(itrc) .and. calc_diag) then
      if (split_flux(itrc) .or. slab_now(itrc)) then
        ! TEST ONLY: split tracer, its limited explicit vertical flux (in
        ! mono_fcd) applied already: the content before it, as for the others
        do k=1,nz
          do i=1,nx
            VFlxD(i,k) = t(i,j,k,nnew,itrc) +dt*pm(i,j)*pn(i,j)&
            &*(mono_fcd(i,j,k,td(itrc))-mono_fcd(i,j,k-1,td(itrc)))
          enddo
        enddo
      else
      do k=1,nz
        do i=1,nx
          Tdiag(i,j,k,tadvz,td(itrc)) = FC(i,k)
          VFlxD(i,k) = t(i,j,k,nnew,itrc)
        enddo
      enddo
      endif
    endif



    if (.not. (split_flux(itrc) .or. slab_now(itrc))) then   ! split tracers: already applied
      do k=1,nz
        do i=istr,iend
          t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc) -dt*pm(i,j)*pn(i,j)&
          &*(FC(i,k)-FC(i,k-1))
        enddo
      enddo
    endif

    if (pipe_source) then
      do k=1,nz
        do i=istr,iend
          if (pipe_idx(i,j)>0._8) then
            pidx = pipe_idx(i,j)
            t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)&
            &+dt*pm(i,j)*pn(i,j)*&
            &pipe_flx(i,j)*pipe_prf(pidx,k)*pipe_trc(pidx,itrc)
          endif
        enddo
      enddo
    endif

    ! Add in the heat of rain water: with bulk forcing at the 2 m air temperature,
    ! otherwise at the local water temperature
    if (itrc==itemp) then
      do i=istr,iend
        if (bulk_frc_on) then
          t(i,j,nz,nnew,itrc)=t(i,j,nz,nnew,itrc) +dt&
          &*swflx(i,j)&
          &*tair(i,j)
        else
          t(i,j,nz,nnew,itrc)=t(i,j,nz,nnew,itrc) +dt&
          &*swflx(i,j)&
          &*t(i,j,nz,nnew,itrc)/Hz(i,j,nz)
        endif
      enddo
    endif

! Start computation of vertical diffusion: add surface forcing fluxes

    !! JM add line for bottom tracer flux
    do i=istr,iend
      t(i,j,nz,nnew,itrc)=t(i,j,nz,nnew,itrc)+dt*stflx(i,j,itrc)
!           t(i,j,1,nnew,itrc)=t(i,j,1,nnew,itrc)+dt*btflx(i,j,itrc)
    enddo

! lmd_kpp: add the solar radiation flux in temperature equation. Also
! compute the nonlocal transport flux for unstable (convective) forcing
! conditions into matrix DC when using the Large et al. 1994 KPP
! scheme (lmd_nonlocal).

    if (lmd_kpp .and. itrc == itemp) then
      if (lmd_nonlocal) then
      do k=nz-1,1,-1
        do i=istr,iend
          cff=srflx(i,j)*swr_frac(i,j,k)&
          &-ghat(i,j,k)*(stflx(i,j,itemp)-srflx(i,j))
          t(i,j,k+1,nnew,itemp)=t(i,j,k+1,nnew,itemp) -dt*cff
          t(i,j,k  ,nnew,itemp)=t(i,j,k  ,nnew,itemp) +dt*cff
        enddo
      enddo
      else
      do k=nz-1,1,-1
        do i=istr,iend
          cff=srflx(i,j)*swr_frac(i,j,k)
          t(i,j,k+1,nnew,itemp)=t(i,j,k+1,nnew,itemp) -dt*cff
          t(i,j,k  ,nnew,itemp)=t(i,j,k  ,nnew,itemp) +dt*cff
        enddo
      enddo
      endif


!?? WARNING: the above implies that light (if any) reaching all the
!?? way to the bottom is entirely absorbed within the botom-most grid
!?? box, rather that reflected/scattered back to the water column. It
!?? is not clear, however, how to deal with this situation correctly
!??
!??         do i=istr,iend
!??           cff=srflx(i,j)*swr_frac(i,j,0)
!??  &               -ghat(i,j,0)*(stflx(i,j,itemp)-srflx(i,j))   ! lmd_nonlocal
!??           t(i,j,1,nnew,itemp)=t(i,j,1,nnew,itemp) -dt*cff
!??         enddo

    elseif (lmd_nonlocal .and. itrc == isalt .and. salinity) then
      do k=nz-1,1,-1
        do i=istr,iend
          cff=-dt*ghat(i,j,k)*stflx(i,j,isalt)
          t(i,j,k+1,nnew,isalt)=t(i,j,k+1,nnew,isalt) -cff
          t(i,j,k  ,nnew,isalt)=t(i,j,k  ,nnew,isalt) +cff
        enddo
      enddo
    endif

! Perform an implicit time step for vertical diffusion
!
!   dq(k)     1     [         q(k+1)-q(k)             q(k)-q(k-1) ]
!  ------ = ----- * [ Akt(k)* ----------- - Akt(k-1)* ----------- ]
!    dt     Hz(k)   [            dz(k)                   dz(k-1)  ]
!
! where q(k) represents tracer field t(:,:,k,:,itrc). Doing so
! implies solution of a tri-diagonal system
!
!     -FC(k-1)*q_new(k-1) +[Hz(k)+FC(k-1)+FC(k)]*q_new(k)
!                       -FC(k)*q_new(k+1) = Hz(k)*q_old(k)
!
!                dt*Akt(k)
! where FC(k) = ----------- is normalized diffusivity coefficient
!                  dz(k)
!
! defined at W-points; q_new(k) is the new-time-step (unknown) tracer
! field; q_old(k) is old-time-step tracer (known).   As long as Akt(k)
! is nonnegative, the tri-diagonal matrix is diagonally dominant which
! guarantees stability of the Gaussian elimination algorithm.  Top and
! bottom boundary conditions are assumed to be no-flux, effectively
! Akt(N)=Akt(0)=0, hence FC(N)=FC(1)=0. This leads to equations for
! top and bottom grid boxes;
!
!   -FC(N-1)*q_new(N-1) +[Hz(N)+FC(N-1)]*q_new(N) = Hz(N)*q_old(N)
!
!          [Hz(1)+FC(1)]*q_new(1) -FC(1)*q_new(2) = Hz(1)*q_old(1)
!
! The FC(N)=FC(0)=0 boundary conditions does not mean that physical
! boundary conditions are no flux: the forcing fluxes have been
! applied explicitly above.  Instead, the no-flux condition should
! be interpreted as that the implicit step merely redistributes the
! tracer concentration throughout the water column. At this moment
! the content of array t(:,:,:,nnew,itrc) has meaning of Hz*tracer.
! After the implicit step it becomes just tracer.


    iAkt=min(itrc,iTandS)

    if (itrc <= iTandS) then
    ! Factor the tridiagonal system (depends on Akt, Hz, Wi only) and solve.
    ! On the iTandS pass, save this row's factors for the tracers that follow.
    if (adv_isoneutral) then
# define ISO_AKZ
# include "step3d_t_factor.h"
# undef ISO_AKZ
    else
# include "step3d_t_factor.h"
    endif
    do i=istr,iend
      cff=Hz(i,j,nz) +FC(i,nz-1)-min(WC(i,nz-1),0._8)&
      &-CF(i,nz-1)*(FC(i,nz-1)+max(WC(i,nz-1),0._8))
      t(i,j,nz,nnew,itrc)=( t(i,j,nz,nnew,itrc) +DC(i,nz-1)*(&
      &FC(i,nz-1)+max(WC(i,nz-1),0._8) )&
      &)/cff&
      &*rmask(i,j)
      if (itrc == iTandS) td_top(i)=cff
    enddo
    do k=nz-1,1,-1
      do i=istr,iend
        t(i,j,k,nnew,itrc)=(DC(i,k)+CF(i,k)*t(i,j,k+1,nnew,itrc))&
        &*rmask(i,j)
      enddo
    enddo           !--> discard FC,WC,CF,DC

    else   ! itrc > iTandS: same matrix as this row's iTandS pass, reuse its factors
    do i=istr,iend
      DC(i,1)=td_piv(i,1)*t(i,j,1,nnew,itrc)
    enddo
    do k=2,nz-1,+1
      do i=istr,iend
        DC(i,k)=td_piv(i,k)*( t(i,j,k,nnew,itrc) +DC(i,k-1)*td_a(i,k-1) )
      enddo
    enddo
    do i=istr,iend
      t(i,j,nz,nnew,itrc)=( t(i,j,nz,nnew,itrc) +DC(i,nz-1)*td_a(i,nz-1)&
      &)/td_top(i)&
      &*rmask(i,j)
    enddo
    do k=nz-1,1,-1
      do i=istr,iend
        t(i,j,k,nnew,itrc)=(DC(i,k)+td_cf(i,k)*t(i,j,k+1,nnew,itrc))&
        &*rmask(i,j)
      enddo
    enddo
    endif  ! itrc <= iTandS

    if (diag_trc .and. wrt_t_dia(itrc) .and. calc_diag) then
      do k=1,nz
        do i=istr,iend
          VFlxD(i,k) =&
          &(VFlxD(i,k) - Hz(i,j,k)*t(i,j,k,nnew,itrc))/dt
        enddo
      enddo
      ! Convert divergence to fluxes on w-points
      do i=istr,iend
        ZFlx(i,1)= VFlxD(i,1)/(pm(i,j)*pn(i,j))
        do k=2,nz
          ZFlx(i,k)= VFlxD(i,k)/(pm(i,j)*pn(i,j)) + ZFlx(i,k-1)
        enddo
      enddo
      if (j==20.and.mynode==0) then
!              print *,maxval(Tdiag(1:nx,j,:,tmixz,td(itrc)))
      endif
      if (adv_isoneutral) then   ! add to the isoneutral part set above
        do i=istr,iend
          do k=1,nz
            Tdiag(i,j,k,tmixz,td(itrc)) = Tdiag(i,j,k,tmixz,td(itrc)) +&
            &ZFlx(i,k) - Tdiag(i,j,k,tadvz,td(itrc))
          enddo
        enddo
      else
        do i=istr,iend
          do k=1,nz
            Tdiag(i,j,k,tmixz,td(itrc)) =&
            &ZFlx(i,k) - Tdiag(i,j,k,tadvz,td(itrc))
          enddo
        enddo
      endif

    endif
  enddo     !<-- itrc
  enddo      !<-- j

do itrc=1,nt
  call t3dbc_tile (istr,iend,jstr,jend, itrc, wrk1)
enddo     !<-- itrc

# if defined(MARBL)
if (use_marbl) then
  if (is_marbl_step(tstep)) then
    ! use_constant_Fe (no-op otherwise): MARBL computes with the constant iron;
    ! the step's changes to Fe (transport, boundaries, rivers, MARBL, lateral
    ! mixing) are undone after t3dmix in roms_step
    call marbldrv_impose_constant_fe(istrR,iendR,jstrR,jendR,t,nnew)
    call reg_tic(rg_marbl)
    call marbldrv_column_physics(istr,iend,jstr,jend,t)
    call reg_toc(rg_marbl)
  end if
end if
# endif

  ! With horizontal diffusion (diff_on), t3dmix runs next: it reads only the
  ! t(nrhs) halo, updates the t(nnew) interior and exchanges t(nnew) itself,
  ! so an exchange here would be overwritten unused.
  if (.not. diff_on) call exchange_tracers(nnew)
end subroutine step3d_t_iso_tile

end module step3d_t_mod
