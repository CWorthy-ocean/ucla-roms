module offline_step_mod

  ! Offline tracer time step.
  !
  ! Replaces roms_step for runs that read a completed simulation's saved physics
  ! instead of integrating the dynamics.  Only the tracer equation is advanced:
  ! no pressure gradient, no momentum step, no barotropic loop.
  !
  ! Sequencing (compare roms_step in main.F90)
  ! ------------------------------------------
  !   read physics at n and at n+1                        offline_frc
  !   read river data, P-E at n                            set_river_frc, set_bulk_frc
  !   read tracer lateral boundary values                  set_bry_all
  !   set_depth  on read zeta(n+1) -> recover DU(n+1)     offline_bar_flux
  !   set_depth  on read zeta(n)   -> recover DU(n)       offline_bar_flux
  !   set_depth  on the zeta(n) the tracers carry          (offline_zeta_mode)
  !   offline_flx (FlxU,FlxV from u, flux fix) / omega    fluxes at n
  !   pre_step3d                                          predictor -> t(...,3,...)
  !   read tracer lateral boundary values (corrector)      set_bry_all
  !   offline_zeta_new                                    zeta(n+1) from budget (*)
  !   set_depth  on diagnosed zeta(n+1)                   geometry at n+1
  !   river, CDR release, P-E / wind, carbonate           the forcing online
  !     sensitivity, surface tracer flux at n+1/2         set_forces gives omega
  !                                                        and step3d_t
  !   offline_flx (FlxU,FlxV from u, flux fix) / omega    fluxes at n+1/2
  !   step3d_t                                            corrector -> t at n+1
  !   t3dmix, then wrt_upscale (do_upscale)               CDR-LiTE edge export of the step
  !
  ! Skipped relative to online: prsgrd, step3d_uv1/2, set_HUV1, the step2d loop,
  ! visc3d, set_weights, lmd_vmix (AKs is read, not computed), rho_eos.
  !
  ! The step ends with the clock advanced to n+1.  main.F90 then calls
  ! roms_step_output, the output tail roms_step shares (averages, log norms,
  ! history, restart, ...); this module cannot call main's internal procedures,
  ! so that call sits in the time loop.
  !
  ! The forcing calls before the corrector use frc_time = '1/2 fwd' with tdays
  ! at n, i.e. the time n+1/2 the second (mid-step) set_forces call of roms_step
  ! uses; the boundary data at n+1 use 'forward'. The saved physics at n+1 is read
  ! at 'current' with tdays set to n+1 as the next step sets it, so that reusing
  ! it at n (offline_reuse_physics) keeps restarts exact.
  !
  !
  ! WHY THIS CLOSES -- constancy preservation
  ! -----------------------------------------
  ! A uniform tracer must stay uniform.  In flux form that requires the discrete
  ! thickness budget to hold in every cell:
  !
  !     [Hz(n+1,k) - Hz(n,k)] / dt = -pm*pn*[ div_h(Flx_k) + W(k) - W(k-1) ]
  !
  ! Two properties of this code reduce that to a purely COLUMN-INTEGRATED
  ! condition, which is the whole reason an offline run can be made exact:
  !
  ! (1) omega does not read zeta (omega_mod.F90).  It integrates div_h from the
  !     bottom up, treats the column total as the implied free-surface tendency,
  !     and removes the grid motion linearly in z:
  !         W(k) = -sum_{k'<=k} div_h(k')  -  wrk*(z_w(k)-z_w(0)),
  !         wrk  = -(column div_h)/H
  !     so  W(k)-W(k-1) = -div_h(k) - wrk*Hz(k), and the requirement collapses to
  !         dHz(k) = dzeta * Hz(k)/H.
  !
  ! (2) The S-coordinate is LINEAR in zeta: z_w(k) = zeta + (zeta+h)*S(k) with S
  !     time-independent (set_depth_mod.F90), so Hz(k) = (zeta+h)*(S(k)-S(k-1))
  !     and therefore
  !         dHz(k) = dzeta*(S(k)-S(k-1)) = dzeta * Hz(k)/H   -- identically.
  !     Hz(k)/H does not depend on zeta, so it also does not matter which geometry
  !     omega happens to be called on.
  !
  ! Hence the per-level condition is satisfied automatically, and the ONLY thing
  ! left to enforce is the column budget
  !
  !     zeta(n+1) - zeta(n) = -dt*pm*pn*div_h( DU ) + dt*swflx               (*)
  !
  ! where DU is the vertically integrated mass flux the tracer step uses and
  ! swflx = P - E (see RAIN AND EVAPORATION; zero without offline_bulk_frc or offline_read_swflx).
  ! offline_zeta_new imposes (*) by construction: it DIAGNOSES zeta(n+1) from the
  ! barotropic flux divergence rather than taking it from the file.  Constancy is
  ! then exact to roundoff everywhere -- interior, shelf, and open boundary alike.
  !
  !
  ! WHICH zeta(n) THE TRACERS CARRY -- constancy versus conservation
  ! ----------------------------------------------------------------
  ! The tracer array holds a concentration, and the step turns it into mass with
  ! Hz(n) (t*Hz) before it advances.  Two choices for the zeta(n) in that Hz:
  !
  !   'diagnose' (default): the saved zeta(n).  Every step starts from the
  !     saved free surface, so the diagnosed surface never drifts from the file.
  !     Constancy is exact, but the mass t*Hz jumps by t*(zeta_saved-zeta_diag)
  !     between one step's end and the next step's start: tracer inventory is
  !     NOT conserved to roundoff, only to the size of the per-step difference
  !     between the diagnosed and the saved surface.
  !   'carry': the diagnosed zeta(n+1) of the previous step, carried forward.
  !     Constancy and inventory are both exact (finite-volume), but the free
  !     surface the tracers see integrates the (small) inconsistency between the
  !     saved zeta and ubar, so it can drift away from the saved surface; the
  !     drift is logged (OFF-VOL zeta_dmax) and offline_relax_zeta pulls it back
  !     at the price of a controlled continuity residual.
  !   In 'diagnose' and 'carry' a column whose new surface leaves it less than
  !     dry_fraction of its depth h stops the run (offline_zeta_new).
  !   'read': geometry straight from the file; (*) is not satisfied and
  !     constancy is not preserved.  For comparison only.
  !
  ! The barotropic flux is always recovered on the SAVED geometry (below), so the
  ! choice only changes the thickness the tracers are carried on.
  !
  !
  ! RECOVERING THE BAROTROPIC FLUX FROM EXPORTED ubar
  ! -------------------------------------------------
  ! This must invert what the online run did, not merely approximate it.
  ! step3d_uv2 sets the exported barotropic velocity as
  !
  !     ubar(i,j,knew) = DU_avg1(i,j) / sum_k[ 0.5*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u ]
  !
  ! (step3d_uv_mod.F90) where DU_avg1 is the FAST-TIME-AVERAGED barotropic mass
  ! flux; the exported zeta is likewise the fast-time average Zt_avg1
  ! (step2d_mod.F90).  Both carry the same weight(1,:), so the exported pair
  ! (zeta,ubar) satisfies the barotropic continuity equation of step2d exactly.
  !
  ! So offline_bar_flux rebuilds DU_avg1 with that identical expression -- the sum
  ! of Hz over the column, NOT the plainer (h+zeta)*dn_u.  Using (h+zeta) leaves
  ! an O(zeta/h) inconsistency that is negligible in deep water and is NOT
  ! negligible on a shelf, which is exactly where offline transport has
  ! historically degraded.
  !
  ! Recovering DU(n+1) requires the geometry at n+1, so it is done from the READ
  ! zeta(n+1) BEFORE the diagnosed surface overwrites that slot -- the read value
  ! is what the online step3d_uv2 divided by, so this inverts it exactly.
  !
  ! This exactness is available only to a native offline mode inside UCLA ROMS.
  ! Another model reconstructing the barotropic flux with its own discretisation
  ! cannot invert it, which is why a cross-model offline run retains an
  ! irreducible continuity residual concentrated near boundaries and on shelves.
  !
  !
  ! THE u(n+1) SLOT -- WHY u(:,:,:,knp1) CAN BE USED DIRECTLY
  ! (history: the driver used to snapshot it into u_np1/v_np1)
  ! ----------------------------------------------------------------------
  ! Online, pre_step3d's 3-D momentum predictor uses time slot indx=3-nstp as
  ! scratch (u(indx) = Hz(n)*u(n)), the slot that holds the read u(n+1), and
  ! writes u(nnew=3).  Offline that momentum predictor is skipped
  ! (offline_on in pre_step3d_mod; u, v are read), so u(:,:,:,knp1) still holds the read u(n+1) when the
  ! corrector builds the half-step velocity, and no snapshot is needed.  The
  ! tracer part of pre_step3d writes t(indx) for the stepped tracers only;
  ! temperature and salinity are not stepped offline (below).  The read SST
  ! goes to sst_frc (offline_frc), not into t, so t's slots keep the start-up
  ! temperature.
  !
  ! NO Hz_u, Hz_v; NO START-UP TRANSPORTS
  ! --------------------------------------
  ! set_HUV_tile writes Hz_u and Hz_v (ocean_vars) at every face, and extract_data only imports
  ! hz_u (and is refused offline), so offline they have no storage, set_HUV never runs, and
  ! roms_init skips its set_HUV and omega: the step builds its own FlxU, FlxV (offline_flx_tile)
  ! and We, Wi (omega) before it reads them.  What reads them between start-up and the first step:
  ! the initial history record (omega comes out 0 and w from zero FlxU, FlxV, not from the initial
  ! u, v) and the start-up diag line (its Courant numbers read 0).  Restarts and averages do not.
  !
  ! TEMPERATURE AND SALINITY ARE NOT STEPPED
  ! ----------------------------------------
  ! Offline, pre_step3d, step3d_t, t3dmix and exchange_tracers loop over
  ! the stepped tracers (itrc_step in the tracers module): from itrc_first = iTandS+1 on, less the
  ! passive and CDR tracers skipped while they are zero and have no input (offline_skip_zero_tracers,
  ! update_skipped_tracers).  Nothing offline uses the stepped T or S:
  ! the temperature the run needs is the surface level of the READ field
  ! (piston velocity, evaporation; it goes to sst_frc in offline_frc; the step
  ! puts it into t's slot kn only for the bulk call at n, and restores it, and
  ! the n+1/2 average into slot 3, which no writer reads).  The output and restart files
  ! therefore carry the start-up temperature in every slot, so a restarted run's
  ! start-up density is the continuous run's.  With offline_read_ts the 3-D salt
  ! is read into t each step, so the output carries the saved salt and, after a
  ! restart, rho comes from the restart file's salt.  The
  ! implicit vertical solve factors, which online come from the salinity pass,
  ! are computed on the first stepped tracer's pass (itrc_fac; same
  ! Akt(:,:,:,iTandS), Hz, Wi) and reused by the others,
  ! with the same arithmetic, so the passive tracers are unchanged.  Only
  ! the surface level of the temperature is interpolated in time
  ! (offline_frc).
  !
  !
  ! TRACER LATERAL BOUNDARY VALUES -- WHY set_bry_all IS CALLED HERE
  ! -------------------------------------------------------------------
  ! t3dbc_tile is called unconditionally from inside both pre_step3d and
  ! step3d_t and blends the interior tracer solution toward
  ! t_east/t_west/t_south/t_north at open boundaries under T_FRC_BRY.  Those
  ! arrays are populated only by boundary%set_bry_all, which online is called
  ! from the step every time.  An offline driver that never calls it leaves them
  ! at whatever they were last allocated with -- silently pulling every tracer
  ! toward that value at the domain edges (a uniform tracer drifted by ~9% in an
  ! hour in the first test).  This does not touch zeta/ubar/vbar/u/v: their
  ! boundary counterparts are separate arrays consumed only by the momentum
  ! boundary routines, none of which the offline driver calls.  Boundary values of
  ! tracers absent from the boundary files are zero.
  !
  !
  ! RAIN AND EVAPORATION (offline_bulk_frc, offline_read_swflx)
  ! ------------------------------------------------------------
  ! omega adds the freshwater flux swflx = P - E to the top of the column
  ! (omega_mod.F90 "rain water") and removes the resulting grid motion linearly in
  ! z, and step2d adds the same dt*swflx to zeta.  A passive tracer is therefore
  ! diluted (or concentrated) in the top layer by P - E online, by
  ! dt*swflx/Hz(nz) per step, and the offline step must see the same swflx or it
  ! misses that term (a uniform tracer then drifts by ~1e-3 on a 5 m shelf per day
  ! in the GOM test).  With bulk forcing swflx is computed by set_bulk_frc from the
  ! bulk atmospheric fields (rain, evaporation from humidity, wind, air and sea
  ! temperature), so with offline_bulk_frc = .true. (default) the driver calls
  ! set_bulk_frc at n and at n+1/2 as set_forces does; that needs swrad, lwrad,
  ! uwnd, vwnd, Tair, qair and rain in frcfiles (they are needed at startup
  ! anyway) and the temperature (read automatically).  With .false. swflx = 0:
  ! the uniform-tracer constancy test, which must hold to roundoff, needs that;
  ! only the wind is read, and only with CDR-LiTE tracers.
  !
  ! With offline_read_swflx = .true. (and offline_bulk_frc = .false.; the two are
  ! refused together) swflx is instead the online run's own P - E, saved at the
  ! physics cadence (wrt_swflx in SURF_FLX_OUTPUT_SETTINGS, m/s, positive for
  ! rain): the driver reads it, linear in time, at n and at n+1/2 where it would
  ! call set_bulk_frc (set_offline_swflx).  It needs no bulk forcing files and no
  ! SST, and it is the P - E the flux correction below is made for.
  !
  ! The column budget (*) therefore carries the freshwater flux, with the swflx
  ! of n+1/2 that the corrector's omega uses (set by offline_set_bulk just
  ! before offline_zeta_new), so omega's thickness change and the layer
  ! thicknesses agree to roundoff.  Without it every layer below the top would
  ! gain about dt*(P-E)/H per step.  The OFF-VOL budget includes the term:
  ! colres_max is at roundoff in 'diagnose' and 'carry', and pe_vol is the
  ! cumulative volume of P - E (m3, positive for rain) since the start.  With
  ! neither offline_bulk_frc nor offline_read_swflx swflx = 0 and nothing changes.
  ! 'read' takes the saved surface, which already holds P - E.
  !
  !
  ! RIVERS
  ! ------
  ! Online set_forces refreshes the river volumes and tracer concentrations
  ! (river_volume, river_tracer) twice per step; at a river face the tracer
  ! advective flux is REPLACED by river_tracer*Hz*river velocity
  ! (compute_horiz_tracer_fluxes.h).  The offline step does the same, at n for the
  ! predictor and at n+1/2 for the corrector.  river_tracer is indexed
  ! positionally by tracer: the river file must have ntracers equal to the run's
  ! own nt, or to nt minus the CDR-LiTE tracers (those then get zero).
  !
  ! The water a river carries into a cell and the tracer it carries must agree: the
  ! tracer flux at the river face is river_tracer*Hz*(river velocity) and
  ! its volume flux is river_volume*fraction, whatever the depth.  The barotropic
  ! flux recovered from the saved ubar at that face is that volume flux times the
  ! ratio of two column depths that differ by the fast-time averaging (1e-4), which
  ! in a cell the river dominates shows up as a 1e-4 error of the tracer
  ! concentration (a uniform tracer was off by 1e-4 in the river-mouth cell of the
  ! GOM test, nowhere else).  offline_river_du therefore sets DU at the river
  ! faces to the river's own volume flux, at n for the predictor and at n+1/2 for
  ! the corrector.
  !
  !
  ! BAROTROPIC FLUX CORRECTION (offline_flux_cor) -- coarse physics in 'carry'
  ! ----------------------------------------------------------------------------
  ! With saved physics far apart in time (daily or 6-hourly records), the
  ! barotropic flux the driver builds from the time-interpolated u, v and zeta
  ! does not carry the volume the saved zeta says moved: 'diagnose' then leaks
  ! tracer at every restart (above), and 'carry' drifts metres away from the
  ! saved surface.  offline_flux_cor adds a correction transport du_cor, dv_cor
  ! to the barotropic fluxes of the predictor (du_n) and of the corrector (du_h,
  ! after the river override) so that the carried surface follows the
  ! linearly interpolated saved surface at every step:
  !
  !     dt*pm*pn*div( du_h + du_cor ) = zeta_saved(n) - zeta_saved(n+1).
  !
  ! The correction is made beforehand (make_flux_cor.py): between breakpoints
  ! (the physics records, the river records, the run start and end) the
  ! driver's du_h is exactly quadratic in time (u and zeta linear, Hz linear in
  ! zeta, trapezoid of the two levels) and the river flux linear, so the
  ! correction is a quadratic in the interval's time s whose three coefficient
  ! fields are potential flows, solutions of pm*pn*div(c) = -(mismatch), zero
  ! potential at the open boundaries, no flux through land or river faces.  The
  ! file holds one record of the three fields per interval, read without time
  ! interpolation; s is the step's midpoint in its interval from step counts.
  ! In 'carry' the inventory is then exact and the surface follows the saved
  ! one.  The saved change holds the online P - E, which the transports alone do
  ! not make up: the correction is made for the P - E the driver adds, dt*swflx
  ! of the step's midpoint, linear in time between the saved records: the saved
  ! swflx (make_flux_cor.py subtracts it from the saved change; the run then reads
  ! the same one, offline_read_swflx = .true.), or none (swflx = 0).  It is never
  ! made for the bulk recomputation, so offline_bulk_frc = .true. is refused with
  ! offline_flux_cor, and a file that states its swflx_source ('saved:NAME' or
  ! 'none') is checked against offline_read_swflx (init_offline_flux_cor).  A run with rain and a flux
  ! correction therefore needs the saved swflx.  Volume and tracer crossing the open
  ! boundaries change by the correction's boundary flux, which bry counts.
  !
  !
  ! EXACT REPLAY (offline_read_step_fields)
  ! ---------------------------------------
  ! The step the saved physics gives is exact only if the physics is saved at every
  ! step.  An online run with wrt_offline_step saves, at every step, the predictor's
  ! FlxU, FlxV, AKs and P - E (swflx) (before pre_step3d) and the corrector's (before step3d_t).
  ! Read by the time of the step's start, they replace offline_flx, the read AKs and the
  ! driver's P - E (bulk or saved) at both stages, and the column sums of the corrector's flux
  ! are the barotropic flux of the free-surface budget (*), so any physics cadence replays
  ! the online passive tracers (offline_zeta_mode = 'carry').  The physics reads stay (u, v, zeta, SST
  ! for the wind and the surface fluxes, and the boundary values).  The P - E is set after
  ! the driver's own, before the predictor's omega and before offline_zeta_new (after the
  ! corrector's forcing reads), so both omegas, the budget and pe_vol use the online value.
  ! Not replayed exactly: the surface gas exchange of CDR_LITE tracers (computed from the SST
  ! interpolated from the saved physics, not the online temperature) and, with obc_t = 'orlanski',
  ! the tracer boundary values, which the flow carries inward.
  !
  !
  ! DIAGNOSTICS (offline_diagnostics)
  ! ---------------------------------
  ! Every ninfo steps (and at the last step) rank 0 prints
  !   OFF-VOL  the column-volume-budget residual colres_max (including P - E), the
  !            total domain volume vol and its closure vol_resid against the net
  !            volume inflow (boundaries, rivers) and the P - E volume, the
  !            difference between the diagnosed and the saved free surface
  !            (zeta_dmax, zeta_drms), and the cumulative P - E volume pe_vol.
  !            colres_max is at roundoff in 'diagnose' and 'carry'; vol_resid
  !            only in 'carry': in 'diagnose' the reset to the saved surface
  !            each step leaks volume by design, and in 'read' it measures how
  !            far the saved surface is from the transports and P - E;
  !   OFF-INV  one line per tracer: domain inventory sum(t*Hz/(pm*pn)), the
  !            cumulative surface flux (stflx), the CDR gas-exchange part of it,
  !            the cumulative advective inflow through open boundaries and
  !            rivers, the cumulative CDR release, and the closure residual
  !                inv - inv0 - (surf + bry + src).
  ! The sums are local and only reduced when printed.

#include "set_global_definitions.h"

  use param, only: nz, lm, mm, nt, mynode, ocean_grid_comm, cdr_lite_on   ! lm,mm: GLOBAL_2D_ARRAY bounds
  use mpi_f08, only: MPI_Request
  use open_boundary_mod, only: ew_periodic, ns_periodic   ! the edge tests of compute_auxiliary_bounds.h
  use offline_settings_mod, only: offline_zeta_mode, offline_relax_zeta, offline_bulk_frc,&
  &offline_read_swflx, offline_diagnostics, offline_flux_cor, offline_reuse_physics, offline_ubar_from_u,&
  &offline_skip_zero_tracers, offline_read_step_fields, offline_substeps
  use ocean_vars, only: FlxU, FlxV
  use offline_substep_mod, only: substep_zone_start, substep_zone, substep_inner, substep_outer_finish, substep_save_hz_n,&
  &                              substep_save_ak_n, substep_save_flx_n, substep_set_flx_np1, substep_active
  implicit none
  private

  public :: init_offline_step, roms_step_offline

  ! The settings (offline_zeta_mode, offline_relax_zeta, offline_bulk_frc,
  ! offline_diagnostics, offline_flux_cor, offline_reuse_physics, ...) are
  ! those of offline_settings_mod (namelist OFFLINE_SETTINGS), which also
  ! documents them.  offline_reuse_physics: the physics at n of a step (zeta, u,
  ! v, SST and the barotropic flux recovered from them) is the previous step's
  ! n+1, read at the same time the next step would read it, so reuse changes
  ! nothing but the number of reads, and a restart stays exact.

  ! time slots holding the two read levels (set each step from nstp)
  integer(kind=4) :: kn = 1, knp1 = 2

  ! recovered barotropic mass fluxes and free-surface bookkeeping
  real(kind=8), allocatable :: du_n(:,:), dv_n(:,:)   ! DU_avg1 at n
  real(kind=8), allocatable :: du_p(:,:), dv_p(:,:)   ! DU_avg1 at n+1
  real(kind=8), allocatable :: du_h(:,:), dv_h(:,:)   ! half-step mean
  real(kind=8), allocatable :: zeta_read(:,:)         ! saved zeta at n+1
  real(kind=8), allocatable :: zeta_dia(:,:)          ! diagnosed zeta at n+1
  real(kind=8), allocatable :: zeta_carry(:,:)        ! zeta(n) the tracers carry ('carry')
  real(kind=8), parameter :: dry_fraction = 0.01_8      ! a column with less of its depth h as water stops the run
                                                        ! (docs, release note and test_offline say 1 %)
  logical                   :: restart_exact = .false. ! exact restart: zeta_carry holds the restart file's zeta
  real(kind=8), allocatable :: du_cor(:,:), dv_cor(:,:) ! flux correction of this step (offline_flux_cor)

  real(kind=8), allocatable :: sst_n(:,:), sst_np1(:,:)   ! SST at n and n+1 (when temperature is read)
  real(kind=8), allocatable :: sst_keep(:,:)              ! start-up surface temperature, during the read-SST bulk call

  ! ---- diagnostics state ----------------------------------------------------
  real(kind=8), allocatable :: area(:,:)               ! rmask/(pm*pn), interior points
  real(kind=8), allocatable :: hsum_n(:,:)             ! column thickness at n
  real(kind=8), allocatable :: cum_surf(:), cum_gas(:), cum_bry(:), cum_src(:)  ! this rank
  real(kind=8), allocatable :: inv0(:)                 ! global inventory at the start
  real(kind=8)              :: vol0 = 0._8, cum_vflux = 0._8, cum_pe = 0._8     ! volume, this rank: flux, P - E
  real(kind=8)              :: colres_run = 0._8, zdmax_run = 0._8              ! maxima since the last print
  real(kind=8)              :: zd2_sum = 0._8, zd_cnt = 0._8                    ! rms since the last print
  logical                   :: diag_started = .false.

  ! ---- skipped tracers (offline_skip_zero_tracers) --------------------------
  ! skip_cand(itrc): the passive, CDR_OAE or CDR_DOR tracer is zero and has had no input yet, so the
  ! step leaves it out (set_tracers_skipped in the tracers module publishes this, and every step
  ! loop reads it there). skip_started: update_skipped_tracers has made its first call.
  logical, allocatable :: skip_cand(:)
  logical              :: skip_started = .false.
  ! the check's nonblocking reduction: posted by start_skip_check, completed by finish_skip_check
  logical, allocatable, asynchronous :: skip_act_loc(:), skip_act(:)
  type(MPI_Request)    :: skip_req
  logical              :: skip_pending = .false.

contains

!----------------------------------------------------------------------
  subroutine init_offline_step  ![
    ! The settings are already read and checked (read_namelists,
    ! check_offline_settings); this allocates the driver's buffers.  Called from
    ! roms_init, after the initial file is read and before any physics is read.
    use offline_frc, only: init_offline_frc, init_offline_flux_cor, init_offline_step_fields
    use offline_diag_mod, only: init_offline_diag
    use dimensions, only: nx, ny
    use grid, only: pm, pn, rmask
    use surf_flux, only: swflx
    use ocean_vars, only: zeta
    use roms_read_write, only: frc_restart_exact
    use scalars, only: nstp
    use tracers, only: t, iTandS
    implicit none
    integer(kind=4) :: i, j, k

    ! Temperature and salinity are not stepped offline: give every time slot of t
    ! their start-up values, which the output and restart files then carry whatever
    ! the step parity (else the slots other than nstp stay 0).  The physics reads
    ! overwrite only the slots they use: surface temperature, and salt with
    ! offline_read_ts.
    do k=1,3
      if (k /= nstp) t(:,:,:,k,1:iTandS) = t(:,:,:,nstp,1:iTandS)
    enddo

    call init_offline_frc( offline_bulk_frc )
    if (.not. offline_bulk_frc) swflx = 0._8   ! roms_init's set_forces left P-E at its initial value

    allocate( du_n(GLOBAL_2D_ARRAY) ) ; du_n = 0._8
    allocate( dv_n(GLOBAL_2D_ARRAY) ) ; dv_n = 0._8
    allocate( du_p(GLOBAL_2D_ARRAY) ) ; du_p = 0._8
    allocate( dv_p(GLOBAL_2D_ARRAY) ) ; dv_p = 0._8
    allocate( du_h(GLOBAL_2D_ARRAY) ) ; du_h = 0._8
    allocate( dv_h(GLOBAL_2D_ARRAY) ) ; dv_h = 0._8
    allocate( zeta_read(GLOBAL_2D_ARRAY) ) ; zeta_read = 0._8
    allocate( zeta_dia (GLOBAL_2D_ARRAY) ) ; zeta_dia  = 0._8
    allocate( zeta_carry(GLOBAL_2D_ARRAY) ) ; zeta_carry = 0._8
    if (offline_flux_cor) then
      allocate( du_cor(GLOBAL_2D_ARRAY) ) ; du_cor = 0._8
      allocate( dv_cor(GLOBAL_2D_ARRAY) ) ; dv_cor = 0._8
      call init_offline_flux_cor
    endif
    if (offline_read_step_fields) call init_offline_step_fields

    ! Exact restart ('carry'): the interrupted run carried the surface of its
    ! last step, which the restart file holds (get_init put it in zeta(:,:,1),
    ! masked, with its halos).  The first step starts the tracers from it, not
    ! from the saved physics' zeta(n), which the first physics read overwrites.
    ! A fresh start, or an approximate restart, has no carried surface.
    restart_exact = frc_restart_exact .and. offline_zeta_mode == 'carry'
    if (restart_exact) zeta_carry(:,:) = zeta(:,:,1)

    allocate( sst_n  (GLOBAL_2D_ARRAY) ) ; sst_n   = 0._8
    allocate( sst_np1(GLOBAL_2D_ARRAY) ) ; sst_np1 = 0._8
    allocate( sst_keep(GLOBAL_2D_ARRAY) ) ; sst_keep = 0._8

    allocate( area(nx,ny), hsum_n(nx,ny) )
    area = 0._8 ; hsum_n = 0._8
    do j=1,ny
      do i=1,nx
        area(i,j) = rmask(i,j)/(pm(i,j)*pn(i,j))
      enddo
    enddo
    allocate( cum_surf(nt), cum_gas(nt), cum_bry(nt), cum_src(nt), inv0(nt) )
    cum_surf = 0._8 ; cum_gas = 0._8 ; cum_bry = 0._8 ; cum_src = 0._8 ; inv0 = 0._8
    call init_offline_diag( offline_diagnostics )   ! the step3d_t and t3dmix call sites accumulate into its arrays
    call init_skip_cand

  end subroutine init_offline_step  !]

!----------------------------------------------------------------------
  subroutine init_skip_cand  ![
    ! The tracers that may be skipped: the passive, CDR_OAE and CDR_DOR tracers (never T, S or a
    ! MARBL tracer) that are zero in every time slot on every rank, from the initial file or the
    ! restart; the two tracers of a CDR_OAE pair both. One collective. A NaN counts as nonzero.
    use tracers, only: t, iTandS, ibgc0
    use mpi_f08, only: mpi_allreduce, mpi_in_place, mpi_land, mpi_logical
    implicit none
    integer(kind=4) :: itrc, ierr, ncand

    allocate( skip_cand(nt), skip_act_loc(nt), skip_act(nt) )
    skip_cand = .false.
    skip_act_loc = .false. ; skip_act = .false.
    if (.not. offline_skip_zero_tracers .or. ibgc0 <= iTandS) return

    do itrc=iTandS+1,ibgc0
      skip_cand(itrc) = all_zero( t(:,:,:,:,itrc) )
    enddo
    call MPI_Allreduce(MPI_IN_PLACE, skip_cand(iTandS+1:ibgc0), ibgc0-iTandS, MPI_LOGICAL, MPI_LAND,&
    &                  ocean_grid_comm, ierr)
    call share_pair_fate
    ncand = count(skip_cand)
    if (mynode == 0) write(*,'(A,I0,A,I0,A)') 'OFFLINE skip: ', ncand, ' of ', ibgc0-iTandS,&
    &' passive/CDR tracers are zero at start-up; they are skipped until an input is nonzero'
  contains
    logical function all_zero(x)
      real(kind=8), intent(in) :: x(:,:,:,:)
      integer(kind=4) :: i, j, k, n
      all_zero = .true.
      do n=1,size(x,4)
        do k=1,size(x,3)
          do j=1,size(x,2)
            do i=1,size(x,1)
              if (.not.(x(i,j,k,n) == 0._8)) then
                all_zero = .false.
                return
              endif
            enddo
          enddo
        enddo
      enddo
    end function all_zero
  end subroutine init_skip_cand  !]

!----------------------------------------------------------------------
  subroutine share_pair_fate  ![
    ! The two tracers of a CDR_OAE pair (DIC's gas flux reads ALK) are skipped together.
    use tracers, only: itrc_alk_pair, iTandS, ibgc0
    implicit none
    integer(kind=4) :: itrc, ialk
    logical :: both

    do itrc=iTandS+1,ibgc0
      ialk = itrc_alk_pair(itrc)
      if (ialk > 0) then
        both = skip_cand(itrc) .and. skip_cand(ialk)
        skip_cand(itrc) = both
        skip_cand(ialk) = both
      endif
    enddo
  end subroutine share_pair_fate  !]

!----------------------------------------------------------------------
  subroutine start_skip_check( corrector )  ![
    ! The one place that decides which tracers the step leaves out (with finish_skip_check). A
    ! skipped tracer is zero and stays zero until an input is nonzero; from then on it is stepped
    ! for the rest of the run. Skipping a tracer whose inputs are all zero gives what stepping it
    ! would, exactly.
    ! Called before the predictor (corrector = .false.) and before the corrector, as soon as that
    ! step's inputs are final, with one nonblocking collective (logical OR) while any candidate
    ! remains, so that no rank decides alone; finish_skip_check completes it just before the step
    ! reads which tracers it steps, and the work in between (depths, fluxes, omega) overlaps it:
    !   predictor: the river values (set_river_frc, at n); on the first call also whether the tracer
    !     is in the boundary files on a side the rank holds (set_bry_all has run), in which case it
    !     is never skipped, its values zero or not;
    !   corrector: the river values (at n+1/2), the CDR release (a tracer has one if some column's
    !     cdr_prf and some cdr_flx of it are nonzero, whatever the forcing type) and the surface
    !     flux stflx.
    ! skip_cand is the same on every rank, so every rank posts and completes the same collectives.
    use tracers, only: iTandS, ibgc0
    use river_frc, only: riv_trc
    use cdr_frc, only: cdr_flx, cdr_prf
    use surf_flux, only: stflx
    use dimensions, only: nx, ny
    use boundary, only: tracer_bry_data_here
    use mpi_f08, only: mpi_iallreduce, mpi_lor, mpi_logical
    implicit none
    logical, intent(in) :: corrector
    integer(kind=4) :: itrc, ierr

    if (.not. any(skip_cand)) return

    ! NaN counts as nonzero
    skip_act_loc = .false.
    do itrc=iTandS+1,ibgc0
      if (.not. skip_cand(itrc)) cycle
      if (allocated(riv_trc)) skip_act_loc(itrc) = skip_act_loc(itrc) .or. any(.not.(riv_trc(:,itrc) == 0._8))
      if (corrector) then
        if (allocated(cdr_flx) .and. allocated(cdr_prf)) then
          if (any(.not.(cdr_flx(:,itrc) == 0._8))) skip_act_loc(itrc) = skip_act_loc(itrc) .or.&
          &                                        any(.not.(cdr_prf(:,itrc,:) == 0._8))
        endif
        skip_act_loc(itrc) = skip_act_loc(itrc) .or. any(.not.(stflx(1:nx,1:ny,itrc) == 0._8))
      elseif (.not. skip_started) then
        skip_act_loc(itrc) = skip_act_loc(itrc) .or. tracer_bry_data_here(itrc)
      endif
    enddo
    call MPI_Iallreduce(skip_act_loc, skip_act, nt, MPI_LOGICAL, MPI_LOR, ocean_grid_comm, skip_req, ierr)
    skip_pending = .true.
  end subroutine start_skip_check  !]

!----------------------------------------------------------------------
  subroutine finish_skip_check  ![
    ! Complete the reduction start_skip_check posted, if any, and publish the tracers to step.
    use tracers, only: iTandS, ibgc0, t_vname, set_tracers_skipped
    use scalars, only: iic
    use mpi_f08, only: mpi_wait, mpi_status_ignore
    implicit none
    logical :: was(nt)
    integer(kind=4) :: itrc, ierr

    if (.not. skip_pending) return
    call MPI_Wait(skip_req, MPI_STATUS_IGNORE, ierr)
    skip_pending = .false.

    was = skip_cand
    skip_cand = skip_cand .and. .not. skip_act
    call share_pair_fate
    if (mynode == 0) then
      if (skip_started) then
        do itrc=iTandS+1,ibgc0
          if (was(itrc) .and. .not. skip_cand(itrc)) write(*,'(A,I8,2A)') 'OFFLINE skip: iic=', iic,&
          &' tracer stepped from now on: ', trim(t_vname(itrc))
        enddo
      else
        write(*,'(A,I0,A)') 'OFFLINE skip: ', count(skip_cand), ' tracers skipped from the first step on'
      endif
    endif
    skip_started = .true.
    call set_tracers_skipped(skip_cand)
  end subroutine finish_skip_check  !]

!----------------------------------------------------------------------
  subroutine offline_bar_flux( tile, itime, du, dv )  ![
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use roms_mpi, only: exchange_xxx
    implicit none
    integer(kind=4) :: tile, itime
    real(kind=8)    :: du(GLOBAL_2D_ARRAY), dv(GLOBAL_2D_ARRAY)
# include "compute_tile_bounds.h"
    call offline_bar_flux_tile( istr,iend,jstr,jend, itime, du, dv )
    ! each rank computes the faces it owns; the east/north face of its last
    ! cell is the next rank's first face
    call exchange_xxx(du,dv)
  end subroutine offline_bar_flux  !]

  subroutine offline_bar_flux_tile( istr,iend,jstr,jend, itime, du, dv )  ![

    ! Rebuild the fast-time-averaged barotropic mass flux from the exported
    ! barotropic velocity, inverting step3d_uv_mod.F90 exactly.  Hz must already
    ! hold the geometry of time level `itime`.
    !
    ! With offline_ubar_from_u (files without ubar/vbar) the flux is instead the
    ! vertical integral of the saved u, v on that geometry, sum_k Hz_u*u*dn_u.
    ! step3d_uv2 makes that integral equal to DU_avg2 (the fast-time average
    ! with the second set of weights, centered half a step earlier) rather than
    ! DU_avg1, so it is not an exact inversion: zeta diagnosed from it differs
    ! a little more from the saved zeta (OFF-VOL zeta_dmax).  Constancy is
    ! unaffected, since zeta(n+1) is diagnosed from whatever flux is used.

    use param, only: ieast, iwest, jnorth, jsouth, np_xi, np_eta
    use dimensions, only: inode, jnode
    use grid, only: dn_u, dm_v
    use ocean_vars, only: hz, ubar, vbar, u, v
    implicit none
    integer(kind=4) :: istr,iend,jstr,jend, itime, i,j,k
    real(kind=8)    :: du(GLOBAL_2D_ARRAY), dv(GLOBAL_2D_ARRAY)
    real(kind=8)    :: hsum, fsum
# include "compute_auxiliary_bounds.h"

    if (offline_ubar_from_u) then
      do j = jstrR,jendR
        do i = istr,iendR
          fsum = 0._8
          do k = 1,nz
            fsum = fsum + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)*u(i,j,k,itime)
          enddo
          du(i,j) = fsum
        enddo
      enddo
      do j = jstr,jendR
        do i = istrR,iendR
          fsum = 0._8
          do k = 1,nz
            fsum = fsum + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*dm_v(i,j)*v(i,j,k,itime)
          enddo
          dv(i,j) = fsum
        enddo
      enddo
      return
    endif

    do j = jstrR,jendR
      do i = istr,iendR
        hsum = 0._8
        do k = 1,nz
          hsum = hsum + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)
        enddo
        du(i,j) = hsum*ubar(i,j,itime)
      enddo
    enddo

    do j = jstr,jendR
      do i = istrR,iendR
        hsum = 0._8
        do k = 1,nz
          hsum = hsum + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*dm_v(i,j)
        enddo
        dv(i,j) = hsum*vbar(i,j,itime)
      enddo
    enddo

  end subroutine offline_bar_flux_tile  !]

!----------------------------------------------------------------------
  subroutine offline_river_du( du, dv )  ![
    ! Set the barotropic flux at the river faces to the river's volume flux of
    ! the current river data (riv_vol*fraction, river_frc), see the header.
    use river_frc, only: river_source, riv_uflx, riv_vflx, riv_vol,&
    &                    nriv_u, riv_u_i, riv_u_j, nriv_v, riv_v_i, riv_v_j
    implicit none
    real(kind=8)    :: du(GLOBAL_2D_ARRAY), dv(GLOBAL_2D_ARRAY)
    integer(kind=4) :: iface, i, j, iriver

    if (.not.river_source) return
    do iface=1,nriv_u
      i = riv_u_i(iface) ; j = riv_u_j(iface)
      iriver = nint(riv_uflx(i,j)/10)
      du(i,j) = riv_vol(iriver)*(riv_uflx(i,j) - 10*iriver)
    enddo
    do iface=1,nriv_v
      i = riv_v_i(iface) ; j = riv_v_j(iface)
      iriver = nint(riv_vflx(i,j)/10)
      dv(i,j) = riv_vol(iriver)*(riv_vflx(i,j) - 10*iriver)
    enddo
  end subroutine offline_river_du  !]

!----------------------------------------------------------------------
  subroutine offline_set_depth  ![
    ! set_depth on the zeta(knew) slot without its halo exchange of z_w, z_r
    ! and Hz.  Under PARALLEL_IO set_depth_tile computes the geometry on the
    ! extended bounds (interior plus the halo), and every zeta the offline
    ! driver puts in a slot has valid halos (set_frc_data exchanges the read
    ! surface, offline_zeta_new exchanges the diagnosed one, zeta_carry is a
    ! copy with halos), so the halo values computed here are the same numbers
    ! the exchange would bring from the neighbour.
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use set_depth_mod, only: set_depth_tile
    implicit none
    integer(kind=4), save :: tile = 0
# include "compute_tile_bounds.h"
    call set_depth_tile( istr,iend,jstr,jend, zeta_exchanged=.true. )
  end subroutine offline_set_depth  !]

!----------------------------------------------------------------------
  subroutine offline_flx( tile, du, dv, fu, fv )  ![
    ! FlxU, FlxV (or fu, fv when given: both or neither) from the velocity in slot nrhs
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    implicit none
    integer(kind=4) :: tile
    real(kind=8)    :: du(GLOBAL_2D_ARRAY), dv(GLOBAL_2D_ARRAY)
    real(kind=8), optional :: fu(GLOBAL_2D_ARRAY,nz), fv(GLOBAL_2D_ARRAY,nz)
# include "compute_tile_bounds.h"
    if (present(fu)) then
      call offline_flx_tile( istr,iend,jstr,jend, du, dv, fu, fv )
    else
      call offline_flx_tile( istr,iend,jstr,jend, du, dv, flxu, flxv )
    endif
  end subroutine offline_flx  !]

  subroutine offline_flx_tile( istr,iend,jstr,jend, du, dv, FlxU, FlxV )  ![

    ! The layer mass fluxes of this stage: FlxU,FlxV from the velocity in slot
    ! nrhs on the current Hz (what set_HUV computes), then the barotropic/
    ! baroclinic mismatch removed so their vertical sums equal the target
    ! barotropic fluxes du,dv.  Same correction form as set_HUV1 / step3d_uv2 --
    ! distribute the mismatch in proportion to layer thickness.  This is what
    ! makes the column budget (*) exact.  One pass per face and one halo
    ! exchange (set_HUV's own exchange and its Hz_u/Hz_v, which nothing
    ! offline reads, are not needed).

    use param, only: ieast, iwest, jnorth, jsouth, np_xi, np_eta
    use dimensions, only: inode, jnode
    use grid, only: dn_u, dm_v
    use ocean_vars, only: hz, u, v
    use scalars, only: nrhs
    use roms_mpi, only: exchange_xxx
    implicit none
    integer(kind=4) :: istr,iend,jstr,jend, i,j,k
    real(kind=8)    :: du(GLOBAL_2D_ARRAY), dv(GLOBAL_2D_ARRAY)
    real(kind=8)    :: FlxU(GLOBAL_2D_ARRAY,nz), FlxV(GLOBAL_2D_ARRAY,nz)   ! the module's, or other targets
    real(kind=8)    :: hsum, fsum, corr
# include "compute_auxiliary_bounds.h"

    ! set_HUV's loops (same order and expressions, so the same FlxU,FlxV);
    ! the correction below then runs as offline_flx_fix did before.
    do k=1,nz
      do j=jstrR,jendR
        do i=istr,iendR
          FlxU(i,j,k)=0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)&
          &*( u(i,j,k,nrhs))
        enddo
      enddo
      do j=jstr,jendR
        do i=istrR,iendR
          FlxV(i,j,k)=0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*dm_v(i,j)&
          &*( v(i,j,k,nrhs))
        enddo
      enddo
    enddo

    do j = jstrR,jendR
      do i = istr,iendR
        hsum = 0._8 ; fsum = 0._8
        do k = 1,nz
          hsum = hsum + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)
          fsum = fsum + FlxU(i,j,k)
        enddo
        if (hsum > 0._8) then
          corr = (fsum - du(i,j))/hsum
          do k = 1,nz
            FlxU(i,j,k) = FlxU(i,j,k)&
            &- corr*0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)
          enddo
        endif
      enddo
    enddo

    do j = jstr,jendR
      do i = istrR,iendR
        hsum = 0._8 ; fsum = 0._8
        do k = 1,nz
          hsum = hsum + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*dm_v(i,j)
          fsum = fsum + FlxV(i,j,k)
        enddo
        if (hsum > 0._8) then
          corr = (fsum - dv(i,j))/hsum
          do k = 1,nz
            FlxV(i,j,k) = FlxV(i,j,k)&
            &- corr*0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*dm_v(i,j)
          enddo
        endif
      enddo
    enddo

    call exchange_xxx(FlxU,FlxV)

  end subroutine offline_flx_tile  !]

!----------------------------------------------------------------------
  subroutine offline_zeta_new( tile )  ![
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use error_handling_mod, only: error_log
    implicit none
    integer(kind=4) :: tile
# include "compute_tile_bounds.h"
    call offline_zeta_new_tile( istr,iend,jstr,jend )
    call error_log%abort_check()   ! every rank, every step: a column the tile routine found dry stops the run
  end subroutine offline_zeta_new  !]

  subroutine offline_zeta_new_tile( istr,iend,jstr,jend )  ![

    ! Impose the column budget (*): advance the free surface with the divergence
    ! of the half-step barotropic flux and the freshwater flux P - E, and store
    ! it in zeta(:,:,knp1).  The surface it starts from is zeta(:,:,kn): the
    ! saved one ('diagnose'), or the one carried from the previous step ('carry';
    ! see the module header).
    !
    ! The half-step flux is the trapezoidal mean of the two read levels, which is
    ! the flux the corrector (step3d_t) uses -- so this is the update that makes
    ! the thickness budget close over the full dt.
    !
    ! A wet column whose new surface leaves it less than dry_fraction of its depth
    ! (h + zeta <= dry_fraction*h, a NaN too) stops the run (offline_zeta_new's
    ! abort_check), before the tracer step uses that thickness. The budgets would
    ! still close, but the step divides what it moved through the column by the
    ! new thickness, so the tracers there, and wherever the flow carries them, grow
    ! by the ratio of the old thickness to the new one; an emptied column (zero or
    ! negative thickness) has no meaning at all.

    use param, only: ieast, iwest, jnorth, jsouth, np_xi, np_eta, iSW_corn, jSW_corn
    use dimensions, only: inode, jnode
    use error_handling_mod, only: error_log
    use grid, only: pm, pn, h
    use grid, only: rmask
    use ocean_vars, only: zeta
    use roms_mpi, only: exchange_xxx
    use scalars, only: dt, iic
    use surf_flux, only: swflx
    implicit none
    integer(kind=4) :: istr,iend,jstr,jend, i,j
    integer(kind=4) :: ndry, idry, jdry
    character(len=400) :: msg
    character(len=:), allocatable :: remedy
# include "compute_auxiliary_bounds.h"

    ! swflx is the n+1/2 P - E (zero without offline_bulk_frc or offline_read_swflx) that the
    ! corrector's omega adds to the top of the column, as step2d does online
    ndry = 0 ; idry = 0 ; jdry = 0
    do j = jstr,jend
      do i = istr,iend
        zeta_dia(i,j) = zeta(i,j,kn)&
        &- dt*pm(i,j)*pn(i,j)*( du_h(i+1,j)-du_h(i,j)&
        &                      +dv_h(i,j+1)-dv_h(i,j) )&
        &+ dt*swflx(i,j)

        ! optional weak pull toward the saved surface: bounded drift at the cost
        ! of a controlled continuity residual
        if (offline_relax_zeta > 0._8) then
          zeta_dia(i,j) = zeta_dia(i,j)&
          &+ dt*offline_relax_zeta*( zeta_read(i,j) - zeta_dia(i,j) )
        endif

        zeta_dia(i,j) = zeta_dia(i,j)*rmask(i,j)
        zeta(i,j,knp1) = zeta_dia(i,j)

        if (rmask(i,j) > 0._8 .and. .not. h(i,j) + zeta_dia(i,j) > dry_fraction*h(i,j)) then   ! also a NaN surface
          ndry = ndry + 1
          if (ndry == 1) then ; idry = i ; jdry = j ; endif
        endif
      enddo
    enddo

    if (ndry > 0) then   ! one entry per rank: the first such column, and how many
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,F0.2,A,ES10.3,A,I0,A)') 'offline: at step ', iic,&
      &  ', the free surface left a column with less than ', nint(100*dry_fraction), ' % of its depth as water at i = ',&
      &  iSW_corn+idry, ', j = ', jSW_corn+jdry, ' (ROMS interior indices, the 0-based rho index of the grid file; h = ',&
      &  h(idry,jdry), ' m, h + zeta = ', h(idry,jdry)+zeta_dia(idry,jdry), ' m), and ', ndry-1, ' more column(s) of this rank'
      if (offline_zeta_mode /= 'carry') then
        remedy = 'One step moved the surface that far: lower dt'
      elseif (offline_flux_cor) then
        remedy = 'The carried surface drifted from the saved one: check the correction file, '//&
        &        'use offline_relax_zeta, or save the physics more often'
      else
        remedy = 'The carried surface drifted from the saved one: use offline_flux_cor (Tools-Roms/flux_cor) '//&
        &        'or offline_relax_zeta, or save the physics more often'
      endif
      call error_log%raise_from_rank( context='offline_step_mod/offline_zeta_new', info=trim(msg)//'. '//remedy )
    endif

    call exchange_xxx(zeta(:,:,knp1))

  end subroutine offline_zeta_new_tile  !]

!----------------------------------------------------------------------
  subroutine column_thickness( hsum )  ![
    ! Column thickness sum_k Hz of the geometry Hz currently holds, interior points
    use ocean_vars, only: hz
    use dimensions, only: nx, ny
    implicit none
    real(kind=8), intent(out) :: hsum(nx,ny)
    integer(kind=4) :: i, j, k
    hsum = 0._8
    do k=1,nz
      do j=1,ny
        do i=1,nx
          hsum(i,j) = hsum(i,j) + Hz(i,j,k)
        enddo
      enddo
    enddo
  end subroutine column_thickness  !]

!----------------------------------------------------------------------
  subroutine local_inventory( itime, inv )  ![
    ! Domain inventory of every non-T/S tracer on this rank,
    ! sum t*Hz/(pm*pn) over wet interior cells, with Hz the geometry of the
    ! time level of t(:,:,:,itime,:).
    use tracers, only: t, iTandS
    use ocean_vars, only: hz
    use dimensions, only: nx, ny
    implicit none
    integer(kind=4), intent(in)  :: itime
    real(kind=8),    intent(out) :: inv(nt)
    integer(kind=4) :: i, j, k, itrc
    real(kind=8)    :: acc
    inv = 0._8
    do itrc=iTandS+1,nt
      acc = 0._8
      do k=1,nz
        do j=1,ny
          do i=1,nx
            acc = acc + t(i,j,k,itime,itrc)*Hz(i,j,k)*area(i,j)
          enddo
        enddo
      enddo
      inv(itrc) = acc
    enddo
  end subroutine local_inventory  !]

!----------------------------------------------------------------------
  subroutine diag_start( itime )  ![
    ! Initial volume and inventory, with the first step's start-of-step state
    use dimensions, only: nx, ny
    use mpi_f08, only: mpi_allreduce, mpi_in_place, mpi_sum, mpi_double_precision
    implicit none
    integer(kind=4), intent(in) :: itime
    real(kind=8) :: buf(nt+1)
    integer(kind=4) :: ierr, i, j

    call local_inventory( itime, inv0 )
    buf(1:nt) = inv0
    buf(nt+1) = 0._8
    do j=1,ny
      do i=1,nx
        buf(nt+1) = buf(nt+1) + hsum_n(i,j)*area(i,j)
      enddo
    enddo
    call MPI_Allreduce(MPI_IN_PLACE, buf, nt+1, MPI_DOUBLE_PRECISION, MPI_SUM,&
    &                  ocean_grid_comm, ierr)
    inv0 = buf(1:nt)
    vol0 = buf(nt+1)
    diag_started = .true.
  end subroutine diag_start  !]

!----------------------------------------------------------------------
  subroutine diag_step_geometry  ![
    ! Column-volume-budget residual and diagnosed-minus-saved free surface of
    ! this step, and the volume that crossed the domain edges and river faces
    ! and that P - E added (swflx, the n+1/2 value omega used).
    ! Hz holds the geometry at n+1 (diagnosed zeta); hsum_n the one at n.
    use dimensions, only: nx, ny
    use grid, only: pm, pn, rmask
    use ocean_vars, only: hz
    use offline_diag_mod, only: nfu, nfv, fu_i, fu_j, fu_s, fv_i, fv_j, fv_s
    use scalars, only: dt
    use surf_flux, only: swflx
    implicit none
    integer(kind=4) :: i, j, k, iface
    real(kind=8)    :: hsum, res, zd, acc, pe

    pe = 0._8
    do j=1,ny
      do i=1,nx
        if (rmask(i,j) > 0._8) then
          pe = pe + swflx(i,j)*area(i,j)
          hsum = 0._8
          do k=1,nz
            hsum = hsum + Hz(i,j,k)
          enddo
          res = (hsum - hsum_n(i,j))/dt + pm(i,j)*pn(i,j)*(&
          &  du_h(i+1,j)-du_h(i,j)+dv_h(i,j+1)-dv_h(i,j) ) - swflx(i,j)
          colres_run = max(colres_run, abs(res))
          zd = zeta_dia(i,j) - zeta_read(i,j)
          zdmax_run = max(zdmax_run, abs(zd))
          zd2_sum = zd2_sum + zd*zd
          zd_cnt = zd_cnt + 1._8
        endif
      enddo
    enddo

    acc = 0._8
    do iface=1,nfu
      acc = acc + fu_s(iface)*du_h(fu_i(iface),fu_j(iface))
    enddo
    do iface=1,nfv
      acc = acc + fv_s(iface)*dv_h(fv_i(iface),fv_j(iface))
    enddo
    cum_vflux = cum_vflux + dt*acc
    cum_pe    = cum_pe    + dt*pe

  end subroutine diag_step_geometry  !]

!----------------------------------------------------------------------
  subroutine diag_step_fluxes  ![
    ! Surface flux, CDR gas exchange and CDR release this step will apply to
    ! each tracer (from stflx and the release arrays, just before step3d_t).
    use tracers, only: iTandS, cdr_gas_flx
    use surf_flux, only: stflx
    use cdr_frc, only: cdr_source, cdr_nprf, cdr_icdr, cdr_prf, cdr_flx
    use dimensions, only: nx, ny
    use scalars, only: dt
    implicit none
    integer(kind=4) :: i, j, k, itrc, cidx, icdr
    real(kind=8)    :: s, g

    do itrc=iTandS+1,nt
      s = 0._8 ; g = 0._8
      do j=1,ny
        do i=1,nx
          s = s + stflx(i,j,itrc)*area(i,j)
          if (cdr_lite_on) g = g + cdr_gas_flx(i,j,itrc)*area(i,j)   ! allocated with CDR-LiTE tracers only
        enddo
      enddo
      cum_surf(itrc) = cum_surf(itrc) + dt*s
      cum_gas (itrc) = cum_gas (itrc) + dt*g
      if (cdr_source) then
        ! the release step3d_t adds: dt*pm*pn*cdr_prf*cdr_flx to t*Hz, i.e.
        ! dt*cdr_prf*cdr_flx to the inventory
        do cidx=1,cdr_nprf
          icdr = cdr_icdr(cidx)
          if (icdr == 0) cycle
          do k=1,nz
            cum_src(itrc) = cum_src(itrc) + dt*cdr_prf(cidx,itrc,k)*cdr_flx(icdr,itrc)
          enddo
        enddo
      endif
    enddo

  end subroutine diag_step_fluxes  !]

!----------------------------------------------------------------------
  subroutine diag_print  ![
    ! Reduce the sums and print the OFF-VOL and OFF-INV lines (rank 0).
    use tracers, only: t_vname, iTandS
    use scalars, only: iic, tdays
    use mpi_f08, only: mpi_allreduce, mpi_in_place, mpi_sum, mpi_max,&
    &                  mpi_double_precision
    implicit none
    real(kind=8) :: sbuf(5*nt+5), mbuf(2)
    real(kind=8) :: vol, vres, scale, resid
    integer(kind=4) :: ierr, itrc, nsum

    ! inventory now: t(nnew) on the geometry of n+1 (Hz currently holds it)
    call local_inventory( nnew_slot(), sbuf(1:nt) )
    sbuf(nt+1:2*nt)   = cum_surf
    sbuf(2*nt+1:3*nt) = cum_gas
    sbuf(3*nt+1:4*nt) = cum_bry
    sbuf(4*nt+1:5*nt) = cum_src
    nsum = 5*nt
    sbuf(nsum+1) = cum_vflux
    sbuf(nsum+2) = zd2_sum
    sbuf(nsum+3) = zd_cnt
    sbuf(nsum+4) = current_volume()
    sbuf(nsum+5) = cum_pe
    mbuf(1) = colres_run
    mbuf(2) = zdmax_run
    call MPI_Allreduce(MPI_IN_PLACE, sbuf, nsum+5, MPI_DOUBLE_PRECISION, MPI_SUM,&
    &                  ocean_grid_comm, ierr)
    call MPI_Allreduce(MPI_IN_PLACE, mbuf, 2, MPI_DOUBLE_PRECISION, MPI_MAX,&
    &                  ocean_grid_comm, ierr)

    if (mynode == 0) then
      vol  = sbuf(nsum+4)
      vres = vol - vol0 - sbuf(nsum+1) - sbuf(nsum+5)
      write(*,'(A,I8,A,F12.5,A,ES13.6,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3,A,ES13.6)')&
      &'OFF-VOL iic=', iic, ' tdays=', tdays, ' vol=', vol,&
      &' vol_resid=', vres, ' colres_max=', mbuf(1), ' zeta_dmax=', mbuf(2),&
      &' zeta_drms=', sqrt(sbuf(nsum+2)/max(sbuf(nsum+3),1._8)),&
      &' pe_vol=', sbuf(nsum+5)
      do itrc=iTandS+1,nt
        resid = sbuf(itrc) - inv0(itrc) - ( sbuf(nt+itrc) + sbuf(3*nt+itrc) + sbuf(4*nt+itrc) )
        scale = max( abs(sbuf(itrc)), abs(inv0(itrc)), abs(sbuf(nt+itrc)),&
        &            abs(sbuf(3*nt+itrc)), abs(sbuf(4*nt+itrc)) )
        write(*,'(A,I8,A,F12.5,A,A,A,ES20.12,A,ES20.12,A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6,A,ES11.3,A,ES11.3)')&
        &'OFF-INV iic=', iic, ' tdays=', tdays, ' trc=', trim(t_vname(itrc)),&
        &' inv=', sbuf(itrc), ' inv0=', inv0(itrc),&
        &' surf=', sbuf(nt+itrc), ' gas=', sbuf(2*nt+itrc),&
        &' bry=', sbuf(3*nt+itrc), ' src=', sbuf(4*nt+itrc),&
        &' resid=', resid, ' rel=', resid/max(scale,tiny(1._8))
      enddo
    endif

    colres_run = 0._8 ; zdmax_run = 0._8 ; zd2_sum = 0._8 ; zd_cnt = 0._8

  contains
    integer(kind=4) function nnew_slot()
      use scalars, only: nnew
      nnew_slot = nnew
    end function nnew_slot
    real(kind=8) function current_volume()
      use dimensions, only: nx, ny
      use ocean_vars, only: hz
      integer(kind=4) :: i, j, k
      current_volume = 0._8
      do k=1,nz
        do j=1,ny
          do i=1,nx
            current_volume = current_volume + Hz(i,j,k)*area(i,j)
          enddo
        enddo
      enddo
    end function current_volume
  end subroutine diag_print  !]

!----------------------------------------------------------------------
  subroutine offline_set_bulk  ![
    ! set_bulk_frc on this rank's whole domain: P - E (swflx) and the wind; the
    ! rest of what it sets (momentum and heat fluxes) is not used offline.
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use bulk_frc, only: set_bulk_frc
    implicit none
    integer(kind=4), save :: tile = 0
# include "compute_tile_bounds.h"
    call set_bulk_frc(istr,iend,jstr,jend)
  end subroutine offline_set_bulk  !]

!----------------------------------------------------------------------
  subroutine roms_step_offline  ![

    use scalars, only:&
    &dt, iic, knew, nnew, nrhs, nstp, ntstart, ntimes, ninfo, sec2day,&
    &start_time, tdays, time, diff_on
    use roms_read_write, only: frc_time, frc_restart_exact
    use ocean_vars, only: zeta, u, v
    use offline_frc, only: set_offline_frc, set_offline_swflx, read_temp, set_offline_flux_cor, sst_frc,&
    &                      set_offline_step_pred, set_offline_step_corr
    use offline_diag_mod, only: bflx
    use boundary, only: set_bry_all
    use omega_mod, only: omega
    use pre_step3d_mod, only: pre_step3d, pre_step3d_box
    use step3d_t_mod, only: step3d_t, step3d_t_box
    use timers, only: reg_tic, reg_toc, rg_pre_step3d, rg_step3d_t, rg_t3dmix
    use river_frc, only: river_source, set_river_frc
    use tracers, only: set_surf_tracer_flx, iTandS, t
    use param, only: itemp
    use t3dmix_mod, only: t3dmix => t3dmix_s
    use cdr_frc, only: set_cdr_frc, cdr_source
    use upscale_output, only: wrt_upscale, do_upscale
    use bulk_frc, only: set_wind_frc
    use surf_flux, only: set_carbonate_sensitivity, bulk_frc_on
    implicit none
    integer(kind=4) :: k, nstep
    logical :: first, do_log, reuse, carried

    time  = start_time + dt*float(iic-ntstart)
    tdays = time*sec2day

    first = (iic == ntstart)
    nstep = iic - ntstart + 1
    do_log = offline_diagnostics .and. (mod(nstep,max(ninfo,1)) == 0 .or. nstep == ntimes)

    nstp = 1+mod(iic-ntstart,2)
    nrhs = nstp ; nnew = 3

    kn   = nstp        ! slot holding the read level n
    knp1 = 3-nstp      ! slot holding the read level n+1

    !=== read the saved physics at n and at n+1 ==========================
    ! set_frc_data derives its target time from frc_time and tdays:
    !   'current' -> tdays,  '1/2 fwd' -> tdays+dt/2,  'forward' -> tdays+dt
    ! n is read at 'current' with tdays at n; n+1 at 'current' with tdays set
    ! to n+1 just for that read (never 'forward' on top of an advanced tdays,
    ! which asks for n+2*dt and skips a record of the two-record buffer).

    reuse = offline_reuse_physics .and. .not.first
    frc_time = 'current'
    if (reuse) then
      ! the previous step's n+1 is this step's n: slot kn still holds its read
      ! u, v (and ubar, vbar) and SST (nothing offline overwrites them, see the
      ! header), the saved surface is in zeta_read, and its barotropic flux in
      ! du_p, dv_p (before the river override)
      zeta(:,:,kn) = zeta_read(:,:)
      du_n(:,:) = du_p(:,:)
      dv_n(:,:) = dv_p(:,:)
    else
      call set_offline_frc( kn, first ) ! zeta(kn), ubar/vbar(kn), u/v(nstp), T; AKs on the first step only
    endif
    if (river_source) call set_river_frc     ! river volume and tracers at n
    if (read_temp) sst_n(:,:) = sst_frc(:,:,1,kn)
    ! P - E at n for the predictor's omega: needs the SST and the surface
    ! current at n, read just above.  set_bulk_frc takes the SST from
    ! t(:,:,nz,nrhs,itemp), where nrhs = kn: put the read SST there for the call
    ! and the start-up temperature back after it
    if (offline_bulk_frc) then
      if (read_temp) then
        sst_keep(:,:) = t(:,:,nz,kn,itemp)
        t(:,:,nz,kn,itemp) = sst_n(:,:)
      endif
      call offline_set_bulk
      if (read_temp) t(:,:,nz,kn,itemp) = sst_keep(:,:)
    endif
    if (offline_read_swflx) call set_offline_swflx    ! the saved P - E at n, frc_time = 'current'

    ! n+1, at the tdays the next step computes for its read at n (not 'forward',
    ! tdays + dt*sec2day, which rounds apart from it): so the physics reused at n
    ! (offline_reuse_physics) is bit for bit what a restarted run reads there
    tdays = (start_time + dt*float(iic+1-ntstart))*sec2day
    frc_time = 'current'
    if (offline_substeps) call substep_save_ak_n   ! AKs at n, which the sub-steps interpolate from
    call set_offline_frc( knp1, .true. ) ! zeta(knp1), ubar/vbar(knp1), u/v(3-nstp), AKs, T
    tdays = time*sec2day

    zeta_read(:,:) = zeta(:,:,knp1)  ! keep the saved surface as the reference

    if (read_temp) then
      sst_np1(:,:) = sst_frc(:,:,1,knp1)    ! SST at n+1/2 (with sst_n) for the piston velocity and evaporation
    endif

    ! tracer lateral boundary values for the predictor -- see the header note.
    frc_time = '1/2 fwd'
    call set_bry_all
    call start_skip_check( .false. )   ! the river values (and, once, the boundary files) the predictor reads;
                                       ! finish_skip_check completes it before pre_step3d, the work between overlaps it

    !=== recover the barotropic fluxes, each on its own geometry ==========
    ! Order matters: DU(n+1) must be recovered from the READ zeta(n+1), before
    ! the diagnosed surface overwrites that slot.

    knew = knp1
    call offline_set_depth                     ! Hz from read zeta(n+1)
    call offline_bar_flux( 0, knp1, du_p, dv_p )

    knew = kn
    if (reuse) then
      ! Hz of the saved zeta(n) is needed only as the tracers' geometry
      ! ('diagnose', 'read'); in 'carry' it is set from zeta_carry below
      if (offline_zeta_mode /= 'carry') call offline_set_depth
    else
      call offline_set_depth                   ! Hz from read zeta(n)
      call offline_bar_flux( 0, kn,   du_n, dv_n )
    endif
    call offline_river_du( du_n, dv_n )        ! river data at n, read above

    du_h(:,:) = 0.5_8*( du_n(:,:) + du_p(:,:) )
    dv_h(:,:) = 0.5_8*( dv_n(:,:) + dv_p(:,:) )

    ! flux correction of this step (n+1/2), also for the predictor's flux
    if (offline_flux_cor) then
      call set_offline_flux_cor( du_cor, dv_cor )
      du_n(:,:) = du_n(:,:) + du_cor(:,:)
      dv_n(:,:) = dv_n(:,:) + dv_cor(:,:)
    endif

    ! Geometry of the predictor and of the t*Hz mass conversion: the saved
    ! zeta(n), or the surface the previous step ended on ('carry').  The first
    ! step has no previous step, unless it restarts an interrupted run, whose
    ! carried surface is in the restart file (init_offline_step put it in
    ! zeta_carry).
    carried = .not.first .or. restart_exact
    if (offline_zeta_mode == 'carry' .and. carried) then
      zeta(:,:,kn) = zeta_carry(:,:)
      call offline_set_depth                   ! knew is still kn
    endif

    if (offline_diagnostics) then
      call column_thickness( hsum_n )          ! thickness at n, the tracers' geometry
      if (first) call diag_start( kn )         ! initial inventory of the IC
    endif

    !=== predictor: fluxes at n, geometry already Hz(n) ==================
    if (offline_substeps) call substep_save_hz_n   ! Hz(n), which the sub-steps interpolate from
    if (offline_read_step_fields) then
      call set_offline_step_pred     ! the online predictor's FlxU, FlxV and AKs (nothing below changes them)
    else
      call offline_flx( 0, du_n, dv_n ) ! FlxU,FlxV from u(nrhs=nstp), Hz(n)
    endif
    if (offline_substeps) call substep_save_flx_n    ! FlxU, FlxV at n, which the sub-steps interpolate from
    call omega                       ! We,Wi at n

    call finish_skip_check           ! decided before the predictor reads the stepped tracers
    call reg_tic(rg_pre_step3d)
    call pre_step3d(0)               ! -> t(:,:,:,3,:) at n+1/2
    call reg_toc(rg_pre_step3d)

    !=== corrector ======================================================
    ! tracer lateral boundary values for the corrector -- see the header note.
    frc_time = 'forward'
    call set_bry_all

    nrhs = 3 ; nnew = 3-nstp

    ! Half-step velocity into slot 3, which offline_flx reads via nrhs: the
    ! two read levels, untouched by pre_step3d offline (see the header note).
    do k = 1,nz
      u(:,:,k,3) = 0.5_8*( u(:,:,k,nstp) + u(:,:,k,knp1) )
      v(:,:,k,3) = 0.5_8*( v(:,:,k,nstp) + v(:,:,k,knp1) )
    enddo
    ! and the SST of the half step, which the piston velocity and the
    ! evaporation read at t(:,:,nz,nrhs=3,itemp)
    if (read_temp) t(:,:,nz,3,itemp) = 0.5_8*( sst_n(:,:) + sst_np1(:,:) )

    !=== forcing at n+1/2, as the second set_forces call of roms_step =======
    ! tdays is at n here, so '1/2 fwd' is n+1/2.  The P - E of the corrector's
    ! omega, the rivers, the CDR release and the surface tracer flux all use it.
    frc_time = '1/2 fwd'
    if (river_source) then
      call set_river_frc
      call offline_river_du( du_h, dv_h )              ! river volume flux at n+1/2
    endif
    if (offline_flux_cor) then                         ! zero at river faces
      du_h(:,:) = du_h(:,:) + du_cor(:,:)
      dv_h(:,:) = dv_h(:,:) + dv_cor(:,:)
    endif
    if (cdr_source) call set_cdr_frc
    if (offline_bulk_frc) call offline_set_bulk       ! P - E and the wind
    if (offline_read_swflx) call set_offline_swflx    ! the saved P - E at n+1/2
    ! the wind alone, for the piston velocity (without bulk forcing k_gas = 0, as online)
    if (cdr_lite_on .and. bulk_frc_on .and. .not.offline_bulk_frc) call set_wind_frc
    if (cdr_lite_on) call set_carbonate_sensitivity   ! beta (ddic_dco2), eta (ddic_dalk)
    if (nt > iTandS) call set_surf_tracer_flx   ! k_gas, then the dDIC sink into stflx
    call start_skip_check( .true. )   ! the river values, CDR release and stflx the corrector reads (all final);
                                      ! finish_skip_check completes it before step3d_t, the free surface, depth and omega overlap it

    ! The first step after an exact restart has made its initial forcing reads
    ! (see frc_restart_exact in roms_read_write), as in roms_step; later first
    ! reads follow the normal rule.  The step makes no forcing read after this.
    frc_restart_exact = .false.

    if (offline_read_step_fields) then
      ! the online corrector's FlxU, FlxV and AKs; their column sums are the barotropic flux
      ! of the budget (*) (they hold the rivers, which replace the override above)
      call set_offline_step_corr
      du_h(:,:) = sum( FlxU(:,:,1:nz), dim=3 )
      dv_h(:,:) = sum( FlxV(:,:,1:nz), dim=3 )
    endif

    if (offline_zeta_mode == 'read') then
      zeta_dia(:,:) = zeta_read(:,:) ! 'read': geometry from file, (*) broken
    else
      call offline_zeta_new( 0 )     ! zeta(knp1) <- budget (*)
    endif
    zeta_carry(:,:) = zeta(:,:,knp1) ! with its halos, for the next step ('carry')

    knew = knp1
    call offline_set_depth           ! Hz at n+1

    if (.not. offline_read_step_fields) then
      call offline_flx( 0, du_h, dv_h ) ! FlxU,FlxV from the half-step velocity
    endif
    if (offline_substeps) call substep_zone_start   ! the zone search's reduction overlaps omega
    call omega                       ! We,Wi at n+1/2

    if (offline_diagnostics) then
      call diag_step_geometry
      call diag_step_fluxes
      bflx(:) = 0._8
    endif

    call finish_skip_check           ! decided before the corrector reads the stepped tracers
    call reg_tic(rg_step3d_t)        ! the sub-steps included
    if (offline_substeps) then       ! the zone of fast columns takes N sub-steps first (offline_substep_mod)
      call substep_zone
      if (substep_active()) call substep_set_flx_np1( flx_np1 )   ! the transports at n+1 for the sub-steps
      call substep_inner( pre_step3d_box, step3d_t_box )
    endif
    call step3d_t(0, tstep=iic)      ! -> t at n+1, incl. vertical diffusion
    if (offline_substeps) call substep_outer_finish   ! the zone cells take the sub-steps' end value
    call reg_toc(rg_step3d_t)

    call reg_tic(rg_t3dmix)
    if (diff_on) call t3dmix         ! horizontal diffusion, incl. the open-boundary sponge
    call reg_toc(rg_t3dmix)

    ! CDR-LiTE edge export, as in roms_step: after t3dmix, so the boundary rates hold this
    ! step's advective flux (step3d_t) plus its horizontal mixing flux (t3dmix), and before
    ! time advances (wrt_upscale labels the window with the start of the step)
    if (do_upscale) call wrt_upscale

    if (offline_diagnostics) then    ! advective (step3d_t) + diffusive (t3dmix) inflow
      cum_bry(:) = cum_bry(:) + dt*bflx(:)
    endif

    if (do_log) call diag_print

    time  = start_time + dt*float(iic-ntstart) + dt
    tdays = time*sec2day

  end subroutine roms_step_offline  !]

!----------------------------------------------------------------------
  subroutine flx_np1( fu, fv )  ![
    ! The transports at n+1 for the sub-steps (substep_set_flx_np1 calls it, on every rank): offline_flx
    ! on u(n+1) and Hz(n+1) into fu, fv, with the barotropic flux du_p, dv_p of n+1 (offline_bar_flux;
    ! nothing changes it before the corrector) plus this step's flux correction, which the transports
    ! at n and n+1/2 carry too
    use scalars, only: nrhs
    implicit none
    real(kind=8) :: fu(GLOBAL_2D_ARRAY,nz), fv(GLOBAL_2D_ARRAY,nz)
    real(kind=8), allocatable :: du_x(:,:), dv_x(:,:)
    integer(kind=4) :: nrhs_in
    nrhs_in = nrhs ; nrhs = knp1
    if (offline_flux_cor) then
      allocate( du_x(GLOBAL_2D_ARRAY), dv_x(GLOBAL_2D_ARRAY) )
      du_x(:,:) = du_p(:,:) + du_cor(:,:) ; dv_x(:,:) = dv_p(:,:) + dv_cor(:,:)
      call offline_flx( 0, du_x, dv_x, fu, fv )
    else
      call offline_flx( 0, du_p, dv_p, fu, fv )
    endif
    nrhs = nrhs_in
  end subroutine flx_np1  !]


end module offline_step_mod
