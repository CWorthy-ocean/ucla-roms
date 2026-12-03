module sl_adv_mod
  ! Swept-volume (flux-form semi-Lagrangian) advection of u, v, T and S on
  ! the IMEX step (imex_igw): faces whose 2-D Courant number c2d exceeds sl_c_lo
  ! blend the stock flux with the swept flux of swept_flux_mod, fully swept
  ! from sl_c_hi on. Namelist group SL_ADV_SETTINGS (absent: off).
  ! Documentation: docs/model_settings/swept_volume_advection.md.
  !
  ! Every step, from the state at its start: the blend weights, the
  ! per-level lists of hot faces, the sl_cmax check and the SL line
  ! (sl_adv_weights). Tracers: T, S and the
  ! passive tracers of the dynamics step take on hot faces the blend
  ! (1 - w) F_UP3(t*) + w F_swept(t~) of the stock corrector flux and the
  ! swept flux (Lin-Rood, sub-passes of V/m, swept_flux_mod) of the
  ! departure field t~, with the corrector transport FlxU of step3d_uv2 as
  ! the swept volume (constancy). Hot columns take their explicit vertical
  ! flux at the half-stepped pseudo-density level; omega's explicit budget
  ! (corrector stage) counts only the stock share (1 - w) of the horizontal
  ! outflow. For T and S, t~ = t^n + nu e^n + rho E, e^n the level-n wave
  ! increment (the advective form of the projected level-n transport acting
  ! on a reference T, S, sl_tref) and E = e^(n-1) + Gd/Hz the n-1 increment
  ! carried by the previous step's swept fluxes (Gd, content per area,
  ! carried in sl_gd and added at the arrival point with weight rho); the
  ! passive tracers' t~ is t^n. With imex_corr_adv = 1 the corrector's X
  ! gets the same change for b (sl_x_prep -> imex_igw advb_slrt).
  ! Momentum (u, v cells; sl_uv_*): a momentum face takes the larger weight
  ! of the two tracer faces it lies between; on hot faces the corrector's
  ! momentum flux is (1 - w) F_stock(u*) + w F_swept(u~)/dt with the swept
  ! volume dt (U^n + U*)/2; u~ = (I + F/2)(u^n + nu e^n + rho E) + (kappa -
  ! 1/2) F rho E (F the C-grid Coriolis over the step, kappa = 3/2, e^n
  ! the level-n PG increment, E the n-1 one carried by the previous step's
  ! swept fluxes in flux form, sl_eu/sl_ev, which join IMEX's pg_nm1); the
  ! points take the Coriolis term along the trajectory, (1 - wc) F u* + wc
  ! (F uw / 2 + (kappa - 1/2) F rho E) and wc F u^(n+1) / 2 by 3 fixed-point
  ! sweeps after the implicit vertical step; hot columns take their explicit
  ! vertical momentum flux at the half-stepped pseudo-density level with U3
  ! on hot interfaces, and the trajectory Coriolis as their only pointwise
  ! change (no V1/Hz factor: SL_CEILING.md); the barotropic
  ! forcing keeps the stock pointwise terms. The hot columns' pseudo-density
  ! is used only at levels with a hot face and a pseudo-volume above
  ! sl_v1min of the cell (u* elsewhere). The arrival half of the Coriolis
  ! term acts on u^(n+1) less the implicit-level PG, (theta_c + mu) pg_*.
  ! Predictor (sl_uv_pred, sl_t_pred; sl_pred): on fully swept faces the
  ! LF-AM3 predictor's Eulerian horizontal advection of u^n, v^n (and of the
  ! tracers) is blended, with a weight that grows from c2d = sl_c_hi, with
  ! a semi-Lagrangian value: the predictor's start field cf_stp q^n + cf_bak
  ! q^(n-1) at the departure point x - dtau U.
  !
  ! c2d of a face = |C_normal| + the mean |C_tangential| of the 4 neighbouring
  ! tangential faces, C = |u| dt / dx with the 2-point mean of pm (pn) at the
  ! face, land faces 0; weight w = smoothstep((c2d - sl_c_lo)/(sl_c_hi - sl_c_lo)).

#include "set_global_definitions.h"
  use open_boundary_mod, only: obc_west, obc_east, obc_south, obc_north,&
  &  ew_periodic, ns_periodic
  use numerics_settings_mod, only: adv_isoneutral, parabolic_splines, upstream_ts_land_curv, uv_cor
  implicit none
  private

  ! Namelist keys (group SL_ADV_SETTINGS)
  logical, public, protected :: sl_adv = .false.     ! swept-volume advection (needs imex_igw)
  real(kind=8), public, protected :: sl_c_lo = 0.6_8   ! c2d where the blend starts (weight 0)
  real(kind=8), public, protected :: sl_c_hi = 0.9_8   ! c2d from which faces are fully swept
  real(kind=8), public, protected :: sl_cmax = 8._8    ! stop when the largest c2d exceeds it (was 5)
  integer(kind=4), public, protected :: sl_diag = 0    ! 1: SL_DIAG line (shadow tracer constancy, budgets)
  ! imex_igw's imex_diag_level (read_nml_sl_adv; -1 not set): sl_diag = 1 from level 2 on; the lines
  ! without a switch of their own print from level 2 on (the SL line and SL_TRC from level 1 on)
  integer(kind=4) :: sl_dlev = -1
  ! sl_uv_vcol's two statistics blocks (dm_def, dm_v1) run at every diagnostics level: under
  ! "sl_diag > 0" the u closure's round-off depended on sl_diag (ifx -O3, fp-model fast); with this flag, which is
  ! never changed, every level gets sl_diag 1's results bit for bit. Not a parameter, so the tests stay compiled
  integer(kind=4) :: sl_vstat = 1
  ! momentum swept volumes: 1 = dt (U^n + U*)/2 with the closure of the cells' volume budget; 2 = dt U* (the
  ! transport the rho cells' volumes are stepped with), no closure
  integer(kind=4), public, protected :: sl_mvol = 1
  ! with sl_mvol = 1: the closure term X def of a hot momentum cell uses def clipped to +-sl_defmax (<= 0: no limit)
  real(kind=8), public, protected :: sl_defmax = 0._8
  ! T, S and the key's X take at least two sub-passes on a level where a face that stays swept has c2d above
  ! sl_c2pass (<= 0: off). A single pass at c2d 0.8-1 keeps most of a 2-dx pattern; two passes damp it
  ! (STAGE3.md 22: it removed a one-level T checkerboard next to an open edge)
  real(kind=8), public, protected :: sl_c2pass = 0.8_8
  ! the predictor's horizontal advection on fully swept faces: 0 = the stock Eulerian flux of u^n, t^n
  ! everywhere; 1 = semi-Lagrangian for u, v (the LF-AM3 start field at the departure point); 2 = for u, v and
  ! the tracers of the dynamics step. The stock predictor amplifies grid-scale velocity 1.2 to 2.2 times at
  ! c2d 2 (a sign-flipping mode of u* that stopped a Gulf of Mexico nest at 1800 s).
  integer(kind=4), public, protected :: sl_pred = 2
  ! sl_filt = 1: at the end of the step (main, after step3d_t and t3dmix, before rho_eos(nnew)) two
  ! explicit passes of q <- q - Lk(Lk q) on u, v, T and S, Lw = div(w grad) in flux form with SL's face weights w of
  ! the step (sl_wu, sl_wv; momentum: mwux .. mwvy), so it acts only across hot faces, and Lk the operator Lw with
  ! every face's conductance times sqrt(k_f) (symmetric, flux form); land and physical-edge faces closed; u, v keep
  ! their depth integrals (sl_filter). (law 2) the per-step
  ! coefficient of a face is
  !     k_f = min(sl_filt_kmax, sl_filt_beta max(0, c_f - sl_filt_cstar)),  c_f = sl_filt_uref dt / dx_f
  ! (dx_f the face's own spacing across it, from pm, pn; momentum faces take the larger of the two tracer faces whose
  ! weights make theirs, as mwux .. mwvy do): uniform on a uniform grid and constant in time, i.e. a law in dt and dx
  ! only: nu4_f = 2 k_f dx^4 / dt = 2 beta (uref dx^3 - cstar dx^4 / dt) above dt* = cstar dx/uref, 0 below.
  ! sl_filt_uref: the speed of the flow whose swept step needs F (1.512 m/s on our steepest test domain).
  integer(kind=4), public, protected :: sl_filt = 1
  real(kind=8), public, protected :: sl_filt_uref = 1.512_8
  real(kind=8), public, protected :: sl_filt_beta = 0.058_8
  real(kind=8), public, protected :: sl_filt_cstar = 2.18_8
  real(kind=8), public, protected :: sl_filt_kmax = 1._8/32._8
  ! sl_edge_fix = 1: the vertical carry of e^n in sl_vflux (the T, S carry Gd of the next step) takes
  ! its pseudo-density (Hz^n e^n + Gd_h)/v1 only where its pseudo-volume v1 = Hz^n - dt pm pn div(w F) is at least
  ! sl_v1min of the cell, as the scheme's other pseudo-densities do; elsewhere v1 = Hz^n (the plain e^n + Gd_h/Hz^n).
  ! With partial weights (a stock inflow face, a swept outflow face) v1 can vanish (3e-5 Hz^n was seen in a test run).
  ! 0: unguarded (as before)
  integer(kind=4), public, protected :: sl_edge_fix = 1
  ! the near-degenerate fallback's upper constant (c2d above it: a flagged face goes back to
  ! stock); default 8 (the parameter it replaced was 3.5)
  real(kind=8), public, protected :: sl_ckeep_t = 8._8
  ! (diagnosis) sl_box = 1: a box dump (stream files slbox_r<rank>.bin in the run directory) of global
  ! columns sl_box_i +- sl_box_hw, sl_box_j +- sl_box_hw, levels sl_box_k0..sl_box_k1, steps sl_box_s0..sl_box_s1
  ! (format: int32 header 7341, step, fid, box 1, gi0, gi1, gj0, gj1, k0, k1, then float64 a(i,j,k))
  integer(kind=4), public, protected :: sl_box = 0, sl_box_i = 64, sl_box_j = 26, sl_box_hw = 8
  integer(kind=4), public, protected :: sl_box_k0 = 44, sl_box_k1 = 50, sl_box_s0 = 0, sl_box_s1 = 2000000000
  ! sl_tmix_dcap: the explicit lateral tracer mixing t3dmix (TS_DIF2; the sponge's v_sponge_trc band, which
  ! reaches diffusion numbers diff2 dt max(pm, pn)^2 of 0.19-0.24 at the open edges at long steps) with each step's
  ! largest diffusion number held at or below sl_tmix_dcap (> 0; 0 = off, as before): n = ceiling(dn_max /
  ! sl_tmix_dcap) passes of t3dmix with dt/n, each from the previous pass's tracers (exchanged), so the step's
  ! diffusion is the requested one without the forward step's overshoot (needs t3dmix to mix t^n+1 in place, IMEX
  ! imex_mix_split = 2; otherwise one pass).
  ! dn_max is the global largest diff2 dt max(pm, pn)^2 over the wet cells and tracers (set once). Flux form
  ! (content kept, a uniform field stays uniform). With sl_diag > 0 an SL_TMIX line per step.
  real(kind=8), public, protected :: sl_tmix_dcap = 0.1_8
  ! sl_cor_mask = 1: sl_uv_cor multiplies its working copies sl_zu, sl_zv of u, v(nnew)/Hz by umask, vmask, so the
  !   Coriolis averages coru, corv of the hot (wet) faces do not read the land faces' unmasked step3d_uv1 values
  !   (up to 1.08 m/s at a domain corner in a test run). 0: as before.
  ! With sl_diag > 0 an SL_VPASS line per step (sl_x_prep): fully swept cells (all four face weights 1) with the key's
  !   cz above 0.5, 1, 2, 4, the sum over those above 0.5 of ceil(cz / 0.5), the same sum on the busiest rank, hot
  !   columns, hot columns with such a cell; a cell's cz is the larger of its two interfaces'.
  integer(kind=4), public, protected :: sl_cor_mask = 1
  ! sl_msubmax: the most swept sub-passes a level may take (tracers or
  ! momentum); a level that needs more stops the run, naming the cell (sl_subpasses, sl_uv_prep_tile). Was a
  ! parameter (16); now a key of SL_ADV_SETTINGS, default 128, at least 1. What a correct count can reach: see the
  ! comment above sl_cstock.
  integer(kind=4), public, protected :: sl_msubmax = 128      ! the setting's value (was 16)
  namelist /SL_ADV_SETTINGS/ sl_msubmax
  ! sl_tfloor = 1: with the weights frozen (sl_ctr 11, which calls sl_ctr_guard in place of the second
  ! sl_cfallback) every level takes
  ! the floor sl_vfloor in the T, S call (sl_t_prep: sl_keept true before its sl_subpasses; the criterion and the
  ! sweeps of step3d_t), in place of 1e-3 on levels without a kept face. 0: off.
  integer(kind=4), public, protected :: sl_tfloor = 1
  namelist /SL_ADV_SETTINGS/ sl_tfloor
  ! sl_madv: the momentum's implicit vertical advection
  ! in advective form. In each tridiagonal of the momentum step (pre_step3d's u, v and step3d_uv1's u, v) row k's
  ! diagonal takes + E_k and its right-hand side + E_k u_ref,k, E_k = WC_k-1 - WC_k (WC the implicit vertical
  ! transport of the face column over the stage, WC_0 = WC_nz = 0), u_ref = u(nstp) in the predictor and u(nrhs) in
  ! the corrector (the level whose flux the explicit horizontal advection took). Every row then sums to Hz_f (plus
  ! the drag at k = 1): a depth-uniform acceleration has gain 1. 0: off (the old statements, untouched); 1: both
  ! stages. With sl_diag > 0 an SL_MADV line
  ! per step and stage where it is on (sl_madv_line).
  integer(kind=4), public, protected :: sl_madv = 1           ! the setting's value (was 0)
  namelist /SL_ADV_SETTINGS/ sl_madv
  namelist /SL_ADV_SETTINGS/ sl_cor_mask
  ! sl_ctr: the tracer step takes the transports of the
  ! corrector's solve (FlxU, FlxV, We, Wi as imex_advb_rhs and the X routine read them,
  ! kept after sl_ts_prep: sl_ctr_keep), the first sl_cfallback's weights (the second call is skipped; only its
  ! sl_cmax guard is kept: sl_ctr_guard), and adds the transport difference dF = F2 - F1 (final less kept) times
  ! centred face values of T* = t(nrhs) for every tracer (horizontal: sl_ctr_h after the horizontal fluxes; vertical:
  ! sl_ctr_v after the explicit vertical fluxes, before the implicit step, which runs with the kept Wi). The kept
  ! transports are swapped in around step3d_t and the final ones put back after it (sl_ctr_swap). Face values: the
  ! operator's (imex_bcoef: centred 4th-order cu, cv and the thickness-aware C4 interface value cz of t_vadv_c4).
  ! Values: 11 (below); 0: off. An SL_CTR line every step (sl_ctr_stats).
  integer(kind=4), public, protected :: sl_ctr = 11
  namelist /SL_ADV_SETTINGS/ sl_ctr
  ! the kept transports (ctr_f*, ctr_w*), the final ones during step3d_t (ctr_s*), the difference
  ! dF, dW = (We + Wi) final less kept (ctr_du, ctr_dv, ctr_dw; with halos as FlxU, We)
  real(kind=8), allocatable, dimension(:,:,:) :: ctr_fu, ctr_fv, ctr_we, ctr_wi, ctr_su, ctr_sv, ctr_swe,&
  &                                              ctr_swi, ctr_du, ctr_dv, ctr_dw
  ! (deviation) The hot columns' pseudo-volume made consistent with the
  ! content: sl_ctr_h adds dF's flux to t(nnew) before sl_vflux, whose pseudo-density divides that content by
  ! Hz^n - dt pm pn div_h(F1). With sl_ctr_pv the divisor also takes div_h(dF) on the wet faces
  ! (ctr_pvd), in the tracers' and the shadow tracer's pseudo-density (sl_vflux), and the shadow's
  ! horizontal content takes dF too (sl_ctr_h), so that SL_DIAG's shadow tests the chain with the difference flux
  logical, public, protected :: sl_ctr_pv = .false.
  ! sl_ctr 11: the explicit centred difference fluxes sl_ctr_h, sl_ctr_v and the pseudo-volume with div_h(dF)
  ! (sl_ctr_pv), with the
  ! difference first passed through the scaling s per face column (sl_ctr_scale, at sl_ctr_swap(1)): s = 0 on a wet
  ! face with a cell within sl_ctr_eb cells of an open edge (bre_edge's rule; 0 = no band), else s = min(1,
  ! sl_ctr_ch / C), C the largest dt pm pn |dF| / min(Hz) of the face's levels: the share 1 - s of dF goes back to
  ! the kept transports, omega remakes the kept We, Wi in the touched columns, and dW is formed from the final
  ! arrays after that, so the difference fluxes act on the scaled difference.
  ! sl_ctr_sc = the scaling is on (11); its counts are printed in the SL_CTRS line (sl_ctr_sline)
  logical, public, protected :: sl_ctr_sc = .false.
  real(kind=8), public, protected :: sl_ctr_ch = 0.5_8
  integer(kind=4), public, protected :: sl_ctr_eb = 2
  namelist /SL_ADV_SETTINGS/ sl_ctr_ch, sl_ctr_eb
  ! sl_ctr_cv: sl_ctr 11's explicit vertical difference flux dW
  ! capped at the Courant number sl_ctr_cv per interface (sl_ctr_cvcap, called from sl_ctr_swap(1) after dW is formed
  ! and before the swap): c = dt pm pn |dW| / min(Hz(k), Hz(k+1)) (Hz^n+1, as sl_ctr_stats); where c > sl_ctr_cv,
  ! r = sl_ctr_cv / c, ctr_wi += (1 - r) dW, dW := r dW, so the excess is carried by the kept implicit Wi. Default
  ! 1e30: off (the call and the extended SL_CTR line are under sl_ctr_cv < 1e29). The cap's counts of the step
  ! (cv_n interfaces capped, cv_pre the largest c before the cap and its cell code, cv_post the largest after it)
  ! are appended to the SL_CTR line
  real(kind=8), public, protected :: sl_ctr_cv = 1._8         ! the setting's value (was 1e30, off)
  namelist /SL_ADV_SETTINGS/ sl_ctr_cv
  real(kind=8) :: cv_n = 0._8, cv_pre(2) = 0._8, cv_post = 0._8
  ! sl_ctr_fct: the flux-corrected (Zalesak) limiter of sl_ctr 11's added tracer fluxes, the
  ! part of value 2 below. Each added flux, dF Tc
  ! (sl_ctr_h's centred C4 value of T*) and dW Tz (sl_ctr_v's C4 value of T*), is split into a low-order part dF Tu
  ! with the upwind value Tu of S^n = t(nstp), applied in place (sl_ctr_hf, sl_ctr_vf), and the antidiffusive rest
  ! A = dF (Tc - Tu), kept (fct_ax, fct_ay, fct_az). After step3d_t's explicit vertical stage, before the surface
  ! fluxes and the implicit step (sl_ctr_fct2_apply), each face's A is scaled by Zalesak's factor C = min(R+ of the
  ! cell it enters, R- of the cell it leaves), R+- = min(1, Q+- / P+-), so that no cell's explicit pseudo-density
  ! tL = content / Ve, Ve = Hz^n+1 + dt pm pn (Wi(k) - Wi(k-1)) (the implicit step's row sum with the kept Wi), is
  ! moved above the max or below the min of S^n and T* = t(nrhs) over its wet 3 x 3 x 3 neighbourhood (a cell with
  ! Ve <= 0 takes no A). R+- are exchanged (halos); flux form, so content is conserved. 0: off.
  integer(kind=4), public, protected :: sl_ctr_fct = 2        ! the setting's value (was 0)
  namelist /SL_ADV_SETTINGS/ sl_ctr_fct
  real(kind=8), allocatable, dimension(:,:,:,:) :: fct_ax, fct_ay, fct_az
  real(kind=8), allocatable, dimension(:,:,:) :: fct_rp, fct_rm
  ! sl_ctr_fct = 2 (needs sl_ctr 11, diag_trc, adv_isoneutral and
  ! parabolic_splines off): that limiter on the corrector's whole explicit tracer flux. The stock fluxes (UP3 of T* =
  ! t(nrhs) on the kept FlxU, FlxV, compute_horiz_tracer_fluxes.h; U3 of T* on the kept We, t_vadv_up3) are split into
  ! the upwind S^n = t(nstp) flux on the same transport, applied in place (sl_f4_hpre, sl_f4_vsplit), and the
  ! antidiffusive rest (stock - upwind), kept in fct_sx, fct_sy, fct_sz and added to sl_ctr 11's fct_ax, fct_ay, fct_az
  ! (sl_f4_hpost, sl_f4_vsplit); then sl_ctr_fct2_apply: one Zalesak limiter on the sum, the same bounds (S^n and T*
  ! over the wet 3 x 3 x 3) and exchange. step3d_t calls the value's own entries sl_hflux_f4, sl_vflux_f4 and
  ! sl_ctr_fct2_apply. Not split (all low order, as coded): the edge
  ! faces of the physical sides, land faces, river faces; and SL's fluxes: a hot face keeps w F_swept/dt + (1 - w) x
  ! the upwind flux as low order and (1 - w) x the stock rest as antidiffusive; in a hot column (a cell with wx > 0)
  ! SL's vertical flux (sl_vflux_k1) is low order at every interface whose U3 stencil (levels k-1 .. k+2) holds a
  ! cell with wx > 0, and is split like the stock flux at the others; the arrival term stays in the content. With
  ! diagnostics level 2 an SL_FCT2 line per tracer and step (format in the start-up text). Nothing is kept across
  ! steps. sl_ctr_fct 2 does not require sl_plim (any value of it is accepted)
  real(kind=8), allocatable, dimension(:,:,:,:) :: fct_sx, fct_sy, fct_sz
  real(kind=8), allocatable, dimension(:,:,:) :: fct_mk, fct_ve, fct_tx, fct_tn, fct_co
  ! sl_plim: the tracer predictor's explicit stages (pre_step3d pass 2, the
  ! horizontal stage H and the explicit vertical stage E, every tracer) bounded. 0: off (the code as before).
  ! 2: a Zalesak limiter on the predictor's six explicit faces. H and E run with the
  ! low-order fluxes Flx x the donor's start field q = cf_stp t^n + cf_bak t^n-1 (sl_pfct_h, sl_pfct_v; sl_t_pred sees
  ! them), the antidiffusive rest A = F_C4 - F_L is kept (pf_ax, pf_ay, pf_az; 0 on land, river and physical-edge
  ! faces); after every row's explicit vertical stage and before the implicit solves (sl_pfct_apply), per wet cell
  ! Ve = Hz_fwd + dtau pm pn (Wi(k) - Wi(k-1)) (the implicit rows' sum), bounds = max / min of t^n and t^n-1 over the
  ! wet 3 x 3 x 3 neighbourhood (+ the river's value in a cell with a river face), P+- = dtau pm pn x the A entering /
  ! leaving (horizontal ones x (1 - w), w sl_t_pred's weight of the cell), Q+ = (tmax Ve - content)+, Q- = (content -
  ! tmin Ve)+, R+- = min(1, Q / P) (0 where Ve <= 0), exchanged; per face C = min(R+ of the cell A enters, R- of the
  ! cell it leaves); the content takes -dtau pm pn ((1 - w) div_h(C A) + d_z(C A)). An SL_PFCT line per tracer and
  ! step (diagnostics level 2). Nothing is kept across steps. Momentum is not touched.
  integer(kind=4), public, protected :: sl_plim = 2           ! the setting's value (was 0)
  namelist /SL_ADV_SETTINGS/ sl_plim
  ! the keys that act outside this module (pre_step3d: sl_plim; step3d_t: sl_ctr_fct; t3dmix: sl_tmix_dcap)
  ! take effect only with sl_adv: the call sites test these flags, set once by read_nml_sl_adv (all .false. when
  ! the group is absent or sl_adv is off, whatever the keys' values)
  logical, public, protected :: sl_plim_on = .false., sl_fct_on = .false., sl_tmix_on = .false.
  ! the antidiffusive fluxes, the start field q, per level the max / min of t^n and t^n-1 over the wet
  ! 3 x 3 cells, sl_t_pred's weight w per cell, R+ and R-; all refilled every step
  real(kind=8), allocatable, dimension(:,:,:,:) :: pf_ax, pf_ay, pf_az, pf_q, pf_mx, pf_mn, pf_rp, pf_rm
  real(kind=8), allocatable, dimension(:,:,:) :: pf_w
  ! the face factors s of the scaling (u, v faces; 1 = unscaled)
  real(kind=8), allocatable, dimension(:,:) :: ctr_shu, ctr_shv
  ! the scaling's counts (sl_ctr_scale): wet band faces set to 0, faces capped outside the band, touched
  ! columns, the smallest s outside the band, the largest C outside the band, 1 if omega was called
  real(kind=8) :: c2_scl(6) = 0._8
  namelist /SL_ADV_SETTINGS/ sl_tmix_dcap,&
  &                          sl_adv, sl_c_lo, sl_c_hi, sl_cmax, sl_diag, sl_mvol, sl_defmax, sl_c2pass, sl_pred,&
  &                          sl_filt,&
  &                          sl_filt_beta, sl_filt_cstar, sl_filt_kmax, sl_filt_uref, sl_edge_fix,&
  &                          sl_ckeep_t, sl_box, sl_box_i, sl_box_j,&
  &                          sl_box_hw, sl_box_k0, sl_box_k1, sl_box_s0, sl_box_s1

  character(len=10) :: module_name = "sl_adv_mod"
  real(kind=8), parameter :: c6 = 0.1666666666666666_8   ! the UP3 constant of compute_horiz_tracer_fluxes.h
  ! stock fallback: faces of a cell whose level-n horizontal outflow over the step leaves less than sl_v1min
  ! of its volume (2-D or either 1-D direction; the Lin-Rood pseudo-volumes), and of its neighbours, are
  ! not swept
  real(kind=8), parameter :: sl_v1min = 0.5_8
  ! the predictor's semi-Lagrangian weight of a fully swept face grows from 0 at c2d = sl_c_hi to 1 at sl_c_hi +
  ! sl_pdc (smoothstep): blended faces keep the stock predictor, whose u* their stock flux share advects (with
  ! the face weight itself, i.e. from sl_c_lo on, a Hawaii nest stopped on day 3 where most hot faces are blended)
  real(kind=8), parameter :: sl_pdc = 0.4_8
  ! the tracer predictor's changes of one level and tracer (sl_t_pred -> sl_t_pred_add): cells and amounts
  integer(kind=4), allocatable, dimension(:) :: tp_i, tp_j
  real(kind=8), allocatable, dimension(:) :: tp_d
  integer(kind=4) :: tp_n = 0
  ! momentum: u-, v-cells next to an interface whose vertical Courant number (the key's) exceeds sl_czmom count
  ! as near-degenerate; <= 0 off (the default: with the pseudo-density guard of the hot columns it is not needed)
  real(kind=8), parameter :: sl_czmom = 0._8
  ! the run stops when a level needs more than sl_msubmax swept sub-passes (the key, declared above the
  ! namelist; default 128). What a correct count can reach: on a level without a kept face the near-degenerate
  ! fallback keeps the pseudo-volumes of swept cells above half the cell (sl_v1min) and sl_cmax bounds c2d, so the
  ! count stays within about 2 sl_cmax / 0.95 (11 at sl_cmax 5, 17 at 8); on a level with a kept face the criterion's
  ! pseudo-volume is floored at sl_vfloor instead, so a kept face of c2d up to sl_ckeep can need up to
  ! sl_ckeep / (0.95 sl_vfloor) = 4.2 sl_ckeep passes (15 at sl_ckeep 3.5, 22 at 5). A count well above both
  ! usually means a cell the criterion should not count (as the open-edge boundary rows did: over 1000 passes).
  ! design (e) of the near-degenerate fallback (STAGE3_FALLBACK.md 5): a flagged cell or neighbour hands a face back
  ! to stock only where stock is stable (c2d <= sl_cstock) or where the floored passes cannot cover it
  ! (c2d > sl_ckeep). The design chose sl_ckeep = 0.95 sl_vfloor sl_msubmax (3.8 at the default cap 16), so that a
  ! kept face always fits within the cap; with sl_ckeep_t above 0.95 sl_vfloor sl_msubmax (e.g. 5 with the cap at 16)
  ! a floored cell next to a kept face can stop the run at the cap. On a level with such a kept face the sub-pass
  ! criterion and the passes floor a cell's pass volume at sl_vfloor of the cell (below it the cell keeps its
  ! concentration)
  real(kind=8), parameter :: sl_cstock = 0.9_8, sl_vfloor = 0.25_8
  real(kind=8) :: sl_ckeep = 3.5_8      ! = sl_ckeep_t (read_nml_sl_adv); was a parameter
  ! SL_VPASS's per-step counts (sl_x_prep)
  real(kind=8) :: vp_l(7) = 0._8
  ! (sl_diag) SL_CKEEP: faces the near-degenerate fallback puts to stock above sl_ckeep this step (tracer
  ! level-n test, tracer corrector tests, momentum) and the largest c2d among them with its cell code (gi*1000+gj)*100+k
  real(kind=8) :: vs_ckn(3) = 0._8, vs_ckm(2) = [0._8, 0._8]
  ! (sl_box) the box dump's unit and whether it is open (a flag: newunit= gives negative units, so a
  ! test vs_bxu < 0 would reopen, i.e. replace, the file at every record), and saved u, v (nnew) before the corrector solve
  integer(kind=4) :: vs_bxu = -1
  logical :: vs_bxo = .false.
  real(kind=8), allocatable, dimension(:,:,:) :: vs_bsu, vs_bsv
  logical, allocatable, dimension(:) :: sl_keept, sl_keepm     ! levels with a kept face: tracer, momentum grids
  real(kind=8) :: sl_kcf_step = 0._8, sl_kcf_max = 0._8          ! faces kept by the corrector tests
  ! sub-passes since the last SL line: the most of a level and of the sum over the swept levels, for the key's X
  ! (sl_x_prep), for T, S (corrector) and for the momentum
  integer(kind=4) :: sl_cnt(6) = 0
  ! faces put back to stock by the corrector-transport test (sl_cfallback): this step's, and the most per step
  ! since the last SL line
  real(kind=8) :: sl_cfb_step = 0._8, sl_cfb_max = 0._8
  real(kind=8), allocatable, dimension(:,:,:) :: sl_cdeg
  ! c2d of every wet u-, v-face at the step's start; the sl_cmax guard tests the faces that stay swept after both
  ! fallbacks (sl_cfallback's second call); the largest such c2d since the last SL line
  real(kind=8), allocatable, dimension(:,:,:) :: sl_c2u, sl_c2v
  ! (O2) the levels this rank works on: a hot face on the rank or on one of its 8 neighbours (sl_lact); the
  ! other levels skip their swept arithmetic (their exchanges are still made, so every rank calls the same ones)
  logical, allocatable, dimension(:) :: sl_lact
  real(kind=8), allocatable, dimension(:,:,:) :: sl_actf
  ! what the tile's own cells of sl_actf hold at each level (.true. = 1)
  logical, allocatable, dimension(:) :: actf_on
  real(kind=8) :: sl_c2sw = 0._8
  integer(kind=4) :: sl_cfb_call = 0
  ! (sl_edge_fix = 1) the carry's cell-levels taken by the guard (T) and the smallest v1/Hz^n met (T) with its
  ! cell code ((gi*1000 + gj)*100 + k) since the last SL_EDGE line
  real(kind=8) :: eg_n = 0._8, eg_min(2) = [1.e30_8, 0._8]

  public :: read_nml_sl_adv

  public :: sl_adv_init, sl_adv_weights, sl_rst_def, sl_rst_wrt, sl_rst_get
  public :: sl_ts_prep, sl_t_prep, sl_hflux, sl_vflux, sl_t_finish, sl_cfallback
  public :: sl_uv_carry_in, sl_uv_hflux, sl_uv_vcol, sl_uv_cor, sl_uv_pred, sl_t_pred, sl_t_pred_add
  public :: sl_filter
  public :: sl_madv_stat, sl_madv_line   ! the SL_MADV line
  public :: sl_box_hook   ! box dump
  public :: sl_ctr_keep, sl_ctr_swap, sl_ctr_guard   ! sl_ctr
  public :: sl_hflux_f4, sl_vflux_f4, sl_ctr_fct2_apply   ! sl_ctr_fct = 2's entries, from step3d_t
  public :: sl_pfct_h, sl_pfct_v, sl_pfct_apply      ! sl_plim 2, from pre_step3d

  ! blend weights of the u- and v-faces (0 stock .. 1 fully swept) for the
  ! step from level n: u-faces istr..iend+1 x jstr..jend, v-faces istr..iend
  ! x jstr..jend+1 of the tile; 0 elsewhere
  real(kind=8), allocatable, dimension(:,:,:), target, public, protected :: sl_wu, sl_wv
  ! hot faces (weight > 0) in the same ranges, per level as compressed rows:
  ! faces hu_off(k-1)+1 .. hu_off(k) of the lists hu_i, hu_j are level k's
  integer(kind=4), allocatable, dimension(:), public, protected :: hu_off, hv_off
  integer(kind=4), allocatable, dimension(:), public, protected :: hu_i, hu_j, hv_i, hv_j
  ! sub-passes per level from the criterion of swept_flux_mod (diagnostic so
  ! far: with the level-n transports over the cells that have a hot face)
  integer(kind=4), allocatable, dimension(:), public, protected :: sl_msub
  ! State carried from step to step (restart): the n-1 momentum increment
  ! after the previous step's swept fluxes (sl_eu, sl_ev; Hz-weighted, as
  ! IMEX's pg_nm1: their swept part only, added to pg_nm1), per tracer itrc = 1..iTandS the
  ! flux divergence of the previous step's swept fluxes of its increment
  ! (sl_gd, content per area) and the reference T, S of the wave increment
  ! (sl_tref: T, S of the step at which it was last taken, every
  ! imex_nbref steps of model time)
  real(kind=8), allocatable, dimension(:,:,:), public :: sl_eu, sl_ev
  real(kind=8), allocatable, dimension(:,:,:,:), public :: sl_gd, sl_tref
  ! per step: Hz at level n (sl_hz0), the level-n wave increment e^n
  ! (sl_en) and the carried n-1 increment E (sl_et), concentrations with
  ! halos; the new Gd (sl_gdn); the shadow tracer's content (sl_diag)
  real(kind=8), allocatable, dimension(:,:,:) :: sl_hz0, sl_sh
  ! river faces (1; land faces with a river transport) with halos: the swept pass carries their volume
  real(kind=8), allocatable, dimension(:,:) :: sl_rfu, sl_rfv
  ! cells below sl_v1min (1) with halos, per level (the stock fallback)
  real(kind=8), allocatable, dimension(:,:,:) :: sl_deg
  real(kind=8), allocatable, dimension(:,:,:,:) :: sl_en, sl_et, sl_gdn
  ! hot faces anywhere on the level (all ranks), on any level, at the
  ! previous step (then Gd /= 0), the step's swept work is on
  logical, allocatable, dimension(:) :: sl_levhot
  logical :: sl_anyhot = .false., sl_hotprev = .false., sl_on = .false., tref_set = .false.
  ! sub-passes per level for the corrector transport (step3d_t)
  integer(kind=4), allocatable, dimension(:) :: sl_msubc
  ! IMEX corrector weights of levels n and n-1 for this step
  real(kind=8) :: sl_nu = 0._8, sl_rho = 0._8, sl_wth = 0._8
  ! sl_diag: shadow tracer error (max), budget residual and scale (per tracer)
  real(kind=8) :: dg_sh = 0._8, dg_edge = 0._8, dg_czmax = 0._8, dg_czn = 0._8, dg_fb = 0._8
  real(kind=8), allocatable, dimension(:,:) :: dg_bud
  character(len=4), parameter :: tsname(2) = [character(len=4) :: 'temp', 'salt']

  ! ---- swept momentum ----
  ! a grid of momentum cells (u or v): cells i0..i1 x j0..j1 (the stock
  ! momentum loops), values valid on ilo..ihi x jlo..jhi (the 2-point halo,
  ! or the boundary row at a physical edge); ow..on: the open-edge inflow rule
  type :: mgrid_t
    integer(kind=4) :: i0, i1, j0, j1, ilo, ihi, jlo, jhi
    logical :: ow, oe, os, on
  end type mgrid_t
  type(mgrid_t) :: gu, gv
  ! the level-n tracer-face transports FlxU^n, FlxV^n (after set_HUV, on steps with hot faces)
  real(kind=8), allocatable, dimension(:,:,:) :: sl_fu0, sl_fv0
  ! momentum face weights (0 stock .. 1 swept): u cells, the x-face west of
  ! u(i,j) (rho(i-1,j)) and the y-face south of it (psi(i,j)); v cells, the
  ! x-face west of v(i,j) (psi(i,j)) and the y-face south of it (rho(i,j-1));
  ! interior faces of interior cells, 0 elsewhere
  real(kind=8), allocatable, dimension(:,:,:) :: mwux, mwuy, mwvx, mwvy
  ! the swept volumes of those faces over the step (dt (U^n + U*)/2, 2-point
  ! means of the tracer faces') and the cell volumes Hz/(pm pn), with halos
  real(kind=8), allocatable, dimension(:,:,:) :: mvux, mvuy, mvvx, mvvy, mvolu, mvolv
  ! departure fields u~, v~; the level-n PG increments e^n; uw = u^n + nu
  ! e^n + rho E; rho E (velocities, with halos)
  real(kind=8), allocatable, dimension(:,:,:) :: sl_ut, sl_vt, sl_ue, sl_ve, sl_uw, sl_vw, sl_ur, sl_vr
  ! per cell: the blended horizontal advective rate (ru units), the blended
  ! transport divergence [m3/s]; per u cell the stock one too (sl_diag only)
  real(kind=8), allocatable, dimension(:,:,:) :: sl_rhu, sl_rhv, sl_dvu, sl_dvv, sl_dsu
  ! the points' trajectory-Coriolis weights; the new carry (pg units); the
  ! Coriolis sweeps' work
  real(kind=8), allocatable, dimension(:,:,:) :: sl_wcu, sl_wcv, sl_eun, sl_evn, sl_zu, sl_zv, sl_r0u, sl_r0v
  ! depth sums of the pointwise changes (kept out of the barotropic forcing)
  real(kind=8), allocatable, dimension(:,:) :: sl_dfu, sl_dfv
  ! face masks of the u, v cells (products of the two cells' masks)
  real(kind=8), allocatable, dimension(:,:) :: mmxu, mmyu, mmxv, mmyv
  ! levels with a hot momentum face (all ranks), their sub-passes
  logical, allocatable, dimension(:) :: sl_levhm
  integer(kind=4), allocatable, dimension(:) :: sl_msubm
  logical :: sl_mon = .false.
  ! sl_diag (SL_MDIAG): hot u- and v-cell faces, sub-passes, fallback faces,
  ! budget residual and scale per grid, the u-cell continuity defect
  ! against the rho cells' (stock and blended transports)
  real(kind=8) :: dm_hot(3) = 0._8, dm_fb = 0._8, dm_bud(2,2) = 0._8, dm_def(2) = 0._8
  ! (the predictor check) grid-scale spikes of the predictor-level density rho* and KPP's hbl at
  ! n+1/2: the largest |q - mean of the 4 neighbours| in cells with a hot face / in the other cells
  real(kind=8) :: dm_spk(4) = 0._8
  ! hot u-, v-columns: the smallest pseudo-volume v1/Hz at levels with a hot face and at all levels, and the largest
  ! vertical Courant number dt pm pn |We|/v1 at the interfaces of levels with a hot face
  real(kind=8) :: dm_v1(3) = [huge(1._8), huge(1._8), 0._8]

contains

! ----------------------------------------------------------------------
  subroutine read_nml_sl_adv
    ! Read SL_ADV_SETTINGS (an absent group: sl_adv off) and check the keys.
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use namelist_open_mod, only: open_namelist_file
    use error_handling_mod, only: error_log
    use param, only: mynode
    use imex_igw, only: imex_on, imex_corr_adv, imex_corr_adv_vimp
    use imex_igw, only: imex_diag_level
    use imex_igw, only: imex_sl_setting_diffs   ! the start-up note
    implicit none
    integer(kind=4) :: namelist_unit, ios
    character(len=15) :: sr_name = "read_nml_sl_adv"
    character(len=256) :: msg
    character(len=512) :: diffs

    call open_namelist_file(namelist_unit)
    rewind(namelist_unit)
    msg = ''
    read (unit=namelist_unit, nml=SL_ADV_SETTINGS, iostat=ios, iomsg=msg)
    close(namelist_unit)
    if (ios == iostat_end) then
      sl_adv = .false.
      return
    else if (ios /= 0) then
      call error_log%raise_global(context=module_name//"/"//sr_name,&
      &info="could not read the SL_ADV_SETTINGS section of the namelist file ("//trim(msg)//")")
      return
    end if
    if (.not. sl_adv) return
    if (.not. imex_on) then
      call error_log%raise_global(context=module_name//"/"//sr_name,&
      &info="sl_adv requires imex_igw = .true. (IMEX_IGW_SETTINGS)")
      return
    end if
    if (imex_diag_level >= 0) then           ! the diagnostics level takes over sl_diag
      sl_dlev = imex_diag_level
      sl_diag = 0
      if (sl_dlev >= 2) sl_diag = 1
    end if
    ! With imex_corr_adv = 0 there is no X and IMEX ignores imex_corr_adv_vimp
    if (imex_corr_adv == 1 .and. imex_corr_adv_vimp /= 1) call error_log%raise_global(&
    &context=module_name//"/"//sr_name, info="sl_adv with imex_corr_adv = 1 requires imex_corr_adv_vimp = 1"&
    &//" in IMEX_IGW_SETTINGS (the corrector's X in cells above vertical Courant number 1 from the tracer"&
    &//" step's estimate; see docs/model_settings/implicit_internal_waves.md)")
    if (sl_c_lo < 0._8 .or. sl_c_hi <= sl_c_lo) call error_log%raise_global(&
    &context=module_name//"/"//sr_name, info="sl_adv: need 0 <= sl_c_lo < sl_c_hi")
    if (sl_cmax <= sl_c_hi) call error_log%raise_global(&
    &context=module_name//"/"//sr_name, info="sl_adv: sl_cmax must exceed sl_c_hi")
    if (sl_diag < 0 .or. sl_diag > 1) call error_log%raise_global(&
    &context=module_name//"/"//sr_name, info="sl_adv: sl_diag must be 0 or 1")
    if (sl_mvol < 1 .or. sl_mvol > 2) call error_log%raise_global(&
    &context=module_name//"/"//sr_name, info="sl_adv: sl_mvol must be 1 or 2")
    if (sl_pred < 0 .or. sl_pred > 2) call error_log%raise_global(&
    &context=module_name//"/"//sr_name, info="sl_adv: sl_pred must be 0, 1 or 2")
    if (adv_isoneutral .or. parabolic_splines) call error_log%raise_global(context=module_name//"/"//sr_name,&
    &info="sl_adv needs the UP3 / U3 tracer corrector (adv_isoneutral and parabolic_splines .false.,"&
    &//" NUMERICS_SETTINGS)")
    if (sl_filt < 0 .or. sl_filt > 1) call error_log%raise_global(&
    &context=module_name//"/"//sr_name, info="sl_adv: sl_filt must be 0 or 1")
    if (sl_edge_fix < 0 .or. sl_edge_fix > 1) call error_log%raise_global(&
    &context=module_name//"/"//sr_name, info="sl_adv: sl_edge_fix must be 0 or 1")
    ! the corner mask, omega's switch
    if (sl_cor_mask < 0 .or. sl_cor_mask > 1) call error_log%raise_global(&
    &context=module_name//"/"//sr_name, info="sl_adv: sl_cor_mask must be 0 or 1")
    if (mynode == 0 .and. sl_cor_mask /= 0) write(*,'(1x,A,I2)') 'SL_ADV: trajectory Coriolis sweeps read'&
    &//' u, v(nnew) masked (land faces 0) sl_cor_mask =', sl_cor_mask
    if (mynode == 0 .and. sl_diag > 0) write(*,'(1x,A)') 'SL_ADV: SL_VPASS line (every step) = step,'&
    &//' fully swept cells with the key''s cz above 0.5, 1, 2, 4; sum of ceil(cz/0.5) over those above 0.5; the'&
    &//' same sum on the busiest rank; hot columns; % of them with such a cell'
    ! the fallback constant, the box dump
    if (sl_ckeep_t <= sl_cstock .or. sl_ckeep_t > sl_cmax) call error_log%raise_global(&
    &context=module_name//"/"//sr_name, info="sl_adv: need sl_cstock (0.9) < sl_ckeep_t <= sl_cmax")
    sl_ckeep = sl_ckeep_t
    ! the sub-pass cap
    if (sl_msubmax < 1) call error_log%raise_global(&
    &context=module_name//"/"//sr_name, info="sl_adv: need sl_msubmax >= 1")
    if (mynode == 0 .and. sl_msubmax /= 16) write(*,'(1x,A,I0)') 'SL_ADV: sub-pass cap (tracers and momentum)'&
    &//' sl_msubmax = ', sl_msubmax
    ! the T, S call's floor
    if (sl_tfloor < 0 .or. sl_tfloor > 1) call error_log%raise_global(context=module_name//"/"//sr_name,&
    &  info="sl_adv: sl_tfloor must be 0 or 1")
    if (mynode == 0 .and. sl_tfloor > 0) write(*,'(1x,A,I2)') 'SL_ADV: T, S call with the floor on every level'&
    &//' when the weights are frozen, sl_tfloor =', sl_tfloor
    ! the momentum's implicit vertical advection in advective form
    if (sl_madv < 0 .or. sl_madv > 1) call error_log%raise_global(context=module_name//"/"//sr_name,&
    &  info="sl_adv: sl_madv must be 0 or 1")
    if (mynode == 0 .and. sl_madv > 0) write(*,'(1x,A,I2)') 'SL_ADV: momentum implicit vertical advection in'&
    &//' advective form (diagonal + E, right-hand side + E u_ref, E = WC_k-1 - WC_k), both stages, sl_madv =', sl_madv
    if (mynode == 0 .and. sl_madv > 0 .and. sl_diag > 0) write(*,'(1x,A)') 'SL_ADV: SL_MADV line (every step and'&
    &//' stage where on) = step, stage (1 predictor, 2 corrector), the largest Dm = E/Hz_f and its face code'&
    &//' ((i*1000+j)*100+k, +1e8 for v), face-levels with |Dm| > 0.5, the largest |E (u_ref - u_new)|/Hz_f [m/s]'&
    &//' and its face code, the largest |row sum/Hz_f - 1| of the rows k >= 2 and that row''s diagonal/Hz_f'
    if (sl_box < 0 .or. sl_box > 1 .or. sl_box_hw < 0 .or. sl_box_k0 < 0 .or. sl_box_k1 < sl_box_k0)&
    &  call error_log%raise_global(context=module_name//"/"//sr_name, info="sl_adv: bad sl_box keys")
    ! sl_ctr needs the corrector's X (imex_corr_adv = 1: the solve's assumed change of b)
    if (sl_ctr /= 0 .and. sl_ctr /= 11)&
    &  call error_log%raise_global(context=module_name//"/"//sr_name, info="sl_adv: sl_ctr must be 0 or 11")
    sl_ctr_pv = (sl_ctr == 11)                                    ! the consistent pseudo-volume (sl_ctr 11)
    sl_ctr_sc = (sl_ctr == 11)                                    ! the scaling s (sl_ctr_scale)
    if (sl_ctr_ch <= 0._8 .or. sl_ctr_eb < 0)&
    &  call error_log%raise_global(context=module_name//"/"//sr_name,&
    &  info="sl_adv: need sl_ctr_ch > 0, sl_ctr_eb >= 0")
    if (.not. (sl_ctr_cv > 0._8)) call error_log%raise_global(context=module_name//"/"//sr_name,&
    &  info="sl_adv: need sl_ctr_cv > 0")
    if (mynode == 0 .and. sl_ctr_cv < 1.d29) write(*,'(1x,A,ES10.3,A)') 'SL_ADV: sl_ctr_cv =', sl_ctr_cv,&
    &': the explicit vertical difference flux dW is capped at this Courant number per interface, the'&
    &//' excess goes to the kept implicit Wi; the SL_CTR line then ends with the interfaces capped, the largest dW'&
    &//' Courant number before the cap and its cell (i, j, k), and the largest after it'
    if ((sl_ctr_fct /= 0 .and. sl_ctr_fct /= 2) .or. (sl_ctr_fct == 2 .and. (sl_ctr /= 11&
    &   .or. adv_isoneutral .or. parabolic_splines)))&   ! sl_ctr_fct 2
    &  call error_log%raise_global(context=module_name//"/"//sr_name,&
    &  info="sl_adv: sl_ctr_fct must be 0 or 2; 2 needs sl_ctr = 11, and adv_isoneutral and"&
    &  //" parabolic_splines off")
    if (mynode == 0 .and. sl_ctr_fct == 2) write(*,'(1x,A,I2,A)') 'SL_ADV: sl_ctr_fct =', sl_ctr_fct,&
    &': the corrector''s whole explicit tracer flux (stock UP3 / U3 of T* on the kept transports and sl_ctr'&
    &//' 11''s added fluxes) as upwind S^n fluxes plus one Zalesak-limited antidiffusive rest (bounds: S^n and T*'&
    &//' over the wet 3 x 3 x 3 neighbourhood; edge, land and river faces and SL''s fluxes stay low order); an'&
    &//' SL_FCT line per tracer, and an SL_FCT2'&
    &//' line (every step, per tracer) = step, tracer, horizontal faces limited, horizontal faces with A, vertical'&
    &//' faces limited, vertical faces with A, share of the stock horizontal and vertical antidiffusive flux removed'&
    &//' (sum (1 - C) |A_stock| / sum |A_stock|), cells with outflow Courant > 1 (low order not convex), cells whose'&
    &//' low-order state tL is out of the bounds: all, with an SL face (kind S), else Courant > 1 (C), else beside an'&
    &//' edge or river face (E), else other (O); wet cells with Ve <= 0; cells out of the bounds after the limiter by'&
    &//' kind S, C, E, V (within the volume-closure residual), O, and O by > 1e-3; the largest excess of kind O and of'&
    &//' all kinds (tolerance 1e-9 max(1, |bound|))'
    if ((sl_plim /= 0 .and. sl_plim /= 2) .or. (sl_plim > 0 .and. parabolic_splines))&
    &  call error_log%raise_global(context=module_name//"/"//sr_name,&
    &  info="sl_adv: sl_plim must be 0 or 2, and 2 needs parabolic_splines = .false.")
    if (mynode == 0 .and. sl_plim == 2) write(*,'(1x,A,I2,A)') 'SL_ADV: sl_plim =', sl_plim,&
    &': the tracer predictor''s explicit fluxes as upwind fluxes of the start field q plus a'&
    &//' Zalesak-limited antidiffusive rest (bounds: min / max of t^n and t^n-1 over the wet 3 x 3 x 3'&
    &//' neighbourhood); SL_PFCT line (every step, per tracer) = step, tracer, faces limited (C < 1), faces with an'&
    &//' antidiffusive flux, smallest C, domain sum of dtau (div_h(C A) + d_z(C A)) dA and of its absolute value'&
    &//' [tracer m3], the sl_t_pred-weighted part dtau w div_h(C A) dA, cells with Ve <= 0'
    if (mynode == 0 .and. sl_ctr == 11) then   ! sl_ctr 11's settings and its SL_CTRS line
      write(*,'(1x,A,ES10.3,A,I3)') 'SL_ADV: sl_ctr = 11, the difference scaled per face column; sl_ctr_ch =',&
      &  sl_ctr_ch, ' sl_ctr_eb =', sl_ctr_eb
      write(*,'(1x,A)') 'SL_ADV: SL_CTRS line (every step, sl_ctr 11) = step; wet faces in the edge band (s = 0); faces'&
      &//' capped outside the band (s < 1); touched columns; smallest s outside the band; largest face Courant number'&
      &//' C outside the band; omega called (1) or not (0). The SL_CTR line of the step (before it) is after the'&
      &//' scaling: its dW and dF are the scaled difference'
    end if
    if (mynode == 0 .and. sl_ctr_pv) write(*,'(1x,A,I2,A)') 'SL_ADV: sl_ctr =', sl_ctr,&
    &  ': the pseudo-volume of the hot columns takes the difference transport dF'
    if (sl_ctr /= 0 .and. imex_corr_adv /= 1) call error_log%raise_global(&
    &context=module_name//"/"//sr_name, info="sl_adv: sl_ctr /= 0 needs imex_corr_adv = 1")
    if (mynode == 0 .and. sl_ctr /= 0) write(*,'(1x,A,I2,A)') 'SL_ADV: sl_ctr =', sl_ctr, ' (the operator''s'&
    &//' face values); SL_CTR line (every step) = step, largest dt pm pn |dW| /'&
    &//' min(Hz) of the transport difference at an interface and its cell (i, j, k), interfaces above 0.5 and 1,'&
    &//' largest dt pm pn |dF| / Hz of a cell''s faces and its cell, largest |volume closure| / Hz of the step'&
    &//' with the kept transports and the difference'
    if (sl_filt_uref <= 0._8) call error_log%raise_global(&
    &context=module_name//"/"//sr_name, info="sl_adv: need sl_filt_uref > 0")
    ! the same Gershgorin bound per face: sqrt(k_f) c <= sqrt(kmax) w V, non-amplifying for kmax <= 1/32
    if (sl_filt_beta < 0._8 .or. sl_filt_cstar < 0._8 .or. sl_filt_kmax <= 0._8 .or.&
    &   sl_filt_kmax > 1._8/32._8) call error_log%raise_global(context=module_name//"/"//sr_name,&
    &info="sl_adv: need sl_filt_beta >= 0, sl_filt_cstar >= 0, 0 < sl_filt_kmax <= 1/32")
    if (mynode == 0) write(*,'(/1x,A,3(A,ES10.3),A,I2)') 'SL_ADV: swept-volume advection on'&
    &//' (tracers and momentum):', ' sl_c_lo =', sl_c_lo, ', sl_c_hi =', sl_c_hi,&
    &', sl_cmax =', sl_cmax, ', sl_diag =', sl_diag
    if (mynode == 0) write(*,'(1x,A,ES10.3)') 'SL_ADV: at least two tracer sub-passes on levels with a swept face'&
    &//' above c2d sl_c2pass =', sl_c2pass
    if (mynode == 0) write(*,'(1x,A,I2,A,ES10.3)') 'SL_ADV: momentum swept volumes sl_mvol =', sl_mvol,&
    &', closure limit sl_defmax =', sl_defmax
    if (mynode == 0) write(*,'(1x,A,I2)') 'SL_ADV: predictor on fully swept faces (0 stock, 1 semi-Lagrangian'&
    &//' u, v, 2 also tracers) sl_pred =', sl_pred
    ! lines only when set away from their defaults, so a run with the keys off logs as before
    if (mynode == 0 .and. sl_filt /= 0) write(*,'(1x,A,I2)') 'SL_ADV: grid-scale filter across hot faces'&
    &//' (two passes of q - Lk(Lk q) on u, v, T, S at the end of the step) sl_filt =', sl_filt
    if (mynode == 0 .and. sl_filt /= 0) write(*,'(1x,A,4(A,ES10.3))') 'SL_ADV: filter law (per face'&
    &//' k = min(kmax, beta max(0, c - cstar)), c = uref dt / dx)', ' sl_filt_beta =', sl_filt_beta,&
    &', sl_filt_cstar =', sl_filt_cstar, ', sl_filt_kmax =', sl_filt_kmax, ', sl_filt_uref =', sl_filt_uref
    if (mynode == 0 .and. sl_edge_fix /= 0) write(*,'(1x,A,I2,A)') 'SL_ADV: the T, S carry''s vertical'&
    &//' pseudo-density only where its pseudo-volume is at least sl_v1min of the cell, sl_edge_fix =', sl_edge_fix,&
    &'; SL_EDGE line = step, cell-levels taken by the guard (T) since the last line, smallest v1/Hz^n (T), its cell'
    if (mynode == 0 .and. sl_diag > 0) write(*,'(1x,A)') 'SL_ADV: SL_UHOT line (every step, SL_FGUARD) = step,'&
    &//' hot tracer faces, 50th / 90th / 99th percentile and maximum of their normal |u| at level n [m/s]'
    ! lines only when the keys are set away from their defaults
    if (mynode == 0 .and. sl_ckeep_t /= 3.5_8) write(*,'(1x,A,ES10.3)') 'SL_ADV: near-degenerate fallback'&
    &//' constant sl_ckeep_t =', sl_ckeep_t
    if (mynode == 0 .and. sl_diag > 0) write(*,'(1x,A)') 'SL_ADV: SL_CKEEP line (every step) = step,'&
    &//' faces put to stock above sl_ckeep (tracer level-n test, tracer corrector tests, momentum), the largest c2d'&
    &//' among them and its cell (i, j, k)'
    if (mynode == 0 .and. sl_box > 0) write(*,'(1x,A,7I8)') 'SL_ADV: box dump sl_box_i, _j, _hw, _k0, _k1, _s0,'&
    &//' _s1 =', sl_box_i, sl_box_j, sl_box_hw, sl_box_k0, sl_box_k1, sl_box_s0, sl_box_s1
    ! the tracer mixing's diffusion-number limit
    if (sl_tmix_dcap < 0._8) call error_log%raise_global(&
    &context=module_name//"/"//sr_name, info="sl_adv: need sl_tmix_dcap >= 0")
    if (mynode == 0 .and. sl_tmix_dcap > 0._8) write(*,'(1x,A,ES10.3,A)') 'SL_ADV: lateral tracer mixing'&
    &//' (t3dmix) with diffusion numbers diff2 dt max(pm, pn)^2 held at or below sl_tmix_dcap =', sl_tmix_dcap,&
    &' by sub-steps'
    ! the keys that act outside this module, on with sl_adv only (this point is reached only with sl_adv
    ! and imex_igw on)
    sl_plim_on = (sl_plim == 2)
    sl_fct_on = (sl_ctr_fct == 2)
    sl_tmix_on = (sl_tmix_dcap > 0._8)
    ! a note (no stop) when the IMEX keys differ from the setting SL was validated with at long steps
    call imex_sl_setting_diffs(diffs)
    if (mynode == 0 .and. len_trim(diffs) > 0) write(*,'(1x,A)') 'SL_ADV: note: swept-volume advection was'&
    &//' validated at long steps with these IMEX_IGW_SETTINGS, which this run does not use: '//trim(diffs)&
    &//' (see docs/model_settings/swept_volume_advection.md)'
  end subroutine read_nml_sl_adv

! ----------------------------------------------------------------------
  subroutine sl_alloc
    ! the module's arrays (at the first of sl_adv_init and sl_rst_get)
    use param, only: Lm, Mm
    use dimensions, only: nz
    use tracers, only: iTandS
    use param, only: nt
    implicit none
    if (allocated(sl_wu)) return
    allocate(sl_wu(GLOBAL_2D_ARRAY,nz), sl_wv(GLOBAL_2D_ARRAY,nz))
    sl_wu = 0._8 ; sl_wv = 0._8
    allocate(hu_off(0:nz), hv_off(0:nz), sl_msub(nz))
    hu_off = 0 ; hv_off = 0 ; sl_msub = 1
    allocate(hu_i(1), hu_j(1), hv_i(1), hv_j(1))
    allocate(sl_eu(GLOBAL_2D_ARRAY,nz), sl_ev(GLOBAL_2D_ARRAY,nz))
    allocate(sl_tref(GLOBAL_2D_ARRAY,nz,iTandS), sl_gd(GLOBAL_2D_ARRAY,nz,iTandS))
    sl_eu = 0._8 ; sl_ev = 0._8 ; sl_tref = 0._8 ; sl_gd = 0._8
    allocate(sl_hz0(GLOBAL_2D_ARRAY,nz), sl_en(GLOBAL_2D_ARRAY,nz,iTandS), sl_et(GLOBAL_2D_ARRAY,nz,iTandS),&
    &        sl_gdn(GLOBAL_2D_ARRAY,nz,iTandS))
    sl_hz0 = 0._8 ; sl_en = 0._8 ; sl_et = 0._8 ; sl_gdn = 0._8
    allocate(sl_levhot(nz), sl_msubc(nz), dg_bud(2,nt))
    sl_levhot = .false. ; sl_msubc = 1 ; dg_bud = 0._8
    if (sl_diag > 0) then
      allocate(sl_sh(GLOBAL_2D_ARRAY,nz)) ; sl_sh = 0._8
    end if
  end subroutine sl_alloc

! ----------------------------------------------------------------------
  pure logical function sl_dl(n)
    ! a line (and the work that only feeds it) of diagnostics level n is on: imex_diag_level not set
    ! (as before) or at least n
    integer(kind=4), intent(in) :: n
    sl_dl = (sl_dlev < 0 .or. sl_dlev >= n)
  end function sl_dl

! ----------------------------------------------------------------------
  subroutine sl_adv_init
    ! roms_init, after the initial state: checks, arrays, the SL line's header
    use param, only: mynode
    use dimensions, only: inode, jnode
    use timers, only: reg_set_node
    use error_handling_mod, only: error_log
    use imex_igw, only: imex_solver_enabled
    implicit none
    if (.not. sl_adv) return
    if (.not. imex_solver_enabled) call error_log%raise_global(context=module_name//"/sl_adv_init",&
    &info="sl_adv requires the IMEX solves (imex_solver_enabled)")
    call error_log%abort_check()
    call reg_set_node(inode, jnode)        ! the per-rank SL timer table names the ranks
    call sl_alloc
    if (mynode == 0) write(*,'(1x,A)') 'SL_ADV: SL line = step, hot u- and v-faces [% of wet faces],'&
    &//' fully swept u, v [%], largest c2d, largest single-direction C, most sub-passes of a level,'&
    &//' levels with more than one (both from the level-n transports); then the sub-passes the swept passes'&
    &//' used since the last line, the most of a level and of the sum over the swept levels, for the key''s X,'&
    &//' for T, S and for u, v; the faces put back to stock by the near-degenerate fallback with the level-n'&
    &//' transports (this step) and with the corrector transports (the most per step since the last line);'&
    &//' the largest c2d of the faces that stay swept after both (since the last line; the sl_cmax guard).'&
    &//' The largest c2d (6th column) is over all faces, the stock ones included. Last: the faces of flagged'&
    &//' cells kept swept (sl_cstock < c2d <= sl_ckeep) by the level-n test (this step) and by the corrector'&
    &//' tests (the most per step since the last line)'
    if (mynode == 0 .and. sl_diag > 0) write(*,'(1x,A)') 'SL_ADV: SL_DIAG line = step, shadow tracer'&
    &//' max |c - 1| in hot columns after the explicit step, most hot faces within 3 cells of an open edge,'&
    &//' most faces put back to stock by the near-degenerate-cell fallback,'&
    &//' the key''s largest vertical Courant number in hot cells and their cell-steps at >= 0.9,'&
    &//' then per tracer the budget residual of the'&
    &//' swept-flux changes relative to their sum of magnitudes; SL_TRC line = step, tracer, content'&
    &//' (sum of Hz t dA after the corrector), min, max'
    if (mynode == 0 .and. sl_diag > 0) write(*,'(1x,A)') 'SL_ADV: SL_MDIAG line = step, most hot u-cell'&
    &//' and v-cell faces, most momentum sub-passes, most faces put back to stock, budget residual of the'&
    &//' momentum swept-flux changes (u, v), largest u-cell continuity defect against the rho cells'' (stock,'&
    &//' blended transports), largest grid-scale spike of rho* in hot / other cells and of hbl in hot /'&
    &//' other columns, the smallest v1/Hz of hot momentum columns at levels with a hot face and at all'&
    &//' levels, the largest dt pm pn |We|/v1 next to levels with a hot face'
  end subroutine sl_adv_init

! ----------------------------------------------------------------------
  subroutine sl_adv_weights
    ! Every step, after set_HUV and omega at level n: blend weights, hot-face
    ! lists, sub-passes, sl_cmax check, SL line.
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use timers, only: reg_tic, reg_toc, rg_sl_adv
    implicit none
    integer(kind=4), save :: tile = 0
# include "compute_tile_bounds.h"
    if (.not. sl_adv) return
    call reg_tic(rg_sl_adv)
    call sl_weights_tile(istr, iend, jstr, jend)
    if (sl_diag > 0) call sl_uhot_line(istr, iend, jstr, jend)   ! diagnostic only
    call reg_toc(rg_sl_adv)
  end subroutine sl_adv_weights

! ----------------------------------------------------------------------
  subroutine sl_uhot_line(istr, iend, jstr, jend)
    ! (sl_diag > 0) SL_UHOT step, hot tracer faces, p50, p90, p99, max of their normal |u| at level n.
    ! Each rank counts its own faces (u-faces i <= iendR, v-faces j <= jendR, as sl_weights_tile's statistics); a
    ! global histogram (nb bins of db m/s; the last bin also takes |u| >= its lower edge) gives the percentiles as the
    ! upper edge of the bin where the cumulative count first reaches p N. Reads u, v, sl_wu, sl_wv; writes nothing.
    use param, only: mynode, ocean_grid_comm
    use dimensions, only: nz
    use scalars, only: nstp, iic
    use ocean_vars, only: u, v
    use grid, only: umask, vmask
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max, mpi_sum
#ifdef MPI
    use dimensions, only: inode, jnode
    use param, only: np_xi, np_eta
#endif
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    integer(kind=4), parameter :: nb = 4000
    real(kind=8), parameter :: db = 0.002_8
    real(kind=8) :: lh(nb+1), gh(nb+1), lmx(1), gmx(1), cum, pq(3), pv(3), s
    integer(kind=4) :: i, j, k, ib, ip, ierr
# include "compute_auxiliary_bounds.h"
    lh = 0._8 ; lmx = 0._8
    do k = 1, nz
      do j = jstr, jend
        do i = istr, iendR
          if (sl_wu(i,j,k) > 0._8 .and. umask(i,j) > 0.5_8) then
            s = abs(u(i,j,k,nstp))
            ib = min(nb, int(s/db) + 1)
            lh(ib) = lh(ib) + 1._8 ; lh(nb+1) = lh(nb+1) + 1._8 ; lmx(1) = max(lmx(1), s)
          end if
        end do
      end do
      do j = jstr, jendR
        do i = istr, iend
          if (sl_wv(i,j,k) > 0._8 .and. vmask(i,j) > 0.5_8) then
            s = abs(v(i,j,k,nstp))
            ib = min(nb, int(s/db) + 1)
            lh(ib) = lh(ib) + 1._8 ; lh(nb+1) = lh(nb+1) + 1._8 ; lmx(1) = max(lmx(1), s)
          end if
        end do
      end do
    end do
    call mpi_allreduce(lh, gh, nb+1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    call mpi_allreduce(lmx, gmx, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (mynode /= 0) return
    pq = [0.5_8, 0.9_8, 0.99_8] ; pv = 0._8
    if (gh(nb+1) > 0.5_8) then
      do ip = 1, 3
        cum = 0._8
        do ib = 1, nb
          cum = cum + gh(ib)
          if (cum >= pq(ip)*gh(nb+1)) then
            pv(ip) = dble(ib)*db
            exit
          end if
        end do
      end do
    end if
    write(*,'(1x,A,I8,I10,4F9.4)') 'SL_UHOT', iic, nint(gh(nb+1)), pv, gmx(1)
  end subroutine sl_uhot_line

! ----------------------------------------------------------------------
  subroutine sl_weights_tile(istr, iend, jstr, jend)
    use param, only: mynode, ocean_grid_comm, Lm, Mm
    use dimensions, only: nz
    use scalars, only: dt, nstp, iic, ninfo, time
    use ocean_vars, only: u, v, hz, flxu, flxv
    use tracers, only: t, iTandS
    use imex_igw, only: imex_nbref
    use omega_mod, only: omega_sl, omega_wu, omega_wv
    use grid, only: pm, pn, umask, vmask, rmask
    use roms_mpi, only: exchange_xxx
    use error_handling_mod, only: error_log
    use swept_flux_mod, only: subpass_crit, subpass_count
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max, mpi_sum
#ifdef MPI
    use dimensions, only: inode, jnode
    use param, only: np_xi, np_eta
#endif
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    ! single-direction Courant numbers |u| dt pm_u (u-faces), |v| dt pn_v (v-faces)
    real(kind=8), dimension(istr-1:iend+2,jstr-1:jend+2) :: cu, cv
    real(kind=8) :: lmx(2+2*nz), gmx(2+2*nz), lsm(9), gsm(9), v1, v1x, v1y, lkt(nz), gkt(nz)
    real(kind=8) :: c2d, w, s, rv, cfc, dvx, dvy, vx0, vx1, vy0, vy1, ds
    integer(kind=4) :: i, j, k, nu, nv, ierr, ip, jp, nlev
    logical :: prt
    character(len=512) :: info
# include "compute_auxiliary_bounds.h"

    ds = 1._8/(sl_c_hi - sl_c_lo)
    lmx = 0._8 ; lsm = 0._8 ; lkt = 0._8
    ! capacity of the hot-face lists: every face of the ranges on every level
    nu = (iend-istr+2)*(jend-jstr+1)*nz
    nv = (iend-istr+1)*(jend-jstr+2)*nz
    if (size(hu_i) < nu) then
      deallocate(hu_i, hu_j) ; allocate(hu_i(nu), hu_j(nu))
    end if
    if (size(hv_i) < nv) then
      deallocate(hv_i, hv_j) ; allocate(hv_i(nv), hv_j(nv))
    end if
    nu = 0 ; nv = 0
    hu_off(0) = 0 ; hv_off(0) = 0
    ! near-degenerate cells (the stock fallback): the level-n transports' net
    ! horizontal outflow over the step leaves less than sl_v1min of the volume
    if (.not. allocated(sl_c2u)) then
      allocate(sl_c2u(GLOBAL_2D_ARRAY,nz), sl_c2v(GLOBAL_2D_ARRAY,nz)) ; sl_c2u = 0._8 ; sl_c2v = 0._8
    end if
    sl_cfb_call = 0
    if (.not. allocated(sl_deg)) then
      allocate(sl_deg(GLOBAL_2D_ARRAY,nz)) ; sl_deg = 0._8
    end if
    do k = 1, nz
      do j = jstr, jend
        do i = istr, iend
          sl_deg(i,j,k) = 0._8
          if (rmask(i,j) < 0.5_8) cycle
          rv = dt*pm(i,j)*pn(i,j)/Hz(i,j,k)
          v1x = 1._8 - rv*(FlxU(i+1,j,k)-FlxU(i,j,k))
          v1y = 1._8 - rv*(FlxV(i,j+1,k)-FlxV(i,j,k))
          v1 = v1x + v1y - 1._8
          if (min(v1, v1x, v1y) < sl_v1min) sl_deg(i,j,k) = 1._8
        end do
      end do
    end do
    call exchange_xxx(sl_deg)
    do k = 1, nz
      do j = jstr-1, jend+1
        do i = istr, iend+1
          cu(i,j) = abs(u(i,j,k,nstp))*dt*0.5_8*(pm(i,j)+pm(i-1,j))*umask(i,j)
        end do
      end do
      do j = jstr, jend+1
        do i = istr-1, iend+1
          cv(i,j) = abs(v(i,j,k,nstp))*dt*0.5_8*(pn(i,j)+pn(i,j-1))*vmask(i,j)
        end do
      end do
      ! u-faces
      do j = jstr, jend
        do i = istr, iend+1
          w = 0._8
          if (umask(i,j) > 0.5_8) then
            c2d = cu(i,j) + 0.25_8*(cv(i-1,j)+cv(i,j)+cv(i-1,j+1)+cv(i,j+1))
            if (c2d >= sl_c_hi) then
              w = 1._8
            else if (c2d > sl_c_lo) then
              s = (c2d - sl_c_lo)*ds
              w = s*s*(3._8 - 2._8*s)
            end if
            if (w > 0._8 .and. (bad(i-1,j) .or. bad(i,j))) then
              if (c2d <= sl_cstock .or. c2d > sl_ckeep) then
                w = 0._8                               ! stock fallback
                if (i <= iendR) lsm(8) = lsm(8) + 1._8
                if (sl_diag > 0 .and. c2d > sl_ckeep .and. i <= iendR) call vs_ck(1, c2d, i, j, k)
              else                                     ! (e) kept swept
                lkt(k) = 1._8
                if (i <= iendR) lsm(9) = lsm(9) + 1._8
              end if
            end if
            sl_c2u(i,j,k) = c2d
            if (i <= iendR) then                 ! faces of this rank (statistics)
              lsm(1) = lsm(1) + 1._8
              if (w > 0._8) lsm(2) = lsm(2) + 1._8
              if (w >= 1._8) lsm(3) = lsm(3) + 1._8
              lmx(1) = max(lmx(1), c2d) ; lmx(2) = max(lmx(2), cu(i,j))
            end if
          end if
          sl_wu(i,j,k) = w
          if (w > 0._8) then
            nu = nu + 1 ; hu_i(nu) = i ; hu_j(nu) = j
            if (i <= iendR .and. near_edge(i, j)) lsm(7) = lsm(7) + 1._8
          end if
        end do
      end do
      hu_off(k) = nu
      ! v-faces
      do j = jstr, jend+1
        do i = istr, iend
          w = 0._8
          if (vmask(i,j) > 0.5_8) then
            c2d = cv(i,j) + 0.25_8*(cu(i,j-1)+cu(i+1,j-1)+cu(i,j)+cu(i+1,j))
            if (c2d >= sl_c_hi) then
              w = 1._8
            else if (c2d > sl_c_lo) then
              s = (c2d - sl_c_lo)*ds
              w = s*s*(3._8 - 2._8*s)
            end if
            if (w > 0._8 .and. (bad(i,j-1) .or. bad(i,j))) then
              if (c2d <= sl_cstock .or. c2d > sl_ckeep) then
                w = 0._8                               ! stock fallback
                if (j <= jendR) lsm(8) = lsm(8) + 1._8
                if (sl_diag > 0 .and. c2d > sl_ckeep .and. j <= jendR) call vs_ck(1, c2d, i, j, k)
              else                                     ! (e) kept swept
                lkt(k) = 1._8
                if (j <= jendR) lsm(9) = lsm(9) + 1._8
              end if
            end if
            sl_c2v(i,j,k) = c2d
            if (j <= jendR) then
              lsm(4) = lsm(4) + 1._8
              if (w > 0._8) lsm(5) = lsm(5) + 1._8
              if (w >= 1._8) lsm(6) = lsm(6) + 1._8
              lmx(1) = max(lmx(1), c2d) ; lmx(2) = max(lmx(2), cv(i,j))
            end if
          end if
          sl_wv(i,j,k) = w
          if (w > 0._8) then
            nv = nv + 1 ; hv_i(nv) = i ; hv_j(nv) = j
            if (j <= jendR .and. near_edge(i, j)) lsm(7) = lsm(7) + 1._8
          end if
        end do
      end do
      hv_off(k) = nv
      lmx(2+nz+k) = dble(hu_off(k)-hu_off(k-1) + hv_off(k)-hv_off(k-1))
      ! sub-pass criterion of the cells with a hot face, with the level-n
      ! transports dt FlxU, dt FlxV over the step (outflow fractions of the
      ! hot faces; 1-D convergences of all faces)
      if (hu_off(k) > hu_off(k-1) .or. hv_off(k) > hv_off(k-1)) then
        do j = jstr, jend
          do i = istr, iend
            if (rmask(i,j) < 0.5_8) cycle
            if (sl_wu(i,j,k) <= 0._8 .and. sl_wu(i+1,j,k) <= 0._8 .and.&
            &   sl_wv(i,j,k) <= 0._8 .and. sl_wv(i,j+1,k) <= 0._8) cycle
            rv = pm(i,j)*pn(i,j)/Hz(i,j,k)
            vx0 = dt*FlxU(i,j,k) ; vx1 = dt*FlxU(i+1,j,k)
            vy0 = dt*FlxV(i,j,k) ; vy1 = dt*FlxV(i,j+1,k)
            cfc = 0._8
            if (sl_wu(i+1,j,k) > 0._8) cfc = max(cfc, max(vx1,0._8)*rv)
            if (sl_wu(i,j,k) > 0._8) cfc = max(cfc, -min(vx0,0._8)*rv)
            if (sl_wv(i,j+1,k) > 0._8) cfc = max(cfc, max(vy1,0._8)*rv)
            if (sl_wv(i,j,k) > 0._8) cfc = max(cfc, -min(vy0,0._8)*rv)
            dvx = vx1 - vx0 ; dvy = vy1 - vy0
            lmx(2+k) = max(lmx(2+k), sl_crit(cfc, dvx, dvy, rv, lkt(k) > 0.5_8))
          end do
        end do
      end if
    end do

    call mpi_allreduce(lmx, gmx, 2+2*nz, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    call mpi_allreduce(lkt, gkt, nz, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (.not. allocated(sl_keept)) allocate(sl_keept(nz), sl_keepm(nz))
    do k = 1, nz
      sl_levhot(k) = (gmx(2+nz+k) > 0.5_8)
      sl_keept(k) = (gkt(k) > 0.5_8)
    end do
    sl_keepm = .false.
    sl_anyhot = any(sl_levhot)
    if (.not. allocated(sl_lact)) then
      allocate(sl_lact(nz), sl_actf(GLOBAL_2D_ARRAY,nz)) ; sl_lact = .false. ; sl_actf = 0._8
      allocate(actf_on(nz)) ; actf_on = .false.
    end if
    sl_lact = .false.
    if (sl_anyhot) then                      ! (O2) one exchange of the per-level hot flags
      ! sl_actf is written only where it changes. Its values are the tile's own cells, 1 or 0 by level (actf_on(k)
      ! says which they hold), the exchanged halos, which the exchange below rewrites at every level, and the other
      ! points, which nothing writes after the allocation's 0
      do k = 1, nz
        if ((lmx(2+nz+k) > 0.5_8) .neqv. actf_on(k)) then
          actf_on(k) = (lmx(2+nz+k) > 0.5_8)
          sl_actf(istr:iend,jstr:jend,k) = merge(1._8, 0._8, actf_on(k))
        end if
      end do
      call exchange_xxx(sl_actf)
      do k = 1, nz
        sl_lact(k) = sl_levhot(k) .and. maxval(sl_actf(istr-2:iend+2,jstr-2:jend+2,k)) > 0.5_8
      end do
    end if
    sl_on = sl_anyhot .or. sl_hotprev
    omega_sl = sl_anyhot                     ! omega's corrector-stage budget
    if (sl_anyhot) then                      ! the level-n transports (swept momentum: (U^n + U*)/2)
      if (.not. allocated(sl_fu0)) allocate(sl_fu0(GLOBAL_2D_ARRAY,nz), sl_fv0(GLOBAL_2D_ARRAY,nz))
      sl_fu0 = FlxU ; sl_fv0 = FlxV
    end if
    omega_wu => sl_wu ; omega_wv => sl_wv
    sl_hz0 = Hz                              ! level n (the swept volumes of the step)
    ! the reference T, S of the wave increment: at the first step (unless
    ! read from an exact restart) and every imex_nbref steps of model time
    ! (sl_adv runs only with imex_igw: read_nml_sl_adv stops without it)
    if (.not. tref_set .or. mod(nint(time/dt, kind=8), int(imex_nbref(), kind=8)) == 0_8) then
      sl_tref(:,:,:,1:iTandS) = t(:,:,:,nstp,1:iTandS)
      tref_set = .true.
    end if
    if (sl_dl(1)) then                       ! the SL line's sums (lines only) from level 1 on
      call mpi_allreduce(lsm, gsm, 9, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    else
      gsm = 0._8
    end if
    dg_edge = max(dg_edge, gsm(7)) ; dg_fb = max(dg_fb, gsm(8))
    nlev = 0
    do k = 1, nz
      sl_msub(k) = sl_count(gmx(2+k))
      if (sl_msub(k) > 1) nlev = nlev + 1
    end do
    ! the SL line at the cadence of diag's line
    sl_cfb_max = max(sl_cfb_max, sl_cfb_step) ; sl_cfb_step = 0._8
    sl_kcf_max = max(sl_kcf_max, sl_kcf_step) ; sl_kcf_step = 0._8
    jp = min(iic, 2*ninfo) - 1
    ip = 1
    do while (ip < jp)
      ip = 2*ip
    end do
    prt = (mod(iic, max(1, min(ip, ninfo))) == 0)
    if (prt .and. mynode == 0 .and. sl_dl(1)) then
      write(*,'(1x,A,I8,4F9.4,2F8.3,2I4,6I6,2I8,F8.3,2I8)') 'SL', iic, 100._8*gsm(2)/max(gsm(1),1._8),&
      &100._8*gsm(5)/max(gsm(4),1._8), 100._8*gsm(3)/max(gsm(1),1._8), 100._8*gsm(6)/max(gsm(4),1._8),&
      &gmx(1), gmx(2), maxval(sl_msub), nlev, sl_cnt, nint(gsm(8)), nint(sl_cfb_max), sl_c2sw,&
      &nint(gsm(9)), nint(sl_kcf_max)
    end if
    if (prt) then
      sl_cnt = 0 ; sl_cfb_max = 0._8 ; sl_c2sw = 0._8 ; sl_kcf_max = 0._8
    end if
  contains
    logical function bad(ii, jj)
      ! the cell or one of its 4 neighbours is near-degenerate at level k
      integer(kind=4), intent(in) :: ii, jj
      bad = max(sl_deg(ii,jj,k), sl_deg(ii-1,jj,k), sl_deg(ii+1,jj,k), sl_deg(ii,jj-1,k), sl_deg(ii,jj+1,k)) > 0.5_8
    end function bad
    logical function near_edge(ii, jj)
      ! (sl_diag) a hot face within 3 cells of an open edge
      integer(kind=4), intent(in) :: ii, jj
      near_edge = .false.
      if (obc_west) then
        if (WESTERN_EDGE .and. ii <= istr+2) near_edge = .true.
      endif
      if (obc_east) then
        if (EASTERN_EDGE .and. ii >= iend-1) near_edge = .true.
      endif
      if (obc_south) then
        if (SOUTHERN_EDGE .and. jj <= jstr+2) near_edge = .true.
      endif
      if (obc_north) then
        if (NORTHERN_EDGE .and. jj >= jend-1) near_edge = .true.
      endif
    end function near_edge
  end subroutine sl_weights_tile

! ----------------------------------------------------------------------
  subroutine sl_cfallback
    ! After set_HUV1 and after step3d_uv2 (before each corrector-stage omega):
    ! the near-degenerate test of sl_weights_tile with the transports the
    ! following swept passes sweep (the corrector's FlxU, FlxV over the volumes
    ! Hz^n). A cell whose net horizontal outflow leaves less than sl_v1min of
    ! its volume (2-D or either 1-D direction) puts its faces and its
    ! neighbours' back to stock, as the level-n test does at the start of the
    ! step; the level-n test stays (the momentum's weights and the key's X
    ! are made between the two calls).
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    implicit none
    integer(kind=4), save :: tile = 0
# include "compute_tile_bounds.h"
    if (.not. sl_anyhot) return
    call sl_cfallback_tile(istr, iend, jstr, jend)
  end subroutine sl_cfallback

  subroutine sl_cfallback_tile(istr, iend, jstr, jend)
    use dimensions, only: nz
    use param, only: ocean_grid_comm, lm, mm
    use scalars, only: dt
    use ocean_vars, only: flxu, flxv
    use grid, only: pm, pn, rmask
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum, mpi_max
    use timers, only: reg_tic, reg_toc, rg_sl_adv
    use scalars, only: iic
    use error_handling_mod, only: error_log
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    character(len=160) :: info
    real(kind=8) :: rv, v1, v1x, v1y, lc, gc, lk, lkk(nz), gkk(nz)
    integer(kind=4) :: i, j, k, ierr
    call reg_tic(rg_sl_adv)
    if (.not. allocated(sl_cdeg)) then
      allocate(sl_cdeg(GLOBAL_2D_ARRAY,nz)) ; sl_cdeg = 0._8
    end if
    do k = 1, nz
      do j = jstr, jend
        do i = istr, iend
          sl_cdeg(i,j,k) = 0._8
          if (.not. sl_lact(k) .or. rmask(i,j) < 0.5_8) cycle
          rv = dt*pm(i,j)*pn(i,j)/sl_hz0(i,j,k)
          v1x = 1._8 - rv*(FlxU(i+1,j,k)-FlxU(i,j,k))
          v1y = 1._8 - rv*(FlxV(i,j+1,k)-FlxV(i,j,k))
          v1 = v1x + v1y - 1._8
          if (min(v1, v1x, v1y) < sl_v1min) sl_cdeg(i,j,k) = 1._8
        end do
      end do
    end do
    call exchange_xxx(sl_cdeg)
    lc = 0._8 ; lk = 0._8 ; lkk = 0._8
    do k = 1, nz
      if (.not. sl_lact(k)) cycle
      do j = jstr, jend
        do i = istr, iend+1
          if (sl_wu(i,j,k) > 0._8 .and. (cbad(i-1, j) .or. cbad(i, j))) then
            if (sl_c2u(i,j,k) <= sl_cstock .or. sl_c2u(i,j,k) > sl_ckeep) then
              sl_wu(i,j,k) = 0._8
              if (i <= iend) lc = lc + 1._8
              if (sl_diag > 0 .and. sl_c2u(i,j,k) > sl_ckeep .and. i <= iend) call vs_ck(2, sl_c2u(i,j,k), i, j, k)
            else                                       ! (e) kept swept
              lkk(k) = 1._8
              if (i <= iend) lk = lk + 1._8
            end if
          end if
        end do
      end do
      do j = jstr, jend+1
        do i = istr, iend
          if (sl_wv(i,j,k) > 0._8 .and. (cbad(i, j-1) .or. cbad(i, j))) then
            if (sl_c2v(i,j,k) <= sl_cstock .or. sl_c2v(i,j,k) > sl_ckeep) then
              sl_wv(i,j,k) = 0._8
              if (j <= jend) lc = lc + 1._8
              if (sl_diag > 0 .and. sl_c2v(i,j,k) > sl_ckeep .and. j <= jend) call vs_ck(2, sl_c2v(i,j,k), i, j, k)
            else                                       ! (e) kept swept
              lkk(k) = 1._8
              if (j <= jend) lk = lk + 1._8
            end if
          end if
        end do
      end do
    end do
    call mpi_allreduce(lc, gc, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    sl_cfb_step = sl_cfb_step + gc
    call mpi_allreduce(lk, gc, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    sl_kcf_step = sl_kcf_step + gc
    call mpi_allreduce(lkk, gkk, nz, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    do k = 1, nz
      sl_keept(k) = sl_keept(k) .or. gkk(k) > 0.5_8
    end do
    sl_cfb_call = sl_cfb_call + 1
    if (sl_cfb_call == 2) then        ! after step3d_uv2: the sl_cmax guard on the faces that stay swept
      lc = 0._8
      do k = 1, nz
        if (.not. sl_lact(k)) cycle
        do j = jstr, jend
          do i = istr, iend+1
            if (sl_wu(i,j,k) > 0._8) lc = max(lc, sl_c2u(i,j,k))
          end do
        end do
        do j = jstr, jend+1
          do i = istr, iend
            if (sl_wv(i,j,k) > 0._8) lc = max(lc, sl_c2v(i,j,k))
          end do
        end do
      end do
      call mpi_allreduce(lc, gc, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
      sl_c2sw = max(sl_c2sw, gc)
      if (gc > sl_cmax) then
        write(info,'(A,I0,A,F8.3,A,F8.3,A)') 'step ', iic, ': the largest c2d of the faces that stay swept, ', gc,&
        &', exceeds sl_cmax = ', sl_cmax, ': shorten dt'
        call error_log%raise_global(context=module_name//"/sl_cfallback", info=info)
        call error_log%abort_check()
      end if
    end if
    call reg_toc(rg_sl_adv)
  contains
    logical function cbad(ii, jj)
      integer(kind=4), intent(in) :: ii, jj
      cbad = max(sl_cdeg(ii,jj,k), sl_cdeg(ii-1,jj,k), sl_cdeg(ii+1,jj,k), sl_cdeg(ii,jj-1,k),&
      &          sl_cdeg(ii,jj+1,k)) > 0.5_8
    end function cbad
  end subroutine sl_cfallback_tile

! ----------------------------------------------------------------------
  pure real(kind=8) function sl_crit(cfc, dvx, dvy, rv, fl)
    ! swept_flux_mod's subpass_crit (pos false); with fl (a level with a kept face) the pseudo-volume is floored
    ! at sl_vfloor instead of 1e-3 (subpass_crit itself stays as BGC subcycling uses it)
    use swept_flux_mod, only: subpass_crit
    real(kind=8), intent(in) :: cfc, dvx, dvy, rv
    logical, intent(in) :: fl
    if (fl) then
      sl_crit = max(cfc, dvx*rv, dvy*rv)/max(min(1._8, 1._8 - (dvx+dvy)*rv), sl_vfloor)
    else
      sl_crit = subpass_crit(cfc, dvx, dvy, 0._8, rv, .false.)
    end if
  end function sl_crit

! ----------------------------------------------------------------------
  pure integer(kind=4) function sl_count(crit)
    ! swept_flux_mod's subpass_count
    use swept_flux_mod, only: subpass_count
    real(kind=8), intent(in) :: crit
    sl_count = subpass_count(crit)
  end function sl_count

  subroutine sl_ranges(istr, iend, jstr, jend, ilo, ihi, jlo, jhi)
    ! valid cell ranges of the swept fluxes: the 2-point halo, or the
    ! boundary row at a physical edge (as bgc_subcycle_mod)
    use param, only: np_xi, np_eta
    use dimensions, only: inode, jnode
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    integer(kind=4), intent(out) :: ilo, ihi, jlo, jhi
    ilo = istr-2 ; ihi = iend+2 ; jlo = jstr-2 ; jhi = jend+2
    if (WESTERN_EDGE) ilo = istr-1
    if (EASTERN_EDGE) ihi = iend+1
    if (SOUTHERN_EDGE) jlo = jstr-1
    if (NORTHERN_EDGE) jhi = jend+1
  end subroutine sl_ranges

! ----------------------------------------------------------------------
  subroutine vs_ck(kind, c, i, j, k)
    ! (sl_diag) one face the near-degenerate fallback puts to stock above sl_ckeep: count it (kind 1 tracer
    ! level-n test, 2 tracer corrector tests, 3 momentum) and keep the largest c2d with its cell code
    use param, only: iSW_corn, jSW_corn
    integer(kind=4), intent(in) :: kind, i, j, k
    real(kind=8), intent(in) :: c
    vs_ckn(kind) = vs_ckn(kind) + 1._8
    if (c > vs_ckm(1)) vs_ckm = [c, real(((i+iSW_corn)*1000 + (j+jSW_corn))*100 + k, 8)]
  end subroutine vs_ck

  pure subroutine sl_cellw(i, j, k, wx, cw)
    ! weights of cell (i,j,k): wx for the level of its explicit vertical
    ! flux (the larger of the mean x- and of the mean y-face weight), cw for
    ! the vertical carry (the larger of the smaller x- and y-face weight);
    ! a 1-D flow takes the mean and the min of its face pair (s0c_model)
    integer(kind=4), intent(in) :: i, j, k
    real(kind=8), intent(out) :: wx, cw
    wx = max(0.5_8*(sl_wu(i,j,k)+sl_wu(i+1,j,k)), 0.5_8*(sl_wv(i,j,k)+sl_wv(i,j+1,k)))
    cw = max(min(sl_wu(i,j,k),sl_wu(i+1,j,k)), min(sl_wv(i,j,k),sl_wv(i,j+1,k)))
  end subroutine sl_cellw

! ----------------------------------------------------------------------
  subroutine u3col(n, hz, q, w, fz)
    ! thickness-aware U3 fluxes q_face w through the interfaces of one
    ! column (advection.F90 t_vadv_up3, the same arithmetic); fz(0) = fz(n) = 0
    implicit none
    integer(kind=4), intent(in) :: n
    real(kind=8), intent(in) :: hz(n), q(n), w(0:n)
    real(kind=8), intent(out) :: fz(0:n)
    real(kind=8) :: dl(0:n), rh(n), cp, cm, hk, hkp, hkm, hkp2, tlin, tpl, tmn
    integer(kind=4) :: k
    do k = 1, n-1
      rh(k) = 1._8/max(hz(k)+hz(k+1), 1.d-30)
      dl(k) = (q(k+1)-q(k))*rh(k)
    end do
    dl(0) = 0._8 ; dl(n) = 0._8
    fz(0) = 0._8 ; fz(n) = 0._8
    do k = 1, n-1
      hk = hz(k) ; hkp = hz(k+1)
      hkm = hk ; if (k >= 2) hkm = hz(k-1)
      hkp2 = hkp ; if (k <= n-2) hkp2 = hz(k+2)
      cp = hk*hkp/max(hkm+hk+hkp, 1.d-30)
      cm = hk*hkp/max(hk+hkp+hkp2, 1.d-30)
      tlin = (hkp*q(k) + hk*q(k+1))*rh(k)
      tpl = tlin - cp*(dl(k)-dl(k-1))
      tmn = tlin - cm*(dl(k+1)-dl(k))
      fz(k) = tpl*max(w(k),0._8) + tmn*min(w(k),0._8)
    end do
  end subroutine u3col

! ----------------------------------------------------------------------
  subroutine sl_halfstep(n, v1, a, w, hz, dtpp)
    ! the explicit vertical half step of a column's pseudo-density a in the
    ! pseudo-thicknesses v1: a + 1/2 dt pm pn [a dW - d(W a_face)] / v1,
    ! U3 faces with the transports w (advective form: a constant stays)
    implicit none
    integer(kind=4), intent(in) :: n
    real(kind=8), intent(in) :: v1(n), w(0:n), hz(n), dtpp
    real(kind=8), intent(inout) :: a(n)
    real(kind=8) :: fz(0:n), b(n)
    integer(kind=4) :: k
    call u3col(n, hz, a, w, fz)
    do k = 1, n
      b(k) = a(k) + 0.5_8*dtpp*(a(k)*(w(k)-w(k-1)) - (fz(k)-fz(k-1)))/v1(k)
    end do
    a = b
  end subroutine sl_halfstep

! ----------------------------------------------------------------------
  subroutine up3_x(q, f, fx, istr, iend, jstr, jend)
    ! UP3 flux (UPSTREAM_TS, compute_horiz_tracer_fluxes.h) of q through the
    ! x-faces istr..iend+1 of rows jstr..jend with the transports f: masked
    ! differences, edge extrapolation, upstream_ts_land_curv, the inflow
    ! correction at open edges
    use param, only: np_xi
    use dimensions, only: inode
    use grid, only: umask
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: q, f
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: fx
    real(kind=8) :: dd(istr-2:iend+2), cv(istr-2:iend+2)
    integer(kind=4) :: i, j, imin, imax
    imin = istr-1 ; imax = iend+1
    if (WESTERN_EDGE) imin = istr
    if (EASTERN_EDGE) imax = iend
    do j = jstr, jend
      do i = imin, imax+1
        dd(i) = (q(i,j)-q(i-1,j))*umask(i,j)
      end do
      if (WESTERN_EDGE) dd(istr-1) = dd(istr)
      if (EASTERN_EDGE) dd(iend+2) = dd(iend+1)
      if (upstream_ts_land_curv) then   ! two copies of the loop: no test inside
        do i = istr-1, iend+1
          cv(i) = dd(i+1)-dd(i)
          cv(i) = cv(i)*umask(i,j)*umask(i+1,j)
        end do
      else
        do i = istr-1, iend+1
          cv(i) = dd(i+1)-dd(i)
        end do
      end if
      do i = istr, iend+1
        fx(i,j) = 0.5_8*(q(i,j)+q(i-1,j))*f(i,j) - c6*(cv(i-1)*max(f(i,j),0._8) + cv(i)*min(f(i,j),0._8))
      end do
      if (obc_west) then
        if (WESTERN_EDGE) fx(istr,j) = fx(istr,j) + 0.5_8*(q(istr-1,j)-q(istr,j))*max(f(istr,j),0._8)
      endif
      if (obc_east) then
        if (EASTERN_EDGE) fx(iend+1,j) = fx(iend+1,j) + 0.5_8*(q(iend+1,j)-q(iend,j))*min(f(iend+1,j),0._8)
      endif
    end do
  end subroutine up3_x

! ----------------------------------------------------------------------
  subroutine up3_y(q, f, fy, istr, iend, jstr, jend)
    ! as up3_x for the y-faces jstr..jend+1 of columns istr..iend
    use param, only: np_eta
    use dimensions, only: jnode
    use grid, only: vmask
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: q, f
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: fy
    real(kind=8) :: dd(istr:iend,jstr-2:jend+2), cv(istr:iend,jstr-2:jend+2)
    integer(kind=4) :: i, j, jmin, jmax
    jmin = jstr-1 ; jmax = jend+1
    if (SOUTHERN_EDGE) jmin = jstr
    if (NORTHERN_EDGE) jmax = jend
    do j = jmin, jmax+1
      do i = istr, iend
        dd(i,j) = (q(i,j)-q(i,j-1))*vmask(i,j)
      end do
    end do
    if (SOUTHERN_EDGE) dd(:,jstr-1) = dd(:,jstr)
    if (NORTHERN_EDGE) dd(:,jend+2) = dd(:,jend+1)
    if (upstream_ts_land_curv) then   ! two copies of the loop: no test inside
      do j = jstr-1, jend+1
        do i = istr, iend
          cv(i,j) = dd(i,j+1)-dd(i,j)
          cv(i,j) = cv(i,j)*vmask(i,j)*vmask(i,j+1)
        end do
      end do
    else
      do j = jstr-1, jend+1
        do i = istr, iend
          cv(i,j) = dd(i,j+1)-dd(i,j)
        end do
      end do
    end if
    do j = jstr, jend+1
      do i = istr, iend
        fy(i,j) = 0.5_8*(q(i,j)+q(i,j-1))*f(i,j) - c6*(cv(i,j-1)*max(f(i,j),0._8) + cv(i,j)*min(f(i,j),0._8))
      end do
    end do
    if (obc_south) then
      if (SOUTHERN_EDGE) then
        do i = istr, iend
          fy(i,jstr) = fy(i,jstr) + 0.5_8*(q(i,jstr-1)-q(i,jstr))*max(f(i,jstr),0._8)
        end do
      end if
    endif
    if (obc_north) then
      if (NORTHERN_EDGE) then
        do i = istr, iend
          fy(i,jend+1) = fy(i,jend+1) + 0.5_8*(q(i,jend+1)-q(i,jend))*min(f(i,jend+1),0._8)
        end do
      end if
    endif
  end subroutine up3_y

! ----------------------------------------------------------------------
  subroutine sl_facevol(k, vx, vy, istr, iend, jstr, jend)
    ! face volumes of level k over the step, dt FlxU and dt FlxV on the wet
    ! faces and the river faces (sl_rfu, sl_rfv), 0 on the other land faces,
    ! on the tile and its halo
    use scalars, only: dt
    use ocean_vars, only: flxu, flxv
    use grid, only: umask, vmask
    implicit none
    integer(kind=4), intent(in) :: k, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: vx, vy
    integer(kind=4) :: i, j
    call sl_rivmask
    do j = jstr-2, jend+2
      do i = istr-2, iend+2
        vx(i,j) = dt*FlxU(i,j,k)*max(umask(i,j), sl_rfu(i,j))
        vy(i,j) = dt*FlxV(i,j,k)*max(vmask(i,j), sl_rfv(i,j))
      end do
    end do
  end subroutine sl_facevol

! ----------------------------------------------------------------------
  subroutine sl_rivmask
    ! the river faces (once): riv_uflx, riv_vflx are set on the halo too
    use river_frc, only: river_source, riv_uflx, riv_vflx
    use param, only: lm, mm
    implicit none
    if (allocated(sl_rfu)) return
    allocate(sl_rfu(GLOBAL_2D_ARRAY), sl_rfv(GLOBAL_2D_ARRAY))
    sl_rfu = 0._8 ; sl_rfv = 0._8
    if (.not. river_source) return
    where (abs(riv_uflx) > 1.e-3_8) sl_rfu = 1._8
    where (abs(riv_vflx) > 1.e-3_8) sl_rfv = 1._8
  end subroutine sl_rivmask

! ----------------------------------------------------------------------
  subroutine sl_rivconc(itrc, q, rcu, rcv, istr, iend, jstr, jend)
    ! concentrations of the river faces in the swept pass: itrc > 0 the
    ! river's tracer itrc, 0 the departure field's own value in the wet
    ! cell next to the face (q; X's buoyancy, as the key's volume sources),
    ! -1 none (an increment), -2 one (the shadow tracer)
    use river_frc, only: riv_uflx, riv_vflx, riv_trc
    use grid, only: rmask
    implicit none
    integer(kind=4), intent(in) :: itrc, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: q
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: rcu, rcv
    integer(kind=4) :: i, j
    rcu = 0._8 ; rcv = 0._8
    do j = jstr-2, jend+2
      do i = istr-1, iend+2
        if (sl_rfu(i,j) < 0.5_8) cycle
        if (itrc > 0) then
          rcu(i,j) = riv_trc(nint(riv_uflx(i,j)/10), itrc)
        else if (itrc == 0) then
          rcu(i,j) = q(i,j)*rmask(i,j) + q(i-1,j)*rmask(i-1,j)
        else if (itrc == -2) then
          rcu(i,j) = 1._8
        end if
      end do
    end do
    do j = jstr-1, jend+2
      do i = istr-2, iend+2
        if (sl_rfv(i,j) < 0.5_8) cycle
        if (itrc > 0) then
          rcv(i,j) = riv_trc(nint(riv_vflx(i,j)/10), itrc)
        else if (itrc == 0) then
          rcv(i,j) = q(i,j)*rmask(i,j) + q(i,j-1)*rmask(i,j-1)
        else if (itrc == -2) then
          rcv(i,j) = 1._8
        end if
      end do
    end do
  end subroutine sl_rivconc

! ----------------------------------------------------------------------
  subroutine sl_subpasses(msub, ic, istr, iend, jstr, jend)
    ! sub-passes per level for the current transports FlxU, FlxV and the
    ! volumes Hz^n: swept_flux_mod's criterion over the cells with a hot
    ! face or next to one (the cells the hot faces' fluxes reach), max over
    ! all ranks (one reduction); ic = 1 (the key's X) or 2 (T, S): the
    ! counts for the SL line. Stops above sl_msubmax, naming the cell.
    use dimensions, only: nz
    use param, only: ocean_grid_comm, iSW_corn, jSW_corn
    use scalars, only: iic
    use grid, only: pm, pn, rmask
    use swept_flux_mod, only: subpass_crit, subpass_count
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max
    use error_handling_mod, only: error_log
    use iso_fortran_env, only: output_unit
    implicit none
    integer(kind=4), intent(in) :: ic, istr, iend, jstr, jend
    integer(kind=4), intent(out) :: msub(nz)
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2) :: vx, vy
    logical :: hc(istr-2:iend+2,jstr-2:jend+2)
    real(kind=8) :: lc(nz), gc(nz), rv, cfc, dvx, dvy, cr
    integer(kind=4) :: i, j, k, ilo, ihi, jlo, jhi, ierr, lij(2,nz), nsw
    character(len=160) :: info
    real(kind=8) :: l2(nz), g2(nz)
    ! the criterion's terms at each level's largest cell, printed (SL_MSUB_T) when
    ! its count exceeds 16
    real(kind=8) :: lt(15,nz)
    call sl_ranges(istr, iend, jstr, jend, ilo, ihi, jlo, jhi)
    lc = 0._8 ; lt = 0._8
    do k = 1, nz
      if (.not. sl_lact(k)) cycle            ! (O2) no hot cell on this rank's levels without a hot face nearby
      call sl_facevol(k, vx, vy, istr, iend, jstr, jend)
      hc = .false.
      do j = jstr, jend
        do i = istr, iend+1
          if (sl_wu(i,j,k) > 0._8) then
            hc(i-1,j) = .true. ; hc(i,j) = .true.
          end if
        end do
      end do
      do j = jstr, jend+1
        do i = istr, iend
          if (sl_wv(i,j,k) > 0._8) then
            hc(i,j-1) = .true. ; hc(i,j) = .true.
          end if
        end do
      end do
      do j = max(jlo,jstr-1), min(jhi,jend+1)
        do i = max(ilo,istr-1), min(ihi,iend+1)
          if (rmask(i,j) < 0.5_8) cycle
          ! the boundary row at a physical edge (ilo, ihi, jlo, jhi there; outside the loop elsewhere) is not
          ! advanced by the passes and supplies inflow at the boundary value: it sets no sub-passes (counted with
          ! the faces it has in range, an inflow cell there asked for about 1000 C passes)
          if (i == ilo .or. i == ihi .or. j == jlo .or. j == jhi) cycle
          if (.not. (hc(i,j) .or. hc(max(i-1,istr-1),j) .or. hc(min(i+1,iend+1),j) .or.&
          &          hc(i,max(j-1,jstr-1)) .or. hc(i,min(j+1,jend+1)))) cycle
          rv = pm(i,j)*pn(i,j)/sl_hz0(i,j,k)
          cfc = 0._8 ; dvx = 0._8 ; dvy = 0._8
          if (i+1 <= ihi) then
            dvx = dvx + vx(i+1,j) ; cfc = max(cfc, max(vx(i+1,j),0._8)*rv)
          end if
          if (i > ilo) then
            dvx = dvx - vx(i,j) ; cfc = max(cfc, -min(vx(i,j),0._8)*rv)
          end if
          if (j+1 <= jhi) then
            dvy = dvy + vy(i,j+1) ; cfc = max(cfc, max(vy(i,j+1),0._8)*rv)
          end if
          if (j > jlo) then
            dvy = dvy - vy(i,j) ; cfc = max(cfc, -min(vy(i,j),0._8)*rv)
          end if
          cr = sl_crit(cfc, dvx, dvy, rv, sl_keept(k))
          if (cr > lc(k)) then
            lc(k) = cr ; lij(1,k) = i ; lij(2,k) = j
            lt(:,k) = [cr, cfc, dvx*rv, dvy*rv, 1._8 - (dvx+dvy)*rv, merge(1._8, 0._8, sl_keept(k)), sl_hz0(i,j,k),&
            &          rmask(i-1,j), rmask(i+1,j), rmask(i,j-1), rmask(i,j+1), vx(i,j)*rv, vx(i+1,j)*rv,&
            &          vy(i,j)*rv, vy(i,j+1)*rv]
          end if
        end do
      end do
    end do
    call mpi_allreduce(lc, gc, nz, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    l2 = 0._8                                ! levels with a swept face above c2d sl_c2pass
    if (sl_c2pass > 0._8) then
      do k = 1, nz
        if (.not. sl_lact(k)) cycle
        do j = jstr, jend
          do i = istr, iend+1
            if (sl_wu(i,j,k) > 0._8 .and. sl_c2u(i,j,k) > sl_c2pass) l2(k) = 1._8
          end do
        end do
        do j = jstr, jend+1
          do i = istr, iend
            if (sl_wv(i,j,k) > 0._8 .and. sl_c2v(i,j,k) > sl_c2pass) l2(k) = 1._8
          end do
        end do
      end do
      call mpi_allreduce(l2, g2, nz, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    end if
    nsw = 0
    do k = 1, nz
      msub(k) = sl_count(gc(k))
      if (sl_c2pass > 0._8 .and. g2(k) > 0.5_8) msub(k) = max(msub(k), 2)
      if (sl_levhot(k)) nsw = nsw + msub(k)
      if (msub(k) > sl_msubmax .and. lc(k) >= gc(k) .and. lc(k) > 0._8)&
      &  write(*,'(1x,A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'SL_ADV: step ', iic, ', level ', k, ': ', msub(k),&
      &  ' tracer sub-passes, set by the cell (', lij(1,k)+iSW_corn, ', ', lij(2,k)+jSW_corn, ')'
      ! above 16 (the former fixed cap), the terms of the criterion at that cell: step, ic, level, count, cell;
      ! crit, cfc (largest outflow fraction), dvx rv, dvy rv (net x, y outflow fractions), pseudo-volume
      ! 1 - (dvx + dvy) rv, floored (a level with a kept face), Hz^n, rmask W E S N, face volume fractions
      ! vx(i) rv, vx(i+1) rv, vy(j) rv, vy(j+1) rv (positive = towards +x / +y)
      if (msub(k) > 16 .and. lc(k) >= gc(k) .and. lc(k) > 0._8)&
      &  write(*,'(1x,A,I7,I2,I4,I5,2I5,15ES11.3)') 'SL_MSUB_T ', iic, ic, k, msub(k), lij(1,k)+iSW_corn,&
      &  lij(2,k)+jSW_corn, lt(:,k)
    end do
    flush(output_unit)                     ! the line above must reach the log before the abort
    sl_cnt(2*ic-1) = max(sl_cnt(2*ic-1), maxval(msub)) ; sl_cnt(2*ic) = max(sl_cnt(2*ic), nsw)
    if (maxval(msub) > sl_msubmax) then
      write(info,'(A,I0,A,I0,A,I0,A)') 'step ', iic, ': a level needs ', maxval(msub), ' tracer sub-passes (more than ',&
      &  sl_msubmax, '; the cell is in the SL_ADV line above): shorten dt'
      call error_log%raise_global(context=module_name//"/sl_subpasses", info=info)
      call error_log%abort_check()
    end if
  end subroutine sl_subpasses

! ----------------------------------------------------------------------
  subroutine sl_sweep(k, msub, vx, vy, q, Fsx, Fsy, istr, iend, jstr, jend, rtrc, idle)
    ! level k: the swept fluxes (volume x concentration over the step) of q
    ! (valid on the 2-point halo or the boundary row) through the x-faces
    ! istr..iend+1 x jstr..jend and the y-faces istr..iend x jstr..jend+1,
    ! as msub Lin-Rood passes of the face volumes vx/msub, vy/msub in the
    ! level-n volumes, each pass from the previous one's concentrations
    ! (exchanged; the same on all ranks when msub > 1); summed over passes.
    ! River faces carry the concentrations of sl_rivconc(rtrc).
    use river_frc, only: river_source
    use dimensions, only: nz
    use grid, only: pm, pn
    use roms_mpi, only: exchange_xxx
    use swept_flux_mod, only: lr_coef, lr_fluxes
    implicit none
    integer(kind=4), intent(in) :: k, msub, istr, iend, jstr, jend, rtrc
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: vx, vy, q
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: Fsx, Fsy
    logical, intent(in), optional :: idle  ! (O2) no hot face here or next door: only the passes' exchanges
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2) :: vol, cc, vxf, cxf, vyf, cyf, dnx, dny,&
    &                                                      Fx, Fy, Fxi, Fyi, sx, sy, dx2, dy2, rcu, rcv
    real(kind=8), allocatable, dimension(:,:), save :: qs, vs
    real(kind=8) :: fm
    integer(kind=4) :: i, j, isub, ilo, ihi, jlo, jhi
    call sl_ranges(istr, iend, jstr, jend, ilo, ihi, jlo, jhi)
    if (.not. allocated(qs)) then
      allocate(qs(istr-2:iend+2,jstr-2:jend+2), vs(istr-2:iend+2,jstr-2:jend+2))
      qs = 0._8 ; vs = 0._8
    end if
    if (present(idle)) then
      if (idle) then                         ! the neighbours read halos of start values from here (finite, and
        !                                      the same whatever the run's history: a restart repeats them)
        Fsx = 0._8 ; Fsy = 0._8
        if (msub > 1) then
          do j = jlo, jhi
            do i = ilo, ihi
              qs(i,j) = q(i,j) ; vs(i,j) = sl_hz0(i,j,k)
            end do
          end do
        end if
        do isub = 2, msub
          call exchange_xxx(qs, vs)
        end do
        return
      end if
    end if
    fm = 1._8/dble(msub)
    do j = jlo, jhi
      do i = ilo, ihi
        qs(i,j) = q(i,j)
        vs(i,j) = sl_hz0(i,j,k)
        vol(i,j) = sl_hz0(i,j,k)/(pm(i,j)*pn(i,j))
      end do
    end do
    do j = jstr, jend
      do i = istr, iend
        cc(i,j) = sl_hz0(i,j,k)*q(i,j)
      end do
    end do
    Fsx = 0._8 ; Fsy = 0._8
    if (river_source) call sl_rivconc(rtrc, q, rcu, rcv, istr, iend, jstr, jend)
    do isub = 1, msub
      if (isub > 1) then
        ! pseudo-volumes and concentrations after the previous passes
        ! (interior; the boundary rows keep the start values)
        do j = jstr, jend
          do i = istr, iend
            vs(i,j) = sl_hz0(i,j,k) - dble(isub-1)*fm*pm(i,j)*pn(i,j)*(vx(i+1,j)-vx(i,j)+vy(i,j+1)-vy(i,j))
            if (sl_keept(k)) then                ! (e) the floor: a drained cell keeps its concentration
              if (vs(i,j) < sl_vfloor*sl_hz0(i,j,k)) then
                vs(i,j) = sl_vfloor*sl_hz0(i,j,k)
              else
                qs(i,j) = cc(i,j)/vs(i,j)
              end if
            else
              if (vs(i,j) > 0._8) qs(i,j) = cc(i,j)/vs(i,j)
            end if
          end do
        end do
        call exchange_xxx(qs, vs)
        do j = jlo, jhi
          do i = ilo, ihi
            vol(i,j) = vs(i,j)/(pm(i,j)*pn(i,j))
          end do
        end do
      end if
      call lr_coef(vol, vx, vy, fm, vxf, cxf, vyf, cyf, dnx, dny, istr, iend, jstr, jend, ilo, ihi, jlo, jhi)
      if (river_source) then
        call lr_fluxes(qs, vol, vxf, cxf, vyf, cyf, dnx, dny, Fx, Fy, Fxi, Fyi, sx, sy, dx2, dy2,&
        &              istr, iend, jstr, jend, ilo, ihi, jlo, jhi, sl_rfu, rcu, sl_rfv, rcv)
      else
        call lr_fluxes(qs, vol, vxf, cxf, vyf, cyf, dnx, dny, Fx, Fy, Fxi, Fyi, sx, sy, dx2, dy2,&
        &              istr, iend, jstr, jend, ilo, ihi, jlo, jhi)
      end if
      do j = jstr, jend
        do i = istr, iend+1
          Fsx(i,j) = Fsx(i,j) + Fx(i,j)
        end do
      end do
      do j = jstr, jend+1
        do i = istr, iend
          Fsy(i,j) = Fsy(i,j) + Fy(i,j)
        end do
      end do
      if (isub < msub) then
        do j = jstr, jend
          do i = istr, iend
            cc(i,j) = cc(i,j) - pm(i,j)*pn(i,j)*(Fx(i+1,j)-Fx(i,j)+Fy(i,j+1)-Fy(i,j))
          end do
        end do
      end if
    end do
  end subroutine sl_sweep

! ----------------------------------------------------------------------
  subroutine sl_sweep2(k, msub, vx, vy, q1, q2, Fsx1, Fsy1, Fsx2, Fsy2, istr, iend, jstr, jend, rtrc1, rtrc2, idle)
    ! sl_sweep for two fields q1, q2 of level k, which share the face volumes, the level-n volumes and the sub-pass
    ! count. Per pass: each field's concentrations by sl_sweep's own loop (the pseudo-volumes vs do not depend on
    ! the field and are set by both loops), ONE exchange of (qs1, qs2, vs) in place of two of (qs, vs), vol and the
    ! Lin-Rood coefficients once (lr_coef), and each field's fluxes (lr_fluxes) with its own river concentrations
    ! (rtrc1, rtrc2). An idle rank sends the start values, as sl_sweep does
    !DIR$ ATTRIBUTES NOINLINE :: sl_sweep2
    use river_frc, only: river_source
    use dimensions, only: nz
    use grid, only: pm, pn
    use roms_mpi, only: exchange_xxx
    use swept_flux_mod, only: lr_coef, lr_fluxes
    implicit none
    integer(kind=4), intent(in) :: k, msub, istr, iend, jstr, jend, rtrc1, rtrc2
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: vx, vy, q1, q2
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: Fsx1, Fsy1, Fsx2, Fsy2
    logical, intent(in) :: idle
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2) :: vol, cc1, cc2, vxf, cxf, vyf, cyf, dnx, dny,&
    &                                                      Fx, Fy, Fxi, Fyi, sx, sy, dx2, dy2, rcu1, rcv1, rcu2, rcv2
    real(kind=8), allocatable, dimension(:,:), save :: qs1, qs2, vs
    real(kind=8) :: fm
    integer(kind=4) :: i, j, isub, ilo, ihi, jlo, jhi
    call sl_ranges(istr, iend, jstr, jend, ilo, ihi, jlo, jhi)
    if (.not. allocated(qs1)) then
      allocate(qs1(istr-2:iend+2,jstr-2:jend+2), qs2(istr-2:iend+2,jstr-2:jend+2), vs(istr-2:iend+2,jstr-2:jend+2))
      qs1 = 0._8 ; qs2 = 0._8 ; vs = 0._8
    end if
    if (idle) then
      Fsx1 = 0._8 ; Fsy1 = 0._8 ; Fsx2 = 0._8 ; Fsy2 = 0._8
      if (msub > 1) then
        do j = jlo, jhi
          do i = ilo, ihi
            qs1(i,j) = q1(i,j) ; qs2(i,j) = q2(i,j) ; vs(i,j) = sl_hz0(i,j,k)
          end do
        end do
      end if
      do isub = 2, msub
        call exchange_xxx(qs1, qs2, vs)
      end do
      return
    end if
    fm = 1._8/dble(msub)
    do j = jlo, jhi
      do i = ilo, ihi
        qs1(i,j) = q1(i,j)
        vs(i,j) = sl_hz0(i,j,k)
        vol(i,j) = sl_hz0(i,j,k)/(pm(i,j)*pn(i,j))
      end do
    end do
    do j = jlo, jhi
      do i = ilo, ihi
        qs2(i,j) = q2(i,j)
      end do
    end do
    do j = jstr, jend
      do i = istr, iend
        cc1(i,j) = sl_hz0(i,j,k)*q1(i,j)
      end do
    end do
    do j = jstr, jend
      do i = istr, iend
        cc2(i,j) = sl_hz0(i,j,k)*q2(i,j)
      end do
    end do
    Fsx1 = 0._8 ; Fsy1 = 0._8 ; Fsx2 = 0._8 ; Fsy2 = 0._8
    if (river_source) then
      call sl_rivconc(rtrc1, q1, rcu1, rcv1, istr, iend, jstr, jend)
      call sl_rivconc(rtrc2, q2, rcu2, rcv2, istr, iend, jstr, jend)
    end if
    do isub = 1, msub
      if (isub > 1) then
        ! pseudo-volumes and concentrations after the previous passes
        ! (interior; the boundary rows keep the start values)
        do j = jstr, jend
          do i = istr, iend
            vs(i,j) = sl_hz0(i,j,k) - dble(isub-1)*fm*pm(i,j)*pn(i,j)*(vx(i+1,j)-vx(i,j)+vy(i,j+1)-vy(i,j))
            if (sl_keept(k)) then                ! (e) the floor: a drained cell keeps its concentration
              if (vs(i,j) < sl_vfloor*sl_hz0(i,j,k)) then
                vs(i,j) = sl_vfloor*sl_hz0(i,j,k)
              else
                qs1(i,j) = cc1(i,j)/vs(i,j)
              end if
            else
              if (vs(i,j) > 0._8) qs1(i,j) = cc1(i,j)/vs(i,j)
            end if
          end do
        end do
        do j = jstr, jend                        ! the same loop for the second field (vs takes the same values)
          do i = istr, iend
            vs(i,j) = sl_hz0(i,j,k) - dble(isub-1)*fm*pm(i,j)*pn(i,j)*(vx(i+1,j)-vx(i,j)+vy(i,j+1)-vy(i,j))
            if (sl_keept(k)) then
              if (vs(i,j) < sl_vfloor*sl_hz0(i,j,k)) then
                vs(i,j) = sl_vfloor*sl_hz0(i,j,k)
              else
                qs2(i,j) = cc2(i,j)/vs(i,j)
              end if
            else
              if (vs(i,j) > 0._8) qs2(i,j) = cc2(i,j)/vs(i,j)
            end if
          end do
        end do
        call exchange_xxx(qs1, qs2, vs)
        do j = jlo, jhi
          do i = ilo, ihi
            vol(i,j) = vs(i,j)/(pm(i,j)*pn(i,j))
          end do
        end do
      end if
      call lr_coef(vol, vx, vy, fm, vxf, cxf, vyf, cyf, dnx, dny, istr, iend, jstr, jend, ilo, ihi, jlo, jhi)
      if (river_source) then
        call lr_fluxes(qs1, vol, vxf, cxf, vyf, cyf, dnx, dny, Fx, Fy, Fxi, Fyi, sx, sy, dx2, dy2,&
        &              istr, iend, jstr, jend, ilo, ihi, jlo, jhi, sl_rfu, rcu1, sl_rfv, rcv1)
      else
        call lr_fluxes(qs1, vol, vxf, cxf, vyf, cyf, dnx, dny, Fx, Fy, Fxi, Fyi, sx, sy, dx2, dy2,&
        &              istr, iend, jstr, jend, ilo, ihi, jlo, jhi)
      end if
      do j = jstr, jend
        do i = istr, iend+1
          Fsx1(i,j) = Fsx1(i,j) + Fx(i,j)
        end do
      end do
      do j = jstr, jend+1
        do i = istr, iend
          Fsy1(i,j) = Fsy1(i,j) + Fy(i,j)
        end do
      end do
      if (isub < msub) then
        do j = jstr, jend
          do i = istr, iend
            cc1(i,j) = cc1(i,j) - pm(i,j)*pn(i,j)*(Fx(i+1,j)-Fx(i,j)+Fy(i,j+1)-Fy(i,j))
          end do
        end do
      end if
      if (river_source) then
        call lr_fluxes(qs2, vol, vxf, cxf, vyf, cyf, dnx, dny, Fx, Fy, Fxi, Fyi, sx, sy, dx2, dy2,&
        &              istr, iend, jstr, jend, ilo, ihi, jlo, jhi, sl_rfu, rcu2, sl_rfv, rcv2)
      else
        call lr_fluxes(qs2, vol, vxf, cxf, vyf, cyf, dnx, dny, Fx, Fy, Fxi, Fyi, sx, sy, dx2, dy2,&
        &              istr, iend, jstr, jend, ilo, ihi, jlo, jhi)
      end if
      do j = jstr, jend
        do i = istr, iend+1
          Fsx2(i,j) = Fsx2(i,j) + Fx(i,j)
        end do
      end do
      do j = jstr, jend+1
        do i = istr, iend
          Fsy2(i,j) = Fsy2(i,j) + Fy(i,j)
        end do
      end do
      if (isub < msub) then
        do j = jstr, jend
          do i = istr, iend
            cc2(i,j) = cc2(i,j) - pm(i,j)*pn(i,j)*(Fx(i+1,j)-Fx(i,j)+Fy(i,j+1)-Fy(i,j))
          end do
        end do
      end if
    end do
  end subroutine sl_sweep2

! ----------------------------------------------------------------------
  subroutine sl_wave_incr(ua, va, e)
    ! e(:,:,:,itrc), itrc = 1..iTandS, interior cells: dt A(sl_tref; PF,
    ! W_PF), the advective-form change of the reference T, S by the
    ! projected transport PF of the velocity ua, va (Hz^n dn_u ua, column
    ! mean removed per face as imex_rhs_transport, closed faces 0) and its
    ! column recursion W_PF (0 at bottom and top): UP3 faces horizontally,
    ! thickness-aware U3 interfaces vertically. The wave increment of T, S
    ! over the step at that velocity's level (the T, S counterpart of the
    ! A(b_ref; PF, W_PF) that imex_advb_rhs removes from X).
    use dimensions, only: nz
    use grid, only: umask, vmask, dn_u, dm_v
    use tracers, only: iTandS
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x, lm, mm
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: ua, va
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz,iTandS), intent(inout) :: e
    real(kind=8), allocatable, dimension(:,:,:), save :: pfu, pfv
    real(kind=8), allocatable, dimension(:,:), save :: fx, fy
    real(kind=8) :: sf, hs
    integer(kind=4) :: i, j, k, itrc
    integer(kind=4), save :: tile = 0
# include "compute_tile_bounds.h"
    if (.not. allocated(pfu)) then
      allocate(pfu(istr-2:iend+2,jstr-2:jend+2,nz), pfv(istr-2:iend+2,jstr-2:jend+2,nz))
      allocate(fx(istr-2:iend+2,jstr-2:jend+2), fy(istr-2:iend+2,jstr-2:jend+2))
      pfu = 0._8 ; pfv = 0._8 ; fx = 0._8 ; fy = 0._8
    end if
    do j = jstr, jend
      do i = istr, iend+1
        sf = 0._8 ; hs = 0._8
        do k = 1, nz
          pfu(i,j,k) = 0.5_8*(sl_hz0(i,j,k)+sl_hz0(i-1,j,k))*dn_u(i,j)*ua(i,j,k)*umask(i,j)
          sf = sf + pfu(i,j,k) ; hs = hs + 0.5_8*(sl_hz0(i,j,k)+sl_hz0(i-1,j,k))
        end do
        do k = 1, nz
          if (umask(i,j) > 0.5_8) then
            pfu(i,j,k) = pfu(i,j,k) - 0.5_8*(sl_hz0(i,j,k)+sl_hz0(i-1,j,k))*sf/hs
          else
            pfu(i,j,k) = 0._8
          end if
        end do
      end do
    end do
    do j = jstr, jend+1
      do i = istr, iend
        sf = 0._8 ; hs = 0._8
        do k = 1, nz
          pfv(i,j,k) = 0.5_8*(sl_hz0(i,j,k)+sl_hz0(i,j-1,k))*dm_v(i,j)*va(i,j,k)*vmask(i,j)
          sf = sf + pfv(i,j,k) ; hs = hs + 0.5_8*(sl_hz0(i,j,k)+sl_hz0(i,j-1,k))
        end do
        do k = 1, nz
          if (vmask(i,j) > 0.5_8) then
            pfv(i,j,k) = pfv(i,j,k) - 0.5_8*(sl_hz0(i,j,k)+sl_hz0(i,j-1,k))*sf/hs
          else
            pfv(i,j,k) = 0._8
          end if
        end do
      end do
    end do
    do itrc = 1, iTandS
      ! horizontal: the advective form per level into e
      do k = 1, nz
        call up3_x(sl_tref(:,:,k,itrc), pfu(:,:,k), fx, istr, iend, jstr, jend)
        call up3_y(sl_tref(:,:,k,itrc), pfv(:,:,k), fy, istr, iend, jstr, jend)
        do j = jstr, jend
          do i = istr, iend
            e(i,j,k,itrc) = fx(i+1,j) - fx(i,j) + fy(i,j+1) - fy(i,j) - sl_tref(i,j,k,itrc)*&
            &               (pfu(i+1,j,k) - pfu(i,j,k) + pfv(i,j+1,k) - pfv(i,j,k))
          end do
        end do
      end do
    end do
    ! vertical, column by column, and the scaling, for every tracer
    call sl_wave_vcol(pfu, pfv, e, istr, iend, jstr, jend)
  end subroutine sl_wave_incr

! ----------------------------------------------------------------------
  subroutine sl_wave_vcol(pfu, pfv, e, istr, iend, jstr, jend)
    ! sl_wave_incr's vertical part and scaling, column by column, once the horizontal part of every tracer is in e.
    ! What the tracers share is computed once a column: W_PF, the column recursion of the projected transports
    ! pfu, pfv (0 at bottom and top), and the column of Hz. Then, per tracer: the U3 interface values (u3col), the
    ! advective form of the vertical term, and the scaling of the sum into e
    !DIR$ ATTRIBUTES NOINLINE :: sl_wave_vcol
    use dimensions, only: nz
    use scalars, only: dt
    use grid, only: pm, pn, rmask
    use tracers, only: iTandS
    use param, only: lm, mm
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2,nz), intent(in) :: pfu, pfv
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz,iTandS), intent(inout) :: e
    real(kind=8) :: q(nz), hzc(nz), w(0:nz), fz(0:nz), az
    integer(kind=4) :: i, j, k, itrc
    do j = jstr, jend
      do i = istr, iend
        w(0) = 0._8 ; w(nz) = 0._8
        do k = 1, nz-1
          w(k) = w(k-1) - (pfu(i+1,j,k) - pfu(i,j,k) + pfv(i,j+1,k) - pfv(i,j,k))
        end do
        do k = 1, nz
          hzc(k) = sl_hz0(i,j,k)
        end do
        do itrc = 1, iTandS
          do k = 1, nz
            q(k) = sl_tref(i,j,k,itrc)
          end do
          call u3col(nz, hzc, q, w, fz)
          do k = 1, nz
            az = fz(k) - q(k)*w(k) - fz(k-1) + q(k)*w(k-1)
            e(i,j,k,itrc) = -dt*pm(i,j)*pn(i,j)/sl_hz0(i,j,k)*(e(i,j,k,itrc) + az)*rmask(i,j)
          end do
        end do
      end do
    end do
  end subroutine sl_wave_vcol

! ----------------------------------------------------------------------
  subroutine sl_ts_prep
    ! Every step with sl_adv, after set_HUV1, omega and rho_eos(nrhs), before
    ! step3d_uv1: the IMEX corrector weights of the step, the T, S wave
    ! increments e^n (u^n) and E = e^(n-1) (u^(n-1)) + Gd/Hz^n with halos,
    ! and (imex_corr_adv = 1) the swept change of X (sl_x_prep). Nothing to
    ! do on a step with no hot face and no carried Gd.
    use dimensions, only: nz
    use ocean_vars, only: u, v
    use scalars, only: nstp
    use tracers, only: iTandS
    use roms_mpi, only: exchange_xxx
    use imex_igw, only: wflx_corr, u_nm1, v_nm1, imex_corr_adv, advb_sl
    use timers, only: reg_tic, reg_toc, rg_sl_trc, rg_sl_wave, rg_sl_xprep
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use param, only: lm, mm
    implicit none
    integer(kind=4) :: i, j, k, itrc
    integer(kind=4), save :: tile = 0
# include "compute_tile_bounds.h"
    advb_sl = .false.
    sl_nu = wflx_corr(3) ; sl_rho = wflx_corr(4) ; sl_wth = wflx_corr(1) + wflx_corr(2)
    call sl_uv_prep                       ! swept momentum: weights, volumes, departure fields
    if (.not. sl_on) return
    call reg_tic(rg_sl_trc)
    if (sl_anyhot) then
      call reg_tic(rg_sl_wave)
      call sl_wave_incr(u(:,:,:,nstp), v(:,:,:,nstp), sl_en)
      call reg_toc(rg_sl_wave)
      call reg_tic(rg_sl_wave)
      call sl_wave_incr(u_nm1, v_nm1, sl_et)
      call reg_toc(rg_sl_wave)
      if (sl_hotprev) then
        do itrc = 1, iTandS
          do k = 1, nz
            do j = jstr, jend
              do i = istr, iend
                sl_et(i,j,k,itrc) = sl_et(i,j,k,itrc) + sl_gd(i,j,k,itrc)/sl_hz0(i,j,k)
              end do
            end do
          end do
        end do
      end if
      if (iTandS == 2) then
        call exchange_xxx(sl_en(:,:,:,1), sl_en(:,:,:,2), sl_et(:,:,:,1), sl_et(:,:,:,2))
      else
        call exchange_xxx(sl_en(:,:,:,1), sl_et(:,:,:,1))
      end if
    end if
    if (imex_corr_adv == 1) then
      call reg_tic(rg_sl_xprep)
      call sl_x_prep(istr, iend, jstr, jend)
      call reg_toc(rg_sl_xprep)
    end if
    call reg_toc(rg_sl_trc)
  end subroutine sl_ts_prep

! ----------------------------------------------------------------------
  subroutine sl_x_prep(istr, iend, jstr, jend)
    ! imex_corr_adv = 1: advb_slrt = the change of the corrector's explicit
    ! advective rate of b that the swept step makes, in X's terms (b* =
    ! -g rho_b/rho0 at level n+1/2, the transports FlxU, FlxV and We of the
    ! corrector-stage omega at the solve, volumes Hz^n): on hot faces
    ! w (F_swept(b~)/dt - F_UP3(b*)), b~ the buoyancy of the departure
    ! fields T~, S~ (b* + the EOS difference); in hot columns the explicit
    ! vertical flux at the half-stepped pseudo-density level; the arrival
    ! term rho Gd_b of the carried T, S increments (EOS difference). The
    ! horizontal and vertical parts in flux form, divided by Hz^n.
    use eos_vars, only: rho1, rho             ! rho_b: rho1 (eos = 'nonlinear') or rho ('linear')
    use numerics_settings_mod, only: nonlin_eos
    use dimensions, only: nz, inode, jnode
    use param, only: np_xi, np_eta
    use scalars, only: dt, g, rho0, nstp
    use ocean_vars, only: hz, flxu, flxv, we, wi
    use grid, only: pm, pn, rmask, umask, vmask
    use tracers, only: t, iTandS
    use param, only: itemp, isalt, lm, mm, iSW_corn, jSW_corn
    use rho_eos_mod, only: rho_eos_point, rho_eos_point_lin   ! eos = 'nonlinear', 'linear'
    use roms_mpi, only: exchange_xxx
    use imex_igw, only: advb_slrt, advb_sl
    use timers, only: reg_tic, reg_toc, rg_sl_sweep
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8), allocatable, dimension(:,:,:), save :: bs, bt, bnum
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2) :: vx, vy, fu, fv, fxs, fys, Fsx, Fsy, dfx, dfy
    real(kind=8) :: ga, dp, tt, ss, wx, cw, gd, czv, v1(nz), wxg(nz), a(nz), bl(nz), qq(nz), hzc(nz), w(0:nz),&
    &               fzb(0:nz), fzs(0:nz)
    integer(kind=4) :: i, j, k, i0, i1, j0, j1, msub(nz)
    logical :: hot
    real(kind=8) :: czb, czt, czc        ! SL_VPASS
    logical :: vpc
    vp_l = 0._8
    if (.not. allocated(advb_slrt)) then
      allocate(advb_slrt(GLOBAL_2D_ARRAY,nz)) ; advb_slrt = 0._8
    end if
    if (.not. allocated(bs)) then
      allocate(bs(GLOBAL_2D_ARRAY,nz), bt(GLOBAL_2D_ARRAY,nz), bnum(GLOBAL_2D_ARRAY,nz))
      bs = 0._8 ; bt = 0._8 ; bnum = 0._8
    end if
    advb_slrt = 0._8
    ga = -g/rho0
    if (sl_anyhot) then
      ! b* and b~ on the owned cells and the ghost rows at physical edges, then the halos
      i0 = istr ; i1 = iend ; j0 = jstr ; j1 = jend
      if (WESTERN_EDGE) i0 = istr-1
      if (EASTERN_EDGE) i1 = iend+1
      if (SOUTHERN_EDGE) j0 = jstr-1
      if (NORTHERN_EDGE) j1 = jend+1
      ss = 34.5_8
      if (nonlin_eos) then                       ! rho_b = rho1, rho_eos_point at dpth = 0
        do k = 1, nz
          do j = j0, j1
            do i = i0, i1
              dp = 0._8
              bs(i,j,k) = ga*rho1(i,j,k)
              if (.not. sl_lact(k)) cycle          ! (O2) b~ only where the sweeps need it
              tt = t(i,j,k,nstp,itemp) + sl_nu*sl_en(i,j,k,1) + sl_rho*sl_et(i,j,k,1)
              if (iTandS > 1) ss = t(i,j,k,nstp,isalt) + sl_nu*sl_en(i,j,k,iTandS) + sl_rho*sl_et(i,j,k,iTandS)
              bt(i,j,k) = rho_eos_point(tt, ss, dp)
              tt = t(i,j,k,3,itemp)
              if (iTandS > 1) ss = t(i,j,k,3,isalt)
              bt(i,j,k) = bs(i,j,k) + ga*(bt(i,j,k) - rho_eos_point(tt, ss, dp))*rmask(i,j)
            end do
          end do
        end do
      else                                       ! eos = 'linear': rho_b = rho
        do k = 1, nz
          do j = j0, j1
            do i = i0, i1
              bs(i,j,k) = ga*rho(i,j,k)
              if (.not. sl_lact(k)) cycle          ! (O2) b~ only where the sweeps need it
              tt = t(i,j,k,nstp,itemp) + sl_nu*sl_en(i,j,k,1) + sl_rho*sl_et(i,j,k,1)
              if (iTandS > 1) ss = t(i,j,k,nstp,isalt) + sl_nu*sl_en(i,j,k,iTandS) + sl_rho*sl_et(i,j,k,iTandS)
              bt(i,j,k) = rho_eos_point_lin(tt, ss)
              tt = t(i,j,k,3,itemp)
              if (iTandS > 1) ss = t(i,j,k,3,isalt)
              bt(i,j,k) = bs(i,j,k) + ga*(bt(i,j,k) - rho_eos_point_lin(tt, ss))*rmask(i,j)
            end do
          end do
        end do
      endif
      call exchange_xxx(bs, bt)
      call sl_subpasses(msub, 1, istr, iend, jstr, jend)
      ! per level: content numerator Hz^n b~ - dt pm pn div(F_UP3(b*) + dF), and the horizontal change
      do k = 1, nz
        if (.not. sl_lact(k)) then           ! (O2) no hot face here or next door: no change, no numerator
          if (sl_levhot(k)) then
            call reg_tic(rg_sl_sweep)
            call sl_sweep(k, msub(k), vx, vy, bs(:,:,k), Fsx, Fsy, istr, iend, jstr, jend, 0, idle=.true.)
            call reg_toc(rg_sl_sweep)
          end if
          cycle
        end if
        do j = jstr-2, jend+2
          do i = istr-2, iend+2
            fu(i,j) = FlxU(i,j,k)*umask(i,j) ; fv(i,j) = FlxV(i,j,k)*vmask(i,j)
          end do
        end do
        call up3_x(bs(:,:,k), fu, fxs, istr, iend, jstr, jend)
        call up3_y(bs(:,:,k), fv, fys, istr, iend, jstr, jend)
        dfx = 0._8 ; dfy = 0._8
        if (sl_levhot(k)) then
          call sl_facevol(k, vx, vy, istr, iend, jstr, jend)
          call reg_tic(rg_sl_sweep)
          call sl_sweep(k, msub(k), vx, vy, bt(:,:,k), Fsx, Fsy, istr, iend, jstr, jend, 0)
          call reg_toc(rg_sl_sweep)
          do j = jstr, jend
            do i = istr, iend+1
              if (sl_wu(i,j,k) > 0._8) dfx(i,j) = sl_wu(i,j,k)*(Fsx(i,j)/dt - fxs(i,j))
            end do
          end do
          do j = jstr, jend+1
            do i = istr, iend
              if (sl_wv(i,j,k) > 0._8) dfy(i,j) = sl_wv(i,j,k)*(Fsy(i,j)/dt - fys(i,j))
            end do
          end do
        end if
        do j = jstr, jend
          do i = istr, iend
            advb_slrt(i,j,k) = -pm(i,j)*pn(i,j)/sl_hz0(i,j,k)*(dfx(i+1,j)-dfx(i,j)+dfy(i,j+1)-dfy(i,j))
            bnum(i,j,k) = sl_hz0(i,j,k)*bt(i,j,k) - dt*pm(i,j)*pn(i,j)*(fxs(i+1,j)+dfx(i+1,j)-fxs(i,j)-dfx(i,j)&
            &           + fys(i,j+1)+dfy(i,j+1)-fys(i,j)-dfy(i,j))
          end do
        end do
      end do
      ! hot columns: the explicit vertical flux of We at the blend of b* and the half-stepped
      ! pseudo-density, against X's U3 flux of b*
      do j = jstr, jend
        do i = istr, iend
          if (rmask(i,j) < 0.5_8) cycle
          hot = .false.
          do k = 1, nz
            call sl_cellw(i, j, k, wx, cw)
            if (wx > 0._8) hot = .true.
          end do
          if (.not. hot) cycle
          do k = 1, nz
            v1(k) = sl_hz0(i,j,k) - dt*pm(i,j)*pn(i,j)*(FlxU(i+1,j,k)*umask(i+1,j) - FlxU(i,j,k)*umask(i,j)&
            &     + FlxV(i,j+1,k)*vmask(i,j+1) - FlxV(i,j,k)*vmask(i,j))
            hzc(k) = Hz(i,j,k) ; qq(k) = bs(i,j,k)
            call sl_cellw(i, j, k, wxg(k), cw)
            if (wxg(k) > 0._8 .and. v1(k) >= sl_v1min*sl_hz0(i,j,k)) then
              a(k) = bnum(i,j,k)/v1(k)
            else                                     ! as sl_vflux: the pseudo-density only where defined
              a(k) = qq(k) ; v1(k) = hzc(k) ; wxg(k) = 0._8
            end if
          end do
          w(0) = 0._8 ; w(nz) = 0._8
          do k = 1, nz-1
            w(k) = We(i,j,k)
          end do
          call sl_halfstep(nz, v1, a, w, hzc, dt*pm(i,j)*pn(i,j))
          do k = 1, nz
            bl(k) = (1._8 - wxg(k))*qq(k) + wxg(k)*a(k)
          end do
          if (sl_diag > 0) then        ! the key's vertical Courant number in the hot cells
            do k = 1, nz-1
              call sl_cellw(i, j, k, wx, cw)
              czv = dt*pm(i,j)*pn(i,j)*abs(We(i,j,k)+Wi(i,j,k))/min(Hz(i,j,k), Hz(i,j,k+1))
              if (wx > 0._8) then
                dg_czmax = max(dg_czmax, czv)
                if (czv >= 0.9_8) dg_czn = dg_czn + 1._8
              end if
            end do
          end if
          if (sl_diag > 0) then        ! SL_VPASS: fully swept cells by the key's cz (larger interface)
            czb = 0._8 ; vpc = .false.
            do k = 1, nz
              czt = 0._8
              if (k < nz) czt = dt*pm(i,j)*pn(i,j)*abs(We(i,j,k)+Wi(i,j,k))/min(Hz(i,j,k), Hz(i,j,k+1))
              czc = max(czb, czt) ; czb = czt
              if (czc > 0.5_8 .and. min(sl_wu(i,j,k), sl_wu(i+1,j,k), sl_wv(i,j,k), sl_wv(i,j+1,k)) >= 1._8) then
                vp_l(1) = vp_l(1) + 1._8
                if (czc > 1._8) vp_l(2) = vp_l(2) + 1._8
                if (czc > 2._8) vp_l(3) = vp_l(3) + 1._8
                if (czc > 4._8) vp_l(4) = vp_l(4) + 1._8
                vp_l(5) = vp_l(5) + real(ceiling(czc/0.5_8 - 1.d-12), 8)
                vpc = .true.
              end if
            end do
            vp_l(6) = vp_l(6) + 1._8
            if (vpc) vp_l(7) = vp_l(7) + 1._8
          end if
          call u3col(nz, hzc, bl, w, fzb)
          call u3col(nz, hzc, qq, w, fzs)
          do k = 1, nz
            advb_slrt(i,j,k) = advb_slrt(i,j,k) - pm(i,j)*pn(i,j)/sl_hz0(i,j,k)*&
            &                  (fzb(k) - fzs(k) - fzb(k-1) + fzs(k-1))
          end do
        end do
      end do
    end if
    if (sl_hotprev) then              ! the arrival term rho Gd of the carried increments, as b
      ss = 34.5_8
      if (nonlin_eos) then                       ! rho_eos_point at dpth = 0
        do k = 1, nz
          do j = jstr, jend
            do i = istr, iend
              if (sl_gd(i,j,k,1) == 0._8 .and. sl_gd(i,j,k,iTandS) == 0._8) cycle
              dp = 0._8
              tt = t(i,j,k,nstp,itemp) + sl_gd(i,j,k,1)/sl_hz0(i,j,k)
              if (iTandS > 1) ss = t(i,j,k,nstp,isalt) + sl_gd(i,j,k,iTandS)/sl_hz0(i,j,k)
              gd = rho_eos_point(tt, ss, dp)
              tt = t(i,j,k,nstp,itemp)
              if (iTandS > 1) ss = t(i,j,k,nstp,isalt)
              gd = ga*(gd - rho_eos_point(tt, ss, dp))*rmask(i,j)
              advb_slrt(i,j,k) = advb_slrt(i,j,k) + sl_rho*gd/dt
            end do
          end do
        end do
      else                                       ! eos = 'linear'
        do k = 1, nz
          do j = jstr, jend
            do i = istr, iend
              if (sl_gd(i,j,k,1) == 0._8 .and. sl_gd(i,j,k,iTandS) == 0._8) cycle
              tt = t(i,j,k,nstp,itemp) + sl_gd(i,j,k,1)/sl_hz0(i,j,k)
              if (iTandS > 1) ss = t(i,j,k,nstp,isalt) + sl_gd(i,j,k,iTandS)/sl_hz0(i,j,k)
              gd = rho_eos_point_lin(tt, ss)
              tt = t(i,j,k,nstp,itemp)
              if (iTandS > 1) ss = t(i,j,k,nstp,isalt)
              gd = ga*(gd - rho_eos_point_lin(tt, ss))*rmask(i,j)
              advb_slrt(i,j,k) = advb_slrt(i,j,k) + sl_rho*gd/dt
            end do
          end do
        end do
      endif
    end if
    advb_sl = .true.
    if (sl_diag > 0) call vp_report     ! SL_VPASS
  end subroutine sl_x_prep

  subroutine vp_report
    ! (sl_diag > 0) the SL_VPASS line of the step from sl_x_prep's counts vp_l (every rank calls it)
    use param, only: mynode, ocean_grid_comm
    use scalars, only: iic
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max, mpi_sum
    implicit none
    real(kind=8) :: gs(7), lm1(1), gm1(1)
    integer(kind=4) :: ierr
    call mpi_allreduce(vp_l, gs, 7, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    lm1(1) = vp_l(5)
    call mpi_allreduce(lm1, gm1, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (mynode == 0) write(*,'(1x,A,I8,4I9,2I10,I9,F8.3)') 'SL_VPASS', iic, nint(gs(1:4)), nint(gs(5)), nint(gm1(1)),&
    &  nint(gs(6)), 100._8*gs(7)/max(gs(6), 1._8)
  end subroutine vp_report

! ----------------------------------------------------------------------
  subroutine sl_t_prep(istr, iend, jstr, jend)
    ! step3d_t (the corrector), before the tracer loops: sub-passes per level
    ! for the corrector transport
    use timers, only: reg_tic, reg_toc, rg_sl_trc
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    if (.not. sl_anyhot) return
    call reg_tic(rg_sl_trc)
    ! (sl_tfloor = 1) with the weights frozen (main calls sl_ctr_guard, not the
    ! second sl_cfallback, for these keys) the T, S call has no flags of its own: every level takes the floor
    ! sl_vfloor in its criterion and sweeps (sl_keept is set again from level n at the next step's weights)
    if (sl_tfloor == 1 .and. sl_ctr == 11) sl_keept(:) = .true.
    call sl_subpasses(sl_msubc, 2, istr, iend, jstr, jend)
    call reg_toc(rg_sl_trc)
  end subroutine sl_t_prep

! ----------------------------------------------------------------------
  subroutine sl_hflux(k, itrc, FX, FE, istr, iend, jstr, jend)
    ! step3d_t's entry: sl_hflux_k1 (d4's sl_hflux, unchanged), then with sl_ctr /= 0 sl_ctr's added
    ! horizontal flux (sl_ctr_h). with sl_ctr_fct = 2 step3d_t calls sl_hflux_f4, which calls this one
    implicit none
    integer(kind=4), intent(in) :: k, itrc, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: FX, FE
    call sl_hflux_k1(k, itrc, FX, FE, istr, iend, jstr, jend)
    if (sl_ctr /= 0) then
      if (sl_ctr_fct >= 1) then                ! the low-order part; the rest kept for the limiter
        call sl_ctr_hf(k, itrc, FX, FE, istr, iend, jstr, jend)
      else
        call sl_ctr_h(k, itrc, FX, FE, istr, iend, jstr, jend)
      end if
    end if
  end subroutine sl_hflux

! ----------------------------------------------------------------------
  subroutine sl_hflux_f4(k, itrc, FX, FE, istr, iend, jstr, jend)
    ! (sl_ctr_fct = 2) step3d_t_horiz_adv.h's entry in place of sl_hflux: the stock fluxes split (sl_f4_hpre),
    ! then sl_hflux (SL's blend, sl_ctr 11's split), then the stock rest weighted on the hot faces and added to sl_ctr 11's
    ! (sl_f4_hpost). A routine of its own so that sl_hflux and its callees compile as before (sl_ctr_fct 0, 1 bit for bit)
    !DIR$ ATTRIBUTES NOINLINE :: sl_hflux_f4
    implicit none
    integer(kind=4), intent(in) :: k, itrc, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: FX, FE
    call sl_f4_hpre(k, itrc, FX, FE, istr, iend, jstr, jend)
    !DIR$ NOINLINE
    call sl_hflux(k, itrc, FX, FE, istr, iend, jstr, jend)
    call sl_f4_hpost(k, itrc, istr, iend, jstr, jend)
  end subroutine sl_hflux_f4

! ----------------------------------------------------------------------
  subroutine sl_hflux_k1(k, itrc, FX, FE, istr, iend, jstr, jend)
    ! step3d_t, level k of tracer itrc, after the stock corrector fluxes FX,
    ! FE: on the hot faces the blend (1 - w) FX + w F_swept(t~)/dt; for T, S
    ! the horizontal part of the new carry Gd (the swept fluxes of e^n,
    ! weighted by w) into sl_gdn; with sl_diag the shadow tracer and the
    ! budget of the changes. For T and S the sweep of the departure field and the sweep of e^n are made in one call
    ! of sl_sweep2 (the pass's coefficients once, one exchange a pass for the two fields)
    !DIR$ ATTRIBUTES NOINLINE :: sl_hflux_k1
    use dimensions, only: nz, inode, jnode
    use param, only: np_xi, np_eta
    use scalars, only: dt, nstp
    use ocean_vars, only: flxu, flxv
    use timers, only: reg_tic, reg_toc, rg_sl_trc, rg_sl_sweep
    use grid, only: pm, pn
    use tracers, only: t, iTandS
    implicit none
    integer(kind=4), intent(in) :: k, itrc, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: FX, FE
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2) :: vx, vy, q, q2, Fsx, Fsy, Fsx2, Fsy2, dfx, dfy
    real(kind=8) :: w, a, sm
    integer(kind=4) :: i, j, n, ilo, ihi, jlo, jhi
    if (.not. sl_on) return
    if (.not. sl_levhot(k)) then
      if (itrc <= iTandS) sl_gdn(:,:,k,itrc) = 0._8
      if (sl_diag > 0 .and. itrc == 1) then     ! shadow tracer: the stock content of a level with no hot face
        do j = jstr, jend
          do i = istr, iend
            sl_sh(i,j,k) = sl_hz0(i,j,k) - dt*pm(i,j)*pn(i,j)*(FlxU(i+1,j,k)-FlxU(i,j,k)+FlxV(i,j+1,k)-FlxV(i,j,k))
          end do
        end do
      end if
      return
    end if
    call reg_tic(rg_sl_trc)
    call sl_ranges(istr, iend, jstr, jend, ilo, ihi, jlo, jhi)
    call sl_facevol(k, vx, vy, istr, iend, jstr, jend)
    ! the departure field on the halo
    do j = jlo, jhi
      do i = ilo, ihi
        q(i,j) = t(i,j,k,nstp,itrc)
      end do
    end do
    if (itrc <= iTandS) then
      do j = jlo, jhi
        do i = ilo, ihi
          q(i,j) = q(i,j) + sl_nu*sl_en(i,j,k,itrc) + sl_rho*sl_et(i,j,k,itrc)
        end do
      end do
      do j = jlo, jhi
        do i = ilo, ihi
          q2(i,j) = sl_en(i,j,k,itrc)
        end do
      end do
      call reg_tic(rg_sl_sweep)
      call sl_sweep2(k, sl_msubc(k), vx, vy, q, q2, Fsx, Fsy, Fsx2, Fsy2, istr, iend, jstr, jend, itrc, -1,&
      &              .not. sl_lact(k))
      call reg_toc(rg_sl_sweep)
    else
      call reg_tic(rg_sl_sweep)
      call sl_sweep(k, sl_msubc(k), vx, vy, q, Fsx, Fsy, istr, iend, jstr, jend, itrc, idle=.not. sl_lact(k))
      call reg_toc(rg_sl_sweep)
    end if
    dfx = 0._8 ; dfy = 0._8
    do n = hu_off(k-1)+1, hu_off(k)
      i = hu_i(n) ; j = hu_j(n) ; w = sl_wu(i,j,k)
      a = (1._8 - w)*FX(i,j) + w*Fsx(i,j)/dt
      dfx(i,j) = a - FX(i,j) ; FX(i,j) = a
    end do
    do n = hv_off(k-1)+1, hv_off(k)
      i = hv_i(n) ; j = hv_j(n) ; w = sl_wv(i,j,k)
      a = (1._8 - w)*FE(i,j) + w*Fsy(i,j)/dt
      dfy(i,j) = a - FE(i,j) ; FE(i,j) = a
    end do
    if (sl_diag > 0) call budget(dfx, dfy)
    if (itrc <= iTandS) then
      ! the step's swept fluxes of e^n on the hot faces, weighted by w: the
      ! horizontal part of the next step's Gd (content per area)
      do j = jstr, jend
        do i = istr, iend+1
          dfx(i,j) = sl_wu(i,j,k)*Fsx2(i,j)
        end do
      end do
      do j = jstr, jend+1
        do i = istr, iend
          dfy(i,j) = sl_wv(i,j,k)*Fsy2(i,j)
        end do
      end do
      do j = jstr, jend
        do i = istr, iend
          sl_gdn(i,j,k,itrc) = -pm(i,j)*pn(i,j)*(dfx(i+1,j)-dfx(i,j)+dfy(i,j+1)-dfy(i,j))
        end do
      end do
      if (sl_diag > 0) call budget(dfx, dfy)
    end if
    if (sl_diag > 0 .and. itrc == 1) then
      ! shadow tracer (c = 1, departure field 1): content after the horizontal step
      q = 1._8
      call reg_tic(rg_sl_sweep)
      call sl_sweep(k, sl_msubc(k), vx, vy, q, Fsx, Fsy, istr, iend, jstr, jend, -2, idle=.not. sl_lact(k))
      call reg_toc(rg_sl_sweep)
      do j = jstr, jend
        do i = istr, iend+1
          w = sl_wu(i,j,k)
          dfx(i,j) = FlxU(i,j,k)
          if (w > 0._8) dfx(i,j) = (1._8 - w)*FlxU(i,j,k) + w*Fsx(i,j)/dt
        end do
      end do
      do j = jstr, jend+1
        do i = istr, iend
          w = sl_wv(i,j,k)
          dfy(i,j) = FlxV(i,j,k)
          if (w > 0._8) dfy(i,j) = (1._8 - w)*FlxV(i,j,k) + w*Fsy(i,j)/dt
        end do
      end do
      do j = jstr, jend
        do i = istr, iend
          sl_sh(i,j,k) = sl_hz0(i,j,k) - dt*pm(i,j)*pn(i,j)*(dfx(i+1,j)-dfx(i,j)+dfy(i,j+1)-dfy(i,j))
        end do
      end do
    end if
    call reg_toc(rg_sl_trc)
  contains
    subroutine budget(gx, gy)
      ! the domain sum of the changes' divergence less their open-edge faces
      ! (zero when every shared face carries the same change on both ranks)
      real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: gx, gy
      integer(kind=4) :: ii, jj
      sm = 0._8 ; a = 0._8
      do jj = jstr, jend
        do ii = istr, iend
          sm = sm + (gx(ii+1,jj)-gx(ii,jj)+gy(ii,jj+1)-gy(ii,jj))
          a = a + abs(gx(ii+1,jj)) + abs(gy(ii,jj+1))
        end do
      end do
      if (WESTERN_EDGE) sm = sm + sum(gx(istr,jstr:jend))
      if (EASTERN_EDGE) sm = sm - sum(gx(iend+1,jstr:jend))
      if (SOUTHERN_EDGE) sm = sm + sum(gy(istr:iend,jstr))
      if (NORTHERN_EDGE) sm = sm - sum(gy(istr:iend,jend+1))
      dg_bud(1,itrc) = dg_bud(1,itrc) + sm
      dg_bud(2,itrc) = dg_bud(2,itrc) + a
    end subroutine budget
  end subroutine sl_hflux_k1

! ----------------------------------------------------------------------
  subroutine sl_vflux(j, itrc, FC, istr, iend)
    ! step3d_t's entry: sl_vflux_k1 (tree k1's sl_vflux), then sl_ctr's added vertical flux
    use dimensions, only: nz
    implicit none
    integer(kind=4), intent(in) :: j, itrc, istr, iend
    real(kind=8), intent(inout) :: FC(istr-2:iend+2,0:nz)
    call sl_vflux_k1(j, itrc, FC, istr, iend)
    if (sl_ctr /= 0) then                    ! sl_ctr's added vertical flux
      if (sl_ctr_fct >= 1) then              ! the low-order part; the rest kept for the limiter
        call sl_ctr_vf(j, itrc, FC, istr, iend)
      else
        call sl_ctr_v(j, itrc, FC, istr, iend)
      end if
    end if
  end subroutine sl_vflux

! ----------------------------------------------------------------------
  subroutine sl_vflux_f4(j, itrc, FC, istr, iend)
    ! (sl_ctr_fct = 2) step3d_t's entry in place of sl_vflux: sl_vflux (SL's hot columns, the arrival term, key
    ! 11's split: FC += dW Tu, fct_az = dW (Tz - Tu)), then the stock (or SL) flux split and added to fct_az
    ! (sl_f4_vsplit). A routine of its own so that sl_vflux and its callees compile as before (sl_ctr_fct 0, 1 bit for bit)
    !DIR$ ATTRIBUTES NOINLINE :: sl_vflux_f4
    use dimensions, only: nz
    implicit none
    integer(kind=4), intent(in) :: j, itrc, istr, iend
    real(kind=8), intent(inout) :: FC(istr-2:iend+2,0:nz)
    !DIR$ NOINLINE
    call sl_vflux(j, itrc, FC, istr, iend)
    call sl_f4_vsplit(j, itrc, FC, istr, iend)
  end subroutine sl_vflux_f4

! ----------------------------------------------------------------------
  subroutine sl_ctr_keep
    ! (sl_ctr /= 0) main, after sl_ts_prep: keep the transports the corrector's solve reads (imex_advb_rhs,
    ! the X routine): FlxU, FlxV (set_HUV1), We, Wi (omega after the first sl_cfallback). Nothing writes them
    ! between here and the solve (set_depth, step3d_uv2 and omega write them).
    !DIR$ ATTRIBUTES NOINLINE :: sl_ctr_keep
    use dimensions, only: nz
    use param, only: lm, mm
    use ocean_vars, only: flxu, flxv, we, wi
    implicit none
    if (.not. sl_adv .or. sl_ctr == 0) return
    if (.not. allocated(ctr_fu)) then
      allocate(ctr_fu(GLOBAL_2D_ARRAY,nz), ctr_fv(GLOBAL_2D_ARRAY,nz), ctr_we(GLOBAL_2D_ARRAY,0:nz),&
      &        ctr_wi(GLOBAL_2D_ARRAY,0:nz), ctr_su(GLOBAL_2D_ARRAY,nz), ctr_sv(GLOBAL_2D_ARRAY,nz),&
      &        ctr_swe(GLOBAL_2D_ARRAY,0:nz), ctr_swi(GLOBAL_2D_ARRAY,0:nz), ctr_du(GLOBAL_2D_ARRAY,nz),&
      &        ctr_dv(GLOBAL_2D_ARRAY,nz), ctr_dw(GLOBAL_2D_ARRAY,0:nz))
      ctr_du = 0._8 ; ctr_dv = 0._8 ; ctr_dw = 0._8
      ctr_swe = 0._8 ; ctr_swi = 0._8        ! the scaling's omega leaves columns of them unwritten, which its
      !                                        exchange then sends (sl_ctr_scale)
      if (sl_ctr_sc) then                    ! the scaling's face factors (sl_ctr 11's)
        allocate(ctr_shu(GLOBAL_2D_ARRAY), ctr_shv(GLOBAL_2D_ARRAY)) ; ctr_shu = 1._8 ; ctr_shv = 1._8
      end if
    end if
    ctr_fu = FlxU ; ctr_fv = FlxV ; ctr_we = We ; ctr_wi = Wi
  end subroutine sl_ctr_keep

! ----------------------------------------------------------------------
  subroutine sl_ctr_swap(stage)
    ! (sl_ctr /= 0) main, around step3d_t. 1 (just before it): dF = FlxU - ctr_fu, FlxV - ctr_fv, dW = (We +
    ! Wi) - (ctr_we + ctr_wi); the SL_CTR line; then FlxU, FlxV, We, Wi take the kept arrays and ctr_su, ctr_sv,
    ! ctr_swe, ctr_swi the final ones.
    ! With sl_ctr 2 the kept arrays are first set to the final ones (dF = 0 exactly). 2 (just after it): the
    ! final arrays back (bgc, the diagnostics and the next step read them).
    ! The arrays change places (move_alloc), with no copy: all arrays of a kind have the same bounds
    ! (GLOBAL_2D_ARRAY, nz or 0:nz) and none is a pointer target. After stage 1 ctr_fu, ctr_fv, ctr_we, ctr_wi hold
    ! the old ctr_s* storage, and after stage 2 ctr_s* hold the kept arrays': nothing reads either before
    ! sl_ctr_keep and the next stage 1 set them again
    !DIR$ ATTRIBUTES NOINLINE :: sl_ctr_swap
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use ocean_vars, only: flxu, flxv, we, wi
    implicit none
    integer(kind=4), intent(in) :: stage
    integer(kind=4), save :: tile = 0
    real(kind=8), allocatable, dimension(:,:,:) :: tq
# include "compute_tile_bounds.h"
    if (.not. sl_adv .or. sl_ctr == 0) return
    if (.not. allocated(ctr_fu)) return
    if (stage == 1) then
      if (sl_ctr_sc) c2_scl = [0._8, 0._8, 0._8, 1._8, 0._8, 0._8]   ! the scaling's counts (11)
      if (sl_ctr_sc) then
        ! dF, then the scaling s (it may change the kept arrays and dF, and calls omega, which writes into
        ! ctr_swe, ctr_swi's storage), then dW from the final We, Wi, which are still in place
        ! sl_ctr 11: the difference fluxes (sl_ctr_h, sl_ctr_v, ctr_pvd) then read the scaled dF, dW
        ctr_du = FlxU - ctr_fu ; ctr_dv = FlxV - ctr_fv
        call sl_ctr_scale(istr, iend, jstr, jend)
        ctr_dw = (We + Wi) - (ctr_we + ctr_wi)
      else
        ctr_du = FlxU - ctr_fu ; ctr_dv = FlxV - ctr_fv ; ctr_dw = (We + Wi) - (ctr_we + ctr_wi)
      end if
      if (sl_ctr_cv < 1.d29) call sl_ctr_cvcap(istr, iend, jstr, jend)   ! dW capped, the excess to Wi
      ! the SL_CTR line from level 2 on; its sums read the ctr_* arrays only, so before the arrays change places
      if (sl_dl(2)) call sl_ctr_stats(istr, iend, jstr, jend)
      call move_alloc(ctr_su, tq) ; call move_alloc(FlxU, ctr_su)
      call move_alloc(ctr_fu, FlxU) ; call move_alloc(tq, ctr_fu)
      call move_alloc(ctr_sv, tq) ; call move_alloc(FlxV, ctr_sv)
      call move_alloc(ctr_fv, FlxV) ; call move_alloc(tq, ctr_fv)
      call move_alloc(ctr_swe, tq) ; call move_alloc(We, ctr_swe)
      call move_alloc(ctr_we, We) ; call move_alloc(tq, ctr_we)
      call move_alloc(ctr_swi, tq) ; call move_alloc(Wi, ctr_swi)
      call move_alloc(ctr_wi, Wi) ; call move_alloc(tq, ctr_wi)
    else
      call move_alloc(FlxU, tq) ; call move_alloc(ctr_su, FlxU) ; call move_alloc(tq, ctr_su)
      call move_alloc(FlxV, tq) ; call move_alloc(ctr_sv, FlxV) ; call move_alloc(tq, ctr_sv)
      call move_alloc(We, tq) ; call move_alloc(ctr_swe, We) ; call move_alloc(tq, ctr_swe)
      call move_alloc(Wi, tq) ; call move_alloc(ctr_swi, Wi) ; call move_alloc(tq, ctr_swi)
      if (sl_ctr_sc .and. sl_dl(2)) call sl_ctr_sline   ! the SL_CTRS line (sl_ctr 11; level 2)
    end if
  end subroutine sl_ctr_swap

! ----------------------------------------------------------------------
  subroutine sl_ctr_cvcap(istr, iend, jstr, jend)
    ! (sl_ctr_cv < 1e29) sl_ctr_swap(1), after dW (ctr_dw) is formed and before the
    ! swap puts the kept arrays in. Per interface k = 1 .. nz-1 of the whole arrays (halos included, as dW is formed):
    ! c = dt pm pn |dW| / min(Hz(k), Hz(k+1)) (Hz = Hz^n+1; sl_ctr_stats' expression); where c > sl_ctr_cv: r =
    ! sl_ctr_cv / c, ctr_wi += (1 - r) dW, dW := r dW. dW + Wi is unchanged (to rounding), so is the volume closure;
    ! the moved part is carried by step3d_t's implicit upwind step (Wi := ctr_wi at the swap). Counts of the step for
    ! the SL_CTR line: interfaces capped (interior wet cells, as sl_ctr_stats counts), the largest c before the cap
    ! (interior wet cells) and its cell code, the largest c after it (all cells of the arrays)
    !DIR$ ATTRIBUTES NOINLINE :: sl_ctr_cvcap
    use dimensions, only: nz
    use param, only: ocean_grid_comm, iSW_corn, jSW_corn
    use scalars, only: dt
    use ocean_vars, only: hz
    use grid, only: pm, pn, rmask
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum, mpi_max, mpi_2double_precision, mpi_maxloc
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8) :: c, hm, r, lp(2), gp(2), ln(2), gn(2)
    integer(kind=4) :: i, j, k, ierr
    logical :: inner
    lp = [0._8, 0._8] ; ln = 0._8
    do k = 1, nz-1
      do j = lbound(ctr_dw,2), ubound(ctr_dw,2)
        do i = lbound(ctr_dw,1), ubound(ctr_dw,1)
          hm = min(Hz(i,j,k), Hz(i,j,k+1))
          if (.not. (hm > 0._8)) cycle
          c = dt*pm(i,j)*pn(i,j)*abs(ctr_dw(i,j,k))/hm
          inner = i >= istr .and. i <= iend .and. j >= jstr .and. j <= jend
          if (inner) inner = rmask(i,j) > 0.5_8
          if (inner .and. c > lp(1)) lp = [c, dble((i+iSW_corn)*1000 + (j+jSW_corn))*100._8 + dble(k)]
          if (c > sl_ctr_cv) then
            r = sl_ctr_cv/c
            ctr_wi(i,j,k) = ctr_wi(i,j,k) + (1._8 - r)*ctr_dw(i,j,k)
            ctr_dw(i,j,k) = r*ctr_dw(i,j,k)
            if (inner) ln(1) = ln(1) + 1._8
            c = dt*pm(i,j)*pn(i,j)*abs(ctr_dw(i,j,k))/hm
          end if
          if (c > ln(2)) ln(2) = c
        end do
      end do
    end do
    if (.not. sl_dl(2)) return                    ! the SL_CTR line's counts from level 2 on
    call mpi_allreduce(lp, gp, 1, mpi_2double_precision, mpi_maxloc, ocean_grid_comm, ierr)
    call mpi_allreduce(ln(1:1), gn(1:1), 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    call mpi_allreduce(ln(2:2), gn(2:2), 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    cv_n = gn(1) ; cv_pre = gp ; cv_post = gn(2)
  end subroutine sl_ctr_cvcap

! ----------------------------------------------------------------------
  subroutine sl_ctr_scale(istr, iend, jstr, jend)
    ! (sl_ctr 11; c2_scl is reset at sl_ctr_swap(1) and reduced in sl_ctr_sline)
    ! sl_ctr_swap(1), after dF (ctr_du, ctr_dv) is formed, before dW; the final FlxU, FlxV, We, Wi are still in
    ! place. Per face column a factor s in
    ! [0, 1] (all levels of a face): s = 0 on a wet face (umask, vmask) with a cell within sl_ctr_eb cells of an open
    ! physical edge (bre_edge's rule, imex_igw; sl_ctr_eb = 0: no band); elsewhere s = min(1, sl_ctr_ch / C), C the
    ! largest dt max(pm pn of the two cells) |dF| / min(Hz of the two cells) over the face's levels (Hz = Hz^n+1
    ! here). s is exchanged (halos); in the face columns with s < 1 of the whole arrays ctr_fu += (1 - s) dFu,
    ! dFu *= s (v likewise). If any face has s < 1 (all ranks): omega from the new kept arrays, only on the columns
    ! with a face s < 1 (touched; omega_cols_tile), and in those columns
    ! (whole arrays, halos included, as omega exchanges We, Wi) ctr_we, ctr_wi := omega's We, Wi.
    ! For omega's call FlxU, FlxV change places with the kept arrays and We, Wi with ctr_swe, ctr_swi, whose
    ! contents nothing needs here (sl_ctr_swap moves the final arrays into them afterwards); then they change back,
    ! so the final arrays are never copied. Counts into c2_scl (interior faces once each)
    !DIR$ ATTRIBUTES NOINLINE :: sl_ctr_scale
    use dimensions, only: nz, inode, jnode
    use param, only: llm, mmm, iSW_corn, jSW_corn, ocean_grid_comm, np_xi, np_eta
    use scalars, only: dt
    use ocean_vars, only: hz, flxu, flxv, we, wi
    use grid, only: pm, pn, rmask, umask, vmask
    use roms_mpi, only: exchange_xxx
    use omega_mod, only: omega_cols_tile
    use mpi_f08, only: mpi_allreduce, mpi_logical, mpi_lor
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8) :: c, cm, s, hm
    real(kind=8), allocatable, dimension(:,:,:) :: tq
    logical, allocatable, dimension(:,:), save :: tch
    integer(kind=4) :: i, j, k, ierr, i0, i1, j0, j1, ilast, jlast
    logical :: anyl, anyg, band, touch
    ctr_shu = 1._8 ; ctr_shv = 1._8
    ilast = iend ; jlast = jend              ! the faces counted here: u faces istr..ilast, v faces jstr..jlast
    if (EASTERN_EDGE) ilast = iend+1          ! (the edge macros test ew_periodic, ns_periodic)
    if (NORTHERN_EDGE) jlast = jend+1
    do j = jstr, jend                        ! u faces (between rho (i-1, j) and (i, j))
      do i = istr, iend+1
        if (umask(i,j) < 0.5_8) cycle
        band = sl_ctr_eb > 0 .and. (ctr_edge(i-1,j) .or. ctr_edge(i,j))
        if (band) then
          s = 0._8
          if (i <= ilast) c2_scl(1) = c2_scl(1) + 1._8
        else
          cm = 0._8
          do k = 1, nz
            hm = min(Hz(i-1,j,k), Hz(i,j,k))
            if (hm <= 0._8) cycle
            c = dt*max(pm(i-1,j)*pn(i-1,j), pm(i,j)*pn(i,j))*abs(ctr_du(i,j,k))/hm
            cm = max(cm, c)
          end do
          s = 1._8
          if (cm > sl_ctr_ch) s = sl_ctr_ch/cm
          if (i <= ilast) then
            c2_scl(5) = max(c2_scl(5), cm)
            if (s < 1._8) then
              c2_scl(2) = c2_scl(2) + 1._8 ; c2_scl(4) = min(c2_scl(4), s)
            end if
          end if
        end if
        ctr_shu(i,j) = s
      end do
    end do
    do j = jstr, jend+1                      ! v faces (between rho (i, j-1) and (i, j))
      do i = istr, iend
        if (vmask(i,j) < 0.5_8) cycle
        band = sl_ctr_eb > 0 .and. (ctr_edge(i,j-1) .or. ctr_edge(i,j))
        if (band) then
          s = 0._8
          if (j <= jlast) c2_scl(1) = c2_scl(1) + 1._8
        else
          cm = 0._8
          do k = 1, nz
            hm = min(Hz(i,j-1,k), Hz(i,j,k))
            if (hm <= 0._8) cycle
            c = dt*max(pm(i,j-1)*pn(i,j-1), pm(i,j)*pn(i,j))*abs(ctr_dv(i,j,k))/hm
            cm = max(cm, c)
          end do
          s = 1._8
          if (cm > sl_ctr_ch) s = sl_ctr_ch/cm
          if (j <= jlast) then
            c2_scl(5) = max(c2_scl(5), cm)
            if (s < 1._8) then
              c2_scl(2) = c2_scl(2) + 1._8 ; c2_scl(4) = min(c2_scl(4), s)
            end if
          end if
        end if
        ctr_shv(i,j) = s
      end do
    end do
    anyl = any(ctr_shu < 1._8) .or. any(ctr_shv < 1._8)
    call mpi_allreduce(anyl, anyg, 1, mpi_logical, mpi_lor, ocean_grid_comm, ierr)
    if (.not. anyg) return
    call exchange_xxx(ctr_shu, ctr_shv)
    c2_scl(6) = 1._8
    i0 = lbound(ctr_shu,1) ; i1 = ubound(ctr_shu,1) ; j0 = lbound(ctr_shu,2) ; j1 = ubound(ctr_shu,2)
    do j = j0, j1                            ! (a face column with s = 1 would keep its values)
      do i = i0, i1
        if (ctr_shu(i,j) < 1._8) then
          do k = 1, nz
            ctr_fu(i,j,k) = ctr_fu(i,j,k) + (1._8 - ctr_shu(i,j))*ctr_du(i,j,k)
            ctr_du(i,j,k) = ctr_shu(i,j)*ctr_du(i,j,k)
          end do
        end if
        if (ctr_shv(i,j) < 1._8) then
          do k = 1, nz
            ctr_fv(i,j,k) = ctr_fv(i,j,k) + (1._8 - ctr_shv(i,j))*ctr_dv(i,j,k)
            ctr_dv(i,j,k) = ctr_shv(i,j)*ctr_dv(i,j,k)
          end do
        end if
      end do
    end do
    ! omega from the new kept transports, into ctr_swe, ctr_swi's storage: the four arrays change places
    call move_alloc(FlxU, tq) ; call move_alloc(ctr_fu, FlxU) ; call move_alloc(tq, ctr_fu)
    call move_alloc(FlxV, tq) ; call move_alloc(ctr_fv, FlxV) ; call move_alloc(tq, ctr_fv)
    call move_alloc(We, tq) ; call move_alloc(ctr_swe, We) ; call move_alloc(tq, ctr_swe)
    call move_alloc(Wi, tq) ; call move_alloc(ctr_swi, Wi) ; call move_alloc(tq, ctr_swi)
    if (.not. allocated(tch)) allocate(tch(i0:i1,j0:j1))
    do j = j0, j1                            ! the columns the loop below copies (its own flag)
      do i = i0, i1
        touch = ctr_shu(i,j) < 1._8 .or. ctr_shv(i,j) < 1._8
        if (i < i1) touch = touch .or. ctr_shu(i+1,j) < 1._8
        if (j < j1) touch = touch .or. ctr_shv(i,j+1) < 1._8
        tch(i,j) = touch
      end do
    end do
    call omega_cols_tile(istr, iend, jstr, jend, tch)
    ! We, Wi are read only in the touched columns. One on the tile is computed; one in the first row beyond a
    ! physical edge gets the tile's edge column by omega's boundary copy; one in the halo gets the neighbour's
    ! values by omega's exchange (the neighbour has the same flags, as s is exchanged). No column of the second
    ! row beyond a physical edge is touched: the faces set above are the tile's, and the exchange of s does not
    ! fill that row
    do j = j0, j1
      do i = i0, i1
        touch = ctr_shu(i,j) < 1._8 .or. ctr_shv(i,j) < 1._8
        if (i < i1) touch = touch .or. ctr_shu(i+1,j) < 1._8
        if (j < j1) touch = touch .or. ctr_shv(i,j+1) < 1._8
        if (.not. touch) cycle
        ctr_we(i,j,:) = We(i,j,:) ; ctr_wi(i,j,:) = Wi(i,j,:)
        if (i >= istr .and. i <= iend .and. j >= jstr .and. j <= jend) then
          if (rmask(i,j) > 0.5_8) c2_scl(3) = c2_scl(3) + 1._8
        end if
      end do
    end do
    ! the final arrays back in place, untouched
    call move_alloc(FlxU, tq) ; call move_alloc(ctr_fu, FlxU) ; call move_alloc(tq, ctr_fu)
    call move_alloc(FlxV, tq) ; call move_alloc(ctr_fv, FlxV) ; call move_alloc(tq, ctr_fv)
    call move_alloc(We, tq) ; call move_alloc(ctr_swe, We) ; call move_alloc(tq, ctr_swe)
    call move_alloc(Wi, tq) ; call move_alloc(ctr_swi, Wi) ; call move_alloc(tq, ctr_swi)
  contains
    logical function ctr_edge(ii, jj)
      ! bre_edge's rule (imex_igw, bre_weights) with sl_ctr_eb cells: the column lies within sl_ctr_eb cells of an
      ! open physical edge
      integer(kind=4), intent(in) :: ii, jj
      ctr_edge = .false.
      ! (obc_* of OPEN_BOUNDARY_SETTINGS were the cpp keys OBC_WEST, OBC_EAST, OBC_SOUTH, OBC_NORTH)
      if (obc_west .and. iSW_corn + ii <= sl_ctr_eb) ctr_edge = .true.
      if (obc_east .and. iSW_corn + ii > llm - sl_ctr_eb) ctr_edge = .true.
      if (obc_south .and. jSW_corn + jj <= sl_ctr_eb) ctr_edge = .true.
      if (obc_north .and. jSW_corn + jj > mmm - sl_ctr_eb) ctr_edge = .true.
    end function ctr_edge
  end subroutine sl_ctr_scale

! ----------------------------------------------------------------------
  subroutine sl_ctr_sline
    ! sl_ctr 11, after step3d_t: reduce sl_ctr_scale's counts c2_scl and
    ! write the SL_CTRS line (format in the start-up text)
    use param, only: mynode, ocean_grid_comm
    use scalars, only: iic
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max, mpi_min, mpi_sum
    implicit none
    real(kind=8) :: gs(3), gmin(1), gmax(2)
    integer(kind=4) :: ierr
    call mpi_allreduce(c2_scl(1:3), gs, 3, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    call mpi_allreduce(c2_scl(4:4), gmin, 1, mpi_double_precision, mpi_min, ocean_grid_comm, ierr)
    call mpi_allreduce(c2_scl(5:6), gmax, 2, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (mynode == 0) write(*,'(1x,A,I8,3I9,2ES11.3,I3)') 'SL_CTRS', iic, nint(gs(1)), nint(gs(2)), nint(gs(3)),&
    &  gmin(1), gmax(1), nint(gmax(2))
  end subroutine sl_ctr_sline

! ----------------------------------------------------------------------
  subroutine sl_ctr_stats(istr, iend, jstr, jend)
    ! the SL_CTR line of the step, after the swap (FlxU ... hold the kept transports; Hz = Hz^n+1, sl_hz0 =
    ! Hz^n): the largest vertical Courant number of the added flux dt pm pn |dW(k)| / min(Hz(k), Hz(k+1)) and its
    ! cell, the interfaces above 0.5 and 1, the largest horizontal one dt pm pn max|dF| / Hz over a cell's four faces
    ! and its cell, and the largest relative volume closure error of the step as the tracers take it,
    ! |Hz^n - dt pm pn [div_h F1 + d We1 + div_h dF + d dW] - (Hz^n+1 + dt pm pn d Wi1)| / Hz^n+1, which is what a
    ! uniform tracer's implicit row sum needs to be 0
    use dimensions, only: nz
    use param, only: mynode, ocean_grid_comm, iSW_corn, jSW_corn
    use scalars, only: dt, iic
    use ocean_vars, only: hz
    use grid, only: pm, pn, rmask
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum, mpi_max, mpi_2double_precision, mpi_maxloc
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8) :: lz(2), gz(2), lh(2), gh(2), ln(3), gn(3), c, dtpp, e
    integer(kind=4) :: i, j, k, ierr, cz, ch
    lz = [0._8, 0._8] ; lh = [0._8, 0._8] ; ln = 0._8
    do k = 1, nz
      do j = jstr, jend
        do i = istr, iend
          if (rmask(i,j) < 0.5_8) cycle
          dtpp = dt*pm(i,j)*pn(i,j)
          if (k < nz) then
            c = dtpp*abs(ctr_dw(i,j,k))/min(Hz(i,j,k), Hz(i,j,k+1))
            if (c > lz(1)) lz = [c, dble((i+iSW_corn)*1000 + (j+jSW_corn))*100._8 + dble(k)]
            if (c > 0.5_8) ln(1) = ln(1) + 1._8
            if (c > 1._8) ln(2) = ln(2) + 1._8
          end if
          c = dtpp*max(abs(ctr_du(i,j,k)), abs(ctr_du(i+1,j,k)), abs(ctr_dv(i,j,k)), abs(ctr_dv(i,j+1,k)))/Hz(i,j,k)
          if (c > lh(1)) lh = [c, dble((i+iSW_corn)*1000 + (j+jSW_corn))*100._8 + dble(k)]
          e =sl_hz0(i,j,k) - dtpp*(ctr_fu(i+1,j,k) - ctr_fu(i,j,k) + ctr_fv(i,j+1,k) - ctr_fv(i,j,k)&
          &   + ctr_we(i,j,k) - ctr_we(i,j,k-1) + ctr_du(i+1,j,k) - ctr_du(i,j,k) + ctr_dv(i,j+1,k) - ctr_dv(i,j,k)&
          &   + ctr_dw(i,j,k) - ctr_dw(i,j,k-1)) - (Hz(i,j,k) + dtpp*(ctr_wi(i,j,k) - ctr_wi(i,j,k-1)))
          ln(3) = max(ln(3), abs(e)/Hz(i,j,k))
        end do
      end do
    end do
    call mpi_allreduce(lz, gz, 1, mpi_2double_precision, mpi_maxloc, ocean_grid_comm, ierr)
    call mpi_allreduce(lh, gh, 1, mpi_2double_precision, mpi_maxloc, ocean_grid_comm, ierr)
    call mpi_allreduce(ln(1:2), gn(1:2), 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    call mpi_allreduce(ln(3:3), gn(3:3), 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    cz =nint(gz(2)) ; ch = nint(gh(2))
    if (sl_ctr_cv < 1.d29) then              ! sl_ctr_cvcap's counts appended at the end of the line
      if (mynode == 0) write(*,'(1x,A,I8,ES11.3,3I5,2I9,ES11.3,3I5,ES11.3,I9,ES11.3,3I5,ES23.15)') 'SL_CTR', iic, gz(1),&
      &  cz/100000, mod(cz/100, 1000), mod(cz, 100), nint(gn(1)), nint(gn(2)), gh(1), ch/100000, mod(ch/100, 1000),&
      &  mod(ch, 100), gn(3), nint(cv_n), cv_pre(1), nint(cv_pre(2))/100000, mod(nint(cv_pre(2))/100, 1000),&
      &  mod(nint(cv_pre(2)), 100), cv_post
    else
    if (mynode == 0) write(*,'(1x,A,I8,ES11.3,3I5,2I9,ES11.3,3I5,ES11.3)') 'SL_CTR', iic, gz(1), cz/100000,&
    &  mod(cz/100, 1000), mod(cz, 100), nint(gn(1)), nint(gn(2)), gh(1), ch/100000, mod(ch/100, 1000), mod(ch, 100),&
    &  gn(3)
    end if
  end subroutine sl_ctr_stats

! ----------------------------------------------------------------------
  subroutine sl_ctr_guard
    ! (sl_ctr 1 or 3) main, in place of the second sl_cfallback: the weights stay the first call's (the
    ! tracer step uses the solve's transports); only that call's sl_cmax guard on the faces that stay swept
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    implicit none
    integer(kind=4), save :: tile = 0
# include "compute_tile_bounds.h"
    if (.not. sl_anyhot) return
    call sl_ctr_guard_tile(istr, iend, jstr, jend)
  end subroutine sl_ctr_guard

  subroutine sl_ctr_guard_tile(istr, iend, jstr, jend)
    ! the guard of sl_cfallback_tile (sl_cfb_call == 2), unchanged
    use dimensions, only: nz
    use param, only: ocean_grid_comm
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max
    use timers, only: reg_tic, reg_toc, rg_sl_adv
    use scalars, only: iic
    use error_handling_mod, only: error_log
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    character(len=160) :: info
    real(kind=8) :: lc, gc
    integer(kind=4) :: i, j, k, ierr
    call reg_tic(rg_sl_adv)
    sl_cfb_call = sl_cfb_call + 1
    lc = 0._8
    do k = 1, nz
      if (.not. sl_lact(k)) cycle
      do j = jstr, jend
        do i = istr, iend+1
          if (sl_wu(i,j,k) > 0._8) lc = max(lc, sl_c2u(i,j,k))
        end do
      end do
      do j = jstr, jend+1
        do i = istr, iend
          if (sl_wv(i,j,k) > 0._8) lc = max(lc, sl_c2v(i,j,k))
        end do
      end do
    end do
    call mpi_allreduce(lc, gc, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    sl_c2sw = max(sl_c2sw, gc)
    if (gc > sl_cmax) then
      write(info,'(A,I0,A,F8.3,A,F8.3,A)') 'step ', iic, ': the largest c2d of the faces that stay swept, ', gc,&
      &', exceeds sl_cmax = ', sl_cmax, ': shorten dt'
      call error_log%raise_global(context=module_name//"/sl_ctr_guard", info=info)
      call error_log%abort_check()
    end if
    call reg_toc(rg_sl_adv)
  end subroutine sl_ctr_guard_tile

! ----------------------------------------------------------------------
  subroutine sl_ctr_h(k, itrc, FX, FE, istr, iend, jstr, jend)
    ! (sl_ctr /= 0) step3d_t, level k of tracer itrc, after the horizontal fluxes FX, FE (stock and swept,
    ! with the kept transports): FX += dFu Tc, FE += dFv Tc on the wet faces (umask, vmask: no land or river face; a
    ! river face's tracer flux is set from the river's own transport at Hz^n+1, which omega's final W already holds).
    ! Tc = the centred face value of T* = t(nrhs): imex_bcoef's cu, cv (centred 4th order, masked differences, edge
    ! extrapolation as there)
    !DIR$ ATTRIBUTES NOINLINE :: sl_ctr_h
    use dimensions, only: inode, jnode
    use param, only: np_xi, np_eta
    use scalars, only: dt, nrhs
    use grid, only: pm, pn, umask, vmask
    use tracers, only: t
    implicit none
    integer(kind=4), intent(in) :: k, itrc, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: FX, FE
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2) :: fd, gr, ax, ay
    integer(kind=4) :: i, j, i0, i1, j0, j1
    ax = 0._8 ; ay = 0._8
    i0 = istr-1 ; i1 = iend+2
    if (WESTERN_EDGE) i0 = istr               ! (the edge macros test ew_periodic, ns_periodic)
    if (EASTERN_EDGE) i1 = iend+1
    do j = jstr, jend
      do i = i0, i1
        fd(i,j) = (t(i,j,k,nrhs,itrc) - t(i-1,j,k,nrhs,itrc))*umask(i,j)
      end do
      if (WESTERN_EDGE) fd(istr-1,j) = fd(istr,j)
      if (EASTERN_EDGE) fd(iend+2,j) = fd(iend+1,j)
      do i = istr-1, iend+1
        gr(i,j) = 0.5_8*(fd(i+1,j) + fd(i,j))
      end do
      do i = istr, iend+1
        if (umask(i,j) > 0.5_8) ax(i,j) = ctr_du(i,j,k)*0.5_8*(t(i,j,k,nrhs,itrc) + t(i-1,j,k,nrhs,itrc)&
        &  - 0.3333333333333333_8*(gr(i,j) - gr(i-1,j)))
      end do
    end do
    j0 = jstr-1 ; j1 = jend+2
    if (SOUTHERN_EDGE) j0 = jstr
    if (NORTHERN_EDGE) j1 = jend+1
    do j = j0, j1
      do i = istr, iend
        fd(i,j) = (t(i,j,k,nrhs,itrc) - t(i,j-1,k,nrhs,itrc))*vmask(i,j)
      end do
    end do
    if (SOUTHERN_EDGE) fd(istr:iend,jstr-1) = fd(istr:iend,jstr)
    if (NORTHERN_EDGE) fd(istr:iend,jend+2) = fd(istr:iend,jend+1)
    do j = jstr-1, jend+1
      do i = istr, iend
        gr(i,j) = 0.5_8*(fd(i,j+1) + fd(i,j))
      end do
    end do
    do j = jstr, jend+1
      do i = istr, iend
        if (vmask(i,j) > 0.5_8) ay(i,j) = ctr_dv(i,j,k)*0.5_8*(t(i,j,k,nrhs,itrc) + t(i,j-1,k,nrhs,itrc)&
        &  - 0.3333333333333333_8*(gr(i,j) - gr(i,j-1)))
      end do
    end do
    do j = jstr, jend
      do i = istr, iend+1
        FX(i,j) = FX(i,j) + ax(i,j)
      end do
    end do
    do j = jstr, jend+1
      do i = istr, iend
        FE(i,j) = FE(i,j) + ay(i,j)
      end do
    end do
    if (sl_ctr_pv .and. sl_diag > 0 .and. itrc == 1 .and. allocated(sl_sh)) then
      ! the shadow tracer (c = 1) takes the difference flux too: its face value is 1
      do j = jstr, jend
        do i = istr, iend
          sl_sh(i,j,k) = sl_sh(i,j,k) - dt*pm(i,j)*pn(i,j)*ctr_pvd(i,j,k)
        end do
      end do
    end if
  end subroutine sl_ctr_h

! ----------------------------------------------------------------------
  real(kind=8) function ctr_pvd(i, j, k)
    ! div_h of the difference transport dF on the wet faces (as sl_ctr_h applies it): dFu(i+1) umask(i+1)
    ! - dFu(i) umask(i) + dFv(j+1) vmask(j+1) - dFv(j) vmask(j)
    use grid, only: umask, vmask
    implicit none
    integer(kind=4), intent(in) :: i, j, k
    ctr_pvd = ctr_du(i+1,j,k)*umask(i+1,j) - ctr_du(i,j,k)*umask(i,j) + ctr_dv(i,j+1,k)*vmask(i,j+1)&
    &       - ctr_dv(i,j,k)*vmask(i,j)
  end function ctr_pvd

! ----------------------------------------------------------------------
  subroutine sl_ctr_v(j, itrc, FC, istr, iend)
    ! (sl_ctr /= 0) step3d_t, row j of tracer itrc, after the explicit vertical fluxes FC (stock, swept, with
    ! the kept We): FC(k) += dW(k) Tz(k), k = 1 .. nz-1 (dW(0) = dW(nz) = 0), before the implicit step (kept Wi).
    ! Tz = the centred interface value of T* = t(nrhs): the thickness-aware C4 value of t_vadv_c4 (imex_bcoef's cz,
    ! on the present Hz)
    !DIR$ ATTRIBUTES NOINLINE :: sl_ctr_v
    use dimensions, only: nz
    use scalars, only: dt, nrhs
    use ocean_vars, only: hz
    use grid, only: pm, pn, rmask
    use tracers, only: t
    implicit none
    integer(kind=4), intent(in) :: j, itrc, istr, iend
    real(kind=8), intent(inout) :: FC(istr-2:iend+2,0:nz)
    real(kind=8) :: dlt(0:nz), tz(0:nz), hk, hkp, hkm, hkp2, rh, tlin, tp, tm
    integer(kind=4) :: i, k
    do i = istr, iend
      if (rmask(i,j) < 0.5_8) cycle
      dlt(0) = 0._8 ; dlt(nz) = 0._8 ; tz(0) = 0._8 ; tz(nz) = 0._8
      do k = 1, nz-1
        dlt(k) = (t(i,j,k+1,nrhs,itrc) - t(i,j,k,nrhs,itrc))/max(Hz(i,j,k) + Hz(i,j,k+1), 1.d-30)
      end do
      do k = 1, nz-1
        hk = Hz(i,j,k) ; hkp = Hz(i,j,k+1)
        hkm = hk
        if (k >= 2) hkm = Hz(i,j,k-1)
        hkp2 = hkp
        if (k <= nz-2) hkp2 = Hz(i,j,k+2)
        rh = 1._8/max(hk + hkp, 1.d-30)
        tlin = (hkp*t(i,j,k,nrhs,itrc) + hk*t(i,j,k+1,nrhs,itrc))*rh
        tp = tlin - hk*hkp/max(hkm + hk + hkp, 1.d-30)*(dlt(k) - dlt(k-1))
        tm = tlin - hk*hkp/max(hk + hkp + hkp2, 1.d-30)*(dlt(k+1) - dlt(k))
        tz(k) = 0.5_8*(tp + tm)
      end do
      do k = 1, nz-1
        FC(i,k) = FC(i,k) + ctr_dw(i,j,k)*tz(k)
      end do
    end do
  end subroutine sl_ctr_v

! ----------------------------------------------------------------------
  subroutine sl_ctr_hf(k, itrc, FX, FE, istr, iend, jstr, jend)
    ! (sl_ctr_fct = 1; sl_ctr 11) sl_ctr_h split for the limiter: the face values Tc of sl_ctr_h (centred
    ! C4 values of T* = t(nrhs), its sl_ctr /= 3 branch), the low-order flux al = dF Tu with the upwind S^n value
    ! (t(nstp) of the cell the face's dF leaves) added to FX, FE, the antidiffusive rest dF Tc - al kept in fct_ax,
    ! fct_ay (wet faces only; 0 elsewhere). The shadow tracer as in sl_ctr_h (its face value 1 either way)
    !DIR$ ATTRIBUTES NOINLINE :: sl_ctr_hf
    use dimensions, only: nz, inode, jnode
    use param, only: np_xi, np_eta, lm, mm
    use scalars, only: dt, nrhs, nstp
    use grid, only: pm, pn, umask, vmask
    use tracers, only: t, nt_step
    implicit none
    integer(kind=4), intent(in) :: k, itrc, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: FX, FE
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2) :: fd, gr, ax, ay
    real(kind=8) :: al
    integer(kind=4) :: i, j, i0, i1, j0, j1
    if (.not. allocated(fct_ax)) then
      allocate(fct_ax(GLOBAL_2D_ARRAY,nz,nt_step), fct_ay(GLOBAL_2D_ARRAY,nz,nt_step),&
      &        fct_az(GLOBAL_2D_ARRAY,0:nz,nt_step), fct_rp(GLOBAL_2D_ARRAY,nz), fct_rm(GLOBAL_2D_ARRAY,nz))
      fct_ax = 0._8 ; fct_ay = 0._8 ; fct_az = 0._8 ; fct_rp = 0._8 ; fct_rm = 0._8
    end if
    ax = 0._8 ; ay = 0._8
    i0 = istr-1 ; i1 = iend+2
    if (WESTERN_EDGE) i0 = istr
    if (EASTERN_EDGE) i1 = iend+1
    do j = jstr, jend
      do i = i0, i1
        fd(i,j) = (t(i,j,k,nrhs,itrc) - t(i-1,j,k,nrhs,itrc))*umask(i,j)
      end do
      if (WESTERN_EDGE) fd(istr-1,j) = fd(istr,j)
      if (EASTERN_EDGE) fd(iend+2,j) = fd(iend+1,j)
      do i = istr-1, iend+1
        gr(i,j) = 0.5_8*(fd(i+1,j) + fd(i,j))
      end do
      do i = istr, iend+1
        if (umask(i,j) > 0.5_8) ax(i,j) = ctr_du(i,j,k)*0.5_8*(t(i,j,k,nrhs,itrc) + t(i-1,j,k,nrhs,itrc)&
        &  - 0.3333333333333333_8*(gr(i,j) - gr(i-1,j)))
      end do
    end do
    j0 = jstr-1 ; j1 = jend+2
    if (SOUTHERN_EDGE) j0 = jstr
    if (NORTHERN_EDGE) j1 = jend+1
    do j = j0, j1
      do i = istr, iend
        fd(i,j) = (t(i,j,k,nrhs,itrc) - t(i,j-1,k,nrhs,itrc))*vmask(i,j)
      end do
    end do
    if (SOUTHERN_EDGE) fd(istr:iend,jstr-1) = fd(istr:iend,jstr)
    if (NORTHERN_EDGE) fd(istr:iend,jend+2) = fd(istr:iend,jend+1)
    do j = jstr-1, jend+1
      do i = istr, iend
        gr(i,j) = 0.5_8*(fd(i,j+1) + fd(i,j))
      end do
    end do
    do j = jstr, jend+1
      do i = istr, iend
        if (vmask(i,j) > 0.5_8) ay(i,j) = ctr_dv(i,j,k)*0.5_8*(t(i,j,k,nrhs,itrc) + t(i,j-1,k,nrhs,itrc)&
        &  - 0.3333333333333333_8*(gr(i,j) - gr(i,j-1)))
      end do
    end do
    do j = jstr, jend
      do i = istr, iend+1
        al = 0._8
        if (umask(i,j) > 0.5_8) then
          if (ctr_du(i,j,k) > 0._8) then
            al = ctr_du(i,j,k)*t(i-1,j,k,nstp,itrc)
          else
            al = ctr_du(i,j,k)*t(i,j,k,nstp,itrc)
          end if
        end if
        FX(i,j) = FX(i,j) + al
        fct_ax(i,j,k,itrc) = ax(i,j) - al
      end do
    end do
    do j = jstr, jend+1
      do i = istr, iend
        al = 0._8
        if (vmask(i,j) > 0.5_8) then
          if (ctr_dv(i,j,k) > 0._8) then
            al = ctr_dv(i,j,k)*t(i,j-1,k,nstp,itrc)
          else
            al = ctr_dv(i,j,k)*t(i,j,k,nstp,itrc)
          end if
        end if
        FE(i,j) = FE(i,j) + al
        fct_ay(i,j,k,itrc) = ay(i,j) - al
      end do
    end do
    if (sl_ctr_pv .and. sl_diag > 0 .and. itrc == 1 .and. allocated(sl_sh)) then
      ! the shadow tracer (c = 1) takes the difference flux too: its face value is 1
      do j = jstr, jend
        do i = istr, iend
          sl_sh(i,j,k) = sl_sh(i,j,k) - dt*pm(i,j)*pn(i,j)*ctr_pvd(i,j,k)
        end do
      end do
    end if
  end subroutine sl_ctr_hf

! ----------------------------------------------------------------------
  subroutine sl_ctr_vf(j, itrc, FC, istr, iend)
    ! (sl_ctr_fct = 1; sl_ctr 11) sl_ctr_v split for the limiter: the high-order interface value Tz
    ! (sl_ctr_v's C4 value of T* = t(nrhs)), the low-order flux
    ! dW Tu with the upwind S^n value (t(nstp) of the cell below where dW > 0, else above) added to FC, the rest
    ! dW (Tz - Tu) kept in fct_az(:,:,k,itrc), k = 1 .. nz-1
    !DIR$ ATTRIBUTES NOINLINE :: sl_ctr_vf
    use dimensions, only: nz
    use scalars, only: nrhs, nstp
    use ocean_vars, only: hz
    use grid, only: rmask
    use tracers, only: t
    implicit none
    integer(kind=4), intent(in) :: j, itrc, istr, iend
    real(kind=8), intent(inout) :: FC(istr-2:iend+2,0:nz)
    real(kind=8) :: dlt(0:nz), tz(0:nz), tu(0:nz), hk, hkp, hkm, hkp2, rh, tlin, tp, tm
    integer(kind=4) :: i, k
    do i = istr, iend
      if (rmask(i,j) < 0.5_8) cycle
      do k = 1, nz-1
        if (ctr_dw(i,j,k) > 0._8) then
          tu(k) = t(i,j,k,nstp,itrc)
        else
          tu(k) = t(i,j,k+1,nstp,itrc)
        end if
      end do
      dlt(0) = 0._8 ; dlt(nz) = 0._8
      do k = 1, nz-1
        dlt(k) = (t(i,j,k+1,nrhs,itrc) - t(i,j,k,nrhs,itrc))/max(Hz(i,j,k) + Hz(i,j,k+1), 1.d-30)
      end do
      do k = 1, nz-1
        hk = Hz(i,j,k) ; hkp = Hz(i,j,k+1)
        hkm = hk
        if (k >= 2) hkm = Hz(i,j,k-1)
        hkp2 = hkp
        if (k <= nz-2) hkp2 = Hz(i,j,k+2)
        rh = 1._8/max(hk + hkp, 1.d-30)
        tlin = (hkp*t(i,j,k,nrhs,itrc) + hk*t(i,j,k+1,nrhs,itrc))*rh
        tp = tlin - hk*hkp/max(hkm + hk + hkp, 1.d-30)*(dlt(k) - dlt(k-1))
        tm = tlin - hk*hkp/max(hk + hkp + hkp2, 1.d-30)*(dlt(k+1) - dlt(k))
        tz(k) = 0.5_8*(tp + tm)
      end do
      do k = 1, nz-1
        FC(i,k) = FC(i,k) + ctr_dw(i,j,k)*tu(k)
        fct_az(i,j,k,itrc) = ctr_dw(i,j,k)*(tz(k) - tu(k))
      end do
    end do
  end subroutine sl_ctr_vf

! ----------------------------------------------------------------------
  subroutine sl_f4_hpre(k, itrc, FX, FE, istr, iend, jstr, jend)
    ! (sl_ctr_fct = 2) sl_hflux, level k, tracer itrc, right after compute_horiz_tracer_fluxes.h (FX, FE = UP3
    ! of T* = t(nrhs) on the kept FlxU, FlxV, with the open-boundary inflow and river faces as coded) and before
    ! sl_hflux_k1: on every wet u (v) face of the tile that is neither the edge face of a physical side nor a river
    ! face, the low-order flux al = FlxU x t(nstp) of the donor cell; fct_sx (fct_sy) = FX - al, FX = al. Other faces:
    ! fct_sx = 0, FX untouched. With diagnostics level 2 the kind mask fct_mk (zeroed at itrc = 1, k = 1) takes 1 in
    ! the cells beside an open edge face or a river face
    !DIR$ ATTRIBUTES NOINLINE :: sl_f4_hpre
    use dimensions, only: nz, inode, jnode
    use param, only: np_xi, np_eta, lm, mm
    use scalars, only: nstp
    use ocean_vars, only: flxu, flxv
    use grid, only: umask, vmask
    use tracers, only: t, nt_step
    use river_frc, only: river_source, nriv_u, riv_u_i, riv_u_j, nriv_v, riv_v_i, riv_v_j
    use timers, only: reg_tic, reg_toc, rg_sl_f4h
    implicit none
    integer(kind=4), intent(in) :: k, itrc, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: FX, FE
    logical, dimension(istr:iend+1,jstr:jend+1) :: rvu, rvv
    real(kind=8) :: al
    integer(kind=4) :: i, j, iface, i0, i1, j0, j1
    logical :: dl
    call reg_tic(rg_sl_f4h)
    if (.not. allocated(fct_sx)) then
      allocate(fct_sx(GLOBAL_2D_ARRAY,nz,nt_step), fct_sy(GLOBAL_2D_ARRAY,nz,nt_step), fct_sz(GLOBAL_2D_ARRAY,0:nz,nt_step),&
      &        fct_mk(GLOBAL_2D_ARRAY,nz), fct_ve(GLOBAL_2D_ARRAY,nz), fct_tx(GLOBAL_2D_ARRAY,nz), fct_tn(GLOBAL_2D_ARRAY,nz),&
      &        fct_co(GLOBAL_2D_ARRAY,nz))
      fct_sx = 0._8 ; fct_sy = 0._8 ; fct_sz = 0._8 ; fct_mk = 0._8 ; fct_ve = 0._8 ; fct_tx = 0._8 ; fct_tn = 0._8
      fct_co = 0._8
    end if
    dl = sl_dl(2) .and. itrc == 1
    if (dl .and. k == 1) fct_mk = 0._8
    rvu = .false. ; rvv = .false.
    if (river_source) then                     ! the river faces of the tile (as compute_horiz_tracer_fluxes.h)
      do iface = 1, nriv_u
        i = riv_u_i(iface) ; j = riv_u_j(iface)
        if (i < istr .or. i > iend+1 .or. j < jstr .or. j > jend) cycle
        rvu(i,j) = .true.
        if (dl) then
          if (i-1 >= istr) fct_mk(i-1,j,k) = max(fct_mk(i-1,j,k), 1._8)
          if (i <= iend) fct_mk(i,j,k) = max(fct_mk(i,j,k), 1._8)
        end if
      end do
      do iface = 1, nriv_v
        i = riv_v_i(iface) ; j = riv_v_j(iface)
        if (i < istr .or. i > iend .or. j < jstr .or. j > jend+1) cycle
        rvv(i,j) = .true.
        if (dl) then
          if (j-1 >= jstr) fct_mk(i,j-1,k) = max(fct_mk(i,j-1,k), 1._8)
          if (j <= jend) fct_mk(i,j,k) = max(fct_mk(i,j,k), 1._8)
        end if
      end do
    end if
    if (dl) then                               ! the cells beside an open edge face
      if (WESTERN_EDGE .and. obc_west) fct_mk(istr,jstr:jend,k) = max(fct_mk(istr,jstr:jend,k), 1._8)
      if (EASTERN_EDGE .and. obc_east) fct_mk(iend,jstr:jend,k) = max(fct_mk(iend,jstr:jend,k), 1._8)
      if (SOUTHERN_EDGE .and. obc_south) fct_mk(istr:iend,jstr,k) = max(fct_mk(istr:iend,jstr,k), 1._8)
      if (NORTHERN_EDGE .and. obc_north) fct_mk(istr:iend,jend,k) = max(fct_mk(istr:iend,jend,k), 1._8)
    end if
    i0 = istr ; i1 = iend+1
    if (WESTERN_EDGE) i0 = istr+1
    if (EASTERN_EDGE) i1 = iend
    do j = jstr, jend
      fct_sx(istr:iend+1,j,k,itrc) = 0._8
      do i = i0, i1
        if (umask(i,j) < 0.5_8 .or. rvu(i,j)) cycle
        if (FlxU(i,j,k) > 0._8) then
          al = FlxU(i,j,k)*t(i-1,j,k,nstp,itrc)
        else
          al = FlxU(i,j,k)*t(i,j,k,nstp,itrc)
        end if
        fct_sx(i,j,k,itrc) = FX(i,j) - al
        FX(i,j) = al
      end do
    end do
    j0 = jstr ; j1 = jend+1
    if (SOUTHERN_EDGE) j0 = jstr+1
    if (NORTHERN_EDGE) j1 = jend
    do j = jstr, jend+1
      fct_sy(istr:iend,j,k,itrc) = 0._8
    end do
    do j = j0, j1
      do i = istr, iend
        if (vmask(i,j) < 0.5_8 .or. rvv(i,j)) cycle
        if (FlxV(i,j,k) > 0._8) then
          al = FlxV(i,j,k)*t(i,j-1,k,nstp,itrc)
        else
          al = FlxV(i,j,k)*t(i,j,k,nstp,itrc)
        end if
        fct_sy(i,j,k,itrc) = FE(i,j) - al
        FE(i,j) = al
      end do
    end do
    call reg_toc(rg_sl_f4h)
  end subroutine sl_f4_hpre

! ----------------------------------------------------------------------
  subroutine sl_f4_hpost(k, itrc, istr, iend, jstr, jend)
    ! (sl_ctr_fct = 2) sl_hflux, level k, tracer itrc, after sl_hflux_k1 and sl_ctr 11's sl_ctr_hf: on the hot
    ! faces sl_hflux_k1 blended (1 - w) FX + w F_swept/dt with FX the low-order flux, so the stock rest there is
    ! (1 - w) fct_sx; then fct_ax += fct_sx, fct_ay += fct_sy (the faces sl_ctr_hf sets). With diagnostics level 2
    ! the cells beside a hot face take kind 2 in fct_mk
    !DIR$ ATTRIBUTES NOINLINE :: sl_f4_hpost
    use dimensions, only: nz
    use timers, only: reg_tic, reg_toc, rg_sl_f4h
    implicit none
    integer(kind=4), intent(in) :: k, itrc, istr, iend, jstr, jend
    real(kind=8) :: w
    integer(kind=4) :: i, j, n
    logical :: dl
    call reg_tic(rg_sl_f4h)
    dl = sl_dl(2) .and. itrc == 1
    if (sl_on) then
      if (sl_levhot(k)) then
        do n = hu_off(k-1)+1, hu_off(k)
          i = hu_i(n) ; j = hu_j(n) ; w = sl_wu(i,j,k)
          fct_sx(i,j,k,itrc) = (1._8 - w)*fct_sx(i,j,k,itrc)
          if (dl .and. w > 0._8) then
            if (i-1 >= istr .and. i-1 <= iend) fct_mk(i-1,j,k) = 2._8
            if (i >= istr .and. i <= iend) fct_mk(i,j,k) = 2._8
          end if
        end do
        do n = hv_off(k-1)+1, hv_off(k)
          i = hv_i(n) ; j = hv_j(n) ; w = sl_wv(i,j,k)
          fct_sy(i,j,k,itrc) = (1._8 - w)*fct_sy(i,j,k,itrc)
          if (dl .and. w > 0._8) then
            if (j-1 >= jstr .and. j-1 <= jend) fct_mk(i,j-1,k) = 2._8
            if (j >= jstr .and. j <= jend) fct_mk(i,j,k) = 2._8
          end if
        end do
      end if
    end if
    do j = jstr, jend
      do i = istr, iend+1
        fct_ax(i,j,k,itrc) = fct_ax(i,j,k,itrc) + fct_sx(i,j,k,itrc)
      end do
    end do
    do j = jstr, jend+1
      do i = istr, iend
        fct_ay(i,j,k,itrc) = fct_ay(i,j,k,itrc) + fct_sy(i,j,k,itrc)
      end do
    end do
    call reg_toc(rg_sl_f4h)
  end subroutine sl_f4_hpost

! ----------------------------------------------------------------------
  subroutine sl_f4_vsplit(j, itrc, FC, istr, iend)
    ! (sl_ctr_fct = 2) sl_vflux_f4, row j, tracer itrc, after sl_vflux: FC = the stock U3 flux of T* on the kept
    ! We (in a hot column SL's flux, sl_vflux_k1) + sl_ctr 11's low-order dW Tu (sl_ctr_vf; Tu = t(nstp) below where
    ! dW > 0, else above). At each wet interface k = 1 .. nz-1 the stock part's low-order flux al = We x t(nstp) of the
    ! donor (level k where We > 0, else k+1): fct_sz = FC - dW Tu - al, FC = al + dW Tu, fct_az += fct_sz. In a hot
    ! column (a cell with wx > 0, sl_vflux_k1's test) an interface whose U3 stencil k-1 .. k+2 holds a cell with
    ! wx > 0 keeps SL's flux as low order (fct_sz = 0). With diagnostics level 2 the cells beside those interfaces,
    ! and the cells that take the arrival term (sl_gd /= 0), take kind 2 in fct_mk
    !DIR$ ATTRIBUTES NOINLINE :: sl_f4_vsplit
    use dimensions, only: nz
    use scalars, only: nstp
    use ocean_vars, only: we
    use grid, only: rmask
    use tracers, only: t, iTandS
    use timers, only: reg_tic, reg_toc, rg_sl_f4v
    implicit none
    integer(kind=4), intent(in) :: j, itrc, istr, iend
    real(kind=8), intent(inout) :: FC(istr-2:iend+2,0:nz)
    real(kind=8) :: al, du, wx(nz), cw(nz)
    integer(kind=4) :: i, k
    logical :: hot, dl
    call reg_tic(rg_sl_f4v)
    dl = sl_dl(2)
    do i = istr, iend
      fct_sz(i,j,:,itrc) = 0._8
      if (rmask(i,j) < 0.5_8) cycle
      hot = .false.
      if (sl_on .and. sl_anyhot) then
        do k = 1, nz
          call sl_cellw(i, j, k, wx(k), cw(k))
          if (wx(k) > 0._8) hot = .true.
        end do
      end if
      do k = 1, nz-1
        if (hot) then
          if (any(wx(max(1,k-1):min(nz,k+2)) > 0._8)) then
            if (dl .and. itrc == 1) then
              fct_mk(i,j,k) = 2._8 ; fct_mk(i,j,k+1) = 2._8
            end if
            cycle
          end if
        end if
        if (We(i,j,k) > 0._8) then
          al = We(i,j,k)*t(i,j,k,nstp,itrc)
        else
          al = We(i,j,k)*t(i,j,k+1,nstp,itrc)
        end if
        if (ctr_dw(i,j,k) > 0._8) then         ! sl_ctr 11's low-order part, as sl_ctr_vf formed it
          du = ctr_dw(i,j,k)*t(i,j,k,nstp,itrc)
        else
          du = ctr_dw(i,j,k)*t(i,j,k+1,nstp,itrc)
        end if
        fct_sz(i,j,k,itrc) = FC(i,k) - du - al
        FC(i,k) = al + du
        fct_az(i,j,k,itrc) = fct_az(i,j,k,itrc) + fct_sz(i,j,k,itrc)
      end do
      if (dl .and. itrc <= iTandS .and. sl_hotprev .and. allocated(sl_gd)) then
        do k = 1, nz
          if (sl_gd(i,j,k,itrc) /= 0._8) fct_mk(i,j,k) = 2._8
        end do
      end if
    end do
    call reg_toc(rg_sl_f4v)
  end subroutine sl_f4_vsplit

! ----------------------------------------------------------------------
  subroutine sl_ctr_fct2_apply(istr, iend, jstr, jend)
    ! (sl_ctr_fct = 2) step3d_t: Zalesak's limiter (the arithmetic of sl_ctr_fct's
    ! description) on the summed A (stock rest + sl_ctr 11's);
    ! with diagnostics level 2 also the SL_FCT2 line: faces with A and limited (horizontal, vertical), the share of
    ! the stock rest removed, and the cells out of the bounds before (tL) and after the limiter by kind (fct_mk: 2 = an
    ! SL face, the hot column's SL interfaces or the arrival term; 1 = beside an open edge or river face; outflow Courant
    ! number co = dt pm pn x the outflow of the kept transports and sl_ctr 11's dF, dW / Hz^n; V = within the volume-closure
    ! residual |Hz^n - dt pm pn (out - in) - Ve| / Ve x the bound)
    !DIR$ ATTRIBUTES NOINLINE :: sl_ctr_fct2_apply
    use dimensions, only: nz
    use param, only: mynode, ocean_grid_comm
    use scalars, only: dt, nstp, nrhs, nnew, iic
    use ocean_vars, only: hz, wi, flxu, flxv, we
    use grid, only: pm, pn, rmask
    use tracers, only: t, nt_step
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum, mpi_min, mpi_max
    use timers, only: reg_tic, reg_toc, rg_sl_f4f, rg_sl_f4x, rg_sl_f4a, rg_sl_f4c
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8), dimension(istr:iend+1,jstr:jend+1) :: bx, by
    real(kind=8) :: dtpp, ve, tl, tmx, tmn, pin, pout, qp, qm, c, a, dc, fzb, fzt, ls(4), gs(4), lm(1), gm(1)
    real(kind=8) :: ds(21), dg(21), dx(2), dxg(2), fo, fi, co, ex, tol, tf, vr
    real(kind=8), allocatable, dimension(:,:,:), save :: b7x, b7n   ! per level 3 x 3 extrema
    integer(kind=4) :: i, j, k, ii, jj, kk, itrc, ierr, n
    logical :: d2
    ! both tracers' factor loops first, one exchange of their R+- (four arrays), then both
    ! applies: phases iph 1, 2 the factor loops, 3, 4 the applies; tracer 1's R+-, its diagnostics arrays (level 2)
    ! and its counters ds, dx wait in h_* / dss, dxs (storage swapped with move_alloc: the loops' statements and arrays
    ! are the same)
    real(kind=8), allocatable, dimension(:,:,:), save :: h_rp, h_rm, h_ve, h_tx, h_tn, h_co
    real(kind=8) :: dss(21), dxs(2)
    integer(kind=4) :: iph, nph
    logical :: h12, dof, doa
    if (.not. allocated(fct_ax)) return
    if (.not. allocated(b7x)) then
      allocate(b7x(istr:iend,jstr:jend,nz), b7n(istr:iend,jstr:jend,nz)) ; b7x = 0._8 ; b7n = 0._8
    end if
    d2 = sl_dl(2)
    ds = 0._8 ; dx = 0._8 ; dss = 0._8 ; dxs = 0._8
    h12 = (nt_step == 2)
    nph = nt_step
    if (h12) nph = 2*nt_step
    do iph = 1, nph
      itrc = iph ; dof = .true. ; doa = .true.
      if (h12) then
        itrc = mod(iph-1, nt_step) + 1 ; dof = (iph <= nt_step) ; doa = .not. dof
        if (doa) call f4_swap                ! this tracer's R+-, diagnostics arrays and counters in place
      end if
      if (dof) then
      call reg_tic(rg_sl_f4f)                ! factor loop, exchange, apply, census and lines
      if (d2) then
        ds = 0._8 ; dx = 0._8
      end if
      ! the bounds in two steps: per level the extrema of t^n and t* over the wet cells of the 3 x 3
      ! (b7x, b7n), then over the levels k-1 .. k+1 in the factor loop; max and min are exact, so these are the
      ! values of the 27-cell search (rmask is the same at every level)
      do k = 1, nz
        do j = jstr, jend
          do i = istr, iend
            if (rmask(i,j) < 0.5_8) cycle
            tmx = -huge(1._8) ; tmn = huge(1._8)
            do jj = j-1, j+1
              do ii = i-1, i+1
                if (rmask(ii,jj) < 0.5_8) cycle
                tmx = max(tmx, t(ii,jj,k,nstp,itrc), t(ii,jj,k,nrhs,itrc))
                tmn = min(tmn, t(ii,jj,k,nstp,itrc), t(ii,jj,k,nrhs,itrc))
              end do
            end do
            b7x(i,j,k) = tmx ; b7n(i,j,k) = tmn
          end do
        end do
      end do
      ! R+- := 0 where the loop leaves a cell (land, Ve <= 0), not over the whole arrays first: the loop visits
      ! every interior cell; the halo towards a neighbour is set by the exchange below; the ghost cells at physical
      ! edges keep the 0 of the allocation (nothing writes them)
      do k = 1, nz
        do j = jstr, jend
          do i = istr, iend
            if (rmask(i,j) < 0.5_8) then
              fct_rp(i,j,k) = 0._8 ; fct_rm(i,j,k) = 0._8
              cycle
            end if
            dtpp = dt*pm(i,j)*pn(i,j)
            ve = Hz(i,j,k)
            if (k < nz) ve = ve + dtpp*Wi(i,j,k)
            if (k > 1) ve = ve - dtpp*Wi(i,j,k-1)
            if (d2) then
              fct_ve(i,j,k) = 0._8
              if (.not. (ve > 0._8)) ds(15) = ds(15) + 1._8
            end if
            if (.not. (ve > 0._8)) then
              fct_rp(i,j,k) = 0._8 ; fct_rm(i,j,k) = 0._8
              cycle
            end if
            pin = max(0._8, fct_ax(i,j,k,itrc)) - min(0._8, fct_ax(i+1,j,k,itrc)) + max(0._8, fct_ay(i,j,k,itrc))&
            &   - min(0._8, fct_ay(i,j+1,k,itrc)) + max(0._8, fct_az(i,j,k-1,itrc)) - min(0._8, fct_az(i,j,k,itrc))
            pout = max(0._8, fct_ax(i+1,j,k,itrc)) - min(0._8, fct_ax(i,j,k,itrc)) + max(0._8, fct_ay(i,j+1,k,itrc))&
            &    - min(0._8, fct_ay(i,j,k,itrc)) + max(0._8, fct_az(i,j,k,itrc)) - min(0._8, fct_az(i,j,k-1,itrc))
            pin = dtpp*pin ; pout = dtpp*pout
            tl = t(i,j,k,nnew,itrc)/ve
            tmx = -huge(1._8) ; tmn = huge(1._8)
            do kk = max(1, k-1), min(nz, k+1)             ! the levels' 3 x 3 extrema
              tmx = max(tmx, b7x(i,j,kk)) ; tmn = min(tmn, b7n(i,j,kk))
            end do
            qp = max(0._8, tmx - tl)*ve ; qm = max(0._8, tl - tmn)*ve
            fct_rp(i,j,k) = 1._8 ; fct_rm(i,j,k) = 1._8
            if (pin > qp) fct_rp(i,j,k) = qp/pin
            if (pout > qm) fct_rm(i,j,k) = qm/pout
            if (d2) then                     ! the low-order state against the bounds, by kind
              fo = max(0._8, FlxU(i+1,j,k)) - min(0._8, FlxU(i,j,k)) + max(0._8, FlxV(i,j+1,k)) - min(0._8, FlxV(i,j,k))&
              &  + max(0._8, ctr_du(i+1,j,k)) - min(0._8, ctr_du(i,j,k)) + max(0._8, ctr_dv(i,j+1,k))&
              &  - min(0._8, ctr_dv(i,j,k))
              fi = max(0._8, FlxU(i,j,k)) - min(0._8, FlxU(i+1,j,k)) + max(0._8, FlxV(i,j,k)) - min(0._8, FlxV(i,j+1,k))&
              &  + max(0._8, ctr_du(i,j,k)) - min(0._8, ctr_du(i+1,j,k)) + max(0._8, ctr_dv(i,j,k))&
              &  - min(0._8, ctr_dv(i,j+1,k))
              if (k < nz) then
                fo = fo + max(0._8, We(i,j,k)) + max(0._8, ctr_dw(i,j,k))
                fi = fi - min(0._8, We(i,j,k)) - min(0._8, ctr_dw(i,j,k))
              end if
              if (k > 1) then
                fo = fo - min(0._8, We(i,j,k-1)) - min(0._8, ctr_dw(i,j,k-1))
                fi = fi + max(0._8, We(i,j,k-1)) + max(0._8, ctr_dw(i,j,k-1))
              end if
              co = dtpp*fo/sl_hz0(i,j,k)
              vr = abs(sl_hz0(i,j,k) - dtpp*(fo - fi) - ve)/ve
              fct_ve(i,j,k) = ve ; fct_tx(i,j,k) = tmx ; fct_tn(i,j,k) = tmn ; fct_co(i,j,k) = vr
              if (co > 1._8) then
                ds(9) = ds(9) + 1._8
                fct_co(i,j,k) = -1._8 - vr          ! negative: Courant > 1 (the residual kept as -1 - vr)
              end if
              tol = 1.d-9*max(1._8, abs(tmx), abs(tmn))
              ex = max(tl - tmx, tmn - tl)
              if (ex > tol) then
                ds(10) = ds(10) + 1._8
                if (fct_mk(i,j,k) > 1.5_8) then
                  ds(11) = ds(11) + 1._8
                else if (co > 1._8) then
                  ds(12) = ds(12) + 1._8
                else if (fct_mk(i,j,k) > 0.5_8) then
                  ds(13) = ds(13) + 1._8
                else
                  ds(14) = ds(14) + 1._8
                end if
              end if
            end if
          end do
        end do
      end do
      call reg_toc(rg_sl_f4f)
      end if
      if (h12 .and. iph == 1) then           ! tracer 1's arrays and counters wait; tracer 2 takes the others
        if (.not. allocated(h_rp)) then
          allocate(h_rp, mold=fct_rp) ; allocate(h_rm, mold=fct_rm) ; h_rp = 0._8 ; h_rm = 0._8
        end if
        if (allocated(fct_ve) .and. .not. allocated(h_ve)) then
          allocate(h_ve, mold=fct_ve) ; allocate(h_tx, mold=fct_tx) ; allocate(h_tn, mold=fct_tn)
          allocate(h_co, mold=fct_co) ; h_ve = 0._8 ; h_tx = 0._8 ; h_tn = 0._8 ; h_co = 0._8
        end if
        call f4_swap
      end if
      if (h12 .and. iph == nt_step) then     ! both tracers' R+- in one exchange
        call reg_tic(rg_sl_f4x)
        call exchange_xxx(h_rp, h_rm, fct_rp, fct_rm)
        call reg_toc(rg_sl_f4x)
      end if
      if (.not. doa) cycle
      if (.not. h12) then
      call reg_tic(rg_sl_f4x)
      call exchange_xxx(fct_rp, fct_rm)
      call reg_toc(rg_sl_f4x)
      end if
      call reg_tic(rg_sl_f4a)
      ls = 0._8 ; lm = 1._8
      do k = 1, nz
        do j = jstr, jend
          do i = istr, iend+1
            a = fct_ax(i,j,k,itrc) ; c = 1._8
            if (a > 0._8) then
              c = min(fct_rp(i,j,k), fct_rm(i-1,j,k))
            else if (a < 0._8) then
              c = min(fct_rp(i-1,j,k), fct_rm(i,j,k))
            end if
            bx(i,j) = c*a
            if (a /= 0._8 .and. i <= iend) then
              ls(2) = ls(2) + 1._8
              if (c < 1._8) ls(1) = ls(1) + 1._8
              lm(1) = min(lm(1), c)
            end if
          end do
        end do
        do j = jstr, jend+1
          do i = istr, iend
            a = fct_ay(i,j,k,itrc) ; c = 1._8
            if (a > 0._8) then
              c = min(fct_rp(i,j,k), fct_rm(i,j-1,k))
            else if (a < 0._8) then
              c = min(fct_rp(i,j-1,k), fct_rm(i,j,k))
            end if
            by(i,j) = c*a
            if (a /= 0._8 .and. j <= jend) then
              ls(2) = ls(2) + 1._8
              if (c < 1._8) ls(1) = ls(1) + 1._8
              lm(1) = min(lm(1), c)
            end if
          end do
        end do
        do j = jstr, jend
          do i = istr, iend
            if (rmask(i,j) < 0.5_8) cycle
            fzb = 0._8 ; fzt = 0._8
            if (k > 1) then                  ! interface k-1 (below the cell)
              a = fct_az(i,j,k-1,itrc) ; c = 1._8
              if (a > 0._8) then
                c = min(fct_rp(i,j,k), fct_rm(i,j,k-1))
              else if (a < 0._8) then
                c = min(fct_rp(i,j,k-1), fct_rm(i,j,k))
              end if
              fzb = c*a
            end if
            if (k < nz) then                 ! interface k (above the cell)
              a = fct_az(i,j,k,itrc) ; c = 1._8
              if (a > 0._8) then
                c = min(fct_rp(i,j,k+1), fct_rm(i,j,k))
              else if (a < 0._8) then
                c = min(fct_rp(i,j,k), fct_rm(i,j,k+1))
              end if
              fzt = c*a
              if (a /= 0._8) then
                ls(2) = ls(2) + 1._8
                if (c < 1._8) ls(1) = ls(1) + 1._8
                lm(1) = min(lm(1), c)
              end if
            end if
            dtpp = dt*pm(i,j)*pn(i,j)
            dc = -dtpp*(bx(i+1,j) - bx(i,j) + by(i,j+1) - by(i,j) + fzt - fzb)
            t(i,j,k,nnew,itrc) = t(i,j,k,nnew,itrc) + dc
            ls(3) = ls(3) + dc/(pm(i,j)*pn(i,j)) ; ls(4) = ls(4) + abs(dc)/(pm(i,j)*pn(i,j))
          end do
        end do
      end do
      call reg_toc(rg_sl_f4a)
      call reg_tic(rg_sl_f4c)
      if (d2) then
        ! diagnostics only, after the limiter (nothing of the model changes): the faces' factors C again (as
        ! above, from the exchanged R+-), the faces with A and limited, the share of the stock rest removed; the state
        ! after the limiter against the bounds, by kind
        do k = 1, nz
          do j = jstr, jend
            do i = istr, iend
              if (rmask(i,j) < 0.5_8) cycle
              a = fct_ax(i,j,k,itrc)
              if (a /= 0._8) then
                if (a > 0._8) then
                  c = min(fct_rp(i,j,k), fct_rm(i-1,j,k))
                else
                  c = min(fct_rp(i-1,j,k), fct_rm(i,j,k))
                end if
                ds(2) = ds(2) + 1._8
                if (c < 1._8) ds(1) = ds(1) + 1._8
                ds(5) = ds(5) + (1._8 - c)*abs(fct_sx(i,j,k,itrc))
              end if
              ds(6) = ds(6) + abs(fct_sx(i,j,k,itrc))
              a = fct_ay(i,j,k,itrc)
              if (a /= 0._8) then
                if (a > 0._8) then
                  c = min(fct_rp(i,j,k), fct_rm(i,j-1,k))
                else
                  c = min(fct_rp(i,j-1,k), fct_rm(i,j,k))
                end if
                ds(2) = ds(2) + 1._8
                if (c < 1._8) ds(1) = ds(1) + 1._8
                ds(5) = ds(5) + (1._8 - c)*abs(fct_sy(i,j,k,itrc))
              end if
              ds(6) = ds(6) + abs(fct_sy(i,j,k,itrc))
              if (k < nz) then
                a = fct_az(i,j,k,itrc)
                if (a /= 0._8) then
                  if (a > 0._8) then
                    c = min(fct_rp(i,j,k+1), fct_rm(i,j,k))
                  else
                    c = min(fct_rp(i,j,k), fct_rm(i,j,k+1))
                  end if
                  ds(4) = ds(4) + 1._8
                  if (c < 1._8) ds(3) = ds(3) + 1._8
                  ds(7) = ds(7) + (1._8 - c)*abs(fct_sz(i,j,k,itrc))
                end if
                ds(8) = ds(8) + abs(fct_sz(i,j,k,itrc))
              end if
              ve = fct_ve(i,j,k)
              if (.not. (ve > 0._8)) cycle
              tf = t(i,j,k,nnew,itrc)/ve
              tmx = fct_tx(i,j,k) ; tmn = fct_tn(i,j,k)
              tol = 1.d-9*max(1._8, abs(tmx), abs(tmn))
              ex = max(tf - tmx, tmn - tf)
              if (ex > tol) then
                dx(2) = max(dx(2), ex)
                vr = fct_co(i,j,k)
                if (vr < 0._8) vr = -1._8 - vr
                if (fct_mk(i,j,k) > 1.5_8) then
                  ds(16) = ds(16) + 1._8
                else if (fct_co(i,j,k) < 0._8) then
                  ds(17) = ds(17) + 1._8
                else if (fct_mk(i,j,k) > 0.5_8) then
                  ds(18) = ds(18) + 1._8
                else if (ex <= vr*max(abs(tmx), abs(tmn)) + tol) then
                  ds(19) = ds(19) + 1._8
                else
                  ds(20) = ds(20) + 1._8
                  if (ex > 1.d-3) ds(21) = ds(21) + 1._8
                  dx(1) = max(dx(1), ex)
                end if
              end if
            end do
          end do
        end do
      end if
      if (sl_dl(2)) then
        call mpi_allreduce(ls, gs, 4, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
        call mpi_allreduce(lm, gm, 1, mpi_double_precision, mpi_min, ocean_grid_comm, ierr)
        if (mynode == 0) write(*,'(1x,A,I8,I3,2I10,ES11.3,2ES24.16)') 'SL_FCT', iic, itrc, nint(gs(1)), nint(gs(2)),&
        &  gm(1), gs(3), gs(4)
      end if
      if (d2) then                           ! the SL_FCT2 line
        call mpi_allreduce(ds, dg, 21, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
        call mpi_allreduce(dx, dxg, 2, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
        if (mynode == 0) write(*,'(1x,A,I8,I3,4I11,2ES11.3,13I9,2ES11.3)') 'SL_FCT2', iic, itrc,&
        &  (nint(dg(n)), n = 1, 4), dg(5)/max(dg(6), tiny(1._8)), dg(7)/max(dg(8), tiny(1._8)),&
        &  (nint(dg(n)), n = 9, 21), dxg(1), dxg(2)
      end if
      call reg_toc(rg_sl_f4c)
    end do
  contains
    subroutine f4_swap
      ! R+-, the diagnostics arrays (level 2) and the counters of the waiting tracer
      ! exchanged with the ones in place (storage moved, no copy of the arrays)
      real(kind=8), allocatable, dimension(:,:,:) :: tq
      real(kind=8) :: t21(21), t2(2)
      call move_alloc(fct_rp, tq) ; call move_alloc(h_rp, fct_rp) ; call move_alloc(tq, h_rp)
      call move_alloc(fct_rm, tq) ; call move_alloc(h_rm, fct_rm) ; call move_alloc(tq, h_rm)
      if (allocated(fct_ve) .and. allocated(h_ve)) then
        call move_alloc(fct_ve, tq) ; call move_alloc(h_ve, fct_ve) ; call move_alloc(tq, h_ve)
        call move_alloc(fct_tx, tq) ; call move_alloc(h_tx, fct_tx) ; call move_alloc(tq, h_tx)
        call move_alloc(fct_tn, tq) ; call move_alloc(h_tn, fct_tn) ; call move_alloc(tq, h_tn)
        call move_alloc(fct_co, tq) ; call move_alloc(h_co, fct_co) ; call move_alloc(tq, h_co)
      end if
      t21 = ds ; ds = dss ; dss = t21
      t2 = dx ; dx = dxs ; dxs = t2
    end subroutine f4_swap
  end subroutine sl_ctr_fct2_apply

! ----------------------------------------------------------------------
  subroutine sl_vflux_k1(j, itrc, FC, istr, iend)
    ! step3d_t, row j of tracer itrc, after the stock explicit vertical
    ! fluxes FC: in hot columns FC = U3 flux of We at (1 - wx) t* + wx t^,
    ! t^ the pseudo-density after the horizontal step (Hz^n t~ - dt pm pn
    ! div F_h)/(Hz^n - dt pm pn div FlxU) with the explicit vertical half
    ! step; for T, S the vertical part of the new carry (the carried e^n's
    ! half-stepped pseudo-density, weight cw, flux form) and the arrival term
    ! rho Gd of the previous step's carry, added to t(nnew)
    use dimensions, only: nz
    use scalars, only: dt, nstp, nnew
    use ocean_vars, only: hz, flxu, flxv, we
    use grid, only: pm, pn, rmask
    use tracers, only: t, iTandS
    use timers, only: reg_tic, reg_toc, rg_sl_trc, rg_sl_vflux
    use param, only: iSW_corn, jSW_corn   ! the SL_EDGE line's cell
    implicit none
    integer(kind=4), intent(in) :: j, itrc, istr, iend
    real(kind=8), intent(inout) :: FC(istr-2:iend+2,0:nz)
    real(kind=8) :: wx(nz), cw(nz), v1(nz), vg(nz), a(nz), bl(nz), hzc(nz), w(0:nz), fz(0:nz), dtpp, sh(nz)
    integer(kind=4) :: i, k
    logical :: hot
    if (.not. sl_on) return
    call reg_tic(rg_sl_trc)
    call reg_tic(rg_sl_vflux)
    do i = istr, iend
      if (.not. sl_anyhot) exit                      ! (only the arrival term below)
      if (rmask(i,j) < 0.5_8) cycle
      hot = .false.
      do k = 1, nz
        call sl_cellw(i, j, k, wx(k), cw(k))
        if (wx(k) > 0._8) hot = .true.
      end do
      if (.not. hot) cycle
      dtpp = dt*pm(i,j)*pn(i,j)
      w(0) = 0._8 ; w(nz) = 0._8
      do k = 1, nz-1
        w(k) = We(i,j,k)
      end do
      do k = 1, nz
        hzc(k) = Hz(i,j,k)
        v1(k) = sl_hz0(i,j,k) - dtpp*(FlxU(i+1,j,k)-FlxU(i,j,k)+FlxV(i,j+1,k)-FlxV(i,j,k))
        if (sl_ctr_pv) v1(k) = v1(k) - dtpp*ctr_pvd(i,j,k)   ! the content holds dF's flux too
        if (wx(k) > 0._8 .and. v1(k) >= sl_v1min*sl_hz0(i,j,k)) then
          a(k) = t(i,j,k,nnew,itrc)
          if (itrc <= iTandS) a(k) = a(k) + sl_hz0(i,j,k)*(sl_nu*sl_en(i,j,k,itrc) + sl_rho*sl_et(i,j,k,itrc))
          a(k) = a(k)/v1(k) ; vg(k) = v1(k)
        else                                         ! the pseudo-density only where it is defined
          a(k) = t(i,j,k,3,itrc) ; vg(k) = hzc(k) ; wx(k) = 0._8
        end if
      end do
      call sl_halfstep(nz, vg, a, w, hzc, dtpp)
      do k = 1, nz
        bl(k) = (1._8 - wx(k))*t(i,j,k,3,itrc) + wx(k)*a(k)
      end do
      call u3col(nz, hzc, bl, w, fz)
      do k = 0, nz
        FC(i,k) = fz(k)
      end do
      if (itrc <= iTandS .and. maxval(cw) > 0._8) then
        ! vertical carry of e^n (its swept-flux pseudo-density, half step, weight cw)
        do k = 1, nz
          v1(k) = sl_hz0(i,j,k) - dtpp*(sl_wu(i+1,j,k)*FlxU(i+1,j,k)-sl_wu(i,j,k)*FlxU(i,j,k)&
          &     + sl_wv(i,j+1,k)*FlxV(i,j+1,k)-sl_wv(i,j,k)*FlxV(i,j,k))
          if (sl_edge_fix == 1) then                 ! the pseudo-density only where it is defined
            if (itrc == 1 .and. v1(k) < eg_min(1)*sl_hz0(i,j,k)) eg_min = [v1(k)/sl_hz0(i,j,k),&
            &  dble((i+iSW_corn)*1000 + (j+jSW_corn))*100._8 + dble(k)]
            if (v1(k) < sl_v1min*sl_hz0(i,j,k)) then
              v1(k) = sl_hz0(i,j,k)
              if (itrc == 1) eg_n = eg_n + 1._8
            end if
          end if
          a(k) = (sl_hz0(i,j,k)*sl_en(i,j,k,itrc) + sl_gdn(i,j,k,itrc))/v1(k)
        end do
        call sl_halfstep(nz, v1, a, w, hzc, dtpp)
        do k = 1, nz
          bl(k) = cw(k)*a(k)
        end do
        call u3col(nz, hzc, bl, w, fz)
        do k = 1, nz
          sl_gdn(i,j,k,itrc) = sl_gdn(i,j,k,itrc) - dtpp*(fz(k)-fz(k-1))
        end do
      end if
      if (sl_diag > 0 .and. itrc == 1) then
        ! shadow tracer: content after the explicit vertical step against that volume
        do k = 1, nz
          v1(k) = sl_hz0(i,j,k) - dtpp*(FlxU(i+1,j,k)-FlxU(i,j,k)+FlxV(i,j+1,k)-FlxV(i,j,k))
          if (sl_ctr_pv) v1(k) = v1(k) - dtpp*ctr_pvd(i,j,k)   ! sl_sh holds dF too (sl_ctr_h)
          sh(k) = sl_sh(i,j,k)
          if (wx(k) > 0._8) then
            a(k) = sh(k)/v1(k) ; vg(k) = v1(k)
          else
            a(k) = 1._8 ; vg(k) = hzc(k)
          end if
        end do
        call sl_halfstep(nz, vg, a, w, hzc, dtpp)
        do k = 1, nz
          bl(k) = (1._8 - wx(k)) + wx(k)*a(k)
        end do
        call u3col(nz, hzc, bl, w, fz)
        do k = 1, nz
          dg_sh = max(dg_sh, abs((sh(k) - dtpp*(fz(k)-fz(k-1)))/(v1(k) - dtpp*(w(k)-w(k-1))) - 1._8))
        end do
      end if
    end do
    if (itrc <= iTandS .and. sl_hotprev) then        ! the arrival term of the carried increment
      do k = 1, nz
        do i = istr, iend
          t(i,j,k,nnew,itrc) = t(i,j,k,nnew,itrc) + sl_rho*sl_gd(i,j,k,itrc)
        end do
      end do
    end if
    call reg_toc(rg_sl_vflux)
    call reg_toc(rg_sl_trc)
  end subroutine sl_vflux_k1

! ----------------------------------------------------------------------
  subroutine sl_t_finish
    ! step3d_t, after the tracer loops: the new carry becomes the state; with
    ! sl_diag, at the SL line's cadence, the SL_DIAG line and per tracer an
    ! SL_TRC line (its content sum Hz t dA after the corrector, min and max)
    use dimensions, only: nz
    use param, only: mynode, ocean_grid_comm, nt, ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use scalars, only: iic, ninfo, nnew
    use ocean_vars, only: hz
    use grid, only: pm, pn, rmask
    use tracers, only: t, nt_step
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max, mpi_sum, mpi_min
    implicit none
    real(kind=8) :: gsh(2), lsh(2), lcz(1), gcz(1), gspk(4), gv1(3)
    real(kind=8), allocatable :: gb(:,:), lc(:), gc(:), lmn(:), gmn(:), lmxx(:), gmxx(:)
    real(kind=8), allocatable :: tq3(:,:,:), tq4(:,:,:,:)
    integer(kind=4) :: ierr, ip, jp, itrc, i, j, k
    integer(kind=4), save :: tile = 0
    character(len=32) :: fmt
# include "compute_tile_bounds.h"
    ! the new carry and the state change places (move_alloc), with no copy. The next step sets sl_gdn before it
    ! reads it (per level and tracer the whole plane to 0, or the interior, which is all that is read of either
    ! array; sl_hflux_k1) and zeroes sl_eun, sl_evn whole (sl_uv_prep_tile)
    if (sl_on) then
      call move_alloc(sl_gd, tq4) ; call move_alloc(sl_gdn, sl_gd) ; call move_alloc(tq4, sl_gdn)
    end if
    if (sl_on .and. allocated(sl_eun)) then   ! the new momentum carry
      call move_alloc(sl_eu, tq3) ; call move_alloc(sl_eun, sl_eu) ; call move_alloc(tq3, sl_eun)
      call move_alloc(sl_ev, tq3) ; call move_alloc(sl_evn, sl_ev) ; call move_alloc(tq3, sl_evn)
    end if
    sl_hotprev = sl_anyhot
    if (sl_edge_fix == 1 .and. sl_dl(2)) call edge_line   ! (from level 2 on)
    if (sl_diag == 0 .and. sl_dlev /= 1) return  ! level 1 has SL_TRC without sl_diag
    if (sl_diag > 0) call vs_lines               ! every step
    jp = min(iic, 2*ninfo) - 1
    ip = 1
    do while (ip < jp)
      ip = 2*ip
    end do
    if (mod(iic, max(1, min(ip, ninfo))) /= 0) return
    allocate(gb(2,nt), lc(nt_step), gc(nt_step), lmn(nt_step), gmn(nt_step), lmxx(nt_step), gmxx(nt_step))
    if (sl_diag > 0) then
      lsh = [dg_sh, dg_czmax] ; lcz(1) = dg_czn
      call mpi_allreduce(lsh, gsh, 2, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
      call mpi_allreduce(lcz, gcz, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      call mpi_allreduce(dg_bud, gb, 2*nt, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    end if
    lc = 0._8 ; lmn = huge(1._8) ; lmxx = -huge(1._8)
    do itrc = 1, nt_step
      do k = 1, nz
        do j = jstr, jend
          do i = istr, iend
            if (rmask(i,j) < 0.5_8) cycle
            lc(itrc) = lc(itrc) + Hz(i,j,k)*t(i,j,k,nnew,itrc)/(pm(i,j)*pn(i,j))
            lmn(itrc) = min(lmn(itrc), t(i,j,k,nnew,itrc)) ; lmxx(itrc) = max(lmxx(itrc), t(i,j,k,nnew,itrc))
          end do
        end do
      end do
    end do
    call mpi_allreduce(lc, gc, nt_step, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    call mpi_allreduce(lmn, gmn, nt_step, mpi_double_precision, mpi_min, ocean_grid_comm, ierr)
    call mpi_allreduce(lmxx, gmxx, nt_step, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (mynode == 0) then
      write(fmt,'(A,I0,A)') '(1x,A,I8,', 5+nt_step, 'ES11.3)'
      if (sl_diag > 0) write(*,fmt) 'SL_DIAG', iic, gsh(1), dg_edge, dg_fb, gsh(2), gcz(1),&
      &            (abs(gb(1,itrc))/max(gb(2,itrc),1.e-300_8), itrc = 1, nt_step)
      do itrc = 1, nt_step
        write(*,'(1x,A,I8,I4,ES24.16,2ES24.16)') 'SL_TRC', iic, itrc, gc(itrc), gmn(itrc), gmxx(itrc)
      end do
    end if
    dg_sh = 0._8 ; dg_bud = 0._8 ; dg_edge = 0._8 ; dg_fb = 0._8 ; dg_czmax = 0._8 ; dg_czn = 0._8
    if (sl_diag == 0) return                     ! level 1: SL_TRC only
    ! momentum: SL_MDIAG = step, most hot u- and v-cell faces, most sub-passes, most fallback faces (per
    ! step since the last line), budget residual of the swept-flux changes (u, v), largest u-cell
    ! continuity defect against the rho cells' in hot u-columns (stock, blended transports), the
    ! largest grid-scale spike of rho* in hot / other cells and of hbl in hot / other columns
    call mpi_allreduce(dm_bud, gb(:,1:2), 4, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    call mpi_allreduce(dm_def, gsh, 2, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    call mpi_allreduce(dm_spk, gspk, 4, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    call mpi_allreduce(dm_v1(1:2), gv1(1:2), 2, mpi_double_precision, mpi_min, ocean_grid_comm, ierr)
    call mpi_allreduce(dm_v1(3), gv1(3), 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    where (gv1(1:2) > 1.e30_8) gv1(1:2) = 1._8
    if (mynode == 0) write(*,'(1x,A,I8,15ES11.3)') 'SL_MDIAG', iic, dm_hot(1), dm_hot(2), dm_hot(3), dm_fb,&
    &  abs(gb(1,1))/max(gb(2,1),1.e-300_8), abs(gb(1,2))/max(gb(2,2),1.e-300_8), gsh(1), gsh(2), gspk, gv1
    dm_hot = 0._8 ; dm_fb = 0._8 ; dm_bud = 0._8 ; dm_def = 0._8 ; dm_spk = 0._8
    dm_v1 = [huge(1._8), huge(1._8), 0._8]
  contains
    subroutine edge_line
      ! at the SL line's cadence: SL_EDGE step, cell-levels the carry's guard took (T), the smallest carry
      ! pseudo-volume v1/Hz^n met (T; 1e30: none in a hot column) and its global cell (i, j, k)
      use mpi_f08, only: mpi_2double_precision, mpi_minloc
      real(kind=8) :: gn(1), gm(2), ln(1)
      integer(kind=4) :: ipp, jpp, code
      jpp = min(iic, 2*ninfo) - 1
      ipp = 1
      do while (ipp < jpp)
        ipp = 2*ipp
      end do
      if (mod(iic, max(1, min(ipp, ninfo))) /= 0) return
      ln(1) = eg_n
      call mpi_allreduce(ln, gn, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      call mpi_allreduce(eg_min, gm, 1, mpi_2double_precision, mpi_minloc, ocean_grid_comm, ierr)
      code = nint(gm(2))
      if (mynode == 0) write(*,'(1x,A,I8,I8,ES11.3,3I5)') 'SL_EDGE', iic, nint(gn(1)), gm(1), code/100000,&
      &  mod(code/100, 1000), mod(code, 100)
      eg_n = 0._8 ; eg_min = [1.e30_8, 0._8]
    end subroutine edge_line
    subroutine vs_lines
      ! (sl_diag) every step: SL_CKEEP step, faces put to stock above sl_ckeep (tracer level-n test,
      ! tracer corrector tests, momentum), the largest c2d among them and its cell (i, j, k).
      use mpi_f08, only: mpi_2double_precision, mpi_maxloc
      real(kind=8) :: gn(3), gm(2)
      integer(kind=4) :: code
      call mpi_allreduce(vs_ckn, gn, 3, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      call mpi_allreduce(vs_ckm, gm, 1, mpi_2double_precision, mpi_maxloc, ocean_grid_comm, ierr)
      code = nint(gm(2))
      if (mynode == 0) write(*,'(1x,A,I8,3I8,F9.3,3I5)') 'SL_CKEEP', iic, nint(gn), gm(1), code/100000,&
      &  mod(code/100, 1000), mod(code, 100)
      vs_ckn = 0._8 ; vs_ckm = [0._8, 0._8]
    end subroutine vs_lines
  end subroutine sl_t_finish

! ======================================================================
! Swept momentum (u, v on the u- and v-grid cells)
! ======================================================================

! ----------------------------------------------------------------------
  subroutine sl_malloc(istr, iend, jstr, jend)
    ! the momentum arrays, the u and v grids of the tile and their face
    ! masks (the products of the two cells' masks), at the first hot step
    use dimensions, only: nz, inode, jnode
    use param, only: np_xi, np_eta, lm, mm
    use grid, only: umask, vmask
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    integer(kind=4) :: i, j
# include "compute_auxiliary_bounds.h"
    if (allocated(mwux)) return
    allocate(mwux(GLOBAL_2D_ARRAY,nz), mwuy(GLOBAL_2D_ARRAY,nz), mwvx(GLOBAL_2D_ARRAY,nz), mwvy(GLOBAL_2D_ARRAY,nz))
    allocate(mvux(GLOBAL_2D_ARRAY,nz), mvuy(GLOBAL_2D_ARRAY,nz), mvvx(GLOBAL_2D_ARRAY,nz), mvvy(GLOBAL_2D_ARRAY,nz))
    allocate(mvolu(GLOBAL_2D_ARRAY,nz), mvolv(GLOBAL_2D_ARRAY,nz))
    allocate(sl_ut(GLOBAL_2D_ARRAY,nz), sl_vt(GLOBAL_2D_ARRAY,nz), sl_ue(GLOBAL_2D_ARRAY,nz), sl_ve(GLOBAL_2D_ARRAY,nz))
    allocate(sl_uw(GLOBAL_2D_ARRAY,nz), sl_vw(GLOBAL_2D_ARRAY,nz), sl_ur(GLOBAL_2D_ARRAY,nz), sl_vr(GLOBAL_2D_ARRAY,nz))
    allocate(sl_rhu(GLOBAL_2D_ARRAY,nz), sl_rhv(GLOBAL_2D_ARRAY,nz), sl_dvu(GLOBAL_2D_ARRAY,nz), sl_dvv(GLOBAL_2D_ARRAY,nz))
    allocate(sl_dsu(GLOBAL_2D_ARRAY,nz))
    allocate(sl_wcu(GLOBAL_2D_ARRAY,nz), sl_wcv(GLOBAL_2D_ARRAY,nz), sl_eun(GLOBAL_2D_ARRAY,nz), sl_evn(GLOBAL_2D_ARRAY,nz))
    allocate(sl_zu(GLOBAL_2D_ARRAY,nz), sl_zv(GLOBAL_2D_ARRAY,nz), sl_r0u(GLOBAL_2D_ARRAY,nz), sl_r0v(GLOBAL_2D_ARRAY,nz))
    allocate(sl_dfu(GLOBAL_2D_ARRAY), sl_dfv(GLOBAL_2D_ARRAY))
    allocate(mmxu(GLOBAL_2D_ARRAY), mmyu(GLOBAL_2D_ARRAY), mmxv(GLOBAL_2D_ARRAY), mmyv(GLOBAL_2D_ARRAY))
    allocate(sl_levhm(nz), sl_msubm(nz))
    mwux = 0._8 ; mwuy = 0._8 ; mwvx = 0._8 ; mwvy = 0._8
    mvux = 0._8 ; mvuy = 0._8 ; mvvx = 0._8 ; mvvy = 0._8 ; mvolu = 1._8 ; mvolv = 1._8
    sl_ut = 0._8 ; sl_vt = 0._8 ; sl_ue = 0._8 ; sl_ve = 0._8 ; sl_uw = 0._8 ; sl_vw = 0._8 ; sl_ur = 0._8 ; sl_vr = 0._8
    sl_rhu = 0._8 ; sl_rhv = 0._8 ; sl_dvu = 0._8 ; sl_dvv = 0._8 ; sl_dsu = 0._8
    sl_wcu = 0._8 ; sl_wcv = 0._8 ; sl_eun = 0._8 ; sl_evn = 0._8 ; sl_zu = 0._8 ; sl_zv = 0._8
    sl_r0u = 0._8 ; sl_r0v = 0._8 ; sl_dfu = 0._8 ; sl_dfv = 0._8
    sl_levhm = .false. ; sl_msubm = 1
    mmxu = 0._8 ; mmyu = 0._8 ; mmxv = 0._8 ; mmyv = 0._8
    do j = jstr-2, jend+2
      do i = istr-1, iend+2
        mmxu(i,j) = umask(i-1,j)*umask(i,j)
        mmxv(i,j) = vmask(i-1,j)*vmask(i,j)
      end do
    end do
    do j = jstr-1, jend+2
      do i = istr-2, iend+2
        mmyu(i,j) = umask(i,j-1)*umask(i,j)
        mmyv(i,j) = vmask(i,j-1)*vmask(i,j)
      end do
    end do
    ! the grids: cells i0..i1 x j0..j1 (as the stock momentum loops), values valid on ilo..ihi x jlo..jhi
    gu%i0 = istrU ; gu%i1 = iend ; gu%j0 = jstr ; gu%j1 = jend
    gv%i0 = istr ; gv%i1 = iend ; gv%j0 = jstrV ; gv%j1 = jend
    gu%ilo = istrU-2 ; gu%ihi = iend+2 ; gu%jlo = jstr-2 ; gu%jhi = jend+2
    gv%ilo = istr-2 ; gv%ihi = iend+2 ; gv%jlo = jstrV-2 ; gv%jhi = jend+2
    gu%ow = .false. ; gu%oe = .false. ; gu%os = .false. ; gu%on = .false.
    gv%ow = .false. ; gv%oe = .false. ; gv%os = .false. ; gv%on = .false.
    if (WESTERN_EDGE) then
      gu%ilo = istrU-1 ; gv%ilo = istr-1
    end if
    if (EASTERN_EDGE) then
      gu%ihi = iend+1 ; gv%ihi = iend+1
    end if
    if (obc_west) then
      gu%ow = WESTERN_EDGE ; gv%ow = WESTERN_EDGE
    endif
    if (obc_east) then
      gu%oe = EASTERN_EDGE ; gv%oe = EASTERN_EDGE
    endif
    if (SOUTHERN_EDGE) then
      gu%jlo = jstr-1 ; gv%jlo = jstrV-1
    end if
    if (NORTHERN_EDGE) then
      gu%jhi = jend+1 ; gv%jhi = jend+1
    end if
    if (obc_south) then
      gu%os = SOUTHERN_EDGE ; gv%os = SOUTHERN_EDGE
    endif
    if (obc_north) then
      gu%on = NORTHERN_EDGE ; gv%on = NORTHERN_EDGE
    endif
  end subroutine sl_malloc

! ----------------------------------------------------------------------
  subroutine ring_set(q, s, g, mk)
    ! one level of a momentum array: q := s (times the mask mk, if given) at the points of the array outside the
    ! cells g%i0..g%i1 x g%j0..g%j1. For a level whose cells the caller's loop sets itself: with this before the
    ! loop, the level is as after "q = s" over the whole array followed by the loop
    use param, only: lm, mm
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(inout) :: q
    real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in) :: s
    type(mgrid_t), intent(in) :: g
    real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in), optional :: mk
    integer(kind=4) :: i, j
    if (present(mk)) then
      do j = lbound(q,2), ubound(q,2)
        if (j < g%j0 .or. j > g%j1) then
          do i = lbound(q,1), ubound(q,1)
            q(i,j) = s(i,j)*mk(i,j)
          end do
        else
          do i = lbound(q,1), g%i0-1
            q(i,j) = s(i,j)*mk(i,j)
          end do
          do i = g%i1+1, ubound(q,1)
            q(i,j) = s(i,j)*mk(i,j)
          end do
        end if
      end do
    else
      do j = lbound(q,2), ubound(q,2)
        if (j < g%j0 .or. j > g%j1) then
          do i = lbound(q,1), ubound(q,1)
            q(i,j) = s(i,j)
          end do
        else
          do i = lbound(q,1), g%i0-1
            q(i,j) = s(i,j)
          end do
          do i = g%i1+1, ubound(q,1)
            q(i,j) = s(i,j)
          end do
        end if
      end do
    end if
  end subroutine ring_set

! ----------------------------------------------------------------------
  subroutine ring_zero(q, g)
    ! ring_set with 0 for s
    use param, only: lm, mm
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(inout) :: q
    type(mgrid_t), intent(in) :: g
    integer(kind=4) :: i, j
    do j = lbound(q,2), ubound(q,2)
      if (j < g%j0 .or. j > g%j1) then
        do i = lbound(q,1), ubound(q,1)
          q(i,j) = 0._8
        end do
      else
        do i = lbound(q,1), g%i0-1
          q(i,j) = 0._8
        end do
        do i = g%i1+1, ubound(q,1)
          q(i,j) = 0._8
        end do
      end if
    end do
  end subroutine ring_zero

! ----------------------------------------------------------------------
  subroutine msweep_x(s, F, vxf, cxf, dx2, mx, g, j0, j1, istr, iend, jstr, jend)
    ! swept_flux_mod's sweep_x on a grid g: the swept fluxes through the
    ! x-faces g%i0..g%i1+1 of rows j0..j1 (s valid on g%ilo..g%ihi), the
    ! face masks mx, the open-edge inflow rule
    implicit none
    type(mgrid_t), intent(in) :: g
    integer(kind=4), intent(in) :: j0, j1, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: s, vxf, cxf, mx
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: F, dx2
    real(kind=8), parameter :: r6 = 1._8/6._8
    real(kind=8) :: c, dn, df, vv
    integer(kind=4) :: ii, jj
    do jj = j0, j1
      do ii = g%ilo+1, g%ihi
        dx2(ii,jj) = (s(ii,jj)-s(ii-1,jj))*mx(ii,jj)
      end do
      do ii = g%i0, g%i1+1
        vv = vxf(ii,jj)
        if (vv > 0._8) then
          c = cxf(ii,jj) ; dn = dx2(ii,jj)
          if (ii-1 > g%ilo) then
            df = dx2(ii-1,jj)
            if (upstream_ts_land_curv) then
              if (mx(ii-1,jj) < 0.5_8) df = dn
            end if
          else
            df = dn
          end if
          F(ii,jj) = vv*(s(ii-1,jj) + (1._8-c)*((2._8-c)*dn + (1._8+c)*df)*r6)
        else if (vv < 0._8) then
          c = cxf(ii,jj) ; dn = dx2(ii,jj)
          if (ii+1 <= g%ihi) then
            df = dx2(ii+1,jj)
            if (upstream_ts_land_curv) then
              if (mx(ii+1,jj) < 0.5_8) df = dn
            end if
          else
            df = dn
          end if
          F(ii,jj) = vv*(s(ii,jj) - (1._8-c)*((2._8-c)*dn + (1._8+c)*df)*r6)
        else
          F(ii,jj) = 0._8
        end if
      end do
      if (g%ow) then
        if (vxf(g%i0,jj) > 0._8) F(g%i0,jj) = vxf(g%i0,jj)*s(g%i0-1,jj)
      end if
      if (g%oe) then
        if (vxf(g%i1+1,jj) < 0._8) F(g%i1+1,jj) = vxf(g%i1+1,jj)*s(g%i1+1,jj)
      end if
    end do
  end subroutine msweep_x

! ----------------------------------------------------------------------
  subroutine msweep_y(s, F, vyf, cyf, dy2, my, g, i0, i1, istr, iend, jstr, jend)
    ! as msweep_x for the y-faces g%j0..g%j1+1 of columns i0..i1
    implicit none
    type(mgrid_t), intent(in) :: g
    integer(kind=4), intent(in) :: i0, i1, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: s, vyf, cyf, my
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: F, dy2
    real(kind=8), parameter :: r6 = 1._8/6._8
    real(kind=8) :: c, dn, df, vv
    integer(kind=4) :: ii, jj
    do jj = g%jlo+1, g%jhi
      do ii = i0, i1
        dy2(ii,jj) = (s(ii,jj)-s(ii,jj-1))*my(ii,jj)
      end do
    end do
    do jj = g%j0, g%j1+1
      do ii = i0, i1
        vv = vyf(ii,jj)
        if (vv > 0._8) then
          c = cyf(ii,jj) ; dn = dy2(ii,jj)
          if (jj-1 > g%jlo) then
            df = dy2(ii,jj-1)
            if (upstream_ts_land_curv) then
              if (my(ii,jj-1) < 0.5_8) df = dn
            end if
          else
            df = dn
          end if
          F(ii,jj) = vv*(s(ii,jj-1) + (1._8-c)*((2._8-c)*dn + (1._8+c)*df)*r6)
        else if (vv < 0._8) then
          c = cyf(ii,jj) ; dn = dy2(ii,jj)
          if (jj+1 <= g%jhi) then
            df = dy2(ii,jj+1)
            if (upstream_ts_land_curv) then
              if (my(ii,jj+1) < 0.5_8) df = dn
            end if
          else
            df = dn
          end if
          F(ii,jj) = vv*(s(ii,jj) - (1._8-c)*((2._8-c)*dn + (1._8+c)*df)*r6)
        else
          F(ii,jj) = 0._8
        end if
      end do
    end do
    if (g%os) then
      do ii = i0, i1
        if (vyf(ii,g%j0) > 0._8) F(ii,g%j0) = vyf(ii,g%j0)*s(ii,g%j0-1)
      end do
    end if
    if (g%on) then
      do ii = i0, i1
        if (vyf(ii,g%j1+1) < 0._8) F(ii,g%j1+1) = vyf(ii,g%j1+1)*s(ii,g%j1+1)
      end do
    end if
  end subroutine msweep_y

! ----------------------------------------------------------------------
  subroutine mlr_coef(vol, vx, vy, fm, vxf, cxf, vyf, cyf, dnx, dny, g, istr, iend, jstr, jend)
    ! one Lin-Rood pass on a grid g, the part that does not read the field (swept_flux_mod's lr_coef with the
    ! grid's ranges): the pass's face volumes fm*vx, fm*vy and Courant numbers, and the cell volumes after the y
    ! and the x pass, from the cell volumes vol (valid on the grid's halo). Two fields that share the volumes
    ! share these
    implicit none
    type(mgrid_t), intent(in) :: g
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8), intent(in) :: fm
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: vol, vx, vy
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: vxf, cxf, vyf, cyf, dnx, dny
    real(kind=8) :: vv
    integer(kind=4) :: ii, jj
    do jj = g%jlo, g%jhi
      do ii = g%i0, g%i1+1
        vv = fm*vx(ii,jj)
        vxf(ii,jj) = vv
        if (vv > 0._8) then
          cxf(ii,jj) = vv/vol(ii-1,jj)
        else if (vv < 0._8) then
          cxf(ii,jj) = -vv/vol(ii,jj)
        else
          cxf(ii,jj) = 0._8
        end if
      end do
    end do
    do jj = g%j0, g%j1+1
      do ii = g%ilo, g%ihi
        vv = fm*vy(ii,jj)
        vyf(ii,jj) = vv
        if (vv > 0._8) then
          cyf(ii,jj) = vv/vol(ii,jj-1)
        else if (vv < 0._8) then
          cyf(ii,jj) = -vv/vol(ii,jj)
        else
          cyf(ii,jj) = 0._8
        end if
      end do
    end do
    do jj = g%j0, g%j1
      do ii = g%ilo, g%ihi
        dny(ii,jj) = vol(ii,jj) - fm*(vy(ii,jj+1)-vy(ii,jj))
      end do
    end do
    do jj = g%jlo, g%jhi
      do ii = g%i0, g%i1
        dnx(ii,jj) = vol(ii,jj) - fm*(vx(ii+1,jj)-vx(ii,jj))
      end do
    end do
  end subroutine mlr_coef

! ----------------------------------------------------------------------
  subroutine mlr_flux(qs, vol, vxf, cxf, vyf, cyf, dnx, dny, mx, my, mc, Fx, Fy, g, istr, iend, jstr, jend)
    ! one Lin-Rood pass on a grid g, the part that reads the field qs (swept_flux_mod's lr_fluxes with the grid's
    ! ranges and masks; no river faces), with mlr_coef's arrays: the inner fluxes, the half-updated values and the
    ! outer swept fluxes Fx (x-faces g%i0..g%i1+1 of rows g%j0..g%j1) and Fy (y-faces g%j0..g%j1+1 of columns
    ! g%i0..g%i1) of qs
    implicit none
    type(mgrid_t), intent(in) :: g
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: qs, vol, vxf, cxf, vyf, cyf, dnx, dny, mx, my, mc
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: Fx, Fy
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2) :: Fxi, Fyi, sx, sy, dx2, dy2
    integer(kind=4) :: ii, jj
    call msweep_y(qs, Fyi, vyf, cyf, dy2, my, g, g%ilo, g%ihi, istr, iend, jstr, jend)
    call msweep_x(qs, Fxi, vxf, cxf, dx2, mx, g, g%jlo, g%jhi, istr, iend, jstr, jend)
    do jj = g%j0, g%j1
      do ii = g%ilo, g%ihi
        if (mc(ii,jj) > 0.5_8 .and. dny(ii,jj) > 0._8) then
          sx(ii,jj) = 0.5_8*(qs(ii,jj) + (vol(ii,jj)*qs(ii,jj) - (Fyi(ii,jj+1)-Fyi(ii,jj)))/dny(ii,jj))
        else
          sx(ii,jj) = qs(ii,jj)
        end if
      end do
    end do
    do jj = g%jlo, g%jhi
      do ii = g%i0, g%i1
        if (mc(ii,jj) > 0.5_8 .and. dnx(ii,jj) > 0._8) then
          sy(ii,jj) = 0.5_8*(qs(ii,jj) + (vol(ii,jj)*qs(ii,jj) - (Fxi(ii+1,jj)-Fxi(ii,jj)))/dnx(ii,jj))
        else
          sy(ii,jj) = qs(ii,jj)
        end if
      end do
    end do
    call msweep_x(sx, Fx, vxf, cxf, dx2, mx, g, g%j0, g%j1, istr, iend, jstr, jend)
    call msweep_y(sy, Fy, vyf, cyf, dy2, my, g, g%i0, g%i1, istr, iend, jstr, jend)
  end subroutine mlr_flux

! ----------------------------------------------------------------------
  subroutine msweep2(msub, g, vol0, vx, vy, q1, q2, mx, my, mc, Fsx1, Fsy1, Fsx2, Fsy2, istr, iend, jstr, jend, idle, fl)
    ! as sl_sweep2 on a grid g: the swept fluxes (volume x value over the
    ! step) of two fields q1, q2 (valid on the grid's halo), which share the cell volumes, the face volumes, the
    ! masks and the sub-pass count, as msub Lin-Rood passes of the
    ! face volumes vx/msub, vy/msub in the cell volumes vol0, each pass from
    ! the previous one's pseudo-densities (exchanged; msub is the same on
    ! all ranks); summed over the passes. Per pass: each field's pseudo-densities by its own loop (the
    ! pseudo-volumes vs do not depend on the field and are set by both loops), ONE exchange of (qs1, qs2, vs), the
    ! Lin-Rood coefficients once (mlr_coef) and each field's fluxes (mlr_flux)
    !DIR$ ATTRIBUTES NOINLINE :: msweep2
    use roms_mpi, only: exchange_xxx
    use param, only: lm, mm
    implicit none
    type(mgrid_t), intent(in) :: g
    integer(kind=4), intent(in) :: msub, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: vol0, vx, vy, q1, q2, mx, my, mc
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: Fsx1, Fsy1, Fsx2, Fsy2
    logical, intent(in) :: idle            ! (O2) no hot face here or next door: only the passes' exchanges
    logical, intent(in) :: fl              ! (e) a level with a kept face: pass volumes floored at sl_vfloor
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2) :: cc1, cc2, Fx, Fy, vxf, cxf, vyf, cyf, dnx, dny
    real(kind=8), allocatable, dimension(:,:), save :: qs1, qs2, vs
    real(kind=8) :: fm
    integer(kind=4) :: i, j, isub
    if (.not. allocated(qs1)) then
      allocate(qs1(GLOBAL_2D_ARRAY), qs2(GLOBAL_2D_ARRAY), vs(GLOBAL_2D_ARRAY))
      qs1 = 0._8 ; qs2 = 0._8 ; vs = 0._8
    end if
    if (idle) then                           ! the neighbours read halos of start values from here (finite, and
      !                                        the same whatever the run's history: a restart repeats them)
      Fsx1 = 0._8 ; Fsy1 = 0._8 ; Fsx2 = 0._8 ; Fsy2 = 0._8
      if (msub > 1) then
        do j = g%jlo, g%jhi
          do i = g%ilo, g%ihi
            qs1(i,j) = q1(i,j) ; qs2(i,j) = q2(i,j) ; vs(i,j) = vol0(i,j)
          end do
        end do
      end if
      do isub = 2, msub
        call exchange_xxx(qs1, qs2, vs)
      end do
      return
    end if
    fm = 1._8/dble(msub)
    do j = g%jlo, g%jhi
      do i = g%ilo, g%ihi
        qs1(i,j) = q1(i,j) ; vs(i,j) = vol0(i,j)
      end do
    end do
    do j = g%jlo, g%jhi
      do i = g%ilo, g%ihi
        qs2(i,j) = q2(i,j)
      end do
    end do
    do j = g%j0, g%j1
      do i = g%i0, g%i1
        cc1(i,j) = vol0(i,j)*q1(i,j)
      end do
    end do
    do j = g%j0, g%j1
      do i = g%i0, g%i1
        cc2(i,j) = vol0(i,j)*q2(i,j)
      end do
    end do
    Fsx1 = 0._8 ; Fsy1 = 0._8 ; Fsx2 = 0._8 ; Fsy2 = 0._8
    do isub = 1, msub
      if (isub > 1) then
        do j = g%j0, g%j1
          do i = g%i0, g%i1
            vs(i,j) = vol0(i,j) - dble(isub-1)*fm*(vx(i+1,j)-vx(i,j)+vy(i,j+1)-vy(i,j))
            if (fl) then                         ! (e) the floor: a drained cell keeps its value
              if (vs(i,j) < sl_vfloor*vol0(i,j)) then
                vs(i,j) = sl_vfloor*vol0(i,j)
              else
                qs1(i,j) = cc1(i,j)/vs(i,j)
              end if
            else
              if (vs(i,j) > 0._8) qs1(i,j) = cc1(i,j)/vs(i,j)
            end if
          end do
        end do
        do j = g%j0, g%j1                        ! the same loop for the second field (vs takes the same values)
          do i = g%i0, g%i1
            vs(i,j) = vol0(i,j) - dble(isub-1)*fm*(vx(i+1,j)-vx(i,j)+vy(i,j+1)-vy(i,j))
            if (fl) then
              if (vs(i,j) < sl_vfloor*vol0(i,j)) then
                vs(i,j) = sl_vfloor*vol0(i,j)
              else
                qs2(i,j) = cc2(i,j)/vs(i,j)
              end if
            else
              if (vs(i,j) > 0._8) qs2(i,j) = cc2(i,j)/vs(i,j)
            end if
          end do
        end do
        call exchange_xxx(qs1, qs2, vs)
      end if
      call mlr_coef(vs, vx, vy, fm, vxf, cxf, vyf, cyf, dnx, dny, g, istr, iend, jstr, jend)
      call mlr_flux(qs1, vs, vxf, cxf, vyf, cyf, dnx, dny, mx, my, mc, Fx, Fy, g, istr, iend, jstr, jend)
      do j = g%j0, g%j1
        do i = g%i0, g%i1+1
          Fsx1(i,j) = Fsx1(i,j) + Fx(i,j)
        end do
      end do
      do j = g%j0, g%j1+1
        do i = g%i0, g%i1
          Fsy1(i,j) = Fsy1(i,j) + Fy(i,j)
        end do
      end do
      if (isub < msub) then
        do j = g%j0, g%j1
          do i = g%i0, g%i1
            cc1(i,j) = cc1(i,j) - (Fx(i+1,j)-Fx(i,j)+Fy(i,j+1)-Fy(i,j))
          end do
        end do
      end if
      call mlr_flux(qs2, vs, vxf, cxf, vyf, cyf, dnx, dny, mx, my, mc, Fx, Fy, g, istr, iend, jstr, jend)
      do j = g%j0, g%j1
        do i = g%i0, g%i1+1
          Fsx2(i,j) = Fsx2(i,j) + Fx(i,j)
        end do
      end do
      do j = g%j0, g%j1+1
        do i = g%i0, g%i1
          Fsy2(i,j) = Fsy2(i,j) + Fy(i,j)
        end do
      end do
      if (isub < msub) then
        do j = g%j0, g%j1
          do i = g%i0, g%i1
            cc2(i,j) = cc2(i,j) - (Fx(i+1,j)-Fx(i,j)+Fy(i,j+1)-Fy(i,j))
          end do
        end do
      end if
    end do
  end subroutine msweep2

! ----------------------------------------------------------------------
  real(kind=8) function coru(va, i, j, k)
    ! the Coriolis term of compute_horiz_rhs_uv_terms.h at u(i,j,k) of the
    ! field va (ru units; f only, without the curvilinear terms), with uv_cor = .true.
    use dimensions, only: nz
    use param, only: lm, mm
    use ocean_vars, only: hz
    use grid, only: fomn
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: va
    integer(kind=4), intent(in) :: i, j, k
    coru = 0.5_8*( 0.5_8*Hz(i,j,k)*fomn(i,j)*(va(i,j,k)+va(i,j+1,k))&
    &            + 0.5_8*Hz(i-1,j,k)*fomn(i-1,j)*(va(i-1,j,k)+va(i-1,j+1,k)) )
  end function coru

! ----------------------------------------------------------------------
  real(kind=8) function corv(ua, i, j, k)
    ! as coru at v(i,j,k) of the field ua
    use dimensions, only: nz
    use param, only: lm, mm
    use ocean_vars, only: hz
    use grid, only: fomn
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: ua
    integer(kind=4), intent(in) :: i, j, k
    corv = -0.5_8*( 0.5_8*Hz(i,j,k)*fomn(i,j)*(ua(i,j,k)+ua(i+1,j,k))&
    &             + 0.5_8*Hz(i,j-1,k)*fomn(i,j-1)*(ua(i,j-1,k)+ua(i+1,j-1,k)) )
  end function corv

! ----------------------------------------------------------------------
  real(kind=8) function cor0(va, i, j, k)
    ! coru and corv with uv_cor = .false. (NUMERICS_SETTINGS): no Coriolis term. The callers choose
    ! between coru/corv and cor0 outside their loops, so coru and corv test no setting
    use dimensions, only: nz
    use param, only: lm, mm
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: va
    integer(kind=4), intent(in) :: i, j, k
    cor0 = 0._8
  end function cor0

! ----------------------------------------------------------------------
  subroutine sl_stock_tr(kind, kk, tx_, ty_, istr, iend, jstr, jend)
    ! the stock face transports of compute_horiz_rhs_uv_terms.h (UPSTREAM_UV: cff/2, with the
    ! Huxx-type corrections and their edge extrapolation) in the grid's face indexing: kind 1 the
    ! u-cells' x-faces (west of u(i,j)) and y-faces (south), kind 2 the v-cells'
    use dimensions, only: inode, jnode
    use param, only: np_xi, np_eta
    use ocean_vars, only: flxu, flxv
    implicit none
    integer(kind=4), intent(in) :: kind, kk, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: tx_, ty_
    real(kind=8), parameter :: delta = 0.1666666666666667_8
    real(kind=8) :: hh(istr-2:iend+2,jstr-2:jend+2)
    integer(kind=4) :: ii, jj, imn, imx, jmn, jmx
# include "compute_auxiliary_bounds.h"
    tx_ = 0._8 ; ty_ = 0._8
    if (kind == 1) then
      imn = istrU-1 ; imx = iend+1
      if (WESTERN_EDGE) imn = istrU
      if (EASTERN_EDGE) imx = iend
      do jj = jstr, jend
        do ii = imn, imx
          hh(ii,jj) = FlxU(ii-1,jj,kk) - 2._8*FlxU(ii,jj,kk) + FlxU(ii+1,jj,kk)
        end do
        if (WESTERN_EDGE) hh(istrU-1,jj) = hh(istrU,jj)
        if (EASTERN_EDGE) hh(iend+1,jj) = hh(iend,jj)
        do ii = istrU-1, iend
          tx_(ii+1,jj) = 0.5_8*(FlxU(ii,jj,kk)+FlxU(ii+1,jj,kk) - delta*(hh(ii,jj)+hh(ii+1,jj)))
        end do
      end do
      do jj = jstr, jend+1
        do ii = istrU-1, iend
          hh(ii,jj) = FlxV(ii-1,jj,kk) - 2._8*FlxV(ii,jj,kk) + FlxV(ii+1,jj,kk)
        end do
        do ii = istrU, iend
          ty_(ii,jj) = 0.5_8*(FlxV(ii,jj,kk)+FlxV(ii-1,jj,kk) - delta*(hh(ii,jj)+hh(ii-1,jj)))
        end do
      end do
    else
      do jj = jstrV-1, jend
        do ii = istr, iend+1
          hh(ii,jj) = FlxU(ii,jj-1,kk) - 2._8*FlxU(ii,jj,kk) + FlxU(ii,jj+1,kk)
        end do
      end do
      do jj = jstrV, jend
        do ii = istr, iend+1
          tx_(ii,jj) = 0.5_8*(FlxU(ii,jj,kk)+FlxU(ii,jj-1,kk) - delta*(hh(ii,jj)+hh(ii,jj-1)))
        end do
      end do
      jmn = jstrV-1 ; jmx = jend+1
      if (SOUTHERN_EDGE) jmn = jstrV
      if (NORTHERN_EDGE) jmx = jend
      do jj = jmn, jmx
        do ii = istr, iend
          hh(ii,jj) = FlxV(ii,jj-1,kk) - 2._8*FlxV(ii,jj,kk) + FlxV(ii,jj+1,kk)
        end do
      end do
      if (SOUTHERN_EDGE) hh(istr:iend,jstrV-1) = hh(istr:iend,jstrV)
      if (NORTHERN_EDGE) hh(istr:iend,jend+1) = hh(istr:iend,jend)
      do jj = jstrV-1, jend
        do ii = istr, iend
          ty_(ii,jj+1) = 0.5_8*(FlxV(ii,jj,kk)+FlxV(ii,jj+1,kk) - delta*(hh(ii,jj)+hh(ii,jj+1)))
        end do
      end do
    end if
  end subroutine sl_stock_tr

! ----------------------------------------------------------------------
  pure subroutine sl_depart(i, j, ax, ay, ilo, ihi, jlo, jhi, i0, j0, fx, fy)
    ! the bilinear stencil (i0, i0+1) x (j0, j0+1) and the weights fx, fy of
    ! the departure point (i - ax, j - ay) of point (i,j), in index units:
    ! the displacement is clipped to 2 points (the halo) and the stencil to
    ! the valid range ilo..ihi, jlo..jhi (the boundary row at a physical
    ! edge, where inflow takes the boundary value)
    implicit none
    integer(kind=4), intent(in) :: i, j, ilo, ihi, jlo, jhi
    real(kind=8), intent(in) :: ax, ay
    integer(kind=4), intent(out) :: i0, j0
    real(kind=8), intent(out) :: fx, fy
    real(kind=8) :: xd, yd
    xd = dble(i) - max(-2._8, min(2._8, ax))
    i0 = max(ilo, min(ihi-1, min(floor(xd), i+1)))
    fx = max(0._8, min(1._8, xd - dble(i0)))
    yd = dble(j) - max(-2._8, min(2._8, ay))
    j0 = max(jlo, min(jhi-1, min(floor(yd), j+1)))
    fy = max(0._8, min(1._8, yd - dble(j0)))
  end subroutine sl_depart

! ----------------------------------------------------------------------
  pure real(kind=8) function sl_pw(c2d)
    ! the predictor's semi-Lagrangian weight at the 2-D Courant number c2d:
    ! 0 up to sl_c_hi, 1 from sl_c_hi + sl_pdc
    implicit none
    real(kind=8), intent(in) :: c2d
    real(kind=8) :: s
    s = max(0._8, min(1._8, (c2d - sl_c_hi)/sl_pdc))
    sl_pw = s*s*(3._8 - 2._8*s)
  end function sl_pw

! ----------------------------------------------------------------------
  subroutine sl_uv_pred(k, ru, rv, UFx, UFe, VFx, VFe, Hz_bak, dtau, cf_stp, cf_bak, istr, iend, jstr, jend)
    ! pre_step3d, pass 1 (u*, v*), level k, after the stock horizontal terms
    ! of u^n (compute_horiz_rhs_uv_terms.h; ru units), with sl_pred > 0: at
    ! the u-, v-points whose tracer face is fully swept the predictor's
    ! Eulerian horizontal momentum advection A is blended with a
    ! semi-Lagrangian one, (1 - wp) A + wp S, wp = sl_pw(c2d of the face).
    ! The LF-AM3 predictor is [Hz_bak q + dtau pm pn ru]/Hz_fwd with the start
    ! field q = cf_stp u^n + cf_bak u^(n-1); S puts q at the departure point
    ! x - dtau (u^n, v^n) in its place and keeps the stock flux's transport
    ! divergence term: S = Hz_bak (q_d - q)/(dtau pm pn) - D u^n, D the
    ! divergence of the stock face transports of the u- (v-) cell, so that
    ! the sum with the vertical flux form's -D_v u^n is the stock one (with
    ! -D q_d the residual D_v (q_d - u^n) is O(1) at vertical Courant numbers
    ! of 5-10: it stopped a Gulf of Mexico nest at 2000 s on day 12.5). q_d
    ! is bilinear on the level, the displacement clipped to 2 points; across
    ! a coast the tangential direction takes the wet rows only, the normal
    ! one the zero of the land faces. For a field frozen in the flow q_d has
    ! a gain between 1/3 and 1 at any Courant number; the stock predictor
    ! amplifies grid-scale velocity 1.2 to 2.2 times at c2d 2 and flips the
    ! sign of a two-point wave. A point with wp = 0 is not touched.
    use dimensions, only: nz, inode, jnode
    use param, only: np_xi, np_eta
    use scalars, only: nstp
    use ocean_vars, only: u, v
    use grid, only: pm, pn, umask, vmask
    use timers, only: reg_tic, reg_toc, rg_sl_mom, rg_sl_mpred
    implicit none
    integer(kind=4), intent(in) :: k, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2,nz), intent(inout) :: ru, rv
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: UFx, UFe, VFx, VFe
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2,nz), intent(in) :: Hz_bak
    real(kind=8), intent(in) :: dtau, cf_stp, cf_bak
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2) :: tx, ty
    real(kind=8) :: w, ax, ay, fx, fy, qd, hb, dc0, dh, s, a, r0, r1, a0, a1
    integer(kind=4) :: i, j, n, i0, j0, ilo, ihi, jlo, jhi, indx
    logical :: first
# include "compute_auxiliary_bounds.h"
    if (sl_pred == 0 .or. .not. sl_anyhot) return
    if (hu_off(k) == hu_off(k-1) .and. hv_off(k) == hv_off(k-1)) return
    call reg_tic(rg_sl_mom)
    call reg_tic(rg_sl_mpred)
    indx = 3 - nstp
    ! ---- u-points: valid on the 2-point halo, or from the boundary face (x) and row (y) at a physical edge
    ilo = istr-2 ; ihi = iend+2 ; jlo = jstr-2 ; jhi = jend+2
    if (WESTERN_EDGE) ilo = istr
    if (EASTERN_EDGE) ihi = iend+1
    if (SOUTHERN_EDGE) jlo = jstr-1
    if (NORTHERN_EDGE) jhi = jend+1
    first = .true.
    do n = hu_off(k-1)+1, hu_off(k)
      i = hu_i(n) ; j = hu_j(n)
      if (i < istrU .or. i > iend) cycle
      if (sl_wu(i,j,k) < 1._8) cycle
      w = sl_pw(sl_c2u(i,j,k))
      if (w <= 0._8) cycle
      if (first) then                        ! the stock face transports of the level's u-cells
        call sl_stock_tr(1, k, tx, ty, istr, iend, jstr, jend)
        first = .false.
      end if
      ax = dtau*u(i,j,k,nstp)*0.5_8*(pm(i,j)+pm(i-1,j))
      ay = dtau*0.25_8*(v(i-1,j,k,nstp)+v(i,j,k,nstp)+v(i-1,j+1,k,nstp)+v(i,j+1,k,nstp))*0.5_8*(pn(i,j)+pn(i-1,j))
      call sl_depart(i, j, ax, ay, ilo, ihi, jlo, jhi, i0, j0, fx, fy)
      r0 = (1._8-fx)*qu(i0,j0) + fx*qu(i0+1,j0)
      r1 = (1._8-fx)*qu(i0,j0+1) + fx*qu(i0+1,j0+1)
      a0 = (1._8-fy)*max(umask(i0,j0), umask(i0+1,j0))
      a1 = fy*max(umask(i0,j0+1), umask(i0+1,j0+1))
      if (a0 + a1 <= 0._8) cycle
      qd = (a0*r0 + a1*r1)/(a0 + a1)
      hb = 0.5_8*(Hz_bak(i,j,k)+Hz_bak(i-1,j,k))
      dc0 = dtau*0.25_8*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))
      dh = tx(i+1,j)-tx(i,j)+ty(i,j+1)-ty(i,j)
      s = hb*(qd - qu(i,j))/dc0 - dh*u(i,j,k,nstp)
      a = -UFx(i,j)+UFx(i-1,j)-UFe(i,j+1)+UFe(i,j)
      ru(i,j,k) = ru(i,j,k) + w*(s - a)
    end do
    ! ---- v-points
    ilo = istr-2 ; ihi = iend+2 ; jlo = jstr-2 ; jhi = jend+2
    if (WESTERN_EDGE) ilo = istr-1
    if (EASTERN_EDGE) ihi = iend+1
    if (SOUTHERN_EDGE) jlo = jstr
    if (NORTHERN_EDGE) jhi = jend+1
    first = .true.
    do n = hv_off(k-1)+1, hv_off(k)
      i = hv_i(n) ; j = hv_j(n)
      if (j < jstrV .or. j > jend) cycle
      if (sl_wv(i,j,k) < 1._8) cycle
      w = sl_pw(sl_c2v(i,j,k))
      if (w <= 0._8) cycle
      if (first) then
        call sl_stock_tr(2, k, tx, ty, istr, iend, jstr, jend)
        first = .false.
      end if
      ax = dtau*0.25_8*(u(i,j-1,k,nstp)+u(i+1,j-1,k,nstp)+u(i,j,k,nstp)+u(i+1,j,k,nstp))*0.5_8*(pm(i,j)+pm(i,j-1))
      ay = dtau*v(i,j,k,nstp)*0.5_8*(pn(i,j)+pn(i,j-1))
      call sl_depart(i, j, ax, ay, ilo, ihi, jlo, jhi, i0, j0, fx, fy)
      r0 = (1._8-fy)*qv(i0,j0) + fy*qv(i0,j0+1)
      r1 = (1._8-fy)*qv(i0+1,j0) + fy*qv(i0+1,j0+1)
      a0 = (1._8-fx)*max(vmask(i0,j0), vmask(i0,j0+1))
      a1 = fx*max(vmask(i0+1,j0), vmask(i0+1,j0+1))
      if (a0 + a1 <= 0._8) cycle
      qd = (a0*r0 + a1*r1)/(a0 + a1)
      hb = 0.5_8*(Hz_bak(i,j,k)+Hz_bak(i,j-1,k))
      dc0 = dtau*0.25_8*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))
      dh = tx(i+1,j)-tx(i,j)+ty(i,j+1)-ty(i,j)
      s = hb*(qd - qv(i,j))/dc0 - dh*v(i,j,k,nstp)
      a = -VFx(i+1,j)+VFx(i,j)-VFe(i,j)+VFe(i,j-1)
      rv(i,j,k) = rv(i,j,k) + w*(s - a)
    end do
    call reg_toc(rg_sl_mpred)
    call reg_toc(rg_sl_mom)
  contains
    real(kind=8) function qu(ii, jj)
      ! the predictor's start field of u (u^n alone on the first step, where cf_bak = 0)
      integer(kind=4), intent(in) :: ii, jj
      qu = u(ii,jj,k,nstp)
      if (cf_bak /= 0._8) qu = cf_stp*u(ii,jj,k,nstp) + cf_bak*u(ii,jj,k,indx)
    end function qu
    real(kind=8) function qv(ii, jj)
      integer(kind=4), intent(in) :: ii, jj
      qv = v(ii,jj,k,nstp)
      if (cf_bak /= 0._8) qv = cf_stp*v(ii,jj,k,nstp) + cf_bak*v(ii,jj,k,indx)
    end function qv
  end subroutine sl_uv_pred

! ----------------------------------------------------------------------
  subroutine sl_t_pred(k, itrc, FX, FE, Hz_bak, dtau, cf_stp, cf_bak, istr, iend, jstr, jend)
    ! pre_step3d, pass 2 (the tracer predictor), level k, tracer itrc, with
    ! sl_pred = 2, between the stock horizontal fluxes FX, FE of t^n and the
    ! stock update (which overwrites t^(n-1)): for the cells with a hot face
    ! whose 2-D Courant number c (the larger of the means of the cell's two
    ! x-faces' and two y-faces' c2d) exceeds sl_c_hi, the change of the
    ! update that sl_t_pred_add adds after it, wp (S - A), wp = sl_pw(c): A
    ! the stock flux divergence term and S = Hz_bak (q_d - q) - dtau pm pn
    ! D t^n, with q = cf_stp t^n + cf_bak t^(n-1) at the departure point x -
    ! dtau U (U the cell's mean predictor transport; bilinear over the wet
    ! cells of the stencil) and D the cell's horizontal transport divergence
    ! (as sl_uv_pred). Cells with a river face keep the stock update.
    use dimensions, only: nz, inode, jnode
    use param, only: np_xi, np_eta
    use scalars, only: nstp
    use ocean_vars, only: hz, flxu, flxv
    use tracers, only: t
    use grid, only: pm, pn, rmask
    use timers, only: reg_tic, reg_toc, rg_sl_trc, rg_sl_tpred
    implicit none
    integer(kind=4), intent(in) :: k, itrc, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: FX, FE
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2,nz), intent(in) :: Hz_bak
    real(kind=8), intent(in) :: dtau, cf_stp, cf_bak
    real(kind=8) :: w, ax, ay, fx_, fy_, a00, a10, a01, a11, s, td, pp, dh
    integer(kind=4) :: i, j, i0, j0, ilo, ihi, jlo, jhi, indx
# include "compute_auxiliary_bounds.h"
    tp_n = 0
    if (sl_pred < 2 .or. .not. sl_anyhot) return
    if (hu_off(k) == hu_off(k-1) .and. hv_off(k) == hv_off(k-1)) return
    call reg_tic(rg_sl_trc)
    call reg_tic(rg_sl_tpred)
    if (.not. allocated(tp_i)) then
      allocate(tp_i((iend-istr+1)*(jend-jstr+1)), tp_j((iend-istr+1)*(jend-jstr+1)), tp_d((iend-istr+1)*(jend-jstr+1)))
    end if
    call sl_rivmask
    indx = 3 - nstp
    ilo = istr-2 ; ihi = iend+2 ; jlo = jstr-2 ; jhi = jend+2
    if (WESTERN_EDGE) ilo = istr-1
    if (EASTERN_EDGE) ihi = iend+1
    if (SOUTHERN_EDGE) jlo = jstr-1
    if (NORTHERN_EDGE) jhi = jend+1
    do j = jstr, jend
      do i = istr, iend
        if (rmask(i,j) < 0.5_8) cycle
        if (sl_wu(i,j,k) <= 0._8 .and. sl_wu(i+1,j,k) <= 0._8 .and. sl_wv(i,j,k) <= 0._8 .and.&
        &   sl_wv(i,j+1,k) <= 0._8) cycle
        w = sl_pw(max(0.5_8*(sl_c2u(i,j,k)+sl_c2u(i+1,j,k)), 0.5_8*(sl_c2v(i,j,k)+sl_c2v(i,j+1,k))))
        if (w <= 0._8) cycle
        if (max(sl_rfu(i,j), sl_rfu(i+1,j), sl_rfv(i,j), sl_rfv(i,j+1)) > 0.5_8) cycle
        pp = dtau*pm(i,j)*pn(i,j)
        ax = pp*0.5_8*(FlxU(i,j,k)+FlxU(i+1,j,k))/Hz(i,j,k)
        ay = pp*0.5_8*(FlxV(i,j,k)+FlxV(i,j+1,k))/Hz(i,j,k)
        call sl_depart(i, j, ax, ay, ilo, ihi, jlo, jhi, i0, j0, fx_, fy_)
        a00 = (1._8-fx_)*(1._8-fy_)*rmask(i0,j0) ; a10 = fx_*(1._8-fy_)*rmask(i0+1,j0)
        a01 = (1._8-fx_)*fy_*rmask(i0,j0+1) ; a11 = fx_*fy_*rmask(i0+1,j0+1)
        s = a00 + a10 + a01 + a11
        if (s < 1.e-6_8) cycle
        td = (a00*qt(i0,j0) + a10*qt(i0+1,j0) + a01*qt(i0,j0+1) + a11*qt(i0+1,j0+1))/s
        dh = FlxU(i+1,j,k)-FlxU(i,j,k)+FlxV(i,j+1,k)-FlxV(i,j,k)
        tp_n = tp_n + 1 ; tp_i(tp_n) = i ; tp_j(tp_n) = j
        if (sl_plim == 2) pf_w(i,j,k) = w             ! the cell's share of the flux taken out
        tp_d(tp_n) = w*(Hz_bak(i,j,k)*(td - qt(i,j)) - pp*dh*t(i,j,k,nstp,itrc)&
        &          + pp*(FX(i+1,j)-FX(i,j)+FE(i,j+1)-FE(i,j)))
      end do
    end do
    call reg_toc(rg_sl_tpred)
    call reg_toc(rg_sl_trc)
  contains
    real(kind=8) function qt(ii, jj)
      ! the predictor's start field of the tracer (t^n alone on the first step, where cf_bak = 0)
      integer(kind=4), intent(in) :: ii, jj
      qt = t(ii,jj,k,nstp,itrc)
      if (cf_bak /= 0._8) qt = cf_stp*t(ii,jj,k,nstp,itrc) + cf_bak*t(ii,jj,k,indx,itrc)
    end function qt
  end subroutine sl_t_pred

! ----------------------------------------------------------------------
  subroutine sl_t_pred_add(k, itrc)
    ! pre_step3d, pass 2, after the stock update of level k of tracer itrc
    ! (Hz_fwd t* before the vertical terms): the changes of sl_t_pred
    use scalars, only: nnew
    use tracers, only: t
    implicit none
    integer(kind=4), intent(in) :: k, itrc
    integer(kind=4) :: n
    do n = 1, tp_n
      t(tp_i(n),tp_j(n),k,nnew,itrc) = t(tp_i(n),tp_j(n),k,nnew,itrc) + tp_d(n)
    end do
    tp_n = 0
  end subroutine sl_t_pred_add

! ----------------------------------------------------------------------
  subroutine sl_pfct_h(k, itrc, FX, FE, cf_stp, cf_bak, istr, iend, jstr, jend)
    ! (sl_plim = 2) pre_step3d pass 2, level k, tracer itrc, right after compute_horiz_tracer_fluxes.h
    ! and before sl_t_pred and the stock update (which overwrites t(indx) = t^n-1 of the tile's interior cells):
    ! - q = cf_stp t^n + cf_bak t^n-1 (t^n alone where cf_bak = 0) on the tile and its 1-point halo (pf_q);
    ! - per wet interior cell the max / min of t^n and t^n-1 over its wet 3 x 3 cells (pf_mx, pf_mn), widened by the
    !   river's value in a cell with a river face;
    ! - every wet u, v face that is not the edge face of a physical side: the low-order flux al = Flx x q of the donor
    !   cell, pf_ax (pf_ay) = FX - al, FX = al; other faces (land, river, physical edge): pf_ax = 0, FX untouched;
    ! - w (pf_w) of level k zeroed at itrc = 1 (sl_t_pred sets it in its cells).
    !DIR$ ATTRIBUTES NOINLINE :: sl_pfct_h
    use dimensions, only: nz, inode, jnode
    use param, only: np_xi, np_eta, lm, mm
    use scalars, only: nstp
    use ocean_vars, only: flxu, flxv
    use grid, only: umask, vmask, rmask
    use tracers, only: t, nt_step
    use river_frc, only: river_source, riv_trc, riv_uflx, riv_vflx, nriv_u, riv_u_i, riv_u_j, nriv_v, riv_v_i, riv_v_j
    use timers, only: reg_tic, reg_toc, rg_sl_a2h
    implicit none
    integer(kind=4), intent(in) :: k, itrc, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(inout) :: FX, FE
    real(kind=8), intent(in) :: cf_stp, cf_bak
    real(kind=8) :: al, tmx, tmn, rv
    integer(kind=4) :: i, j, ii, jj, indx, iface, i0, i1, j0, j1, n
    call reg_tic(rg_sl_a2h)
    if (.not. allocated(pf_ax)) then
      allocate(pf_ax(GLOBAL_2D_ARRAY,nz,nt_step), pf_ay(GLOBAL_2D_ARRAY,nz,nt_step), pf_az(GLOBAL_2D_ARRAY,0:nz,nt_step),&
      &        pf_q(GLOBAL_2D_ARRAY,nz,nt_step), pf_mx(GLOBAL_2D_ARRAY,nz,nt_step), pf_mn(GLOBAL_2D_ARRAY,nz,nt_step),&
      &        pf_rp(GLOBAL_2D_ARRAY,nz,nt_step), pf_rm(GLOBAL_2D_ARRAY,nz,nt_step), pf_w(GLOBAL_2D_ARRAY,nz))
      pf_ax = 0._8 ; pf_ay = 0._8 ; pf_az = 0._8 ; pf_q = 0._8 ; pf_mx = 0._8 ; pf_mn = 0._8
      pf_rp = 0._8 ; pf_rm = 0._8 ; pf_w = 0._8
    end if
    indx = 3 - nstp
    if (itrc == 1) pf_w(:,:,k) = 0._8
    do j = jstr-1, jend+1
      do i = istr-1, iend+1
        if (cf_bak /= 0._8) then
          pf_q(i,j,k,itrc) = cf_stp*t(i,j,k,nstp,itrc) + cf_bak*t(i,j,k,indx,itrc)
        else
          pf_q(i,j,k,itrc) = t(i,j,k,nstp,itrc)
        end if
      end do
    end do
    do j = jstr, jend
      do i = istr, iend
        if (rmask(i,j) < 0.5_8) cycle
        tmx = -huge(1._8) ; tmn = huge(1._8)
        do jj = j-1, j+1
          do ii = i-1, i+1
            if (rmask(ii,jj) < 0.5_8) cycle
            tmx = max(tmx, t(ii,jj,k,nstp,itrc), t(ii,jj,k,indx,itrc))
            tmn = min(tmn, t(ii,jj,k,nstp,itrc), t(ii,jj,k,indx,itrc))
          end do
        end do
        pf_mx(i,j,k,itrc) = tmx ; pf_mn(i,j,k,itrc) = tmn
      end do
    end do
    if (river_source) then                     ! the river's value in the wet cells next to a river face
      do iface = 1, nriv_u
        i = riv_u_i(iface) ; j = riv_u_j(iface)
        if (i < istr .or. i > iend+1 .or. j < jstr .or. j > jend) cycle
        rv = riv_trc(nint(riv_uflx(i,j)/10), itrc)
        do n = i-1, i
          if (n < istr .or. n > iend) cycle
          if (rmask(n,j) < 0.5_8) cycle
          pf_mx(n,j,k,itrc) = max(pf_mx(n,j,k,itrc), rv) ; pf_mn(n,j,k,itrc) = min(pf_mn(n,j,k,itrc), rv)
        end do
      end do
      do iface = 1, nriv_v
        i = riv_v_i(iface) ; j = riv_v_j(iface)
        if (i < istr .or. i > iend .or. j < jstr .or. j > jend+1) cycle
        rv = riv_trc(nint(riv_vflx(i,j)/10), itrc)
        do n = j-1, j
          if (n < jstr .or. n > jend) cycle
          if (rmask(i,n) < 0.5_8) cycle
          pf_mx(i,n,k,itrc) = max(pf_mx(i,n,k,itrc), rv) ; pf_mn(i,n,k,itrc) = min(pf_mn(i,n,k,itrc), rv)
        end do
      end do
    end if
    i0 = istr ; i1 = iend+1
    if (WESTERN_EDGE) i0 = istr+1
    if (EASTERN_EDGE) i1 = iend
    do j = jstr, jend
      pf_ax(istr:iend+1,j,k,itrc) = 0._8
      do i = i0, i1
        if (umask(i,j) < 0.5_8) cycle
        if (FlxU(i,j,k) > 0._8) then
          al = FlxU(i,j,k)*pf_q(i-1,j,k,itrc)
        else
          al = FlxU(i,j,k)*pf_q(i,j,k,itrc)
        end if
        pf_ax(i,j,k,itrc) = FX(i,j) - al
        FX(i,j) = al
      end do
    end do
    j0 = jstr ; j1 = jend+1
    if (SOUTHERN_EDGE) j0 = jstr+1
    if (NORTHERN_EDGE) j1 = jend
    do j = jstr, jend+1
      pf_ay(istr:iend,j,k,itrc) = 0._8
    end do
    do j = j0, j1
      do i = istr, iend
        if (vmask(i,j) < 0.5_8) cycle
        if (FlxV(i,j,k) > 0._8) then
          al = FlxV(i,j,k)*pf_q(i,j-1,k,itrc)
        else
          al = FlxV(i,j,k)*pf_q(i,j,k,itrc)
        end if
        pf_ay(i,j,k,itrc) = FE(i,j) - al
        FE(i,j) = al
      end do
    end do
    call reg_toc(rg_sl_a2h)
  end subroutine sl_pfct_h

! ----------------------------------------------------------------------
  subroutine sl_pfct_v(j, itrc, FC, istr, iend)
    ! (sl_plim = 2) pre_step3d pass 2, the limiter's first row loop, row j, tracer itrc, right after
    ! compute_vert_tracer_fluxes.h (FC = We x the thickness-aware C4 value of t^n): at the wet interfaces k = 1 .. nz-1
    ! the low-order flux al = We x q of the donor (level k where We > 0, else k+1), pf_az = FC - al, FC = al
    !DIR$ ATTRIBUTES NOINLINE :: sl_pfct_v
    use dimensions, only: nz
    use ocean_vars, only: we
    use grid, only: rmask
    use timers, only: reg_tic, reg_toc, rg_sl_a2v
    implicit none
    integer(kind=4), intent(in) :: j, itrc, istr, iend
    real(kind=8), intent(inout) :: FC(istr-2:iend+2,0:nz)
    real(kind=8) :: al
    integer(kind=4) :: i, k
    call reg_tic(rg_sl_a2v)
    do i = istr, iend
      if (rmask(i,j) < 0.5_8) then
        pf_az(i,j,:,itrc) = 0._8
        cycle
      end if
      do k = 1, nz-1
        if (We(i,j,k) > 0._8) then
          al = We(i,j,k)*pf_q(i,j,k,itrc)
        else
          al = We(i,j,k)*pf_q(i,j,k+1,itrc)
        end if
        pf_az(i,j,k,itrc) = FC(i,k) - al
        FC(i,k) = al
      end do
    end do
    call reg_toc(rg_sl_a2v)
  end subroutine sl_pfct_v

! ----------------------------------------------------------------------
  subroutine sl_pfct_apply(Hz_fwd, dtau, istr, iend, jstr, jend)
    ! (sl_plim = 2) pre_step3d pass 2, after every row's explicit vertical stage (t(nnew) holds the
    ! content with the low-order fluxes) and before the implicit solves: Zalesak's limiter on pf_ax, pf_ay, pf_az
    ! (as sl_ctr_fct2_apply): per wet interior cell Ve = Hz_fwd + dtau pm pn (Wi(k) - Wi(k-1)) (Wi(0) = Wi(nz) = 0, the
    ! implicit rows' sum), tmax / tmin = max / min of pf_mx / pf_mn over levels k-1 .. k+1, P+ (P-) = dtau pm pn x the
    ! A entering (leaving), horizontal ones x (1 - pf_w), Q+ = (tmax Ve - content)+, Q- = (content - tmin Ve)+, R+- =
    ! min(1, Q / P) (1 where P = 0; 0 where Ve <= 0, on land and in ghost cells at physical edges); one exchange of R+,
    ! R- (four arrays for two tracers); per face C = min(R+ of the cell A enters, R- of the cell it leaves); the
    ! content takes -dtau pm pn ((1 - pf_w) div_h(C A) + d_z(C A)). The SL_PFCT line (diagnostics level 2): two
    ! reductions a step
    !DIR$ ATTRIBUTES NOINLINE :: sl_pfct_apply
    use dimensions, only: nz
    use param, only: mynode, ocean_grid_comm
    use scalars, only: nnew, iic
    use ocean_vars, only: wi
    use grid, only: pm, pn, rmask
    use tracers, only: t, nt_step
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum, mpi_min
    use timers, only: reg_tic, reg_toc, rg_sl_a2f, rg_sl_a2x, rg_sl_a2a, rg_sl_a2l
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2,nz), intent(in) :: Hz_fwd
    real(kind=8), intent(in) :: dtau
    real(kind=8), dimension(istr:iend+1,jstr:jend+1) :: bx, by
    real(kind=8) :: dtpp, ve, w1, tmx, tmn, pin, pout, qp, qm, c, a, dvh, fzb, fzt, cont
    real(kind=8) :: ls(6,nt_step), gs(6,nt_step), lm(nt_step), gm(nt_step)
    integer(kind=4) :: i, j, k, kk, itrc, ierr, n
    logical :: dl
    call reg_tic(rg_sl_a2f)
    dl = sl_dl(2)
    ls = 0._8 ; lm = 1._8
    ! R+- := 0 where the loop leaves a cell (land, Ve <= 0), not over the whole arrays first: the loop visits every
    ! interior cell; the halo towards a neighbour is set by the exchange below; the ghost cells at physical edges
    ! keep the 0 of the allocation (nothing writes them)
    do itrc = 1, nt_step
      do k = 1, nz
        do j = jstr, jend
          do i = istr, iend
            if (rmask(i,j) < 0.5_8) then
              pf_rp(i,j,k,itrc) = 0._8 ; pf_rm(i,j,k,itrc) = 0._8
              cycle
            end if
            dtpp = dtau*pm(i,j)*pn(i,j)
            ve = Hz_fwd(i,j,k)
            if (k < nz) ve = ve + dtpp*Wi(i,j,k)
            if (k > 1) ve = ve - dtpp*Wi(i,j,k-1)
            if (.not. (ve > 0._8)) then
              ls(6,itrc) = ls(6,itrc) + 1._8
              pf_rp(i,j,k,itrc) = 0._8 ; pf_rm(i,j,k,itrc) = 0._8
              cycle
            end if
            w1 = 1._8 - pf_w(i,j,k)
            pin = w1*(max(0._8, pf_ax(i,j,k,itrc)) - min(0._8, pf_ax(i+1,j,k,itrc)) + max(0._8, pf_ay(i,j,k,itrc))&
            &   - min(0._8, pf_ay(i,j+1,k,itrc))) + max(0._8, pf_az(i,j,k-1,itrc)) - min(0._8, pf_az(i,j,k,itrc))
            pout = w1*(max(0._8, pf_ax(i+1,j,k,itrc)) - min(0._8, pf_ax(i,j,k,itrc)) + max(0._8, pf_ay(i,j+1,k,itrc))&
            &    - min(0._8, pf_ay(i,j,k,itrc))) + max(0._8, pf_az(i,j,k,itrc)) - min(0._8, pf_az(i,j,k-1,itrc))
            pin = dtpp*pin ; pout = dtpp*pout
            tmx = -huge(1._8) ; tmn = huge(1._8)
            do kk = max(1, k-1), min(nz, k+1)
              tmx = max(tmx, pf_mx(i,j,kk,itrc)) ; tmn = min(tmn, pf_mn(i,j,kk,itrc))
            end do
            cont = t(i,j,k,nnew,itrc)
            qp = max(0._8, tmx*ve - cont) ; qm = max(0._8, cont - tmn*ve)
            pf_rp(i,j,k,itrc) = 1._8 ; pf_rm(i,j,k,itrc) = 1._8
            if (pin > qp) pf_rp(i,j,k,itrc) = qp/pin
            if (pout > qm) pf_rm(i,j,k,itrc) = qm/pout
          end do
        end do
      end do
    end do
    call reg_toc(rg_sl_a2f)
    call reg_tic(rg_sl_a2x)
    if (nt_step == 2) then
      call exchange_xxx(pf_rp(:,:,:,1), pf_rm(:,:,:,1), pf_rp(:,:,:,2), pf_rm(:,:,:,2))
    else
      do itrc = 1, nt_step
        call exchange_xxx(pf_rp(:,:,:,itrc), pf_rm(:,:,:,itrc))
      end do
    end if
    call reg_toc(rg_sl_a2x)
    call reg_tic(rg_sl_a2a)
    do itrc = 1, nt_step
      do k = 1, nz
        do j = jstr, jend
          do i = istr, iend+1
            a = pf_ax(i,j,k,itrc) ; c = 1._8
            if (a > 0._8) then
              c = min(pf_rp(i,j,k,itrc), pf_rm(i-1,j,k,itrc))
            else if (a < 0._8) then
              c = min(pf_rp(i-1,j,k,itrc), pf_rm(i,j,k,itrc))
            end if
            bx(i,j) = c*a
            if (dl .and. a /= 0._8 .and. i <= iend) then
              ls(2,itrc) = ls(2,itrc) + 1._8
              if (c < 1._8) ls(1,itrc) = ls(1,itrc) + 1._8
              lm(itrc) = min(lm(itrc), c)
            end if
          end do
        end do
        do j = jstr, jend+1
          do i = istr, iend
            a = pf_ay(i,j,k,itrc) ; c = 1._8
            if (a > 0._8) then
              c = min(pf_rp(i,j,k,itrc), pf_rm(i,j-1,k,itrc))
            else if (a < 0._8) then
              c = min(pf_rp(i,j-1,k,itrc), pf_rm(i,j,k,itrc))
            end if
            by(i,j) = c*a
            if (dl .and. a /= 0._8 .and. j <= jend) then
              ls(2,itrc) = ls(2,itrc) + 1._8
              if (c < 1._8) ls(1,itrc) = ls(1,itrc) + 1._8
              lm(itrc) = min(lm(itrc), c)
            end if
          end do
        end do
        do j = jstr, jend
          do i = istr, iend
            if (rmask(i,j) < 0.5_8) cycle
            fzb = 0._8 ; fzt = 0._8
            if (k > 1) then                  ! interface k-1 (below the cell)
              a = pf_az(i,j,k-1,itrc) ; c = 1._8
              if (a > 0._8) then
                c = min(pf_rp(i,j,k,itrc), pf_rm(i,j,k-1,itrc))
              else if (a < 0._8) then
                c = min(pf_rp(i,j,k-1,itrc), pf_rm(i,j,k,itrc))
              end if
              fzb = c*a
            end if
            if (k < nz) then                 ! interface k (above the cell)
              a = pf_az(i,j,k,itrc) ; c = 1._8
              if (a > 0._8) then
                c = min(pf_rp(i,j,k+1,itrc), pf_rm(i,j,k,itrc))
              else if (a < 0._8) then
                c = min(pf_rp(i,j,k,itrc), pf_rm(i,j,k+1,itrc))
              end if
              fzt = c*a
              if (dl .and. a /= 0._8) then
                ls(2,itrc) = ls(2,itrc) + 1._8
                if (c < 1._8) ls(1,itrc) = ls(1,itrc) + 1._8
                lm(itrc) = min(lm(itrc), c)
              end if
            end if
            dtpp = dtau*pm(i,j)*pn(i,j)
            dvh = bx(i+1,j) - bx(i,j) + by(i,j+1) - by(i,j)
            t(i,j,k,nnew,itrc) = t(i,j,k,nnew,itrc) - dtpp*((1._8 - pf_w(i,j,k))*dvh + fzt - fzb)
            if (dl) then
              ls(3,itrc) = ls(3,itrc) + dtau*(dvh + fzt - fzb) ; ls(4,itrc) = ls(4,itrc) + abs(dtau*(dvh + fzt - fzb))
              ls(5,itrc) = ls(5,itrc) + dtau*pf_w(i,j,k)*dvh
            end if
          end do
        end do
      end do
    end do
    call reg_toc(rg_sl_a2a)
    call reg_tic(rg_sl_a2l)
    if (dl) then
      call mpi_allreduce(ls, gs, 6*nt_step, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      call mpi_allreduce(lm, gm, nt_step, mpi_double_precision, mpi_min, ocean_grid_comm, ierr)
      if (mynode == 0) then
        do n = 1, nt_step
          write(*,'(1x,A,I8,I3,2I10,ES11.3,3ES24.16,I9)') 'SL_PFCT', iic, n, nint(gs(1,n)), nint(gs(2,n)), gm(n),&
          &  gs(3,n), gs(4,n), gs(5,n), nint(gs(6,n))
        end do
      end if
    end if
    call reg_toc(rg_sl_a2l)
  end subroutine sl_pfct_apply

! ----------------------------------------------------------------------
  subroutine sl_uv_carry_in
    ! main, before the corrector's prsgrd: the carried n-1 momentum
    ! increment's swept part (sl_eu, sl_ev) joins IMEX's pg_nm1, so the
    ! corrector's rho pg_nm1 is rho E
    use imex_igw, only: imex_pg_nm1_add
    implicit none
    if (.not. sl_adv .or. .not. sl_hotprev) return
    call imex_pg_nm1_add(sl_eu, sl_ev)
  end subroutine sl_uv_carry_in

! ----------------------------------------------------------------------
  subroutine sl_uv_prep
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use timers, only: reg_tic, reg_toc, rg_sl_mom, rg_sl_mprep
    implicit none
    integer(kind=4), save :: tile = 0
# include "compute_tile_bounds.h"
    call reg_tic(rg_sl_mom)
    call reg_tic(rg_sl_mprep)
    call sl_uv_prep_tile(istr, iend, jstr, jend)
    call reg_toc(rg_sl_mprep)
    call reg_toc(rg_sl_mom)
  end subroutine sl_uv_prep

! ----------------------------------------------------------------------
  subroutine sl_uv_prep_tile(istr, iend, jstr, jend)
    ! sl_ts_prep (after set_HUV1, omega, the corrector's prsgrd; before
    ! step3d_uv1): the momentum face weights (the larger of the two
    ! tracer-face weights a momentum face lies between; 0 on faces of land
    ! cells), the swept volumes dt (U^n + U*)/2 of the momentum faces (2-point
    ! means of the tracer faces'), the stock fallback of near-degenerate u, v
    ! cells (as the tracers'), the hot levels and sub-passes (one MAX
    ! reduction), the departure fields u~ = uw + 1/2 F uw + (kappa - 1/2) F
    ! (rho E), uw = u^n + nu e^n + rho E (kappa = 3/2; e^n, E the level-n and
    ! carried n-1 PG increments over the step) and the points' Coriolis
    ! weights. Nothing to do without a hot tracer face.
    use dimensions, only: nz, inode, jnode
    use param, only: ocean_grid_comm, np_xi, np_eta, lm, mm
    use param, only: iSW_corn, jSW_corn      ! the SL_MSUB_M line
    use scalars, only: dt, nstp, iic
    use ocean_vars, only: u, v, hz, flxu, flxv
    use eos_vars, only: rho1, rho             ! spikes: rho1 (eos = 'nonlinear') or rho ('linear')
    use numerics_settings_mod, only: nonlin_eos
    use grid, only: pm, pn, umask, vmask
    use roms_mpi, only: exchange_xxx
    use imex_igw, only: pg_n_u, pg_n_v, pg_nm1_u, pg_nm1_v
    use swept_flux_mod, only: subpass_crit, subpass_count
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max, mpi_sum
    use error_handling_mod, only: error_log
    use timers, only: reg_tic, reg_toc, rg_sl_mp1, rg_sl_mp2, rg_sl_mp3, rg_sl_mp4, rg_sl_mp5, rg_sl_mp6
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    character(len=160) :: info
    real(kind=8), allocatable, dimension(:,:,:), save :: wtu, wtv, degu, degv
    ! per level: wtu, wtv hold values of a step at which the level was active (wt_act); the face weights or degu,
    ! degv may hold nonzero values in the tile (mw_act)
    logical, allocatable, dimension(:), save :: wt_act, mw_act
    real(kind=8) :: fa, fb, rv, v1, v1x, v1y, cfc, dvx, dvy, lmx(2*nz), gmx(2*nz), lsm(3), gsm(3), lkm(nz), gkm(nz),&
    &               cm2
    logical :: hc(istr-2:iend+2,jstr-2:jend+2)
    integer(kind=4) :: i, j, k, ierr
    ! the momentum criterion's terms at each level's largest cell (crit, cfc,
    ! dvx rv, dvy rv, pseudo-volume, floored) and the cell (1 u / 2 v grid, local i, j), printed (SL_MSUB_M) when the
    ! level's count exceeds 16
    real(kind=8) :: mt(6,nz)
    integer(kind=4) :: mij(3,nz)
# include "compute_auxiliary_bounds.h"
    if (.not. sl_anyhot) then
      sl_mon = .false.
      if (allocated(sl_eun)) then
        sl_eun = 0._8 ; sl_evn = 0._8
      end if
      return
    end if
    call reg_tic(rg_sl_mp1)                 ! the blocks: weights, volumes, fallback, criterion, diag, departure
    call sl_malloc(istr, iend, jstr, jend)
    if (.not. allocated(wtu)) then
      allocate(wtu(GLOBAL_2D_ARRAY,nz), wtv(GLOBAL_2D_ARRAY,nz), degu(GLOBAL_2D_ARRAY,nz), degv(GLOBAL_2D_ARRAY,nz))
      ! the four as the levels' tests below take them: all 0 (the face weights are 0 from sl_malloc)
      allocate(wt_act(nz), mw_act(nz))
      wtu = 0._8 ; wtv = 0._8 ; degu = 0._8 ; degv = 0._8 ; wt_act = .false. ; mw_act = .false.
    end if
    ! a level's copy is made when the level is active (sl_lact) or was at its last copy. Otherwise the level of wtu,
    ! wtv already holds what the copy would give: at a level that is not active, the tile has no hot face
    ! (sl_weights_tile: a hot face on the tile makes sl_lact true), so sl_wu, sl_wv are 0 on the faces that
    ! sl_weights_tile sets, and nothing else writes them after their allocation's 0 but sl_cfallback_tile's zeros;
    ! they were 0 likewise at the last copy, made at a step with the level not active (or never made: the
    ! allocation's 0 above). The exchange below rewrites the halos at every level
    do k = 1, nz
      if (sl_lact(k) .or. wt_act(k)) then
        wtu(:,:,k) = sl_wu(:,:,k) ; wtv(:,:,k) = sl_wv(:,:,k)
        wt_act(k) = sl_lact(k)
      end if
    end do
    ! (e) the tracer faces' c2d on the halo for the momentum faces: exchanged together with the volumes after their
    ! loop, which does not read these four
    if (sl_mvol == 2) then          ! swept volume dt U* alone (the means below then give dt U*)
      sl_fu0 = FlxU ; sl_fv0 = FlxV
    end if
    call reg_toc(rg_sl_mp1)
    call reg_tic(rg_sl_mp2)
    ! swept volumes of the momentum faces and the cell volumes
    do k = 1, nz
      do j = jstr-2, jend+2
        do i = istr-1, iend+2
          fa = 0.5_8*(sl_fu0(i-1,j,k)+FlxU(i-1,j,k)) ; fb = 0.5_8*(sl_fu0(i,j,k)+FlxU(i,j,k))
          mvux(i,j,k) = 0.5_8*dt*(fa+fb)
          fa = 0.5_8*(sl_fv0(i-1,j,k)+FlxV(i-1,j,k)) ; fb = 0.5_8*(sl_fv0(i,j,k)+FlxV(i,j,k))
          mvuy(i,j,k) = 0.5_8*dt*(fa+fb)
          mvolu(i,j,k) = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))/(0.25_8*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j)))
        end do
      end do
      do j = jstr-1, jend+2
        do i = istr-2, iend+2
          fa = 0.5_8*(sl_fu0(i,j-1,k)+FlxU(i,j-1,k)) ; fb = 0.5_8*(sl_fu0(i,j,k)+FlxU(i,j,k))
          mvvx(i,j,k) = 0.5_8*dt*(fa+fb)
          fa = 0.5_8*(sl_fv0(i,j-1,k)+FlxV(i,j-1,k)) ; fb = 0.5_8*(sl_fv0(i,j,k)+FlxV(i,j,k))
          mvvy(i,j,k) = 0.5_8*dt*(fa+fb)
          mvolv(i,j,k) = 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))/(0.25_8*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1)))
        end do
      end do
    end do
    ! the ten fields in one exchange call (the same values as the separate calls)
    call exchange_xxx(wtu, wtv, sl_c2u, sl_c2v, mvux, mvuy, mvvx, mvvy, mvolu, mvolv)
    call reg_toc(rg_sl_mp2)
    call reg_tic(rg_sl_mp3)
    ! face weights before the fallback
    do k = 1, nz
      ! the six arrays are zeroed level by level, an active level just before its loops, another level only if it
      ! was active at its last zeroing. A level that was not is still all 0 in the face weights (they are written
      ! only under sl_lact(k), here and in the fallback loop below) and, in degu, degv, at every point but the
      ! exchanged halos, which the exchange below rewrites before bad() reads them
      if (sl_lact(k) .or. mw_act(k)) then
        mwux(:,:,k) = 0._8 ; mwuy(:,:,k) = 0._8 ; mwvx(:,:,k) = 0._8 ; mwvy(:,:,k) = 0._8
        degu(:,:,k) = 0._8 ; degv(:,:,k) = 0._8
        mw_act(k) = sl_lact(k)
      end if
      if (.not. sl_lact(k)) cycle            ! (O2) no tracer hot face on the rank or its halo: weights 0
      do j = gu%j0, gu%j1
        do i = gu%i0, gu%i1+1
          if (mmxu(i,j) > 0.5_8) mwux(i,j,k) = max(wtu(i-1,j,k), wtu(i,j,k))
        end do
      end do
      do j = gu%j0, gu%j1+1
        do i = gu%i0, gu%i1
          if (mmyu(i,j) > 0.5_8) mwuy(i,j,k) = max(wtv(i-1,j,k), wtv(i,j,k))
        end do
      end do
      do j = gv%j0, gv%j1
        do i = gv%i0, gv%i1+1
          if (mmxv(i,j) > 0.5_8) mwvx(i,j,k) = max(wtu(i,j-1,k), wtu(i,j,k))
        end do
      end do
      do j = gv%j0, gv%j1+1
        do i = gv%i0, gv%i1
          if (mmyv(i,j) > 0.5_8) mwvy(i,j,k) = max(wtv(i,j-1,k), wtv(i,j,k))
        end do
      end do
      ! near-degenerate cells: the swept volumes' net outflow leaves less than sl_v1min of the volume
      do j = gu%j0, gu%j1
        do i = gu%i0, gu%i1
          if (umask(i,j) < 0.5_8) cycle
          rv = 1._8/mvolu(i,j,k)
          v1x = 1._8 - rv*(mvux(i+1,j,k)-mvux(i,j,k))
          v1y = 1._8 - rv*(mvuy(i,j+1,k)-mvuy(i,j,k))
          v1 = v1x + v1y - 1._8
          if (min(v1, v1x, v1y) < sl_v1min) degu(i,j,k) = 1._8
          ! optionally (sl_czmom > 0) a cell next to an interface where the key's vertical Courant number
          ! exceeds sl_czmom. (Inheriting the tracers' near-degenerate flags made a river-plume nest blow up
          ! earlier at lowered thresholds, so they are not inherited.)
          if (sl_czmom > 0._8) then
            if (max(czr(i-1,j,k), czr(i,j,k)) > sl_czmom) degu(i,j,k) = 1._8
          end if
        end do
      end do
      do j = gv%j0, gv%j1
        do i = gv%i0, gv%i1
          if (vmask(i,j) < 0.5_8) cycle
          rv = 1._8/mvolv(i,j,k)
          v1x = 1._8 - rv*(mvvx(i+1,j,k)-mvvx(i,j,k))
          v1y = 1._8 - rv*(mvvy(i,j+1,k)-mvvy(i,j,k))
          v1 = v1x + v1y - 1._8
          if (min(v1, v1x, v1y) < sl_v1min) degv(i,j,k) = 1._8
          if (sl_czmom > 0._8) then
            if (max(czr(i,j-1,k), czr(i,j,k)) > sl_czmom) degv(i,j,k) = 1._8
          end if
        end do
      end do
    end do
    call exchange_xxx(degu, degv)
    lsm = 0._8 ; lmx = 0._8 ; lkm = 0._8
    do k = 1, nz
      if (.not. sl_lact(k)) then             ! (O2) no momentum hot face at this level on the rank
        lmx(k) = lsm(1) + lsm(2)
        cycle
      end if
      ! the fallback: faces of a near-degenerate cell and of its neighbours are not swept
      do j = gu%j0, gu%j1
        do i = gu%i0, gu%i1+1
          if (mwux(i,j,k) > 0._8 .and. (bad(degu, i-1, j) .or. bad(degu, i, j))) then
            cm2 = max(sl_c2u(i-1,j,k), sl_c2u(i,j,k))
            if (cm2 <= sl_cstock .or. cm2 > sl_ckeep) then
              mwux(i,j,k) = 0._8 ; lsm(3) = lsm(3) + 1._8
              if (sl_diag > 0 .and. cm2 > sl_ckeep .and. i <= gu%i1) call vs_ck(3, cm2, i, j, k)
            else
              lkm(k) = 1._8                      ! (e) kept swept
            end if
          end if
        end do
      end do
      do j = gu%j0, gu%j1+1
        do i = gu%i0, gu%i1
          if (mwuy(i,j,k) > 0._8 .and. (bad(degu, i, j-1) .or. bad(degu, i, j))) then
            cm2 = max(sl_c2v(i-1,j,k), sl_c2v(i,j,k))
            if (cm2 <= sl_cstock .or. cm2 > sl_ckeep) then
              mwuy(i,j,k) = 0._8 ; lsm(3) = lsm(3) + 1._8
              if (sl_diag > 0 .and. cm2 > sl_ckeep .and. j <= gu%j1) call vs_ck(3, cm2, i, j, k)
            else
              lkm(k) = 1._8                      ! (e) kept swept
            end if
          end if
        end do
      end do
      do j = gv%j0, gv%j1
        do i = gv%i0, gv%i1+1
          if (mwvx(i,j,k) > 0._8 .and. (bad(degv, i-1, j) .or. bad(degv, i, j))) then
            cm2 = max(sl_c2u(i,j-1,k), sl_c2u(i,j,k))
            if (cm2 <= sl_cstock .or. cm2 > sl_ckeep) then
              mwvx(i,j,k) = 0._8 ; lsm(3) = lsm(3) + 1._8
              if (sl_diag > 0 .and. cm2 > sl_ckeep .and. i <= gv%i1) call vs_ck(3, cm2, i, j, k)
            else
              lkm(k) = 1._8                      ! (e) kept swept
            end if
          end if
        end do
      end do
      do j = gv%j0, gv%j1+1
        do i = gv%i0, gv%i1
          if (mwvy(i,j,k) > 0._8 .and. (bad(degv, i, j-1) .or. bad(degv, i, j))) then
            cm2 = max(sl_c2v(i,j-1,k), sl_c2v(i,j,k))
            if (cm2 <= sl_cstock .or. cm2 > sl_ckeep) then
              mwvy(i,j,k) = 0._8 ; lsm(3) = lsm(3) + 1._8
              if (sl_diag > 0 .and. cm2 > sl_ckeep .and. j <= gv%j1) call vs_ck(3, cm2, i, j, k)
            else
              lkm(k) = 1._8                      ! (e) kept swept
            end if
          end if
        end do
      end do
      ! hot faces of the level (the ranks' shared faces count twice: only the flag is used)
      do j = gu%j0, gu%j1
        do i = gu%i0, gu%i1+1
          if (mwux(i,j,k) > 0._8) lsm(1) = lsm(1) + 1._8
        end do
      end do
      do j = gu%j0, gu%j1+1
        do i = gu%i0, gu%i1
          if (mwuy(i,j,k) > 0._8) lsm(1) = lsm(1) + 1._8
        end do
      end do
      do j = gv%j0, gv%j1
        do i = gv%i0, gv%i1+1
          if (mwvx(i,j,k) > 0._8) lsm(2) = lsm(2) + 1._8
        end do
      end do
      do j = gv%j0, gv%j1+1
        do i = gv%i0, gv%i1
          if (mwvy(i,j,k) > 0._8) lsm(2) = lsm(2) + 1._8
        end do
      end do
      lmx(k) = lsm(1) + lsm(2)
    end do
    call reg_toc(rg_sl_mp3)
    call reg_tic(rg_sl_mp4)
    ! (e) the levels with a kept momentum face (all ranks), then the sub-pass criterion
    call mpi_allreduce(lkm, gkm, nz, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    mt = 0._8 ; mij = 0
    do k = 1, nz
      sl_keepm(k) = (gkm(k) > 0.5_8)
      if (.not. sl_lact(k)) cycle
      call crit(gu, mwux(:,:,k), mwuy(:,:,k), mvux(:,:,k), mvuy(:,:,k), mvolu(:,:,k), umask, sl_keepm(k),&
      &         lmx(nz+k), 1)
      call crit(gv, mwvx(:,:,k), mwvy(:,:,k), mvvx(:,:,k), mvvy(:,:,k), mvolv(:,:,k), vmask, sl_keepm(k),&
      &         lmx(nz+k), 2)
    end do
    do k = nz, 2, -1                                ! hot faces per level (not cumulative)
      lmx(k) = lmx(k) - lmx(k-1)
    end do
    call mpi_allreduce(lmx, gmx, 2*nz, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    do k = 1, nz
      sl_levhm(k) = (gmx(k) > 0.5_8)
      sl_msubm(k) = sl_count(gmx(nz+k))
    end do
    sl_mon = any(sl_levhm)
    ! above 16 (the former fixed cap): step, level, count, grid (1 u, 2 v), global i, j of the cell, then crit, cfc,
    ! dvx rv, dvy rv, pseudo-volume 1 - (dvx + dvy) rv, floored
    do k = 1, nz
      if (sl_msubm(k) > 16 .and. lmx(nz+k) >= gmx(nz+k) .and. lmx(nz+k) > 0._8)&
      &  write(*,'(1x,A,I7,I4,I5,I2,2I5,6ES11.3)') 'SL_MSUB_M ', iic, k, sl_msubm(k), mij(1,k),&
      &  mij(2,k)+iSW_corn, mij(3,k)+jSW_corn, mt(:,k)
    end do
    sl_cnt(5) = max(sl_cnt(5), maxval(sl_msubm)) ; sl_cnt(6) = max(sl_cnt(6), sum(sl_msubm, mask=sl_levhm))
    if (maxval(sl_msubm) > sl_msubmax) then
      write(info,'(A,I0,A,I0,A,I0,A)') 'step ', iic, ': a level needs ', maxval(sl_msubm),&
      &  ' momentum sub-passes (more than ', sl_msubmax, '): shorten dt'
      call error_log%raise_global(context=module_name//"/sl_uv_prep_tile", info=info)
      call error_log%abort_check()
    end if
    call reg_toc(rg_sl_mp4)
    call reg_tic(rg_sl_mp5)
    if (sl_diag > 0) then
      call mpi_allreduce(lsm, gsm, 3, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      dm_hot(1) = max(dm_hot(1), gsm(1)) ; dm_hot(2) = max(dm_hot(2), gsm(2)) ; dm_fb = max(dm_fb, gsm(3))
      dm_hot(3) = max(dm_hot(3), dble(maxval(sl_msubm)))
    end if
    if (sl_diag > 0) then
      if (nonlin_eos) then
        call spikes(rho1)
      else
        call spikes(rho)
      endif
    endif
    sl_eun = 0._8 ; sl_evn = 0._8 ; sl_dfu = 0._8 ; sl_dfv = 0._8
    call reg_toc(rg_sl_mp5)
    if (.not. sl_mon) return
    call reg_tic(rg_sl_mp6)
    ! departure fields
    ! (the loops below set every cell of the u grid (gu) of sl_uw, sl_ur, sl_ue, sl_ut and of the v grid (gv) of
    ! sl_vw, sl_vr, sl_ve, sl_vt, at every level. Outside those cells the arrays hold u, v (nstp) or 0: ring_set
    ! and ring_zero put these values there, level by level just before the level's loops, so every point is set as
    ! by a whole-array copy or zeroing followed by the loops)
    do k = 1, nz
      call ring_set(sl_uw(:,:,k), u(:,:,k,nstp), gu) ; call ring_set(sl_vw(:,:,k), v(:,:,k,nstp), gv)
      call ring_zero(sl_ur(:,:,k), gu) ; call ring_zero(sl_vr(:,:,k), gv)
      call ring_zero(sl_ue(:,:,k), gu) ; call ring_zero(sl_ve(:,:,k), gv)
      do j = gu%j0, gu%j1
        do i = gu%i0, gu%i1
          rv = dt*0.25_8*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))/(0.5_8*(Hz(i,j,k)+Hz(i-1,j,k)))*umask(i,j)
          sl_ue(i,j,k) = rv*pg_n_u(i,j,k)
          sl_ur(i,j,k) = sl_rho*rv*pg_nm1_u(i,j,k)
          sl_uw(i,j,k) = u(i,j,k,nstp) + sl_nu*sl_ue(i,j,k) + sl_ur(i,j,k)
        end do
      end do
      do j = gv%j0, gv%j1
        do i = gv%i0, gv%i1
          rv = dt*0.25_8*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))/(0.5_8*(Hz(i,j,k)+Hz(i,j-1,k)))*vmask(i,j)
          sl_ve(i,j,k) = rv*pg_n_v(i,j,k)
          sl_vr(i,j,k) = sl_rho*rv*pg_nm1_v(i,j,k)
          sl_vw(i,j,k) = v(i,j,k,nstp) + sl_nu*sl_ve(i,j,k) + sl_vr(i,j,k)
        end do
      end do
    end do
    call exchange_xxx(sl_uw, sl_vw, sl_ur, sl_vr)
    if (uv_cor) then
      do k = 1, nz
        call ring_set(sl_ut(:,:,k), u(:,:,k,nstp), gu) ; call ring_set(sl_vt(:,:,k), v(:,:,k,nstp), gv)
        do j = gu%j0, gu%j1
          do i = gu%i0, gu%i1
            rv = dt*0.25_8*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))/(0.5_8*(Hz(i,j,k)+Hz(i-1,j,k)))*umask(i,j)
            sl_ut(i,j,k) = sl_uw(i,j,k) + rv*(0.5_8*coru(sl_vw, i, j, k) + coru(sl_vr, i, j, k))
            sl_wcu(i,j,k) = max(min(mwux(i,j,k),mwux(i+1,j,k)), min(mwuy(i,j,k),mwuy(i,j+1,k)))
          end do
        end do
        do j = gv%j0, gv%j1
          do i = gv%i0, gv%i1
            rv = dt*0.25_8*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))/(0.5_8*(Hz(i,j,k)+Hz(i,j-1,k)))*vmask(i,j)
            sl_vt(i,j,k) = sl_vw(i,j,k) + rv*(0.5_8*corv(sl_uw, i, j, k) + corv(sl_ur, i, j, k))
            sl_wcv(i,j,k) = max(min(mwvx(i,j,k),mwvx(i+1,j,k)), min(mwvy(i,j,k),mwvy(i,j+1,k)))
          end do
        end do
      end do
    else              ! uv_cor = .false.: no Coriolis term (cor0 = 0)
      do k = 1, nz
        call ring_set(sl_ut(:,:,k), u(:,:,k,nstp), gu) ; call ring_set(sl_vt(:,:,k), v(:,:,k,nstp), gv)
        do j = gu%j0, gu%j1
          do i = gu%i0, gu%i1
            rv = dt*0.25_8*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))/(0.5_8*(Hz(i,j,k)+Hz(i-1,j,k)))*umask(i,j)
            sl_ut(i,j,k) = sl_uw(i,j,k) + rv*(0.5_8*cor0(sl_vw, i, j, k) + cor0(sl_vr, i, j, k))
            sl_wcu(i,j,k) = max(min(mwux(i,j,k),mwux(i+1,j,k)), min(mwuy(i,j,k),mwuy(i,j+1,k)))
          end do
        end do
        do j = gv%j0, gv%j1
          do i = gv%i0, gv%i1
            rv = dt*0.25_8*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))/(0.5_8*(Hz(i,j,k)+Hz(i,j-1,k)))*vmask(i,j)
            sl_vt(i,j,k) = sl_vw(i,j,k) + rv*(0.5_8*cor0(sl_uw, i, j, k) + cor0(sl_ur, i, j, k))
            sl_wcv(i,j,k) = max(min(mwvx(i,j,k),mwvx(i+1,j,k)), min(mwvy(i,j,k),mwvy(i,j+1,k)))
          end do
        end do
      end do
    end if
    call exchange_xxx(sl_ut, sl_vt, sl_ue, sl_ve)
    call reg_toc(rg_sl_mp6)
  contains
    real(kind=8) function czr(ii, jj, kk)
      ! the key's vertical Courant number dt pm pn |We + Wi| / min Hz of rho cell (ii,jj,kk): the larger of
      ! its two interfaces' (the corrector-stage omega of set_HUV1, as omega's SL budget and SL_DIAG use it)
      use ocean_vars, only: we, wi
      integer(kind=4), intent(in) :: ii, jj, kk
      czr = 0._8
      if (kk > 1) czr = max(czr, dt*pm(ii,jj)*pn(ii,jj)*abs(We(ii,jj,kk-1)+Wi(ii,jj,kk-1))&
      &                         /min(Hz(ii,jj,kk-1),Hz(ii,jj,kk)))
      if (kk < nz) czr = max(czr, dt*pm(ii,jj)*pn(ii,jj)*abs(We(ii,jj,kk)+Wi(ii,jj,kk))&
      &                          /min(Hz(ii,jj,kk),Hz(ii,jj,kk+1)))
    end function czr
    subroutine spikes(rq)
      ! rho* (rq: rho1 for eos = 'nonlinear', rho for 'linear') and hbls at n+1/2 (after rho_eos(nrhs),
      ! lmd_vmix(nrhs)): the largest |q - mean of the 4 neighbours| over wet cells with 4 wet neighbours,
      ! cells with a hot face (1, 3) or not (2, 4); hbls per column (a column with a hot face on any level
      ! counts as hot)
      use mixing, only: hbls            ! lmd_kpp only
      use scalars, only: lmd_kpp
      use grid, only: rmask
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: rq
      real(kind=8) :: wxc, cwc, dd
      logical :: hcol
      integer(kind=4) :: ii, jj, kk
      do jj = jstr, jend
        do ii = istr, iend
          if (rmask(ii,jj)*rmask(ii-1,jj)*rmask(ii+1,jj)*rmask(ii,jj-1)*rmask(ii,jj+1) < 0.5_8) cycle
          hcol = .false.
          do kk = 1, nz
            call sl_cellw(ii, jj, kk, wxc, cwc)
            dd = abs(rq(ii,jj,kk) - 0.25_8*(rq(ii-1,jj,kk)+rq(ii+1,jj,kk)+rq(ii,jj-1,kk)+rq(ii,jj+1,kk)))
            if (wxc > 0._8) then
              hcol = .true. ; dm_spk(1) = max(dm_spk(1), dd)
            else
              dm_spk(2) = max(dm_spk(2), dd)
            end if
          end do
          if (lmd_kpp) then   ! once per column, in this diagnostic only
            dd = abs(hbls(ii,jj) - 0.25_8*(hbls(ii-1,jj)+hbls(ii+1,jj)+hbls(ii,jj-1)+hbls(ii,jj+1)))
            if (hcol) then
              dm_spk(3) = max(dm_spk(3), dd)
            else
              dm_spk(4) = max(dm_spk(4), dd)
            end if
          end if
        end do
      end do
    end subroutine spikes
    logical function bad(dg, ii, jj)
      ! the cell or one of its 4 neighbours is near-degenerate at level k
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: dg
      integer(kind=4), intent(in) :: ii, jj
      bad = max(dg(ii,jj,k), dg(ii-1,jj,k), dg(ii+1,jj,k), dg(ii,jj-1,k), dg(ii,jj+1,k)) > 0.5_8
    end function bad
    subroutine crit(g, wx_, wy_, vx_, vy_, vol_, mk, fl, cm, ig)
      ! swept_flux_mod's criterion over the cells of g with a hot face or next to one; ig = 1 (u), 2 (v):
      ! the level's largest cell and its terms go to mt, mij (host, level k)
      type(mgrid_t), intent(in) :: g
      real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in) :: wx_, wy_, vx_, vy_, vol_, mk
      logical, intent(in) :: fl
      real(kind=8), intent(inout) :: cm
      integer(kind=4), intent(in) :: ig
      integer(kind=4) :: ii, jj
      real(kind=8) :: cr
      hc = .false.
      do jj = g%j0, g%j1
        do ii = g%i0, g%i1+1
          if (wx_(ii,jj) > 0._8) then
            hc(ii-1,jj) = .true. ; hc(ii,jj) = .true.
          end if
        end do
      end do
      do jj = g%j0, g%j1+1
        do ii = g%i0, g%i1
          if (wy_(ii,jj) > 0._8) then
            hc(ii,jj-1) = .true. ; hc(ii,jj) = .true.
          end if
        end do
      end do
      do jj = max(g%jlo,g%j0-1), min(g%jhi,g%j1+1)
        do ii = max(g%ilo,g%i0-1), min(g%ihi,g%i1+1)
          if (mk(ii,jj) < 0.5_8) cycle
          ! the boundary row at a physical edge (ilo, ihi, jlo, jhi there; outside the loop elsewhere) is not
          ! advanced by the passes and supplies inflow at the boundary value: it sets no sub-passes (counted with
          ! the faces it has in range, a strong inflow cell there asked for over 1000)
          if (ii == g%ilo .or. ii == g%ihi .or. jj == g%jlo .or. jj == g%jhi) cycle
          if (.not. (hc(ii,jj) .or. hc(max(ii-1,g%i0-1),jj) .or. hc(min(ii+1,g%i1+1),jj) .or.&
          &          hc(ii,max(jj-1,g%j0-1)) .or. hc(ii,min(jj+1,g%j1+1)))) cycle
          rv = 1._8/vol_(ii,jj)
          cfc = 0._8 ; dvx = 0._8 ; dvy = 0._8
          if (ii+1 <= g%ihi) then
            dvx = dvx + vx_(ii+1,jj) ; cfc = max(cfc, max(vx_(ii+1,jj),0._8)*rv)
          end if
          if (ii > g%ilo) then
            dvx = dvx - vx_(ii,jj) ; cfc = max(cfc, -min(vx_(ii,jj),0._8)*rv)
          end if
          if (jj+1 <= g%jhi) then
            dvy = dvy + vy_(ii,jj+1) ; cfc = max(cfc, max(vy_(ii,jj+1),0._8)*rv)
          end if
          if (jj > g%jlo) then
            dvy = dvy - vy_(ii,jj) ; cfc = max(cfc, -min(vy_(ii,jj),0._8)*rv)
          end if
          cr = sl_crit(cfc, dvx, dvy, rv, fl)
          if (cr > cm) then
            mt(:,k) = [cr, cfc, dvx*rv, dvy*rv, 1._8 - (dvx+dvy)*rv, merge(1._8, 0._8, fl)]
            mij(:,k) = [ig, ii, jj]
          end if
          cm = max(cm, cr)
        end do
      end do
    end subroutine crit
  end subroutine sl_uv_prep_tile

! ----------------------------------------------------------------------
  subroutine sl_uv_hflux(k, ru, rv, UFx, UFe, VFx, VFe, istr, iend, jstr, jend)
    ! step3d_uv1, level k, after the stock horizontal momentum fluxes of
    ! u* (compute_horiz_rhs_uv_terms.h; ru units): on the hot faces the blend
    ! (1 - w) F_stock + w F_swept(u~)/dt (msweep2: the swept volumes dt (U^n +
    ! U*)/2), added to ru, rv as the change of the flux divergence; per cell
    ! the blended advective rate and the blended transport divergence (the
    ! hot columns' pseudo-density); the horizontal part of
    ! the new carry (the swept fluxes of e^n weighted by w, pg units). Per
    ! grid the departure field and e^n are swept in one call of msweep2, which
    ! shares each pass's coefficients and makes one exchange a pass for both.
    ! The u cells' stock transport divergence sl_dsu is stored only with
    ! sl_diag: its one reader is the statistic of sl_uv_vcol that SL_MDIAG prints
    !DIR$ ATTRIBUTES NOINLINE :: sl_uv_hflux
    use dimensions, only: nz, inode, jnode
    use param, only: np_xi, np_eta
    use scalars, only: dt
    use grid, only: umask, vmask
    use timers, only: reg_tic, reg_toc, rg_sl_mom, rg_sl_mhflux
    implicit none
    integer(kind=4), intent(in) :: k, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2,nz), intent(inout) :: ru, rv
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: UFx, UFe, VFx, VFe
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2) :: q, q2, Fsx, Fsy, Fsx2, Fsy2, dfx, dfy, tx, ty, gx, gy
    real(kind=8) :: w, a
    integer(kind=4) :: i, j
# include "compute_auxiliary_bounds.h"
    if (.not. sl_mon) return
    call reg_tic(rg_sl_mom)
    call reg_tic(rg_sl_mhflux)
    ! ---- u: UFx(i,j) is the x-face east of u(i,j) (rho(i,j)), UFe(i,j) the y-face south of it
    call sl_stock_tr(1, k, tx, ty, istr, iend, jstr, jend)
    dfx = 0._8 ; dfy = 0._8 ; gx = tx ; gy = ty
    if (sl_levhm(k)) then
      q = sl_ut(:,:,k)
      q2 = sl_ue(:,:,k)
      call msweep2(sl_msubm(k), gu, mvolu(:,:,k), mvux(:,:,k), mvuy(:,:,k), q, q2, mmxu, mmyu, umask, Fsx, Fsy,&
      &            Fsx2, Fsy2, istr, iend, jstr, jend, .not. sl_lact(k), sl_keepm(k))
      do j = gu%j0, gu%j1
        do i = gu%i0, gu%i1+1
          w = mwux(i,j,k)
          if (w > 0._8) then
            a = (1._8 - w)*UFx(i-1,j) + w*Fsx(i,j)/dt
            dfx(i,j) = a - UFx(i-1,j)
            gx(i,j) = (1._8 - w)*tx(i,j) + w*mvux(i,j,k)/dt
          end if
        end do
      end do
      do j = gu%j0, gu%j1+1
        do i = gu%i0, gu%i1
          w = mwuy(i,j,k)
          if (w > 0._8) then
            a = (1._8 - w)*UFe(i,j) + w*Fsy(i,j)/dt
            dfy(i,j) = a - UFe(i,j)
            gy(i,j) = (1._8 - w)*ty(i,j) + w*mvuy(i,j,k)/dt
          end if
        end do
      end do
      do j = gu%j0, gu%j1
        do i = gu%i0, gu%i1
          ru(i,j,k) = ru(i,j,k) - (dfx(i+1,j)-dfx(i,j)+dfy(i,j+1)-dfy(i,j))
        end do
      end do
      if (sl_diag > 0) call budget(gu, dfx, dfy, 1)
      ! the new carry: swept fluxes of e^n
      do j = gu%j0, gu%j1
        do i = gu%i0, gu%i1
          sl_eun(i,j,k) = -(mwux(i+1,j,k)*Fsx2(i+1,j) - mwux(i,j,k)*Fsx2(i,j)&
          &               + mwuy(i,j+1,k)*Fsy2(i,j+1) - mwuy(i,j,k)*Fsy2(i,j))/dt*umask(i,j)
        end do
      end do
    end if
    if (sl_diag == 0) then
      do j = gu%j0, gu%j1
        do i = gu%i0, gu%i1
          sl_rhu(i,j,k) = -(UFx(i,j)+dfx(i+1,j)-UFx(i-1,j)-dfx(i,j) + UFe(i,j+1)+dfy(i,j+1)-UFe(i,j)-dfy(i,j))
          sl_dvu(i,j,k) = gx(i+1,j)-gx(i,j)+gy(i,j+1)-gy(i,j)
        end do
      end do
    else
      do j = gu%j0, gu%j1
        do i = gu%i0, gu%i1
          sl_rhu(i,j,k) = -(UFx(i,j)+dfx(i+1,j)-UFx(i-1,j)-dfx(i,j) + UFe(i,j+1)+dfy(i,j+1)-UFe(i,j)-dfy(i,j))
          sl_dvu(i,j,k) = gx(i+1,j)-gx(i,j)+gy(i,j+1)-gy(i,j)
          sl_dsu(i,j,k) = tx(i+1,j)-tx(i,j)+ty(i,j+1)-ty(i,j)
        end do
      end do
    end if
    ! ---- v: VFx(i,j) is the x-face west of v(i,j) (psi(i,j)), VFe(i,j) the y-face north of it (rho(i,j))
    call sl_stock_tr(2, k, tx, ty, istr, iend, jstr, jend)
    dfx = 0._8 ; dfy = 0._8 ; gx = tx ; gy = ty
    if (sl_levhm(k)) then
      q = sl_vt(:,:,k)
      q2 = sl_ve(:,:,k)
      call msweep2(sl_msubm(k), gv, mvolv(:,:,k), mvvx(:,:,k), mvvy(:,:,k), q, q2, mmxv, mmyv, vmask, Fsx, Fsy,&
      &            Fsx2, Fsy2, istr, iend, jstr, jend, .not. sl_lact(k), sl_keepm(k))
      do j = gv%j0, gv%j1
        do i = gv%i0, gv%i1+1
          w = mwvx(i,j,k)
          if (w > 0._8) then
            a = (1._8 - w)*VFx(i,j) + w*Fsx(i,j)/dt
            dfx(i,j) = a - VFx(i,j)
            gx(i,j) = (1._8 - w)*tx(i,j) + w*mvvx(i,j,k)/dt
          end if
        end do
      end do
      do j = gv%j0, gv%j1+1
        do i = gv%i0, gv%i1
          w = mwvy(i,j,k)
          if (w > 0._8) then
            a = (1._8 - w)*VFe(i,j-1) + w*Fsy(i,j)/dt
            dfy(i,j) = a - VFe(i,j-1)
            gy(i,j) = (1._8 - w)*ty(i,j) + w*mvvy(i,j,k)/dt
          end if
        end do
      end do
      do j = gv%j0, gv%j1
        do i = gv%i0, gv%i1
          rv(i,j,k) = rv(i,j,k) - (dfx(i+1,j)-dfx(i,j)+dfy(i,j+1)-dfy(i,j))
        end do
      end do
      if (sl_diag > 0) call budget(gv, dfx, dfy, 2)
      do j = gv%j0, gv%j1
        do i = gv%i0, gv%i1
          sl_evn(i,j,k) = -(mwvx(i+1,j,k)*Fsx2(i+1,j) - mwvx(i,j,k)*Fsx2(i,j)&
          &               + mwvy(i,j+1,k)*Fsy2(i,j+1) - mwvy(i,j,k)*Fsy2(i,j))/dt*vmask(i,j)
        end do
      end do
    end if
    do j = gv%j0, gv%j1
      do i = gv%i0, gv%i1
        sl_rhv(i,j,k) = -(VFx(i+1,j)+dfx(i+1,j)-VFx(i,j)-dfx(i,j) + VFe(i,j)+dfy(i,j+1)-VFe(i,j-1)-dfy(i,j))
        sl_dvv(i,j,k) = gx(i+1,j)-gx(i,j)+gy(i,j+1)-gy(i,j)
      end do
    end do
    call reg_toc(rg_sl_mhflux)
    call reg_toc(rg_sl_mom)
  contains
    subroutine budget(g, gx_, gy_, ig)
      ! the domain sum of the changes' divergence less their open-edge faces, and the sum of magnitudes
      type(mgrid_t), intent(in) :: g
      real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2), intent(in) :: gx_, gy_
      integer(kind=4), intent(in) :: ig
      real(kind=8) :: sm, sa
      integer(kind=4) :: ii, jj
      sm = 0._8 ; sa = 0._8
      do jj = g%j0, g%j1
        do ii = g%i0, g%i1
          sm = sm + (gx_(ii+1,jj)-gx_(ii,jj)+gy_(ii,jj+1)-gy_(ii,jj))
          sa = sa + abs(gx_(ii+1,jj)) + abs(gy_(ii,jj+1))
        end do
      end do
      if (g%ow .or. g%ilo == g%i0-1) sm = sm + sum(gx_(g%i0,g%j0:g%j1))
      if (g%oe .or. g%ihi == g%i1+1) sm = sm - sum(gx_(g%i1+1,g%j0:g%j1))
      if (g%os .or. g%jlo == g%j0-1) sm = sm + sum(gy_(g%i0:g%i1,g%j0))
      if (g%on .or. g%jhi == g%j1+1) sm = sm - sum(gy_(g%i0:g%i1,g%j1+1))
      dm_bud(1,ig) = dm_bud(1,ig) + sm
      dm_bud(2,ig) = dm_bud(2,ig) + sa
    end subroutine budget
  end subroutine sl_uv_hflux

! ----------------------------------------------------------------------
  subroutine spl_faces(n, hs, q, fc)
    ! the parabolic-spline face values of compute_vert_rhs_uv_terms.h
    ! (SPLINE_UV, not NEUMANN_UV) of a column q with the interpolated
    ! thicknesses hs: fc(1..n-1)
    implicit none
    integer(kind=4), intent(in) :: n
    real(kind=8), intent(in) :: hs(n), q(n)
    real(kind=8), intent(out) :: fc(0:n)
    real(kind=8) :: cf(n), cff
    integer(kind=4) :: k
    cf(1) = 1._8 ; fc(0) = 2.0_8*q(1)
    do k = 1, n-1
      cff = 1._8/(2._8*hs(k)+hs(k+1)*(2._8-cf(k)))
      cf(k+1) = cff*hs(k)
      fc(k) = cff*(3._8*(hs(k)*q(k+1)+hs(k+1)*q(k)) - hs(k+1)*fc(k-1))
    end do
    fc(n) = (2._8*q(n)-fc(n-1))/(1._8-cf(n))
    do k = n-1, 1, -1
      fc(k) = fc(k) - cf(k+1)*fc(k+1)
    end do
  end subroutine spl_faces

! ----------------------------------------------------------------------
  subroutine sl_uv_vcol(j, ru, rv, istr, iend, jstr, jend)
    ! step3d_uv1, row j, after the stock vertical advection (before the
    ! implicit vertical step), in the hot columns (a u- or v-point with a hot
    ! face on some level):
    !  - the explicit vertical flux of We at X = (1 - wx) u* + wx u^, u^ the
    !    pseudo-density after the horizontal step (Hz u~ + dt pm pn
    !    blended advective rate)/(Hz - dt pm pn blended transport divergence)
    !    with the explicit vertical half step; U3 faces on the hot
    !    interfaces, the stock spline elsewhere (replacing the stock flux of u*);
    !  - the pointwise term: the Coriolis term (1 - wc) F u* + wc (1/2 F uw +
    !    (kappa - 1/2) F rho E) in place of the stock F u* (the PG increments
    !    are the stock ones, nu pg_n + rho pg_E with the carry in pg_nm1); its
    !    depth sum is kept out of the barotropic forcing (sl_dfu);
    !  - the vertical part of the new carry (the half-stepped e^n carry, weight cw)
    ! u-points use We, Wi interpolated as the stock code does.
    use dimensions, only: nz, inode, jnode
    use param, only: np_xi, np_eta
    use scalars, only: dt
    use ocean_vars, only: u, v, hz, we, wi, flxu, flxv
    use grid, only: pm, pn, umask, vmask
    use timers, only: reg_tic, reg_toc, rg_sl_mom, rg_sl_mvcol
    implicit none
    integer(kind=4), intent(in) :: j, istr, iend, jstr, jend
    real(kind=8), dimension(istr-2:iend+2,jstr-2:jend+2,nz), intent(inout) :: ru, rv
    real(kind=8) :: hzc(nz), hs(nz), v1(nz), a(nz), x(nz), us(nz), wx(nz), cw(nz), wmx(nz), we_(0:nz), wi_(0:nz),&
    &               fzx(0:nz), fzs(0:nz), fz3(0:nz), fsp(0:nz), dtpp, cs, cwv, ce, dn, qr0, qr1, qu, def
    integer(kind=4) :: i, k, nrhs3
    logical :: hot
# include "compute_auxiliary_bounds.h"
    if (.not. sl_mon) return
    call reg_tic(rg_sl_mom)
    call reg_tic(rg_sl_mvcol)
    nrhs3 = 3
    ! ---- u-points of row j
    do i = gu%i0, gu%i1
      if (umask(i,j) < 0.5_8) cycle
      hot = .false.
      do k = 1, nz
        wmx(k) = max(mwux(i,j,k), mwux(i+1,j,k), mwuy(i,j,k), mwuy(i,j+1,k))
        if (wmx(k) > 0._8) hot = .true.
      end do
      if (.not. hot) cycle
      dtpp = dt*0.25_8*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))
      do k = 1, nz
        hzc(k) = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))
        hs(k) = 0.5625_8*(Hz(i,j,k)+Hz(i-1,j,k)) - 0.0625_8*(Hz(i+1,j,k)+Hz(i-2,j,k))
        wx(k) = max(0.5_8*(mwux(i,j,k)+mwux(i+1,j,k)), 0.5_8*(mwuy(i,j,k)+mwuy(i,j+1,k)))
        cw(k) = sl_wcu(i,j,k)
        us(k) = u(i,j,k,nrhs3)
      end do
      we_(0) = 0._8 ; we_(nz) = 0._8 ; wi_(0) = 0._8 ; wi_(nz) = 0._8
      do k = 1, nz-1
        we_(k) = 0.5_8*( We(i,j,k)+We(i-1,j,k) -0.125_8*((We(i+1,j,k)-We(i,j,k))*umask(i+1,j)&
        &                                              -(We(i-1,j,k)-We(i-2,j,k))*umask(i-1,j)) )
        wi_(k) = 0.5_8*(Wi(i,j,k)+Wi(i-1,j,k))
      end do
      call column(sl_ut(i,j,:), sl_rhu(i,j,:), sl_dvu(i,j,:))
      do k = 1, nz
        ru(i,j,k) = ru(i,j,k) - (fzx(k)-fzx(k-1)) + (fzs(k)-fzs(k-1))
        ! close the cell's volume budget: its relative volume loss by its own transports (the blended horizontal
        ! ones and the interpolated We, Wi) less the mean loss of its two rho cells; the flux form leaves
        ! X (1 - def) for a uniform X, so X def is added back (advective: in ru, and in the barotropic forcing);
        ! only at levels with a hot face: elsewhere the fluxes are the stock ones, which carry the same residual
        qr0 = dt*pm(i-1,j)*pn(i-1,j)*(FlxU(i,j,k)-FlxU(i-1,j,k)+FlxV(i-1,j+1,k)-FlxV(i-1,j,k)&
        &   + We(i-1,j,k)-We(i-1,j,k-1)+Wi(i-1,j,k)-Wi(i-1,j,k-1))/Hz(i-1,j,k)
        qr1 = dt*pm(i,j)*pn(i,j)*(FlxU(i+1,j,k)-FlxU(i,j,k)+FlxV(i,j+1,k)-FlxV(i,j,k)&
        &   + We(i,j,k)-We(i,j,k-1)+Wi(i,j,k)-Wi(i,j,k-1))/Hz(i,j,k)
        qu = dtpp*(we_(k)-we_(k-1)+wi_(k)-wi_(k-1))/hzc(k)
        def = qu + dtpp*sl_dvu(i,j,k)/hzc(k) - 0.5_8*(qr0+qr1)
        if (sl_mvol == 1 .and. wmx(k) > 0._8) ru(i,j,k) = ru(i,j,k) + x(k)*hzc(k)*dlim(def)/dtpp
        if (sl_vstat > 0) then       ! the residual the term cancels (stock and blended transports; every level)
          ! sl_dsu holds the stock divergence only with sl_diag (sl_uv_hflux), which is when dm_def is printed
          dm_def(1) = max(dm_def(1), abs(qu + dtpp*sl_dsu(i,j,k)/hzc(k) - 0.5_8*(qr0+qr1)))
          dm_def(2) = max(dm_def(2), abs(def))
        end if
      end do
      ! pointwise term: the trajectory Coriolis in place of the stock F u* (the PG stays the stock one; no V1/H
      ! factor: scaling the explicit pointwise increments by the volume after the implicit vertical share
      ! unbalances them against the IMEX corrector's unscaled implicit PG where that share is O(1))
      if (uv_cor) then
        do k = 1, nz
          cs = coru(v(:,:,:,nrhs3), i, j, k)
          cwv = coru(sl_vw, i, j, k)
          ce = coru(sl_vr, i, j, k)
          dn = cw(k)*(0.5_8*cwv + ce - cs)
          ru(i,j,k) = ru(i,j,k) + dn
          sl_dfu(i,j) = sl_dfu(i,j) + dn
        end do
      else              ! uv_cor = .false.: no Coriolis term (cor0 = 0)
        do k = 1, nz
          cs = cor0(v(:,:,:,nrhs3), i, j, k)
          cwv = cor0(sl_vw, i, j, k)
          ce = cor0(sl_vr, i, j, k)
          dn = cw(k)*(0.5_8*cwv + ce - cs)
          ru(i,j,k) = ru(i,j,k) + dn
          sl_dfu(i,j) = sl_dfu(i,j) + dn
        end do
      end if
      call vcarry(sl_ue(i,j,:), sl_eun(i,j,:))
    end do
    ! ---- v-points of row j
    if (j >= gv%j0) then
      do i = gv%i0, gv%i1
        if (vmask(i,j) < 0.5_8) cycle
        hot = .false.
        do k = 1, nz
          wmx(k) = max(mwvx(i,j,k), mwvx(i+1,j,k), mwvy(i,j,k), mwvy(i,j+1,k))
          if (wmx(k) > 0._8) hot = .true.
        end do
        if (.not. hot) cycle
        dtpp = dt*0.25_8*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))
        do k = 1, nz
          hzc(k) = 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
          hs(k) = 0.5625_8*(Hz(i,j,k)+Hz(i,j-1,k)) - 0.0625_8*(Hz(i,j+1,k)+Hz(i,j-2,k))
          wx(k) = max(0.5_8*(mwvx(i,j,k)+mwvx(i+1,j,k)), 0.5_8*(mwvy(i,j,k)+mwvy(i,j+1,k)))
          cw(k) = sl_wcv(i,j,k)
          us(k) = v(i,j,k,nrhs3)
        end do
        we_(0) = 0._8 ; we_(nz) = 0._8 ; wi_(0) = 0._8 ; wi_(nz) = 0._8
        do k = 1, nz-1
          we_(k) = 0.5_8*( We(i,j,k)+We(i,j-1,k) -0.125_8*((We(i,j+1,k)-We(i,j,k))*vmask(i,j+1)&
          &                                              -(We(i,j-1,k)-We(i,j-2,k))*vmask(i,j-1)) )
          wi_(k) = 0.5_8*(Wi(i,j,k)+Wi(i,j-1,k))
        end do
        call column(sl_vt(i,j,:), sl_rhv(i,j,:), sl_dvv(i,j,:))
        do k = 1, nz
          rv(i,j,k) = rv(i,j,k) - (fzx(k)-fzx(k-1)) + (fzs(k)-fzs(k-1))
          ! the cell's volume budget closed, as for u (its rho cells (i,j-1), (i,j))
          qr0 = dt*pm(i,j-1)*pn(i,j-1)*(FlxU(i+1,j-1,k)-FlxU(i,j-1,k)+FlxV(i,j,k)-FlxV(i,j-1,k)&
          &   + We(i,j-1,k)-We(i,j-1,k-1)+Wi(i,j-1,k)-Wi(i,j-1,k-1))/Hz(i,j-1,k)
          qr1 = dt*pm(i,j)*pn(i,j)*(FlxU(i+1,j,k)-FlxU(i,j,k)+FlxV(i,j+1,k)-FlxV(i,j,k)&
          &   + We(i,j,k)-We(i,j,k-1)+Wi(i,j,k)-Wi(i,j,k-1))/Hz(i,j,k)
          qu = dtpp*(we_(k)-we_(k-1)+wi_(k)-wi_(k-1))/hzc(k)
          def = qu + dtpp*sl_dvv(i,j,k)/hzc(k) - 0.5_8*(qr0+qr1)
          if (sl_mvol == 1 .and. wmx(k) > 0._8) rv(i,j,k) = rv(i,j,k) + x(k)*hzc(k)*dlim(def)/dtpp
        end do
        if (uv_cor) then
          do k = 1, nz
            cs = corv(u(:,:,:,nrhs3), i, j, k)
            cwv = corv(sl_uw, i, j, k)
            ce = corv(sl_ur, i, j, k)
            dn = cw(k)*(0.5_8*cwv + ce - cs)
            rv(i,j,k) = rv(i,j,k) + dn
            sl_dfv(i,j) = sl_dfv(i,j) + dn
          end do
        else              ! uv_cor = .false.: no Coriolis term (cor0 = 0)
          do k = 1, nz
            cs = cor0(u(:,:,:,nrhs3), i, j, k)
            cwv = cor0(sl_uw, i, j, k)
            ce = cor0(sl_ur, i, j, k)
            dn = cw(k)*(0.5_8*cwv + ce - cs)
            rv(i,j,k) = rv(i,j,k) + dn
            sl_dfv(i,j) = sl_dfv(i,j) + dn
          end do
        end if
        call vcarry(sl_ve(i,j,:), sl_evn(i,j,:))
      end do
    end if
    call reg_toc(rg_sl_mvcol)
    call reg_toc(rg_sl_mom)
  contains
    real(kind=8) function dlim(d)
      ! the closure defect, clipped to +-sl_defmax when sl_defmax > 0: the term X def is an explicit source of
      ! def times the cell's content per step; beyond 1 - sl_v1min (half the content) the u-cell's own transports
      ! and the rho cells disagree about the cell's volume by as much as the near-degenerate fallback allows
      real(kind=8), intent(in) :: d
      dlim = d
      if (sl_defmax > 0._8) dlim = max(-sl_defmax, min(sl_defmax, d))
    end function dlim
    subroutine column(qt, rh, dv)
      ! the hot column's explicit vertical fluxes: fzx of X (U3 on hot interfaces, spline elsewhere),
      ! fzs the stock spline of u*
      real(kind=8), intent(in) :: qt(nz), rh(nz), dv(nz)
      real(kind=8) :: wxg(nz)
      integer(kind=4) :: kk
      do kk = 1, nz
        v1(kk) = hzc(kk) - dtpp*dv(kk)
        if (sl_vstat > 0) then     ! every level
          dm_v1(2) = min(dm_v1(2), v1(kk)/hzc(kk))
          if (wx(kk) > 0._8) then
            dm_v1(1) = min(dm_v1(1), v1(kk)/hzc(kk))
            dm_v1(3) = max(dm_v1(3), dtpp*max(abs(we_(kk-1)), abs(we_(kk)))/max(v1(kk), 1.e-30_8))
          end if
        end if
        ! the pseudo-density only at levels with a hot face whose pseudo-volume is not near zero; u* elsewhere
        if (wx(kk) > 0._8 .and. v1(kk) >= sl_v1min*hzc(kk)) then
          a(kk) = (hzc(kk)*qt(kk) + dtpp*rh(kk))/v1(kk) ; wxg(kk) = wx(kk)
        else
          a(kk) = us(kk) ; v1(kk) = hzc(kk) ; wxg(kk) = 0._8
        end if
      end do
      call sl_halfstep(nz, v1, a, we_, hzc, dtpp)
      do kk = 1, nz
        x(kk) = (1._8 - wxg(kk))*us(kk) + wxg(kk)*a(kk)
      end do
      call spl_faces(nz, hs, x, fsp)
      call u3col(nz, hzc, x, we_, fz3)
      fzx(0) = 0._8 ; fzx(nz) = 0._8
      do kk = 1, nz-1
        if (wmx(kk) > 0._8 .or. wmx(kk+1) > 0._8) then
          fzx(kk) = fz3(kk)
        else
          fzx(kk) = fsp(kk)*we_(kk)
        end if
      end do
      call spl_faces(nz, hs, us, fsp)
      fzs(0) = 0._8 ; fzs(nz) = 0._8
      do kk = 1, nz-1
        fzs(kk) = fsp(kk)*we_(kk)
      end do
    end subroutine column
    subroutine vcarry(en, eun)
      ! the vertical carry of e^n: E1 = e^n + its horizontal carry, half step, weight cw (pg units)
      real(kind=8), intent(in) :: en(nz)
      real(kind=8), intent(inout) :: eun(nz)
      integer(kind=4) :: kk
      if (maxval(cw) <= 0._8) return
      do kk = 1, nz
        a(kk) = en(kk) + dtpp*eun(kk)/hzc(kk)
      end do
      call sl_halfstep(nz, hzc, a, we_, hzc, dtpp)
      call u3col(nz, hzc, a, we_, fz3)
      do kk = 1, nz
        eun(kk) = eun(kk) + cw(kk)*(a(kk)*(we_(kk)-we_(kk-1)) - (fz3(kk)-fz3(kk-1)))
      end do
    end subroutine vcarry
  end subroutine sl_uv_vcol

! ----------------------------------------------------------------------
  subroutine sl_uv_cor(istr, iend, jstr, jend)
    ! step3d_uv1, after the implicit vertical step, before the IMEX
    ! corrector solve: the arrival half of the trajectory Coriolis, z = R +
    ! 1/2 wc F z by 3 fixed-point sweeps (Jacobi, halos exchanged) at the
    ! points with wc > 0 (u, v(nnew) Hz-weighted); the barotropic forcing
    ! keeps the stock pointwise terms (rufrc, rvfrc less the depth sums of
    ! the pointwise changes)
    use dimensions, only: nz
    use param, only: lm, mm
    use scalars, only: dt, nnew, nstp
    use ocean_vars, only: u, v, hz
    use grid, only: pm, pn
    use coupling, only: rufrc, rvfrc
    use roms_mpi, only: exchange_xxx
    use timers, only: reg_tic, reg_toc, rg_sl_mom, rg_sl_mcor
    use grid, only: umask, vmask
    use imex_igw, only: pg_star_u, pg_star_v
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8), allocatable, dimension(:,:,:), save :: tu, tv, pu, pv
    logical, allocatable, dimension(:), save :: p_act    ! the level of pu, pv was last set as active
    real(kind=8) :: hzc, rvl
    integer(kind=4) :: i, j, k, isw
    if (.not. sl_mon) return
    call reg_tic(rg_sl_mom)
    call reg_tic(rg_sl_mcor)
    if (.not. allocated(tu)) then
      allocate(tu(GLOBAL_2D_ARRAY,nz), tv(GLOBAL_2D_ARRAY,nz), pu(GLOBAL_2D_ARRAY,nz), pv(GLOBAL_2D_ARRAY,nz))
      tu = 0._8 ; tv = 0._8 ; pu = 0._8 ; pv = 0._8
      allocate(p_act(nz)) ; p_act = .false.
    end if
    ! p = (theta_c + mu) dt pm pn pg_*/Hz, the implicit-level PG's explicit part that u(nnew) holds: the
    ! arrival half acts on z - p (the implicit-level PG is applied after the sweeps, as in the frozen scheme)
    ! pu, pv are not zeroed whole. At an active level the loop below sets every cell of the u, v grids; at another
    ! level those cells are 0 already unless the level was active when last set: then it is zeroed here. The
    ! exchanged halos are rewritten by the exchange below at every level, and nothing writes the other points after
    ! the allocation's 0
    do k = 1, nz
      if (.not. sl_lact(k) .and. p_act(k)) then
        pu(:,:,k) = 0._8 ; pv(:,:,k) = 0._8
      end if
      p_act(k) = sl_lact(k)
    end do
    do k = 1, nz
      if (.not. sl_lact(k)) cycle            ! (O2) read only at the hot points of the level
      do j = gu%j0, gu%j1
        do i = gu%i0, gu%i1
          pu(i,j,k) = sl_wth*dt*0.25_8*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))*pg_star_u(i,j,k)&
          &         /(0.5_8*(Hz(i,j,k)+Hz(i-1,j,k)))*umask(i,j)
        end do
      end do
      do j = gv%j0, gv%j1
        do i = gv%i0, gv%i1
          pv(i,j,k) = sl_wth*dt*0.25_8*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))*pg_star_v(i,j,k)&
          &         /(0.5_8*(Hz(i,j,k)+Hz(i,j-1,k)))*vmask(i,j)
        end do
      end do
    end do
    call exchange_xxx(pu, pv)
    ! sl_zu, sl_zv get u, v (nstp), masked with sl_cor_mask 1 (the levels not filled below: masked too), in one pass
    ! a level, and at an active level only outside the cells of the u, v grids, every one of which the loops below
    ! set (ring_set)
    do k = 1, nz
      if (sl_lact(k)) then
        if (sl_cor_mask == 1) then
          call ring_set(sl_zu(:,:,k), u(:,:,k,nstp), gu, umask) ; call ring_set(sl_zv(:,:,k), v(:,:,k,nstp), gv, vmask)
        else
          call ring_set(sl_zu(:,:,k), u(:,:,k,nstp), gu) ; call ring_set(sl_zv(:,:,k), v(:,:,k,nstp), gv)
        end if
      else if (sl_cor_mask == 1) then
        sl_zu(:,:,k) = u(:,:,k,nstp)*umask(:,:) ; sl_zv(:,:,k) = v(:,:,k,nstp)*vmask(:,:)
      else
        sl_zu(:,:,k) = u(:,:,k,nstp) ; sl_zv(:,:,k) = v(:,:,k,nstp)
      end if
    end do
    if (uv_cor) then
      do k = 1, nz
        if (.not. sl_lact(k)) cycle            ! (O2) no point with wc > 0 on this level of the rank
        do j = gu%j0, gu%j1
          do i = gu%i0, gu%i1
            sl_zu(i,j,k) = u(i,j,k,nnew)/(0.5_8*(Hz(i,j,k)+Hz(i-1,j,k)))
            ! land faces carry unmasked step3d_uv1 values until step3d_uv2
            if (sl_cor_mask == 1) sl_zu(i,j,k) = sl_zu(i,j,k)*umask(i,j)
            sl_r0u(i,j,k) = sl_zu(i,j,k)
            if (sl_wcu(i,j,k) > 0._8) then
              rvl = dt*0.25_8*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))/(0.5_8*(Hz(i,j,k)+Hz(i-1,j,k)))
              sl_r0u(i,j,k) = sl_zu(i,j,k) - 0.5_8*sl_wcu(i,j,k)*rvl*coru(pv, i, j, k)
            end if
          end do
        end do
        do j = gv%j0, gv%j1
          do i = gv%i0, gv%i1
            sl_zv(i,j,k) = v(i,j,k,nnew)/(0.5_8*(Hz(i,j,k)+Hz(i,j-1,k)))
            if (sl_cor_mask == 1) sl_zv(i,j,k) = sl_zv(i,j,k)*vmask(i,j)   ! as sl_zu
            sl_r0v(i,j,k) = sl_zv(i,j,k)
            if (sl_wcv(i,j,k) > 0._8) then
              rvl = dt*0.25_8*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))/(0.5_8*(Hz(i,j,k)+Hz(i,j-1,k)))
              sl_r0v(i,j,k) = sl_zv(i,j,k) - 0.5_8*sl_wcv(i,j,k)*rvl*corv(pu, i, j, k)
            end if
          end do
        end do
      end do
    else              ! uv_cor = .false.: no Coriolis term (cor0 = 0)
      do k = 1, nz
        if (.not. sl_lact(k)) cycle            ! (O2) no point with wc > 0 on this level of the rank
        do j = gu%j0, gu%j1
          do i = gu%i0, gu%i1
            sl_zu(i,j,k) = u(i,j,k,nnew)/(0.5_8*(Hz(i,j,k)+Hz(i-1,j,k)))
            if (sl_cor_mask == 1) sl_zu(i,j,k) = sl_zu(i,j,k)*umask(i,j)     ! as with uv_cor
            sl_r0u(i,j,k) = sl_zu(i,j,k)
            if (sl_wcu(i,j,k) > 0._8) then
              rvl = dt*0.25_8*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))/(0.5_8*(Hz(i,j,k)+Hz(i-1,j,k)))
              sl_r0u(i,j,k) = sl_zu(i,j,k) - 0.5_8*sl_wcu(i,j,k)*rvl*cor0(pv, i, j, k)
            end if
          end do
        end do
        do j = gv%j0, gv%j1
          do i = gv%i0, gv%i1
            sl_zv(i,j,k) = v(i,j,k,nnew)/(0.5_8*(Hz(i,j,k)+Hz(i,j-1,k)))
            if (sl_cor_mask == 1) sl_zv(i,j,k) = sl_zv(i,j,k)*vmask(i,j)     ! as with uv_cor
            sl_r0v(i,j,k) = sl_zv(i,j,k)
            if (sl_wcv(i,j,k) > 0._8) then
              rvl = dt*0.25_8*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))/(0.5_8*(Hz(i,j,k)+Hz(i,j-1,k)))
              sl_r0v(i,j,k) = sl_zv(i,j,k) - 0.5_8*sl_wcv(i,j,k)*rvl*cor0(pu, i, j, k)
            end if
          end do
        end do
      end do
    end if
    do isw = 1, 3
      call exchange_xxx(sl_zu, sl_zv)
      if (uv_cor) then
        do k = 1, nz
          if (.not. sl_lact(k)) cycle
          do j = gu%j0, gu%j1
            do i = gu%i0, gu%i1
              if (sl_wcu(i,j,k) <= 0._8) cycle
              rvl = dt*0.25_8*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))/(0.5_8*(Hz(i,j,k)+Hz(i-1,j,k)))
              tu(i,j,k) = sl_r0u(i,j,k) + 0.5_8*sl_wcu(i,j,k)*rvl*coru(sl_zv, i, j, k)
            end do
          end do
          do j = gv%j0, gv%j1
            do i = gv%i0, gv%i1
              if (sl_wcv(i,j,k) <= 0._8) cycle
              rvl = dt*0.25_8*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))/(0.5_8*(Hz(i,j,k)+Hz(i,j-1,k)))
              tv(i,j,k) = sl_r0v(i,j,k) + 0.5_8*sl_wcv(i,j,k)*rvl*corv(sl_zu, i, j, k)
            end do
          end do
        end do
      else              ! uv_cor = .false.: no Coriolis term (cor0 = 0)
        do k = 1, nz
          if (.not. sl_lact(k)) cycle
          do j = gu%j0, gu%j1
            do i = gu%i0, gu%i1
              if (sl_wcu(i,j,k) <= 0._8) cycle
              rvl = dt*0.25_8*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))/(0.5_8*(Hz(i,j,k)+Hz(i-1,j,k)))
              tu(i,j,k) = sl_r0u(i,j,k) + 0.5_8*sl_wcu(i,j,k)*rvl*cor0(sl_zv, i, j, k)
            end do
          end do
          do j = gv%j0, gv%j1
            do i = gv%i0, gv%i1
              if (sl_wcv(i,j,k) <= 0._8) cycle
              rvl = dt*0.25_8*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))/(0.5_8*(Hz(i,j,k)+Hz(i,j-1,k)))
              tv(i,j,k) = sl_r0v(i,j,k) + 0.5_8*sl_wcv(i,j,k)*rvl*cor0(sl_zu, i, j, k)
            end do
          end do
        end do
      end if
      do k = 1, nz
        if (.not. sl_lact(k)) cycle
        do j = gu%j0, gu%j1
          do i = gu%i0, gu%i1
            if (sl_wcu(i,j,k) > 0._8) sl_zu(i,j,k) = tu(i,j,k)
          end do
        end do
        do j = gv%j0, gv%j1
          do i = gv%i0, gv%i1
            if (sl_wcv(i,j,k) > 0._8) sl_zv(i,j,k) = tv(i,j,k)
          end do
        end do
      end do
    end do
    do k = 1, nz
      ! (a level that is not active has sl_wcu = sl_wcv = 0 in every cell, as sl_uv_prep_tile forms them from face
      ! weights that are 0 at such a level, so the loops below would change nothing there)
      if (.not. sl_lact(k)) cycle
      do j = gu%j0, gu%j1
        do i = gu%i0, gu%i1
          hzc = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))
          if (sl_wcu(i,j,k) > 0._8) u(i,j,k,nnew) = sl_zu(i,j,k)*hzc
        end do
      end do
      do j = gv%j0, gv%j1
        do i = gv%i0, gv%i1
          hzc = 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
          if (sl_wcv(i,j,k) > 0._8) v(i,j,k,nnew) = sl_zv(i,j,k)*hzc
        end do
      end do
    end do
    do j = gu%j0, gu%j1
      do i = gu%i0, gu%i1
        rufrc(i,j) = rufrc(i,j) - sl_dfu(i,j)
      end do
    end do
    do j = gv%j0, gv%j1
      do i = gv%i0, gv%i1
        rvfrc(i,j) = rvfrc(i,j) - sl_dfv(i,j)
      end do
    end do
    call reg_toc(rg_sl_mcor)
    call reg_toc(rg_sl_mom)
  end subroutine sl_uv_cor

! ----------------------------------------------------------------------
! Exact restart (EXACT_RESTART, with sl_adv on): the state the next step
! reads (sl_eu, sl_ev, sl_gd_*, sl_tref_*), as one time-less copy per file
! written with the second record of the exact-restart pair (the record a
! restart continues from), like the IMEX state (imex_igw.F90 imex_rst_def).
! The weights, hot-face lists and the wave increments (from u^n, u^n-1 and
! sl_tref) are recomputed and are not in the file.
  subroutine sl_rst_def(ncid)
    use nc_read_write, only: nccreate
    use roms_read_write, only: dn_xr, dn_xu, dn_yr, dn_yv, dn_zr
    use dimensions, only: ds_xr, ds_xu, ds_yr, ds_yv, nz
    use tracers, only: iTandS
    use netcdf, only: nf90_double, nf90_put_att
    implicit none
    integer(kind=4), intent(in) :: ncid
    integer(kind=4) :: varid, ierr, itrc
    if (.not. sl_adv) return
    varid = nccreate(ncid,'sl_eu',(/dn_xu,dn_yr,dn_zr/),(/ds_xu,ds_yr,nz/),nf90_double)
    ierr = nf90_put_att(ncid, varid, 'long_name', 'SL_ADV n-1 momentum increment after the swept fluxes, u')
    varid = nccreate(ncid,'sl_ev',(/dn_xr,dn_yv,dn_zr/),(/ds_xr,ds_yv,nz/),nf90_double)
    ierr = nf90_put_att(ncid, varid, 'long_name', 'SL_ADV n-1 momentum increment after the swept fluxes, v')
    do itrc = 1, iTandS
      varid = nccreate(ncid,'sl_tref_'//tsname(itrc),(/dn_xr,dn_yr,dn_zr/),(/ds_xr,ds_yr,nz/),nf90_double)
      ierr = nf90_put_att(ncid, varid, 'long_name', 'SL_ADV reference of the wave increment, '//tsname(itrc))
      varid = nccreate(ncid,'sl_gd_'//tsname(itrc),(/dn_xr,dn_yr,dn_zr/),(/ds_xr,ds_yr,nz/),nf90_double)
      ierr = nf90_put_att(ncid, varid, 'long_name', 'SL_ADV flux divergence of the carried increment, '&
      &//tsname(itrc))
    end do
  end subroutine sl_rst_def

! ----------------------------------------------------------------------
  subroutine sl_rst_wrt(ncid, rec)
    ! all ranks (PIO collective with PARALLEL_IO), second record only
    use nc_read_write, only: ncwrite
    use dimensions, only: i0, i1, j0, j1
    use pio_roms, only: pio_gtype
    use tracers, only: iTandS
    implicit none
    integer(kind=4), intent(in) :: ncid, rec
    integer(kind=4) :: itrc
    character(len=len(pio_gtype)) :: gsv
    if (.not. sl_adv .or. rec /= 2) return
    gsv = pio_gtype
    pio_gtype = '3Duw'
    call ncwrite(ncid,'sl_eu', sl_eu( 1:i1,j0:j1,:),PP=.true.)
    pio_gtype = '3Dvw'
    call ncwrite(ncid,'sl_ev', sl_ev(i0:i1, 1:j1,:),PP=.true.)
    pio_gtype = '3Drw'
    do itrc = 1, iTandS
      call ncwrite(ncid,'sl_tref_'//tsname(itrc), sl_tref(i0:i1,j0:j1,:,itrc),PP=.true.)
      call ncwrite(ncid,'sl_gd_'//tsname(itrc), sl_gd(i0:i1,j0:j1,:,itrc),PP=.true.)
    end do
    pio_gtype = gsv
  end subroutine sl_rst_wrt

! ----------------------------------------------------------------------
  subroutine sl_rst_get(ncid, record, tindx)
    ! get_init (tindx = 1, the record the run continues from): read the state
    ! of an exact restart from a file that has it; otherwise it starts at zero
    ! (with a note)
    use nc_read_write, only: ncread
    use dimensions, only: x_, x0, x1, y_, y0, y1
    use pio_roms, only: pio_gtype
    use param, only: mynode
    use scalars, only: forw_start
    use tracers, only: iTandS
    use roms_mpi, only: exchange_xxx
    use netcdf, only: nf90_inq_varid, nf90_noerr
    use param, only: ocean_grid_comm
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max
    implicit none
    integer(kind=4), intent(in) :: ncid, record, tindx
    integer(kind=4) :: varid, itrc, ierr
    real(kind=8) :: lnz(1), gnz(1)
    character(len=len(pio_gtype)) :: gsv
    if (tindx /= 1 .or. .not. sl_adv) return
    call sl_alloc
    if (forw_start /= 1) then
      if (mynode == 0) write(*,'(1x,A)') 'SL_ADV: not an exact restart: the SL state starts from zero'
      return
    end if
    if (nf90_inq_varid(ncid, 'sl_eu', varid) /= nf90_noerr) then
      if (mynode == 0) write(*,'(1x,A)') 'SL_ADV: no SL state in the initial file: it starts from zero'
      return
    end if
    gsv = pio_gtype
    pio_gtype = '3Dur'
    call ncread(ncid, 'sl_eu', sl_eu(x_:x1,y0:y1,:))
    pio_gtype = '3Dvr'
    call ncread(ncid, 'sl_ev', sl_ev(x0:x1,y_:y1,:))
    pio_gtype = '3Drr'
    do itrc = 1, iTandS
      call ncread(ncid, 'sl_tref_'//tsname(itrc), sl_tref(x0:x1,y0:y1,:,itrc))
      call ncread(ncid, 'sl_gd_'//tsname(itrc), sl_gd(x0:x1,y0:y1,:,itrc))
    end do
    pio_gtype = gsv
    call exchange_xxx(sl_eu, sl_ev)
    do itrc = 1, iTandS
      call exchange_xxx(sl_tref(:,:,:,itrc), sl_gd(:,:,:,itrc))
    end do
    ! sl_hotprev as the continuous run has it (sl_t_finish: the step before had a hot face). A step with a
    ! hot face leaves a nonzero carry (Gd, or the momentum's sl_eu, sl_ev); a step without one sets the
    ! carry to zero (or leaves it zero), so the restarted run takes the same paths as the continuous one
    lnz(1) = 0._8
    if (any(sl_eu /= 0._8) .or. any(sl_ev /= 0._8) .or. any(sl_gd /= 0._8)) lnz(1) = 1._8
    call mpi_allreduce(lnz, gnz, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    sl_hotprev = (gnz(1) > 0.5_8)
    tref_set = .true.
    if (mynode == 0) write(*,'(1x,A,I0,A)') 'SL_ADV: SL state read from the initial file (record ', record,&
    &', exact restart)'
  end subroutine sl_rst_get

! ----------------------------------------------------------------------
  subroutine sl_box_hook(stage)
    ! (sl_box = 1) the box dump, called from main: 1 start of the step (u, v nstp: fields 1, 2);
    ! 2 after sl_ts_prep (the key's cz per interface dt pm pn |We + Wi| / min(Hz_k, Hz_k+1) of the corrector-stage
    ! omega: 12; Hz: 113); 3 before the corrector's solve (u, v nnew kept); 4 after it (u, v nnew before 30, 31
    ! and after 32, 33, as they are there (Hz-weighted); the correction after - before 52, 53); 5 after the
    ! solve (u, v nnew 34, 35); 6 after the second sl_cfallback (sl_wu, sl_wv 20, 21; sl_c2u, sl_c2v 22, 23; the
    ! stage-2 flags sl_cdeg 64; FlxU, FlxV 67, 68); 7 after sl_filter (u, v nnew 46, 47). No-op unless sl_box = 1.
    ! (dump only, fields >= 300) 1: T, S (nstp) 300, 301; 2: prsgrd's ru, rv (the pressure-gradient
    ! term, private scratch A3d 1, 2) 311, 312, We, Wi 313, 314, advb_slrt 315; 7: T, S (nnew) 320, 321; 8 (main, after
    ! pre_step3d): the predictor's u, v (nnew, m/s) 302, 303 and T, S (nnew) 304, 305; 9 (after set_HUV1 and the first
    ! sl_cfallback): the predictor-stage FlxU, FlxV 306, 307 and sl_wu, sl_wv 308, 309; 10 (after step3d_uv1, before
    ! visc3d): u, v (nnew, Hz-weighted) 316, 317 and ru, rv (pressure gradient + Coriolis + advection) 318, 319.
    ! (dump only) 2-D fields, one record each with levels 0..0 (bx2): 1 (start of the step):
    ! zeta(knew) (level n, the step's set_depth) 330 and DU_avg1, DV_avg1 336, 337; 10 (after step3d_uv1): rufrc,
    ! rvfrc (the 3-D forcing of the barotropic step) 331, 332; 6 (after step3d_uv2 and the second sl_cfallback):
    ! zeta(knew) (level n+1) 333 and DU_avg1, DV_avg1 (the barotropic step's transports) 334, 335.
    use dimensions, only: nz
    use param, only: lm, mm, itemp, isalt
    use scalars, only: iic, nstp, nnew, dt, knew
    use ocean_vars, only: u, v, hz, we, wi, flxu, flxv, zeta
    use coupling, only: rufrc, rvfrc, DU_avg1, DV_avg1
    use grid, only: pm, pn
    use tracers, only: t
    use private_scratch, only: a3d
    use imex_igw, only: advb_slrt
    integer(kind=4), intent(in) :: stage
    real(kind=8), allocatable :: a(:,:,:)
    integer(kind=4) :: i, j, k
    if (sl_box /= 1) return
    if (iic < sl_box_s0 .or. iic > sl_box_s1) return
    select case (stage)
    case (1)
      call bxw(1, u(:,:,:,nstp), 1, nz) ; call bxw(2, v(:,:,:,nstp), 1, nz)
      call bxw(300, t(:,:,:,nstp,itemp), 1, nz) ; call bxw(301, t(:,:,:,nstp,isalt), 1, nz)
      call bx2(330, zeta(:,:,knew)) ; call bx2(336, DU_avg1) ; call bx2(337, DV_avg1)
    case (8)
      call bxw(302, u(:,:,:,nnew), 1, nz) ; call bxw(303, v(:,:,:,nnew), 1, nz)
      call bxw(304, t(:,:,:,nnew,itemp), 1, nz) ; call bxw(305, t(:,:,:,nnew,isalt), 1, nz)
    case (9)
      call bxw(306, FlxU, 1, nz) ; call bxw(307, FlxV, 1, nz)
      call bxw(308, sl_wu, 1, nz) ; call bxw(309, sl_wv, 1, nz)
    case (10)
      call bxw(316, u(:,:,:,nnew), 1, nz) ; call bxw(317, v(:,:,:,nnew), 1, nz)
      call bxp(318, A3d(:,1)) ; call bxp(319, A3d(:,2))
      call bx2(331, rufrc) ; call bx2(332, rvfrc)
    case (2)
      call bxp(311, A3d(:,1)) ; call bxp(312, A3d(:,2))
      call bxw(313, We, 0, nz) ; call bxw(314, Wi, 0, nz)
      if (allocated(advb_slrt)) call bxw(315, advb_slrt, 1, nz)
      allocate(a(GLOBAL_2D_ARRAY,0:nz)) ; a = 0._8
      do k = 1, nz-1
        do j = 0, mm+1
          do i = 0, lm+1
            a(i,j,k) = dt*pm(i,j)*pn(i,j)*abs(We(i,j,k)+Wi(i,j,k))/min(Hz(i,j,k), Hz(i,j,k+1))
          end do
        end do
      end do
      call bxw(12, a, 0, nz) ; call bxw(113, Hz, 1, nz)
    case (3)
      if (.not. allocated(vs_bsu)) allocate(vs_bsu(GLOBAL_2D_ARRAY,nz), vs_bsv(GLOBAL_2D_ARRAY,nz))
      vs_bsu = u(:,:,:,nnew) ; vs_bsv = v(:,:,:,nnew)
    case (4)
      if (.not. allocated(vs_bsu)) return
      call bxw(30, vs_bsu, 1, nz) ; call bxw(31, vs_bsv, 1, nz)
      call bxw(32, u(:,:,:,nnew), 1, nz) ; call bxw(33, v(:,:,:,nnew), 1, nz)
      allocate(a(GLOBAL_2D_ARRAY,nz))
      a = u(:,:,:,nnew) - vs_bsu ; call bxw(52, a, 1, nz)
      a = v(:,:,:,nnew) - vs_bsv ; call bxw(53, a, 1, nz)
    case (5)
      call bxw(34, u(:,:,:,nnew), 1, nz) ; call bxw(35, v(:,:,:,nnew), 1, nz)
    case (6)
      call bxw(20, sl_wu, 1, nz) ; call bxw(21, sl_wv, 1, nz)
      call bxw(22, sl_c2u, 1, nz) ; call bxw(23, sl_c2v, 1, nz)
      if (allocated(sl_cdeg)) call bxw(64, sl_cdeg, 1, nz)
      call bxw(67, FlxU, 1, nz) ; call bxw(68, FlxV, 1, nz)
      call bx2(333, zeta(:,:,knew)) ; call bx2(334, DU_avg1) ; call bx2(335, DV_avg1)
    case (7)
      call bxw(46, u(:,:,:,nnew), 1, nz) ; call bxw(47, v(:,:,:,nnew), 1, nz)
      call bxw(320, t(:,:,:,nnew,itemp), 1, nz) ; call bxw(321, t(:,:,:,nnew,isalt), 1, nz)
    end select
  contains
    subroutine bxp(fid, q1)
      ! a private-scratch 3-D array (A3d column, laid out as PRIVATE_2D_SCRATCH_ARRAY x nz on this rank's
      ! single tile, as prsgrd and step3d_uv1 pass it) into the dump
      use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
      integer(kind=4), intent(in) :: fid
      real(kind=8), intent(in) :: q1(:)
      integer(kind=4), save :: tile = 0
# include "compute_tile_bounds.h"
      call bxp2(fid, q1, istr, iend, jstr, jend)
    end subroutine bxp
    subroutine bxp2(fid, q, istr, iend, jstr, jend)
      integer(kind=4), intent(in) :: fid, istr, iend, jstr, jend
      real(kind=8), intent(in) :: q(PRIVATE_2D_SCRATCH_ARRAY,nz)
      real(kind=8), allocatable :: b(:,:,:)
      allocate(b(GLOBAL_2D_ARRAY,nz)) ; b = 0._8
      b(istr-1:iend+1,jstr-1:jend+1,:) = q(istr-1:iend+1,jstr-1:jend+1,:)
      call bxw(fid, b, 1, nz)
    end subroutine bxp2
    subroutine bxw(fid, q, k0, k1)
      ! this rank's part of the box (local 0 / 1 .. lm+1, mm+1: the east and north faces too), levels
      ! max(k0, sl_box_k0) .. min(k1, sl_box_k1)
      use param, only: mynode, iSW_corn, jSW_corn
      integer(kind=4), intent(in) :: fid, k0, k1
      real(kind=8), intent(in) :: q(GLOBAL_2D_ARRAY,k0:k1)
      integer(kind=4) :: i0, i1, j0, j1, ka, kb
      character(len=32) :: fn
      i0 = max(sl_box_i-sl_box_hw-iSW_corn, merge(0, 1, iSW_corn == 0)) ; i1 = min(sl_box_i+sl_box_hw-iSW_corn, lm+1)
      j0 = max(sl_box_j-sl_box_hw-jSW_corn, merge(0, 1, jSW_corn == 0)) ; j1 = min(sl_box_j+sl_box_hw-jSW_corn, mm+1)
      ka = max(k0, sl_box_k0) ; kb = min(k1, sl_box_k1)
      if (i0 > i1 .or. j0 > j1 .or. ka > kb) return
      if (.not. vs_bxo) then
        write(fn,'(A,I4.4,A)') 'slbox_r', mynode, '.bin'
        open(newunit=vs_bxu, file=trim(fn), access='stream', form='unformatted', status='replace')
        vs_bxo = .true.
      end if
      write(vs_bxu) 7341, iic, fid, 1, i0+iSW_corn, i1+iSW_corn, j0+jSW_corn, j1+jSW_corn, ka, kb
      write(vs_bxu) q(i0:i1,j0:j1,ka:kb)
      flush(vs_bxu)
    end subroutine bxw
    subroutine bx2(fid, q)
      ! a 2-D field: this rank's part of the box as bxw's, one record with levels 0..0
      use param, only: mynode, iSW_corn, jSW_corn
      integer(kind=4), intent(in) :: fid
      real(kind=8), intent(in) :: q(GLOBAL_2D_ARRAY)
      integer(kind=4) :: i0, i1, j0, j1
      character(len=32) :: fn
      i0 = max(sl_box_i-sl_box_hw-iSW_corn, merge(0, 1, iSW_corn == 0)) ; i1 = min(sl_box_i+sl_box_hw-iSW_corn, lm+1)
      j0 = max(sl_box_j-sl_box_hw-jSW_corn, merge(0, 1, jSW_corn == 0)) ; j1 = min(sl_box_j+sl_box_hw-jSW_corn, mm+1)
      if (i0 > i1 .or. j0 > j1) return
      if (.not. vs_bxo) then
        write(fn,'(A,I4.4,A)') 'slbox_r', mynode, '.bin'
        open(newunit=vs_bxu, file=trim(fn), access='stream', form='unformatted', status='replace')
        vs_bxo = .true.
      end if
      write(vs_bxu) 7341, iic, fid, 1, i0+iSW_corn, i1+iSW_corn, j0+jSW_corn, j1+jSW_corn, 0, 0
      write(vs_bxu) q(i0:i1,j0:j1)
      flush(vs_bxu)
    end subroutine bx2
  end subroutine sl_box_hook

  subroutine sl_madv_stat(mx, cd, cn, hf, wu, fu, wd, fd, uref, unew, code, k)
    ! one row of an advective-form momentum tridiagonal into the SL_MADV statistics (called by
    ! pre_step3d and step3d_uv1 with sl_madv on and sl_diag > 0, after the back-substitution; reads only): wu, fu =
    ! WC, FC at the row's upper interface (0 at k = nz), wd, fd at its lower one (0 at k = 1), hf = Hz_f, E = wd - wu.
    ! mx(1) the largest Dm = E/hf, cd(1) its face code; cn the rows with |Dm| > 0.5; mx(2) the largest
    ! |E (uref - unew)|/hf [m/s] (the increment that is not in flux form), cd(2) its face code; mx(3) the largest
    ! |row sum/hf - 1| of the rows k >= 2, the row assembled as in the solve (diagonal hf + fd - min(wd, 0) + fu +
    ! max(wu, 0) + E, off-diagonals fu - min(wu, 0) and fd + max(wd, 0)), cd(3) that row's diagonal/hf
    real(kind=8), intent(inout) :: mx(3), cd(3), cn
    real(kind=8), intent(in) :: hf, wu, fu, wd, fd, uref, unew, code
    integer(kind=4), intent(in) :: k
    real(kind=8) :: e, d, dg, rs
    e = wd - wu
    d = e/hf
    if (d > mx(1)) then
      mx(1) = d ; cd(1) = code
    end if
    if (abs(d) > 0.5_8) cn = cn + 1._8
    d = abs(e*(uref - unew))/hf
    if (d > mx(2)) then
      mx(2) = d ; cd(2) = code
    end if
    if (k >= 2) then
      dg = hf + fd - min(wd, 0._8) + fu + max(wu, 0._8) + e
      rs = dg - (fu - min(wu, 0._8)) - (fd + max(wd, 0._8))
      d = abs(rs/hf - 1._8)
      if (d > mx(3)) then
        mx(3) = d ; cd(3) = dg/hf
      end if
    end if
  end subroutine sl_madv_stat

  subroutine sl_madv_line(stage, mx, cd, cn)
    ! the SL_MADV line of a stage (1 predictor, 2 corrector; rank 0; collective): step, stage,
    ! the largest Dm and its face code ((i*1000 + j)*100 + k global, +1e8 for a v face), the face-levels with
    ! |Dm| > 0.5, the largest |E (u_ref - u_new)|/Hz_f [m/s] and its face code, the largest |row sum/Hz_f - 1| of
    ! the rows k >= 2 and that row's diagonal/Hz_f (sl_madv_stat)
    use param, only: mynode, ocean_grid_comm
    use scalars, only: iic
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max, mpi_sum
    integer(kind=4), intent(in) :: stage
    real(kind=8), intent(in) :: mx(3), cd(3), cn
    real(kind=8) :: lcd(3), gmx(3), gcd(3), gcn
    integer(kind=4) :: i, ierr
    call mpi_allreduce(mx, gmx, 3, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    lcd = cd
    do i = 1, 3
      if (mx(i) < gmx(i)) lcd(i) = -huge(1._8)
    end do
    call mpi_allreduce(lcd, gcd, 3, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    call mpi_allreduce(cn, gcn, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    if (mynode == 0) write(*,'(1x,A,I8,I2,ES11.3,I11,I9,ES11.3,I11,2ES11.3)') 'SL_MADV', iic, stage, gmx(1),&
    &  nint(gcd(1)), nint(gcn), gmx(2), nint(gcd(2)), gmx(3), gcd(3)
  end subroutine sl_madv_line

  subroutine sl_filter
    ! (sl_filt = 1) main, at the end of the step: after step3d_t (T, S corrector) and t3dmix,
    ! before rho_eos(nnew). Two explicit passes of q <- q - Lk(Lk q) on u, v (nnew), T and S (nnew).
    ! Lw q = (1/V) sum over the 4 faces of c (q_nbr - q), c = w min(V_L, V_R), V the cell volume Hz/(pm pn)
    ! (u, v cells: as mvolu, mvolv) with the step's Hz (n+1), w SL's face weight of the step (T, S: sl_wu, sl_wv
    ! after both near-degenerate fallbacks; u, v: mwux .. mwvy), 0 on stock, land and physical-edge faces (so
    ! nothing crosses an open-boundary row). Flux form: sum of V q (T, S content) is kept to rounding. u, v then
    ! take minus their change's Hz-weighted column mean, so their depth integrals stay those of step3d_uv2 (the
    ! barotropic step's). After the passes u, v, T, S (nnew) are exchanged. No-op without a hot face.
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    implicit none
    integer(kind=4), save :: tile = 0
# include "compute_tile_bounds.h"
    if (sl_filt == 0 .or. .not. sl_anyhot) return
    call sl_filter_tile(istr, iend, jstr, jend)
  end subroutine sl_filter

  subroutine sl_filter_tile(istr, iend, jstr, jend)
    use dimensions, only: nz, inode, jnode
    use param, only: mynode, ocean_grid_comm, np_xi, np_eta, iSW_corn, jSW_corn, lm, mm, LLm, MMm
    use scalars, only: nnew, iic, dt
    use ocean_vars, only: u, v, hz
    use grid, only: pm, pn, rmask, umask, vmask
    use tracers, only: t, iTandS
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max, mpi_min, mpi_sum, mpi_wtime
    use timers, only: reg_tic, reg_toc, rg_sl_adv
    use timers, only: rg_sl_fl1, rg_sl_fl2, rg_sl_fl5
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    ! (diagnostic) ldt, imxt: this rank's largest |dT|, |dS| and their cells; own, gown: the rank that
    ! reports each of the three sites (u/v, T, S); gl: the sites' cells and front indicators; lpc, gpc: hot-cell counts
    ! (lgl, gl 14-15 and lpc, gpc 5-6: unused, 0)
    real(kind=8) :: ldt(2), own(3), gown(3), lgl(15), gl(15), gpc(6), lpc(6), gq
    integer(kind=4) :: imxt(3,2)
    ! conductances of the x- and y-faces and cell volumes of the three grids (rho, u, v); per field the
    ! filtered field's start copy and Lw q
    real(kind=8), allocatable, dimension(:,:,:), save :: cxr, cyr, vlr, cxu, cyu, vlu, cxv, cyv, vlv
    real(kind=8), allocatable, dimension(:,:,:,:), save :: fr, f0
    real(kind=8), allocatable, dimension(:,:,:), save :: fsh
    real(kind=8) :: t0, lmx(9), gmx(9), lsm(6), gsm(6), s, d, hzu
    ! kq: the coefficient of the update (1: the law's sqrt(k_f) sits in the conductances); lw4, gw4: largest k_f,
    ! faces with k_f > 0, faces at kmax, tracer faces counted (all grids)
    real(kind=8) :: kq, lw4(4), gw4(4)
    integer(kind=4) :: i, j, k, ip, nf, ierr, imx(3)
    integer(kind=4) :: kb0, kb1                 ! the band of the hot levels (the same on every rank)
    ! (sl_filt_fast = 1) ff_set: the levels whose conductances the last call made (the only ones to zero);
    ! kxr .. kyv: each face's sqrt(k_f), which depends on the grid only (uref dt / dx), made once;
    ! ff_none: law 2 and k_f = 0 on every face of every rank (the conductances are 0 whatever the weights: the filter
    ! cannot change anything); frow, nrow: per level and grid (1 rho, 2 u, 3 v) the rows with a cell that has a face
    ! with a conductance /= 0 (the passes' other rows keep their values exactly)
    logical, save :: ff_init = .false., ff_none = .false.
    logical, allocatable, dimension(:), save :: ff_set
    real(kind=8), allocatable, dimension(:,:), save :: kxr, kyr, kxu, kyu, kxv, kyv
    integer(kind=4), allocatable, dimension(:,:,:), save :: frow
    integer(kind=4), allocatable, dimension(:,:), save :: nrow
    logical :: fnone
# include "compute_auxiliary_bounds.h"
    ! the filter's own cost: no exchange before the passes, zeroing by level, law 2's sqrt(k_f) made once,
    ! no work when k_f = 0 on every face, the passes by rows, T, S exchanged over the band at the end
    if (.not. ff_init) call ff_setup
    fnone = ff_none
    if (fnone .and. .not. sl_dl(2)) return   ! nothing can change, and no line to print
    call reg_tic(rg_sl_adv)
    t0 = mpi_wtime()
    call reg_tic(rg_sl_fl1)             ! the blocks: setup, start, pass 1, pass 2, lines
    nf = 2 + iTandS                     ! u, v, the tracers; with sl_diag a uniform shadow field (last)
    if (sl_diag > 0) nf = nf + 1
    if (.not. allocated(cxr)) then
      allocate(cxr(GLOBAL_2D_ARRAY,nz), cyr(GLOBAL_2D_ARRAY,nz), vlr(GLOBAL_2D_ARRAY,nz))
      allocate(cxu(GLOBAL_2D_ARRAY,nz), cyu(GLOBAL_2D_ARRAY,nz), vlu(GLOBAL_2D_ARRAY,nz))
      allocate(cxv(GLOBAL_2D_ARRAY,nz), cyv(GLOBAL_2D_ARRAY,nz), vlv(GLOBAL_2D_ARRAY,nz))
      allocate(fr(GLOBAL_2D_ARRAY,nz,nf), f0(GLOBAL_2D_ARRAY,nz,nf))
      vlr = 1._8 ; vlu = 1._8 ; vlv = 1._8 ; fr = 0._8 ; f0 = 0._8
      if (sl_diag > 0) allocate(fsh(GLOBAL_2D_ARRAY,nz))
    end if
    do k = 1, nz                             ! only the levels the last call made (all at the first)
      if (.not. ff_set(k)) cycle
      cxr(:,:,k) = 0._8 ; cyr(:,:,k) = 0._8 ; cxu(:,:,k) = 0._8 ; cyu(:,:,k) = 0._8
      cxv(:,:,k) = 0._8 ; cyv(:,:,k) = 0._8
      ff_set(k) = .false.
    end do
    ! the update's coefficient: 1 (law 2's sqrt(k_f) sits in the conductances)
    kq = 1._8
    lw4 = 0._8
    if (sl_diag > 0) fsh = 1._8
    kb0 = nz ; kb1 = 1                          ! (sl_filter returns without a hot face)
    do k = 1, nz
      if (sl_levhot(k)) then
        kb0 = min(kb0, k) ; kb1 = max(kb1, k)
      end if
    end do
    ! volumes and conductances at the levels with a hot tracer face (anywhere); the momentum weights are this
    ! step's (sl_uv_prep_tile ran with sl_anyhot)
    do k = 1, nz
      if (.not. sl_levhot(k)) cycle
      do j = jstr-1, jend+1
        do i = istr-1, iend+1
          vlr(i,j,k) = Hz(i,j,k)/(pm(i,j)*pn(i,j))
        end do
      end do
      ! without a hot face on this rank or its 8 neighbours at level k (sl_lact) every conductance of
      ! the level here is 0 (they were zeroed above): the filter cannot act, so neither they nor the passes are made
      ! (vlr is still made: SL_FILT_DIAG's sums read it at every level)
      if (.not. sl_lact(k)) cycle
      ff_set(k) = .true.                       ! this level's conductances are made
      do j = jstr-1, jend+1
        do i = istrU-1, iend+1
          vlu(i,j,k) =0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))/(0.25_8*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j)))
        end do
      end do
      do j = jstrV-1, jend+1
        do i = istr-1, iend+1
          vlv(i,j,k) = 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))/(0.25_8*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1)))
        end do
      end do
      do j = jstr, jend
        do i = istr, iend+1
          cxr(i,j,k) = sl_wu(i,j,k)*umask(i,j)*min(vlr(i-1,j,k), vlr(i,j,k))
        end do
      end do
      do j = jstr, jend+1
        do i = istr, iend
          cyr(i,j,k) = sl_wv(i,j,k)*vmask(i,j)*min(vlr(i,j-1,k), vlr(i,j,k))
        end do
      end do
      if (sl_lact(k)) then                 ! (momentum weights are 0 elsewhere)
        do j = jstr, jend
          do i = istrU, iend+1
            cxu(i,j,k) = mwux(i,j,k)*min(vlu(i-1,j,k), vlu(i,j,k))
          end do
        end do
        do j = jstr, jend+1
          do i = istrU, iend
            cyu(i,j,k) = mwuy(i,j,k)*min(vlu(i,j-1,k), vlu(i,j,k))
          end do
        end do
        do j = jstrV, jend
          do i = istr, iend+1
            cxv(i,j,k) = mwvx(i,j,k)*min(vlv(i-1,j,k), vlv(i,j,k))
          end do
        end do
        do j = jstrV, jend+1
          do i = istr, iend
            cyv(i,j,k) = mwvy(i,j,k)*min(vlv(i,j-1,k), vlv(i,j,k))
          end do
        end do
      end if
      ! physical edges: closed (no filtering across the boundary rows)
      if (WESTERN_EDGE) then                   ! (the edge macros test ew_periodic, ns_periodic)
        cxr(istr,:,k) = 0._8 ; cxu(istrU,:,k) = 0._8 ; cxv(istr,:,k) = 0._8
      end if
      if (EASTERN_EDGE) then
        cxr(iend+1,:,k) = 0._8 ; cxu(iend+1,:,k) = 0._8 ; cxv(iend+1,:,k) = 0._8
      end if
      if (SOUTHERN_EDGE) then
        cyr(:,jstr,k) = 0._8 ; cyu(:,jstr,k) = 0._8 ; cyv(:,jstrV,k) = 0._8
      end if
      if (NORTHERN_EDGE) then
        cyr(:,jend+1,k) = 0._8 ; cyu(:,jend+1,k) = 0._8 ; cyv(:,jend+1,k) = 0._8
      end if
      ! every face's conductance times sqrt(k_f) (the same loop bounds as the conductances above)
      ! the faces' sqrt(k_f) made once (ff_setup: law 2 depends on the grid only)
      do j = jstr, jend
        do i = istr, iend+1
          cxr(i,j,k) = cxr(i,j,k)*kxr(i,j)
        end do
      end do
      do j = jstr, jend+1
        do i = istr, iend
          cyr(i,j,k) = cyr(i,j,k)*kyr(i,j)
        end do
      end do
      do j = jstr, jend
        do i = istrU, iend+1
          cxu(i,j,k) = cxu(i,j,k)*kxu(i,j)
        end do
      end do
      do j = jstr, jend+1
        do i = istrU, iend
          cyu(i,j,k) = cyu(i,j,k)*kyu(i,j)
        end do
      end do
      do j = jstrV, jend
        do i = istr, iend+1
          cxv(i,j,k) = cxv(i,j,k)*kxv(i,j)
        end do
      end do
      do j = jstrV, jend+1
        do i = istr, iend
          cyv(i,j,k) = cyv(i,j,k)*kyv(i,j)
        end do
      end do
      ! SL_FILT_LAW statistics on this rank's tracer faces with w > 0 (u-faces i <= iend, v-faces j <= jend)
      ! (from diagnostics level 2 on)
      if (sl_dl(2)) then
        do j = jstr, jend
          do i = istr, iend
            if (sl_wu(i,j,k)*umask(i,j) > 0._8) then
              d = kf(ccu(i,j,k)) ; lw4(1) = max(lw4(1), d) ; lw4(4) = lw4(4) + 1._8
              if (d > 0._8) lw4(2) = lw4(2) + 1._8
              if (d >= sl_filt_kmax) lw4(3) = lw4(3) + 1._8
            end if
            if (sl_wv(i,j,k)*vmask(i,j) > 0._8) then
              d = kf(ccv(i,j,k)) ; lw4(1) = max(lw4(1), d) ; lw4(4) = lw4(4) + 1._8
              if (d > 0._8) lw4(2) = lw4(2) + 1._8
              if (d >= sl_filt_kmax) lw4(3) = lw4(3) + 1._8
            end if
          end do
        end do
      end if
    end do
    if (.not. fnone) call ff_rows            ! the passes' rows
    call reg_toc(rg_sl_fl1)
    call reg_tic(rg_sl_fl2)
    ! no exchange here: u, v (nnew) come exchanged from step3d_uv2 and T, S (nnew) from t3dmix (or
    ! step3d_t), and nothing has changed them since
    ! start copies (their halos hold the neighbours' values, for the SL_FILT_AT front indicators; the filter reads
    ! f0 only in the interior)
    f0(:,:,:,1) = u(:,:,:,nnew) ; f0(:,:,:,2) = v(:,:,:,nnew)
    if (sl_dl(2)) then                       ! the tracers' copies feed only the lines (level 2)
      do ip = 1, iTandS
        f0(:,:,:,2+ip) = t(:,:,:,nnew,ip)
      end do
    end if
    if (sl_diag > 0) f0(:,:,:,nf) = fsh
    call reg_toc(rg_sl_fl2)
    do ip = 1, merge(0, 2, fnone)             ! no pass when nothing can change
      call reg_tic(rg_sl_fl2 + ip)            ! rows fl3 (pass 1), fl4 (pass 2)
      ! Lw q
      call lw(u(:,:,:,nnew), fr(:,:,:,1), cxu, cyu, vlu, umask, istrU, iend, jstr, jend, 2)
      call lw(v(:,:,:,nnew), fr(:,:,:,2), cxv, cyv, vlv, vmask, istr, iend, jstrV, jend, 3)
      do i = 1, iTandS
        call lw(t(:,:,:,nnew,i), fr(:,:,:,2+i), cxr, cyr, vlr, rmask, istr, iend, jstr, jend, 1)
      end do
      if (sl_diag > 0) call lw(fsh, fr(:,:,:,nf), cxr, cyr, vlr, rmask, istr, iend, jstr, jend, 1)
      ! Lw q is read only at the hot levels: its halos are exchanged over their band kb0..kb1 (all ranks
      ! hold the same sl_levhot)
      if (nf >= 4) then                      ! the first four fields in one exchange call
        call exchange_xxx(fr(:,:,kb0:kb1,1), fr(:,:,kb0:kb1,2), fr(:,:,kb0:kb1,3), fr(:,:,kb0:kb1,4))
        do i = 5, nf
          call exchange_xxx(fr(:,:,kb0:kb1,i))
        end do
      else
        call exchange_xxx(fr(:,:,kb0:kb1,1), fr(:,:,kb0:kb1,2))
        do i = 3, nf
          call exchange_xxx(fr(:,:,kb0:kb1,i))
        end do
      end if
      ! q - k Lw(Lw q)
      call upd(u(:,:,:,nnew), fr(:,:,:,1), cxu, cyu, vlu, umask, istrU, iend, jstr, jend, 2)
      call upd(v(:,:,:,nnew), fr(:,:,:,2), cxv, cyv, vlv, vmask, istr, iend, jstrV, jend, 3)
      do i = 1, iTandS
        call upd(t(:,:,:,nnew,i), fr(:,:,:,2+i), cxr, cyr, vlr, rmask, istr, iend, jstr, jend, 1)
      end do
      if (sl_diag > 0) call upd(fsh, fr(:,:,:,nf), cxr, cyr, vlr, rmask, istr, iend, jstr, jend, 1)
      if (ip == 1) then
        ! pass 1 changed u, v, T, S only at the hot levels: their halos are exchanged over the band
        ! (the other levels' halos are those of the full exchange before the passes, and unchanged)
        if (iTandS == 2) then                ! one exchange call
          call exchange_xxx(u(:,:,kb0:kb1,nnew), v(:,:,kb0:kb1,nnew), t(:,:,kb0:kb1,nnew,1), t(:,:,kb0:kb1,nnew,2))
        else
          call exchange_xxx(u(:,:,kb0:kb1,nnew), v(:,:,kb0:kb1,nnew))
          do i = 1, iTandS
            call exchange_xxx(t(:,:,kb0:kb1,nnew,i))
          end do
        end if
        if (sl_diag > 0) call exchange_xxx(fsh(:,:,kb0:kb1))
        call reg_toc(rg_sl_fl2 + ip)          ! the pass-1 row ends here (the cycle skips the loop's end)
        cycle
      end if
      if (ip == 2 .and. any(sl_lact)) then    ! (a rank without an active level changed nothing)
        ! u, v keep their depth integrals: minus the change's Hz-weighted column mean (columns without a
        ! change are left exactly as they are)
        do j = jstr, jend
          do i = istrU, iend
            s = 0._8 ; d = 0._8
            do k = 1, nz
              hzu = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))
              s = s + hzu*(u(i,j,k,nnew)-f0(i,j,k,1)) ; d = d + hzu
            end do
            if (s /= 0._8) u(i,j,:,nnew) = u(i,j,:,nnew) - s/d
          end do
        end do
        do j = jstrV, jend
          do i = istr, iend
            s = 0._8 ; d = 0._8
            do k = 1, nz
              hzu = 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
              s = s + hzu*(v(i,j,k,nnew)-f0(i,j,k,2)) ; d = d + hzu
            end do
            if (s /= 0._8) v(i,j,:,nnew) = v(i,j,:,nnew) - s/d
          end do
        end do
      end if
      if (iTandS == 2) then                  ! T, S changed only at the hot levels (u, v: the column means)
        call exchange_xxx(u(:,:,:,nnew), v(:,:,:,nnew), t(:,:,kb0:kb1,nnew,1), t(:,:,kb0:kb1,nnew,2))
      else
        call exchange_xxx(u(:,:,:,nnew), v(:,:,:,nnew))
        do i = 1, iTandS
          call exchange_xxx(t(:,:,:,nnew,i))
        end do
      end if
      if (sl_diag > 0) call exchange_xxx(fsh)
      call reg_toc(rg_sl_fl2 + ip)
    end do
    if (.not. sl_dl(2)) then                 ! the lines below and their work from level 2 on
      call reg_toc(rg_sl_adv)
      return
    end if
    call reg_tic(rg_sl_fl5)
    ! SL_FILT line (every step with a hot face): step, largest |change| of u, v [m/s], T, S, the largest
    ! remaining depth-integral change of u, v [m2/s], the filter's wall time on rank 0 [ms], the cell of the
    ! largest |change| of u or v (global i, j, k; written by the rank that holds it); with sl_diag: per tracer the
    ! content change sum V dq relative to sum V |dq| and to the content, and the uniform field's max |c - 1|
    lmx = 0._8 ; lsm = 0._8 ; imx = 0 ; ldt = 0._8 ; imxt = 0
    do k = 1, nz
      do j = jstr, jend
        do i = istrU, iend
          d = abs(u(i,j,k,nnew)-f0(i,j,k,1))
          lmx(1) = max(lmx(1), d)
          if (d > lmx(9)) then
            lmx(9) = d ; imx = [i, j, k]
          end if
        end do
      end do
      do j = jstrV, jend
        do i = istr, iend
          d = abs(v(i,j,k,nnew)-f0(i,j,k,2))
          lmx(2) = max(lmx(2), d)
          if (d > lmx(9)) then
            lmx(9) = d ; imx = [i, j, k]
          end if
        end do
      end do
      do j = jstr, jend
        do i = istr, iend
          if (rmask(i,j) < 0.5_8) cycle
          do ip = 1, min(2, iTandS)
            lmx(2+ip) = max(lmx(2+ip), abs(t(i,j,k,nnew,ip)-f0(i,j,k,2+ip)))
            d = abs(t(i,j,k,nnew,ip)-f0(i,j,k,2+ip))
            if (d > ldt(ip)) then
              ldt(ip) = d ; imxt(:,ip) = [i, j, k]
            end if
            lsm(3*ip-2) = lsm(3*ip-2) + vlr(i,j,k)*(t(i,j,k,nnew,ip)-f0(i,j,k,2+ip))
            lsm(3*ip-1) = lsm(3*ip-1) + vlr(i,j,k)*abs(t(i,j,k,nnew,ip)-f0(i,j,k,2+ip))
            lsm(3*ip) = lsm(3*ip) + vlr(i,j,k)*f0(i,j,k,2+ip)
          end do
          if (sl_diag > 0) lmx(7) = max(lmx(7), abs(fsh(i,j,k)-1._8))
        end do
      end do
    end do
    do j = jstr, jend
      do i = istrU, iend
        s = 0._8
        do k = 1, nz
          s = s + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*(u(i,j,k,nnew)-f0(i,j,k,1))
        end do
        lmx(5) = max(lmx(5), abs(s))
      end do
    end do
    do j = jstrV, jend
      do i = istr, iend
        s = 0._8
        do k = 1, nz
          s = s + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*(v(i,j,k,nnew)-f0(i,j,k,2))
        end do
        lmx(6) = max(lmx(6), abs(s))
      end do
    end do
    call mpi_allreduce(lmx, gmx, 9, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    call mpi_allreduce(lsm, gsm, 6, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    t0 = 1.e3_8*(mpi_wtime() - t0)
    if (mynode == 0) write(*,'(1x,A,I8,6ES11.3,F9.2)') 'SL_FILT', iic, gmx(1:6), t0
    ! SL_FILT_LAW: step, the largest k_f of the hot tracer faces, the percentage of them with k_f > 0 and
    ! at sl_filt_kmax, their number
    call mpi_allreduce(lw4(1), gw4(1), 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    call mpi_allreduce(lw4(2:4), gw4(2:4), 3, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    if (mynode == 0) write(*,'(1x,A,I8,ES11.3,2F9.4,I10)') 'SL_FILT_LAW', iic, gw4(1),&
    &  100._8*gw4(2)/max(gw4(4), 1._8), 100._8*gw4(3)/max(gw4(4), 1._8), nint(gw4(4))
    ! SL_FILT_AT, written by rank 0 (after the filter's timing, so SL_FILT's ms is F's own time):
    ! the cell (global i, j, k) of the largest |du| or |dv|; for T and S the size and cell of the largest |dT|, |dS|
    ! and two indicators of the pre-filter field there, at that level:
    !   grad: |grad q| (centred: the mean of the two wet faces' differences times pm, pn, per direction) [per km];
    !   pct:  the percentage of the hot cells (wet cells at a hot level with a face c > 0, all ranks) whose |grad q| is
    !         below the site's: near 100 = the site is on one of the sharpest fronts F touches;
    !   rough: |q - mean of the wet 4 neighbours| / (max - min over the cell and those neighbours), 0..1: about 1 at
    !         a 2-cell (checkerboard) extremum, at most 0.5 on a resolved front, 0 on a linear ramp.
    ! nhot: the number of hot cells. Ties: the lowest rank holding the maximum reports it.
    own = huge(1._8)
    if (gmx(9) > 0._8 .and. lmx(9) >= gmx(9)) own(1) = real(mynode, 8)
    do ip = 1, min(2, iTandS)
      if (gmx(2+ip) > 0._8 .and. ldt(ip) >= gmx(2+ip)) own(1+ip) = real(mynode, 8)
    end do
    call mpi_allreduce(own, gown, 3, mpi_double_precision, mpi_min, ocean_grid_comm, ierr)
    lgl = 0._8
    if (gown(1) == real(mynode, 8)) lgl(1:3) = real([imx(1)+iSW_corn, imx(2)+jSW_corn, imx(3)], 8)
    do ip = 1, min(2, iTandS)
      if (gown(1+ip) == real(mynode, 8)) then
        i = imxt(1,ip) ; j = imxt(2,ip) ; k = imxt(3,ip)
        lgl(5*ip-1:5*ip+1) = real([i+iSW_corn, j+jSW_corn, k], 8)
        lgl(5*ip+2) = gradq(f0(:,:,:,2+ip), i, j, k)
        lgl(5*ip+3) = roughq(f0(:,:,:,2+ip), i, j, k)
      end if
    end do
    call mpi_allreduce(lgl, gl, 15, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    ! hot cells, and those whose |grad T| (|grad S|) is below the T (S) site's
    lpc = 0._8
    do k = 1, nz
      if (.not. sl_levhot(k)) cycle
      do j = jstr, jend
        do i = istr, iend
          if (rmask(i,j) < 0.5_8) cycle
          if (cxr(i,j,k) + cxr(i+1,j,k) + cyr(i,j,k) + cyr(i,j+1,k) <= 0._8) cycle
          lpc(1) = lpc(1) + 1._8
          do ip = 1, min(2, iTandS)
            gq = gradq(f0(:,:,:,2+ip), i, j, k)
            if (gq < gl(5*ip+2)) lpc(2*ip) = lpc(2*ip) + 1._8
          end do
        end do
      end do
    end do
    call mpi_allreduce(lpc, gpc, 6, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    if (mynode == 0 .and. maxval(gmx([3, 4, 9])) > 0._8) write(*,&
    &  '(1x,A,I8,A,3I5,2(A,ES10.3,A,3I5,A,ES10.3,A,F6.2,A,F5.3),A,I9)')&
    &  'SL_FILT_AT', iic, ' largest |du|, |dv| at (i,j,k)', nint(gl(1:3)),&
    &  ' |dT|', gmx(3), ' at', nint(gl(4:6)), ' gradT/km', 1.e3_8*gl(7), ' pct', 100._8*gpc(2)/max(gpc(1), 1._8),&
    &  ' rough', gl(8),&
    &  ' |dS|', gmx(4), ' at', nint(gl(9:11)), ' gradS/km', 1.e3_8*gl(12), ' pct', 100._8*gpc(4)/max(gpc(1), 1._8),&
    &  ' rough', gl(13), ' nhot', nint(gpc(1))
    if (sl_diag > 0 .and. mynode == 0) write(*,'(1x,A,I8,5ES11.3)') 'SL_FILT_DIAG', iic,&
    &  gsm(1)/max(gsm(2),1.e-300_8), gsm(1)/gsm(3), gsm(4)/max(gsm(5),1.e-300_8), gsm(4)/gsm(6), gmx(7)
    call reg_toc(rg_sl_fl5)
    call reg_toc(rg_sl_adv)
  contains
    real(kind=8) function kf(c)
      ! the law's per-face coefficient at swept Courant number c
      real(kind=8), intent(in) :: c
      kf = min(sl_filt_kmax, sl_filt_beta*max(0._8, c - sl_filt_cstar))
    end function kf
    real(kind=8) function ccu(ii, jj, kk)
      ! the law's Courant number of tracer u-face (ii, jj, kk): uref dt pm_u (law 2; kk not used)
      integer(kind=4), intent(in) :: ii, jj, kk
      ccu = sl_filt_uref*dt*0.5_8*(pm(ii,jj)+pm(ii-1,jj))
    end function ccu
    real(kind=8) function ccv(ii, jj, kk)
      ! the same for tracer v-face (ii, jj, kk): uref dt pn_v (law 2; kk not used)
      integer(kind=4), intent(in) :: ii, jj, kk
      ccv = sl_filt_uref*dt*0.5_8*(pn(ii,jj)+pn(ii,jj-1))
    end function ccv
    real(kind=8) function gradq(q, ii, jj, kk)
      ! |grad q| at rho cell (ii, jj, kk): per direction the mean of the wet faces' differences times
      ! pm (pn); 0 without a wet face
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: q
      integer(kind=4), intent(in) :: ii, jj, kk
      real(kind=8) :: gx, gy, nx, ny
      gx = umask(ii,jj)*(q(ii,jj,kk)-q(ii-1,jj,kk))*0.5_8*(pm(ii,jj)+pm(ii-1,jj))&
      &  + umask(ii+1,jj)*(q(ii+1,jj,kk)-q(ii,jj,kk))*0.5_8*(pm(ii+1,jj)+pm(ii,jj))
      gy = vmask(ii,jj)*(q(ii,jj,kk)-q(ii,jj-1,kk))*0.5_8*(pn(ii,jj)+pn(ii,jj-1))&
      &  + vmask(ii,jj+1)*(q(ii,jj+1,kk)-q(ii,jj,kk))*0.5_8*(pn(ii,jj+1)+pn(ii,jj))
      nx = max(umask(ii,jj) + umask(ii+1,jj), 1._8) ; ny = max(vmask(ii,jj) + vmask(ii,jj+1), 1._8)
      gradq = sqrt((gx/nx)**2 + (gy/ny)**2)
    end function gradq
    real(kind=8) function roughq(q, ii, jj, kk)
      ! |q - mean of the wet 4 neighbours| / (max - min over the cell and those neighbours); 0 if flat
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: q
      integer(kind=4), intent(in) :: ii, jj, kk
      real(kind=8) :: sm, nw, qmx, qmn
      integer(kind=4) :: m, di(4), dj(4)
      di = [1, -1, 0, 0] ; dj = [0, 0, 1, -1]
      sm = 0._8 ; nw = 0._8 ; qmx = q(ii,jj,kk) ; qmn = q(ii,jj,kk)
      do m = 1, 4
        if (rmask(ii+di(m),jj+dj(m)) < 0.5_8) cycle
        sm = sm + q(ii+di(m),jj+dj(m),kk) ; nw = nw + 1._8
        qmx = max(qmx, q(ii+di(m),jj+dj(m),kk)) ; qmn = min(qmn, q(ii+di(m),jj+dj(m),kk))
      end do
      roughq = 0._8
      if (nw > 0._8 .and. qmx > qmn) roughq = abs(q(ii,jj,kk) - sm/nw)/(qmx - qmn)
    end function roughq
    subroutine lw(q, r, cx, cy, vl, mk, i0, i1, j0, j1, g)
      ! r = Lw q on cells i0..i1 x j0..j1 at the hot levels (0 elsewhere) (the levels active here,
      ! sl_lact; at the others every conductance is 0 and r is not read). (sl_filt_fast = 1) only the rows
      ! frow(:,kk,g) of grid g: in the other rows every face of every cell has conductance 0, so r there is read
      ! only times 0 (by upd, as the halo of a neighbour's) and keeps its old value
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: q, cx, cy, vl
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: r
      real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in) :: mk
      integer(kind=4), intent(in) :: i0, i1, j0, j1, g
      integer(kind=4) :: ii, jj, kk, n
      do kk = 1, nz
        if (.not. sl_lact(kk)) then
          r(i0:i1,j0:j1,kk) = 0._8
          cycle
        end if
        do n = 1, nrow(kk,g)
          jj = frow(n,kk,g)
          do ii = i0, i1
            r(ii,jj,kk) = mk(ii,jj)*(cx(ii+1,jj,kk)*(q(ii+1,jj,kk)-q(ii,jj,kk)) - cx(ii,jj,kk)*(q(ii,jj,kk)&
            &           - q(ii-1,jj,kk)) + cy(ii,jj+1,kk)*(q(ii,jj+1,kk)-q(ii,jj,kk)) - cy(ii,jj,kk)*(q(ii,jj,kk)&
            &           - q(ii,jj-1,kk)))/vl(ii,jj,kk)
          end do
        end do
      end do
    end subroutine lw
    subroutine upd(q, r, cx, cy, vl, mk, i0, i1, j0, j1, g)
      ! q <- q - kq Lw r on cells i0..i1 x j0..j1 at the hot levels (kq = 1: sqrt(k_f) sits in the conductances)
      ! (at the levels active here, sl_lact; elsewhere every conductance is 0 and q stays as it is).
      ! (sl_filt_fast = 1) only the rows frow(:,kk,g) of grid g (q stays as it is in the others)
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: q
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: r, cx, cy, vl
      real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in) :: mk
      integer(kind=4), intent(in) :: i0, i1, j0, j1, g
      integer(kind=4) :: ii, jj, kk, n
      do kk = 1, nz
        if (.not. sl_lact(kk)) cycle
        do n = 1, nrow(kk,g)
          jj = frow(n,kk,g)
          do ii = i0, i1
            q(ii,jj,kk) = q(ii,jj,kk) - kq*mk(ii,jj)*(cx(ii+1,jj,kk)*(r(ii+1,jj,kk)-r(ii,jj,kk))&
            &           - cx(ii,jj,kk)*(r(ii,jj,kk)-r(ii-1,jj,kk)) + cy(ii,jj+1,kk)*(r(ii,jj+1,kk)-r(ii,jj,kk))&
            &           - cy(ii,jj,kk)*(r(ii,jj,kk)-r(ii,jj-1,kk)))/vl(ii,jj,kk)
          end do
        end do
      end do
    end subroutine upd
    subroutine ff_setup
      ! (sl_filt_fast = 1) once, at the first call: the level flags (all levels zeroed at this call, as the
      ! code without the key); every face's sqrt(k_f) on the multiply loops' ranges (k_f of the grid alone: ccu,
      ! ccv ignore the level) and whether any face of any rank has k_f > 0 (one MAX reduction; all ranks call
      ! sl_filter_tile together, sl_anyhot being global)
      real(kind=8) :: lk(1), gk(1)
      integer(kind=4) :: ii, jj
      ff_init = .true.
      allocate(ff_set(nz)) ; ff_set = .true.
      ff_none = .false.
      allocate(kxr(GLOBAL_2D_ARRAY), kyr(GLOBAL_2D_ARRAY), kxu(GLOBAL_2D_ARRAY), kyu(GLOBAL_2D_ARRAY),&
      &        kxv(GLOBAL_2D_ARRAY), kyv(GLOBAL_2D_ARRAY))
      kxr = 0._8 ; kyr = 0._8 ; kxu = 0._8 ; kyu = 0._8 ; kxv = 0._8 ; kyv = 0._8
      do jj = jstr, jend
        do ii = istr, iend+1
          kxr(ii,jj) = sqrt(kf(ccu(ii,jj,1)))
        end do
      end do
      do jj = jstr, jend+1
        do ii = istr, iend
          kyr(ii,jj) = sqrt(kf(ccv(ii,jj,1)))
        end do
      end do
      do jj = jstr, jend
        do ii = istrU, iend+1
          kxu(ii,jj) = sqrt(kf(max(ccu(ii-1,jj,1), ccu(ii,jj,1))))
        end do
      end do
      do jj = jstr, jend+1
        do ii = istrU, iend
          kyu(ii,jj) = sqrt(kf(max(ccv(ii-1,jj,1), ccv(ii,jj,1))))
        end do
      end do
      do jj = jstrV, jend
        do ii = istr, iend+1
          kxv(ii,jj) = sqrt(kf(max(ccu(ii,jj-1,1), ccu(ii,jj,1))))
        end do
      end do
      do jj = jstrV, jend+1
        do ii = istr, iend
          kyv(ii,jj) = sqrt(kf(max(ccv(ii,jj-1,1), ccv(ii,jj,1))))
        end do
      end do
      lk(1) = max(maxval(kxr), maxval(kyr), maxval(kxu), maxval(kyu), maxval(kxv), maxval(kyv))
      call mpi_allreduce(lk, gk, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
      ff_none = .not. (gk(1) > 0._8)
      if (mynode == 0) write(*,'(1x,A,ES11.3,A,L2)') 'SL_ADV: filter: largest sqrt(k_f) of the faces',&
      &  gk(1), '; the filter cannot act (k_f = 0 on every face):', ff_none
    end subroutine ff_setup
    subroutine ff_rows
      ! (sl_filt_fast = 1) per active level and grid the rows j0..j1 with a cell that has a face with a
      ! conductance /= 0 (x-faces i0..i1+1 of the row, y-faces i0..i1 of rows j and j+1), as the passes' loops read
      ! them; the passes then sweep only these rows
      integer(kind=4) :: jj, kk, nr0
      if (.not. allocated(frow)) then
        nr0 = jend - jstr + 2
        allocate(frow(nr0,nz,3), nrow(nz,3)) ; frow = 0 ; nrow = 0
      end if
      nrow = 0
      do kk = 1, nz
        if (.not. sl_lact(kk)) cycle
        do jj = jstr, jend
          if (any(cxr(istr:iend+1,jj,kk) /= 0._8) .or. any(cyr(istr:iend,jj,kk) /= 0._8) .or.&
          &   any(cyr(istr:iend,jj+1,kk) /= 0._8)) then
            nrow(kk,1) = nrow(kk,1) + 1 ; frow(nrow(kk,1),kk,1) = jj
          end if
          if (any(cxu(istrU:iend+1,jj,kk) /= 0._8) .or. any(cyu(istrU:iend,jj,kk) /= 0._8) .or.&
          &   any(cyu(istrU:iend,jj+1,kk) /= 0._8)) then
            nrow(kk,2) = nrow(kk,2) + 1 ; frow(nrow(kk,2),kk,2) = jj
          end if
        end do
        do jj = jstrV, jend
          if (any(cxv(istr:iend+1,jj,kk) /= 0._8) .or. any(cyv(istr:iend,jj,kk) /= 0._8) .or.&
          &   any(cyv(istr:iend,jj+1,kk) /= 0._8)) then
            nrow(kk,3) = nrow(kk,3) + 1 ; frow(nrow(kk,3),kk,3) = jj
          end if
        end do
      end do
    end subroutine ff_rows
  end subroutine sl_filter_tile

end module sl_adv_mod
