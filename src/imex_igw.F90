module imex_igw
  !-----------------------------------------------------------------------
  !     MODULE: imex_igw
  !
  !     DESCRIPTION:
  !     Implicit-explicit (IMEX) treatment of the internal-wave terms in
  !     the LF-AM3 baroclinic step (imex_igw = .true. in IMEX_IGW_SETTINGS): the baroclinic
  !     pressure gradient (PG) and the buoyancy response to the transport
  !     divergence get implicit weights in both stages, through one
  !     elliptic solve after each explicit stage.
  !
  !     This module owns everything the scheme adds:
  !     - the namelist group IMEX_IGW_SETTINGS and its constraint checks;
  !     - the weights derived from it (first step of a run and regular
  !       steps), which the consumers read but never branch on;
  !     - the stored PG at levels n-1, n and * (Hz-weighted, as prsgrd's
  !       ru, rv) and the velocity at level n-1;
  !     - the explicit PG combination (called at the end of prsgrd_tile),
  !       the predictor tracer transport (called by pre_step3d), and the
  !       end-of-step level shift (called by roms_step).
  !     With imex_igw = .false. the module only reads the namelist group
  !     (required in every namelist); nothing is allocated.
  !
  !     Time levels: n current, * predicted (u,v slot 3 after
  !     pre_step3d), n+1 new. Weights:
  !       predictor PG        (theta_p+phi) pg_n + (1-theta_p-phi) pg_nm1
  !       predictor transport Hz^n (theta_p u* + phi u^n + (1-theta_p-phi) u^n-1)
  !       corrector PG        (theta_c+mu) pg_* + nu pg_n + rho pg_nm1
  !       corrector transport mu Flx* + DC (theta_c u^n+1 + nu u^n + rho u^n-1)
  !
  !     STATUS: Both stages solve for the implicit correction
  !     (imex_solve_stage) and correct the momentum; imex_solver_enabled =
  !     .false. leaves the explicit weighted combination (tests). The solve
  !     is for the displacement eta = db/N2 ('adjoint' force mode; the
  !     'gradient' mode, a pressure problem, was removed) with
  !     the operator N2 + c D_b D_b^T of the model's buoyancy response D_b
  !     (C2 face values of a reference buoyancy b_ref) and corrects
  !     with -D_b^T. Startup test: imex_selftest = 1, the elliptic solver
  !     (imex_selftest_adj: D against -W_true with its classification, the
  !     linear-b identity, the pair, symmetry, the exact diagonal and a
  !     manufactured solve).
  !
  !     RIGHT-HAND SIDE (in the buoyancy form, wave-linearized, with
  !     the LF-AM3 memory term):
  !       predictor  r0* = dtau R(Flx_pred_expl) - cf_bak dbw
  !       corrector  r0  = dt R(Flx_corr_expl)   - db*
  !     R(Flx) = N2 D(Flx) is the model's linearized buoyancy response to a
  !     projected transport; db* is the predictor's solution (the linearized
  !     b* - b^n) and dbw = db* + db of the previous step (b^n - b^n-1). The
  !     tracer predictor carries the memory cf_bak (t^n-1 - t^n); only the wave
  !     (linearized) part enters r0, the rest of the physics stays explicit.
  !
  !     ELLIPTIC OPERATOR: (I + c2 N2 D D^T) db = r0, c2 = (theta_stage
  !     dt_stage)^2, solved as M eta = r0/N2 (M = 1/N2 + c2 D D^T) by a
  !     Jacobi-preconditioned CG in the volume-weighted inner product on fields
  !     with zero Hz-weighted column mean (baroclinic, rigid lid: the
  !     correction's depth mean is removed); the correction is
  !     du = -theta dt_stage D^T db.
  !
  !     REFERENCE BUOYANCY (b_ref): the adjoint force -D^T db
  !     equals the linearized pressure gradient only when the operator's
  !     background buoyancy depends on z alone; with horizontal background
  !     gradients where N2 is small, D^T carries a part ~ grad_h b x db/N2
  !     that is not a pressure gradient (it made the correction blow up in
  !     mixed layers and at fronts on realistic domains). So D, D^T, n2c
  !     and the diagonal are built from a reference b_ref (imex_bref_build:
  !     a column sort to a stable profile, smoothing along geopotentials,
  !     an N2 floor imex_n2_ref) whose horizontal gradients on geopotentials
  !     are those of a smooth stratification only. The stage transports are
  !     the actual ones; fronts and mixed layers stay with the explicit
  !     tracer step.
  !     The smoothing's neighbour test (does the neighbour column span the
  !     cell's z_r?) is made with the tolerance imex_bref_ztol (a module
  !     parameter, 1e-8) relative to the cell's thickness Hz: a neighbour
  !     whose top or bottom z_r lies within imex_bref_ztol Hz of the cell's
  !     z_r is taken (its b linearly extrapolated over that distance).
  !     Without it, columns of equal geometry (flat bottom, the far field of
  !     a seamount) decided the test on the last bit of z_r, so builds and
  !     the GPU port took different neighbour sets at the top and bottom
  !     levels (b_ref differences up to 1e-6 relative from 1-ulp inputs).
  !
  !     OPEN BOUNDARY (imex_obc_mode): 'fixed' the open faces are out of
  !     D, D^T and carry the OBC's explicit value in the stage rhs; 'modal'
  !     the characteristic condition on the vertical modes of the operator's
  !     L_z, implicit in the stage solves (section 'modal', obm_*); 'auto'
  !     (default) selects 'modal' where it is supported, else 'fixed'.
  !
  !     DOCS PAGE: docs/model_settings/implicit_internal_waves.md
  !     (settings, time step, open boundaries, restarts, limitations).
  !-----------------------------------------------------------------------
#include "set_global_definitions.h"

  use open_boundary_mod, only: obc_west, obc_east, obc_south, obc_north, any_open_side,&
  &  use_m3_boundary_data, use_t_boundary_data, ew_periodic, ns_periodic
  use numerics_settings_mod, only: upstream_ts_land_curv
  implicit none
  private

  public :: read_nml_imex_igw     ! in every run: the group and its key imex_igw are required

  ! The switch imex_igw of IMEX_IGW_SETTINGS (a module variable cannot share the module's name):
  ! .true. the IMEX step, .false. the stock baroclinic step
  logical, public, protected :: imex_on = .false.

  character(len=8) :: module_name = "imex_igw"

  public :: init_arrays_imex_igw
  public :: imex_begin_step
  public :: imex_pg_store_combine
  public :: imex_solve_stage
  public :: imex_predictor_transport
  public :: imex_shift_levels
  public :: imex_rst_def, imex_rst_wrt, imex_rst_wrt_scal, imex_rst_get
  public :: imex_obc_faces
  public :: imex_nbref
  public :: imex_fd_keep, imex_bt_feed, imex_fd_back   ! (SL_FD12, tree fd12) imex_corr_bt = 3 (main)
  public :: imex_pg_nm1_add

  ! SL_ADV (sl_adv_mod, sl_x_prep): with advb_sl, imex_advb_rhs adds advb_slrt to the advective
  ! buoyancy rate of every cell: the change of the corrector's explicit advective rate of b* that the
  ! swept-volume fluxes make (hot faces, hot columns and the carried increment), so that X is the
  ! estimate of the swept step's change. Interior cells; zero elsewhere.
  logical, public :: advb_sl = .false.
  real(kind=8), allocatable, dimension(:,:,:), public :: advb_slrt

  ! Stage identifiers passed by the consumers
  integer(kind=4), parameter, public :: imex_stage_pred = 1  ! prsgrd at n, pre_step3d
  integer(kind=4), parameter, public :: imex_stage_corr = 2  ! prsgrd at *, step3d_uv1

  ! Namelist IMEX_IGW_SETTINGS, required in every namelist. Its logical key imex_igw (required, no
  ! default) says whether the run takes the IMEX step (imex_on). It is a local of read_nml_imex_igw,
  ! which also holds the namelist statement, since a module variable cannot share the module's name.
  ! With imex_igw = .false. the other keys are read (and ignored, with a note), so that a full group
  ! runs either way. src/namelist.nml lists the keys a user sets (imex_verbose,
  ! imex_bref_hours, imex_rst_state, imex_obc_mode, imex_obc_tref); the others are solver and
  ! development settings. Defaults: weight set B, the tested solver configuration
  real(kind=8)    :: imex_theta_p = 0.5_8        ! implicit PG weight, predictor
  real(kind=8)    :: imex_phi = 0.25_8           ! weight of level n, predictor
  real(kind=8)    :: imex_theta_c = 0.6_8        ! implicit PG weight, corrector
  real(kind=8)    :: imex_mu = 0._8              ! weight of level *, corrector
  real(kind=8)    :: imex_nu = 0.3_8             ! weight of level n, corrector
  real(kind=8)    :: imex_rho = 0.1_8            ! weight of level n-1, corrector
  real(kind=8)    :: imex_am3_crv = 1._8/6._8    ! LF-AM3 curvature (= 2 gamma)
  real(kind=8)    :: imex_tol_pred = 1.e-2_8     ! relative PCG tolerance, predictor
  real(kind=8)    :: imex_tol_corr = 1.e-3_8     ! relative PCG tolerance, corrector
  integer(kind=4) :: imex_maxit = 200            ! PCG iteration cap
  integer(kind=4) :: imex_verbose = 0            ! 0 quiet, 1 solver statistics, 2 + true residual
                                                 ! (IMEX_PCHK), residual history (IMEX_RH) and max |dp|;
                                                 ! 0, 1 and 2 give the same results
  ! imex_diag_level: one diagnostics level for IMEX, SL and the implicit free surface; when set
  ! (0-3) it takes over imex_verbose, sl_diag and fs_verbose:
  !   0  no per-step line from the three modules and no work that only feeds one (SL's shadow tracer, the filter's
  !      statistics, the line-only reductions); kept: the guards and their lines (sl_cmax, SL_MSUB_*, the unconverged
  !      count), the end-of-run totals and the timer tables;
  !   1  at the step line's cadence SL (hot faces, sub-passes), SL_TRC, 'IMEX it' (iterations, unconverged),
  !      IMEX_BREF_E and FS_SOLVE;
  !   2  every line of imex_verbose = 1, sl_diag = 1, fs_verbose = 1;
  !   3  2 with imex_verbose = 2 and fs_verbose = 2.
  ! Every level gives the same results. -1 (default): not set; imex_verbose, sl_diag and fs_verbose act as before.
  ! imex_dlev is the level in effect (2 when the key is not set: the lines without a switch print as before)
  integer(kind=4), public, protected :: imex_diag_level = -1
  integer(kind=4) :: imex_dlev = 2
  integer(kind=4) :: imex_selftest = 0           ! startup test: 0 none, 1 elliptic solver
  logical, public, protected :: imex_solver_enabled = .true.  ! .false.: skip the elliptic solves (tests)
  logical         :: imex_allow_explicit = .false.  ! tests only: allow theta_p, theta_c < 0.5
  real(kind=8), parameter :: imex_bref_ztol = 1.e-8_8  ! 'ref' smoothing: a neighbour column is taken if
                                                 ! it spans the cell's z_r to within imex_bref_ztol Hz
                                                 ! (robust to rounding of z_r; see the header)
  real(kind=8)    :: imex_bref_hours = 24._8     ! the b_ref cadence in model
                                                 ! hours; b_ref (the reference stratification) is rebuilt
                                                 ! then, and with it the operator, its preconditioner and the
                                                 ! 'modal' boundary modes. 24 from the stage 4(b) tests (no
                                                 ! change in stability or accuracy against 6 on Pac, N1, N3,
                                                 ! sargasso; ~3 % per model day saved on Pac at 1800 s);
                                                 ! 12 is the cautious alternative (was 6; 1: the cadence
                                                 ! before the setup lag). It is the longest age of b_ref:
                                                 ! imex_bref_trigger rebuilds it earlier where it goes stale
  real(kind=8)    :: imex_bref_trigger = 0.646_8 ! b_ref also rebuilt on demand (0: never; imex_bref_exposure): at
                                                 ! the next step when the exposure E of some column exceeds this and
                                                 ! b_ref is at least imex_bref_minhours old. Between rebuilds the
                                                 ! corrector carries the stratification that b_ref no longer holds,
                                                 ! N2act - N2raw (N2 of b* and of b_ref), explicitly (in X with
                                                 ! imex_corr_adv = 1, else in the explicit buoyancy), against the
                                                 ! operator's N2op; under a deepening mixed layer this residual grows,
                                                 ! and past a threshold a grid-scale mode of the stiff internal waves
                                                 ! grows at long steps (column models of a Gulf of Mexico nest at 1350
                                                 ! s: from e 0.21-0.27). Per column and WKB mode m = 1..3 of N2op,
                                                 ! e_m = [sum (N2act - N2raw) w_m^2 Hz/sum N2op w_m^2 Hz] W^2/(W^2 + 2),
                                                 ! W = c_m dt sqrt(4 pm^2 + 4 pn^2) (the (pi, pi) wave; columns
                                                 ! within two cells of an open edge left out), and
                                                 ! E = max_m e_m/x_inf, x_inf the stiff-mode threshold of the residual
                                                 ! (r - 1 at which the one-mode model of the step goes unstable,
                                                 ! W -> infinity) for the weights in effect and imex_corr_adv
                                                 ! (bre_xinf: 0.3096 for set B, 0.2695 with theta_c 0.7, 1/(2
                                                 ! theta_c) without imex_corr_adv), so that one value serves any
                                                 ! weights. 0.646 is e = 0.200 for set B: 6 demands in 7 days on that
                                                 ! nest at 600 s, at b_ref ages of 6-10 h; none on a Hawaii nest at
                                                 ! 900 s, whose internal tide reaches E 0.43. E is computed every
                                                 ! step and printed (IMEX_BREF_E lines) also with 0
  integer(kind=4) :: imex_setup_lag = 1          ! operator coefficients: 1 rebuilt with b_ref only: the
                                                 ! operator, its Jacobi diagonal and the PCG inner products
                                                 ! are those of the rebuild step (Hz and its face sums
                                                 ! frozen there, hz_op); the rhs projection and the
                                                 ! correction use the current Hz; 0 rebuilt every step
                                                 ! (from b_ref, Hz, z_r). 1 falls back to 0 (printed) where
                                                 ! it is not supported (see check_settings)
  real(kind=8)    :: imex_n2_taper = 1.e-7_8     ! coupling taper s = N2raw/(N2raw + taper) at weakly
                                                 ! stratified cells (0: off), see imex_eta_setup
  real(kind=8)    :: imex_n2_ref = 1.e-6_8       ! 'ref': N2 floor of b_ref [s-2] (operator coefficients, modal
                                                 ! OBC speeds). 1e-6 since 2026-11-10 (was 3e-7): with 3e-7 the
                                                 ! weakly stratified abyssal cells that imex_n2_taper half-
                                                 ! decouples (N2raw ~ 1e-8..1e-6) kept their weak operator N2,
                                                 ! and a deep internal-wave-like mode of the IMEX step grew
                                                 ! there (sargasso, from day ~10: KE x2, surface 2.8 K colder
                                                 ! than stock at day 30); with 1e-6 every tapered cell is also
                                                 ! floored and the run tracks stock. The
                                                 ! mode-1 Courant number N_ref H dt sqrt(pm2+pn2)/pi of the floor
                                                 ! is printed at startup (sargasso 1440 s: 1.4); the earlier
                                                 ! guide "<~ 0.5" did not bind in any test
  integer(kind=4), public, protected :: imex_mix_split = 2  ! lateral mixing as a split step ahead of the corrector's solve
                                                 ! (default 2 since 2026-11, was 1; see below).
                                                 ! 1 visc3d's Laplacian from u^n + the baroclinic part
                                                 ! of this step's increment, i.e. u,v(nnew)/Hz after the corrector's implicit
                                                 ! correction less the depth mean of the increment (interior faces; open-boundary
                                                 ! faces keep u^n, wall ghost rows the wall rule; the depth mean of u(nnew) is the
                                                 ! explicit barotropic step that step3d_uv2 replaces, so it stays at u^n; land faces
                                                 ! masked, as u^n is);
                                                 ! 2 the same split Laplacian from the explicit state, i.e. u,v(nnew)/Hz
                                                 ! before the corrector's implicit correction, added before it (roms_step calls
                                                 ! imex_solve_stage(corr) after visc3d), so that the solve's pressure and the
                                                 ! corrector transport answer to the viscous increment, and t3dmix from t^n+1
                                                 ! (after step3d_t, flux form); with 1 the increment added after the solve
                                                 ! reaches the buoyancy through the corrector transport with no pressure
                                                 ! response, which lets an along-edge mode grow at 'modal' open edges from
                                                 ! v dt/dx^2 ~ 0.09 (hence the rule <= 0.05 for value 1); 2 removes it
                                                 ! (sargasso 3040 s with v_sponge 300: 0.10). The Laplacian's
                                                 ! own explicit limit remains (v dt/dx^2 ~ 0.25). Not with NHMG;
                                                 ! under BGC subcycling only T and S are mixed here (the window is unchanged);
                                                 ! 0 as before (visc3d from u^n added after the implicit
                                                 ! correction). With the additive form the implicit step's stiff-limit eigenvalue
                                                 ! (-0.25 +- 0.32i for set B) plus the explicit Laplacian -4 v dt/dx^2 leaves the
                                                 ! unit circle at v dt/dx^2 ~ 0.07-0.08 (C_igw 2.4-2.7); the split form multiplies
                                                 ! it by (1 - 4 v dt/dx^2). Lateral tracer mixing (t3dmix) is from t^n with 0 and 1
                                                 ! (main.F90): the predictor's implicit correction overshoots and is reversed by the
                                                 ! corrector's, so mixing the predictor state t^n+1/2 anti-diffuses the step's net
                                                 ! change
  integer(kind=4), public, protected :: imex_corr_adv = 1  ! corrector rhs with the step's advective buoyancy change: 1 on
                                                 ! (default since 2026-11, was 0); 0 off (the earlier results:
                                                 ! about 4 % cheaper, shorter longest stable step on domains
                                                 ! limited by an interior jet). The corrector's implicit-level
                                                 ! pressure is that of b* + db, and r0 = dt R(F) - dps holds only the
                                                 ! wave-linearized part of the step's change, so with advection
                                                 ! b* + db holds the predictor's non-wave change NW = b* - b^n - dps
                                                 ! (about half a step of advection) instead of the step's. 1 adds
                                                 ! X = n2c dt [A(b*; F) - A(b_ref; PF)] - NW (imex_advb_rhs), A the
                                                 ! tracer corrector's advection (UP3 horizontal, U3 vertical) with
                                                 ! set_HUV1's transport F, PF its projection: the advective change
                                                 ! of the step less the wave part that R carries (ADVECTIVE_LIMIT_DIAG:
                                                 ! uniform-current limit 0.5 -> 0.9 in the slice). Cost: one more
                                                 ! advection pass of one scalar and a halo exchange per step
  real(kind=8)    :: imex_corr_adv_clip = 0.1_8 ! imex_corr_adv = 1: X clipped per cell so that the face velocity
                                                 ! it commands through the cell's own along-level coupling stays
                                                 ! below this Courant number (adj_diag in imex_adj_setup); 0 off.
                                                 ! Where b_ref varies along a level by much more than its N2
                                                 ! allows (the b_ref smoothing near the bed and the surface of
                                                 ! sloping columns at fronts; operator N2 near the floor) a cell is
                                                 ! stiff along the level, and the corrector turns X into a velocity
                                                 ! of one cell on one level (1-25 m/s on a Bay of Bengal nest,
                                                 ! blow-ups from 810 s). The clip acted on 1e-5 of the cell-steps
                                                 ! there and on none of a Hawaii nest and the Sargasso Sea
  integer(kind=4) :: imex_corr_adv_vimp = 0     ! imex_corr_adv = 1: X in a cell where the vertical Courant number
                                                 ! dt pm pn |We + Wi|/min(Hz) exceeds 1 at either interface (any
                                                 ! step, any cell; imex_advb_rhs), where the explicit U3 estimate
                                                 ! overshoots: 0 X = 0 (the cell runs without the key); 1 X from
                                                 ! the tracer step's own vertical estimate (vimp_col: explicit with
                                                 ! We, then the implicit first-order upwind column solve with Wi).
                                                 ! 0 is the arithmetic before the key, bit for bit. Swept-volume
                                                 ! advection needs 1
  public :: imex_corr_adv_vimp                   ! SL_ADV (read_nml_sl_adv) stops with imex_corr_adv = 1 unless it is 1
  protected :: imex_corr_adv_vimp
  ! (test key, SL_FD12, tree fd12; SL_BLOOP.md sec. 5, "S3b" with one pass) imex_corr_bt = 3: the two-way pass. Pass 0,
  ! the corrector's solve as without the key, only for the depth integral of its implicit force (the feed,
  ! imex_bt_feed); its correction is discarded (imex_fd_keep, imex_fd_back); the barotropic step then runs before the
  ! corrector's solve (main; SL_FIX9, SL_N3AMP.md sec. 6) and takes the feed at the new level and outside its rates
  ! (implicit_fs_mod's fs_feed_add); pass 1 is the corrector's solve with the faces made again (imex_bt_faces) and X
  ! with the buoyancy change that the depth-mean transport difference (the barotropic step's DU_avg2, DV_avg2 less the
  ! depth sum of set_HUV1's FlxU, FlxV) makes on b* (imex_advb_rhs_eos_bt, imex_advb_bt_eos). Needs imex_corr_adv = 1,
  ! imex_mix_split = 2, the implicit free surface (fs_mode = 'implicit') and imex_eos = 2. Pass 0's solve is
  ! IMEX_SOLVE stage 3 and is counted on its own (IMEX_FEED line). 0: off (the stock order). Values 1 and 2 of the
  ! test trees fd8, fd9 are not carried
  integer(kind=4), public, protected :: imex_corr_bt = 0
  ! (SL_FD12) imex_corr_bt = 3: the pass flag (-1 before the first pass, 0 pass 0, 1 pass 1 until the next step's pass
  ! 0), fd_p0 = pass 0 in progress, IMEX_SOLVE's stage tag of pass 0
  integer(kind=4) :: fd_pass = -1
  logical :: fd_p0 = .false.
  integer(kind=4), parameter :: imex_stage_fd0 = 3
  ! (test key, SL_KAPPA, tree fd11; SL_EOSPC.md sec. 12 item 2, 'kapx'; on SL_EOSB's tree fd10) imex_eos = 2: the
  ! equation-of-state factor kappa = N_c/N_1s, N_c the centred adiabatic N2 of the state's column in adiabatically
  ! stable order (imex_eos_build, at each b_ref rebuild) over its own rho1 N2 N_1s, both floored at imex_n2_ref: the
  ! operator's N2 is kappa N1ref (N1ref the floored N2 of b_ref, as without the key) and every coupling of a cell is
  ! scaled by kappa (imex_eos_setup2); X takes rho1's changes as displacements, the state's terms over N1ref (an
  ! in-situ change kappa db1 is displaced by kappa db1/(kappa N1ref) = db1/N1ref) and the reference's wave term over
  ! N1ref (imex_advb_rhs_eos); E's residual is weighted by kappa (bre_weights_eos, modes of kappa N1ref). b_ref, the
  ! kernels, the floor and the taper are as without the key; b_ref's smoothing offset is not corrected. Needs
  ! eos = 'nonlinear' (was SPLIT_EOS) and imex_n2_ref > 0; not with imex_selftest /= 0. 0: off. Value 1 (SL_EOSB's R = N_c/N1ref,
  ! imex_eos_setup) is not carried
  integer(kind=4), public, protected :: imex_eos = 0
  integer(kind=4) :: imex_warm = 1              ! stage-solve start: 0 zero; 1 the stage's previous solution
  integer(kind=4) :: imex_pcg_start = 3          ! stage solve: 0 imex_pcg_warm/
                                                 ! imex_pcg; 1 imex_pcg_s: rhs scaling, residual of the guess,
                                                 ! norm of b, Jacobi and p in one pass, the guess kept in place
                                                 ! (no copies); 2 as 1 with the Jacobi by a stored reciprocal
                                                 ! per stage (start-up and iterations; rounding-level change);
                                                 ! 3 as 2, and with imex_warm = 1 and the operator unchanged since
                                                 ! the stage's previous solve (imex_setup_lag) M x0 = b - r of that
                                                 ! solve (stored) instead of an operator application
  integer(kind=4) :: imex_pcg_fused = 1          ! stage solve (imex_pcg_start >= 2): 1 the PCG iteration in two
                                                 ! fused sweeps in the volume-weighted (W-scaled) form (imex_pcgf8/4):
                                                 ! operator with the deferred x and p updates, then residual, Jacobi
                                                 ! and <r,z>; reciprocals only, z's halo exchanged instead of p's
                                                 ! (rounding-level change); 0 imex_pcg_sc. 1 falls back to 0
                                                 ! (printed) where it is not supported
  integer(kind=4) :: imex_solver_prec = 4        ! imex_pcg_fused = 1: storage of the operator coefficients and the PCG
                                                 ! vectors p, q, z and the Jacobi reciprocal: 8 real(8); 4 real(4)
                                                 ! (arithmetic, x, the residual and the reductions stay FP64; the stop
                                                 ! is on the FP64 recursive residual); 4 falls back to 8 (printed)
                                                 ! without the fused solve
  integer(kind=4) :: imex_stage_fused = 1         ! imex_pcg_fused = 1: 1 the stage rhs fused with the solve's
                                                 ! start-up (one row sweep from the velocities, in the solve's
                                                 ! W-scaled form with its coefficient set: imex_sf_rhs8/4) and the
                                                 ! end of the solve fused with the correction (last x update, W M x,
                                                 ! dps/dpw and D^T x in one sweep, x's halo kept by the sweeps
                                                 ! instead of an exchange: imex_sf_fin8/4); rounding-level change.
                                                 ! 0 the separate passes (imex_rhs_transport, imex_pcgf8/4 start-up,
                                                 ! imex_correct). 1 falls back to 0 (printed) where unsupported
  integer(kind=4) :: imex_redu = 0               ! global sums of the stage solves (imex_pcg_start >= 1) and of the
                                                 ! b_ref mean: 0 MPI_Allreduce of each rank's local sum (rank-
                                                 ! order dependent); 1 independent of the tiling and of the rank
                                                 ! count: per-column partial sums (k ascending) added exactly as
                                                 ! fixed-point integers (rd_sum). 1 falls back to 0 (printed)
                                                 ! with imex_pcg_start 0
  integer(kind=4) :: imex_rst_state = 1          ! EXACT_RESTART files: 1 the IMEX state (imex_* variables, one
                                                 ! copy per file, exact restart); 0 none (small files: the first
                                                 ! step after a restart starts the IMEX stores, inexact restart)
  character(len=8) :: imex_obc_mode = 'auto'     ! normal velocity at open-boundary faces (docs page, sec. 5):
                                                 ! 'fixed' the OBC's explicit value, faces out of the operator (as
                                                 ! before); 'modal' the characteristic (per-mode Flather) condition
                                                 ! u_b = u_ext + s Y (p_int - p_ext - m) on the baroclinic part,
                                                 ! implicit in the stage solves (see the OPEN BOUNDARY section of the
                                                 ! header); 'auto' (default) 'modal' where it is supported (an open
                                                 ! edge with boundary data for u, v, T, S and the settings it needs),
                                                 ! else 'fixed' (printed)
  integer(kind=4) :: imex_obc_nmodes = 3         ! 'modal': vertical modes kept; the rest get the admittance of
                                                 ! the last one (remainder term)
  real(kind=8)    :: imex_obc_q0 = 0._8          ! 'modal': rotating tuning q0 = sqrt(1 - f^2/omega0^2), f at the
                                                 ! open edges: every admittance is divided by q0, y_m = 1/(q0 c_m),
                                                 ! exact at normal incidence for the frequency omega0 (a rotating
                                                 ! wave has u = p/(c q), q = sqrt(1 - f^2/omega^2); before
                                                 ! 2026-11-10 the code used q0/c_m, which reflects more than no
                                                 ! tuning). A wave with another q is reflected by (q0 - q)/(q0 + q)
                                                 ! in amplitude, so tune only where one near-inertial frequency
                                                 ! dominates what reaches the edges (M2 at high latitude).
                                                 ! 0 (default): off (q0 = 1). Otherwise 0.2 <= q0 <= 1 (omega0 >=
                                                 ! 1.02 f, admittances <= 5/c_m): below 0.2 every wave far from
                                                 ! omega0 (q ~ 1) is reflected by > 44 % in energy, a slow
                                                 ! mismatch d - m drives > 5x the untuned face velocity, and the
                                                 ! group velocity c q0 that the tuning serves is < 0.2 c
  real(kind=8)    :: imex_obc_tref = 259200._8   ! 'modal': time scale [s] of the reference m(z) (obm_explicit): the
                                                 ! condition radiates p_int - p_ext - m, m an exponential low-pass of
                                                 ! (p_int - p_ext) (baroclinic) per face column, so slow child-parent
                                                 ! mismatch is not exported; 0: no reference (stage-2 behaviour).
                                                 ! The filter starts from m = d with the e-folding time T0 =
                                                 ! min(tref, 1 d), continues as the running mean of the mismatch until
                                                 ! t = tref (weight max(1 - exp(-dt/tref), min(1/n, 1 - exp(-dt/T0))),
                                                 ! n the updates since m was set), also after a restart without m: the
                                                 ! filter time never drops below T0 (a reference that follows d within
                                                 ! hours removes the radiation of edge transients: on a Hawaii
                                                 ! nest 6 h blew up within a day). Choose tref >= ~3 inertial periods at the open
                                                 ! edges' lowest |f| (first order; the first build prints |H| at that
                                                 ! frequency against the rule's 0.053) and not below 1 d (NOTE);
                                                 ! a value in (0, 3600) s counts as 1 h in the restart check
  integer(kind=4) :: imex_obc_mprint = 0         ! 'modal' (diagnostic): an OBCM line per open edge every
                                                 ! imex_obc_mprint steps (0 off; predictor, after the reference
                                                 ! update; obm_explicit): edge rms of d = P(b_int - b_ext)
                                                 ! (baroclinic), m, d - m, of Y d, Y m, Y (d - m), of the normal
                                                 ! baroclinic face velocity u^n, and their mode-1 values at the
                                                 ! edge's middle column; and an OBCF line per edge (pre_step3d,
                                                 ! imex_obc_faces): fractions of the (face, level) pairs where the
                                                 ! predictor's u* is inflow (t3dbc's test), where its barotropic
                                                 ! part is inflow, and where both agree; rms of both parts
  character(len=8) :: imex_pc = 'modes'          ! stage-solve preconditioner: 'modes' the mode-split (default; with
                                                 ! imex_pc_modes = 0 it is Jacobi wherever the automatic K is 0), with
                                                 ! the fused (imex_pcg_fused = 1, imex_redu 0 or 1) or the unfused
                                                 ! solve (imex_redu = 0), imex_pcg_start 2 or 3 and no self-test: the
                                                 ! other settings are diagnostics and need 'jacobi' (check_settings
                                                 ! stops, no fallback); 'jacobi' the exact diagonal. 'modes': in each
                                                 ! column the imex_pc_modes fastest vertical modes replace the Jacobi on
                                                 ! their subspace, each mode's 2-D Helmholtz problem gets one 3-level
                                                 ! V-cycle (implicit_fs_mod's level kernels, aggregates inside the tile:
                                                 ! the result depends on the tiling at the tolerance level), and a Jacobi
                                                 ! with those modes deflated from the diagonal handles the rest; the stop
                                                 ! is on the deflated diagonal's norm (section 'mode-split', pcm_*)
  integer(kind=4) :: imex_pc_modes = 0           ! 'modes': modes per column: 0 automatic at each b_ref rebuild (default):
                                                 ! off (Jacobi) when the median column's mode-1 Courant number
                                                 ! (theta_c dt c_1 max(pm,pn))^2 is below imex_pc_cou_on, else K = the
                                                 ! number of the 4 fastest modes whose median is >= imex_pc_cou_k (a
                                                 ! printed IMEX_PCM line); 1..4: that K always
  real(kind=8)    :: imex_pc_cou_on = 0.5_8      ! 'modes', automatic: switch-on threshold (PRECOND_SCOPE sec. 6)
  real(kind=8)    :: imex_pc_cou_k = 0.3_8       ! 'modes', automatic: a mode is kept while its median Courant number
                                                 ! is at least this (PRECOND_SCOPE sec. 4.3 reading 3)
  integer(kind=4) :: imex_pc_levels = 0          ! 'modes': V-cycle levels, 0 automatic (2 while the median mode-1
                                                 ! Courant number is <= 1.5, else 3), 2 or 3
  integer(kind=4) :: imex_pc_ncoarse = 2         ! 'modes': sweeps before and after on the coarsest level (1 or 2)
  character(len=8) :: imex_pc_smoother = 'rbgs'  ! 'modes': V-cycle smoother, 'rbgs' red-black Gauss-Seidel (one sweep
                                                 ! before and after per level) or 'jacobi' (damped, omega 0.8)
  integer(kind=4) :: imex_pc_dump = 0            ! 'modes' (measurement): the imex_pc_dump-th corrector solve of the run
                                                 ! (its step of the run, counted from 1 also after a restart) writes
                                                 ! pcm_dump.<rank> (modes, 2-D operators, b, x, r0 and z0 = P r0); 0 off
  ! (SL_OPF, performance; SL_PERF.md sec. 2, B4's remainder; the same results bit for bit; it was the key sl_hk2 in the
  ! performance rounds) with the fused stage and the real(4) set, pass 0 of imex_corr_bt = 3 makes no velocity
  ! correction (discarded by imex_fd_back anyway), and only the halo ring of u, v (nnew), which pass 0's exchange
  ! rewrites, is kept and put back instead of the whole arrays; the feed (imex_bt_feed) remakes its real(8) copies of
  ! the solver's real(4) coefficients only at a new coefficient version (also in sl_adv_mod: F4's R+- of both tracers
  ! in one exchange, and sl_uv_prep_tile's first three exchanges as one)
  logical :: hk_p0 = .false.        ! (SL_OPF) this step's pass 0 skips the velocity correction (set in imex_fd_keep)
  integer(kind=4) :: fd_cv4 = -1    ! (SL_OPF) the coefficient version imex_bt_feed's real(8) copies hold
  integer(kind=4) :: imex_pc_direct = 0          ! (SL_BR1, R1; SL_PERF.md sec. 4) 'modes': how pcm_build forms the K
                                                 ! 2-D mode operators (pcm_ci: centre, east and north couplings of
                                                 ! Phi_m^T A Phi_m per unit c2; pcm_cb: the 'modal' open-face part per
                                                 ! unit sqrt(c2)). 0: probed with the 5-colouring through imex_pf_op8
                                                 ! (K x 5 x 2 applications; as before, bit for bit). 1: assembled
                                                 ! directly per column and face from imex_pf_op8's own coefficients
                                                 ! (pcm_direct_all; no application). Results differ from 0 at the
                                                 ! round-off of the operators (SL_BR1, SL_CR1)
  real(kind=8)    :: imex_obc_cmin = 0.3_8       ! 'modal': floor [m/s] on the mode speeds in the admittances
                                                 ! (default 0.3; 0 off): y_m = min(1/(q0 c_m), 1/cmin). In shallow or
                                                 ! unstratified edge columns the modes are at the N2 floor (c_1 =
                                                 ! 1-9 cm/s on shelves), the flow exceeds them all the time, and
                                                 ! the admittance 1/c_m turns pressure mismatches of 0.005-0.01
                                                 ! m2/s2 into face velocities of 0.2-0.5 m/s rms and vertical
                                                 ! Courant numbers of 2-10 in the edge cell;
                                                 ! the cap removes that and leaves the incoming tide unchanged
                                                 ! (29-day nests). A mode slower than
                                                 ! cmin is reflected by ((cmin - c)/(cmin + c))^2 at normal
                                                 ! incidence (measured 2-7 % of mode 3 at deep winter edges with
                                                 ! c_3 = 0.17-0.27 m/s). The default was 0 before 2026-11-10

  ! Former keys, fixed at their former defaults (removed from the namelist 2026-11-13; docs page, 'Removed keys')
  real(kind=8), parameter :: imex_n2_min = 1.e-8_8   ! the self-test's 'state' N2 floor [s-2]
  real(kind=8), parameter :: imex_n2_reg = 1.e-12_8  ! N2 floor (regularization of the diagonal) [s-2]
  integer(kind=4), parameter :: imex_bref_smooth = 4 ! b_ref smoothing passes along geopotentials
  real(kind=8), parameter :: imex_bref_minhours = 1._8   ! smallest age [h] of b_ref at an on-demand rebuild
                                                 ! (imex_bref_trigger): staleness builds over hours (e reached
                                                 ! 0.2 at ages of 2.8 h and more), while the b_ref smoothing alone
                                                 ! gives E > 0 on a fresh b_ref; the floor bounds the cost (at most
                                                 ! one rebuild per model hour) and rules out a rebuild every step
  ! keys removed from IMEX_IGW_SETTINGS: a namelist that sets one stops at the read with a note listing them
  integer(kind=4), parameter :: n_removed = 34
  character(len=20), parameter :: removed_keys(n_removed) = [character(len=20) ::&
  &  'imex_force_mode', 'imex_n2_min', 'imex_bt_mode', 'imex_bt_passes', 'imex_s2d_check', 'imex_rhs_full',&
  &  'imex_probe_steps', 'imex_pcols', 'imex_win', 'imex_precond', 'imex_pcg_variant', 'imex_pcg_overlap',&
  &  'imex_adj_fused', 'imex_bref', 'imex_bref_floor', 'imex_bref_every', 'imex_bref_smooth', 'imex_n2_reg',&
  &  'imex_obc_rhs', 'imex_obc_op', 'imex_obc_zero', 'imex_obc_diag', 'imex_pred_btfix', 'imex_tsmix_n',&
  &  'imex_sponge_eq', 'imex_trim3d', 'imex_obc_eig', 'imex_obc_dcols', 'imex_obc_scrit', 'imex_obc_sband',&
  &  'imex_obc_fref', 'imex_obc_trelax', 'imex_obc_cslow', 'imex_obc_supercrit']

  ! Derived quantities read by the consumers (and scalars' AM3_crv, set from
  ! imex_am3_crv for pre_step3d and omega)
  real(kind=8), public, protected :: wflx_corr(4)  ! corrector transport weights on
                                                   ! (u^n+1, Flx*, u^n, u^n-1), step3d_uv2
  real(kind=8), public, protected, allocatable, dimension(:,:,:) :: u_nm1  ! u at n-1 [m/s]
  real(kind=8), public, protected, allocatable, dimension(:,:,:) :: v_nm1  ! v at n-1 [m/s]

  ! Weights of the current step: predictor PG on (n, n-1), predictor
  ! transport on (u*, u^n, u^n-1), corrector PG on (*, n, n-1)
  real(kind=8) :: wpg_pred(2), wflx_pred(3), wpg_corr(3)
  ! The same for a regular step and for the first step of a run
  ! (phi := 1 - theta_p, rho := 0, nu := 1 - theta_c - mu)
  real(kind=8) :: wpg_pred_reg(2), wflx_pred_reg(3), wpg_corr_reg(3), wflx_corr_reg(4)
  real(kind=8) :: wpg_pred_1st(2), wflx_pred_1st(3), wpg_corr_1st(3), wflx_corr_1st(4)
  ! Corrector rhs transport weights on (u^n+1, u*, u^n, u^n-1): the scheme's
  ! (theta_c, mu, nu, rho), equal to wflx_corr
  real(kind=8) :: wrhs_corr(4), wrhs_corr_reg(4), wrhs_corr_1st(4)
  logical :: first_step = .true.  ! first step of the run: n-1 stores not valid yet

  ! PG stores, Hz-weighted [m4/s2] like prsgrd's ru, rv
  real(kind=8), allocatable, dimension(:,:,:) :: pg_nm1_u, pg_nm1_v  ! level n-1
  real(kind=8), allocatable, dimension(:,:,:) :: pg_n_u, pg_n_v      ! level n
  real(kind=8), allocatable, dimension(:,:,:) :: pg_star_u, pg_star_v  ! level *
  ! SL_ADV (sl_adv_mod) reads the levels n and n-1 for the momentum departure field and adds the swept
  ! part of the carried n-1 increment to pg_nm1 before the corrector's combination (imex_pg_nm1_add)
  public :: pg_n_u, pg_n_v, pg_nm1_u, pg_nm1_v, pg_star_u, pg_star_v
  protected :: pg_n_u, pg_n_v, pg_nm1_u, pg_nm1_v, pg_star_u, pg_star_v

  ! Elliptic solver. Geometry (static, set at the first operator setup):
  ! tile interior bounds, physical edges, face coefficients
  ! cx = umask dn_u/dm_u, cy = vmask dm_v/dn_v (zero through closed edges),
  ! and act = 1 on wet rho points with at least one open face.
  logical :: geometry_ready = .false.
  integer(kind=4) :: ib0, ib1, jb0, jb1
  logical :: w_edge = .false., e_edge = .false., s_edge = .false., n_edge = .false.
  real(kind=8), allocatable, dimension(:,:) :: cx, cy, act, darea  ! darea = act/(pm pn)
  real(kind=8), allocatable, dimension(:,:) :: cxo, cyo   ! faces of the adjoint operator D (cx, cy;
                                                          ! open-boundary faces 0)
  ! per-solve geometry: act/sum_k Hz (rsh, self-tests) and
  ! 1/sum_k(face thickness) at u- and v-faces (rshu, rshv)
  ! Sigma-consistent operator, per step: s-level slopes between
  ! columns at u- and v-faces (dzx, dzy) and the inverse spacing of the
  ! column derivative Dz (dza; centred, one-sided at k = 1 and nz); work:
  ! Dz of the field, face gradients/fluxes, cell divergence
  real(kind=8), allocatable, dimension(:,:,:) :: dzx, dzy, dza, wk_dz, wk_gx, wk_gy, wk_div
  real(kind=8), allocatable, dimension(:,:)   :: rsh, rshu, rshv
  real(kind=8), allocatable, dimension(:,:,:) :: wk_r, wk_z, wk_p, wk_q
  ! Stage solves: the predictor's solution dps (linearized p* - p^n), the previous step's linearized
  ! pressure increment dpw (p^n - p^n-1), rhs transports, r0, b and dp
  real(kind=8), allocatable, dimension(:,:,:) :: dps, dpw
  ! imex_corr_adv = 1 (imex_advb_save, imex_advb_rhs; allocated at first use): rho_b at level n (copied at
  ! the predictor solve), b* with halos, and the corrector's memory term dps - X
  real(kind=8), allocatable, dimension(:,:,:) :: advb_rn, advb_bs, advb_mem
  ! advb_lstat: the run-time test of the IMEX_ADVB / IMEX_VIMP statistics inside the
  ! loops that form X (imex_advb_rhs_b, imex_advb_rhs_eos, imex_advb_rhs_eos_bt). It is never set, so those
  ! statements never run: with imex_verbose 2 taking them there, the loops' compiled arithmetic changed the results
  ! at round-off. The test is kept, not deleted, so that the loops compile as before (imex_verbose 0 and 1 bit
  ! for bit); imex_advb_stats forms the line's numbers after the loops instead
  integer(kind=4) :: advb_lstat = 0
  ! (SL_FIX9) imex_corr_bt = 3 (imex_advb_bt_eos; allocated at first use): the term of X made by the depth-mean transport
  ! difference [eta units], the face and interface values of b* (imex_bcoef), per face the difference over the
  ! face's thickness (bt_ru, bt_rv) and copies of DU_avg2, DV_avg2 with halos
  real(kind=8), allocatable, dimension(:,:,:) :: advb_btx, bt_cu, bt_cv, bt_cz
  real(kind=8), allocatable, dimension(:,:)   :: bt_ru, bt_rv, bt_du, bt_dv
  real(kind=8), allocatable, dimension(:,:,:) :: wk_fu, wk_fv, wk_r0, wk_b, wk_dp
  ! Statistics since the last diagnostics line: solves, iterations (sum,
  ! max) per stage, unconverged solves, max |dp| (imex_verbose >= 2) and max |du| (this rank)
  integer(kind=4) :: st_n(2) = 0, st_it(2) = 0, st_itmax(2) = 0, st_bad = 0
  real(kind=8) :: st_dp(2) = 0._8, st_du(2) = 0._8
  integer(kind=4) :: st_duloc(3,2) = 0            ! local (i,j,k) of st_du (imex_verbose >= 1)
  ! the run's totals of st_n, st_it, st_bad (IMEX_STAT line at the end with imex_diag_level set)
  integer(kind=4) :: tot_n(2) = 0, tot_it(2) = 0, tot_bad = 0
  ! Setup levels: per run (geometry, above), per step (the operator and the Hz sums,
  ! computed at the first solve of a step and reused by the second: N2 is
  ! frozen at the predictor's state, Hz does not change before step2d).
  integer(kind=4) :: coef_iic = -huge(1)  ! step of the per-step coefficients
  integer(kind=4) :: coef_version = 0     ! bumped at every per-step setup
  integer(kind=4) :: n_maxit_hits = 0     ! solves that stopped unconverged (cap or breakdown)
  ! Timing of the last imex_pcg (this rank): factorization, the rest of the
  ! start-up (rhs projection, first preconditioner, reduction), iterations
  real(kind=8) :: pcg_t_factor = 0._8, pcg_t_init = 0._8, pcg_t_loop = 0._8
  ! Adjoint force mode (imex_adj_setup), per-step
  ! coefficients of D (background buoyancy bb, N2 at cells n2c, en2 = act
  ! pm pn/(Hz n2c), interface values cz (0:nz), face values cu, cv, diag(D D^T)
  ! dd, act with halos) and work arrays (column adjoints zc, dbar; face
  ! transports fu, fv; face velocities uf, vf)
  real(kind=8), allocatable, dimension(:,:,:) :: ad_bb, ad_n2c, ad_en2, ad_cz, ad_cu, ad_cv, ad_dd
  ! each cell's top (czt(k), interface k) and bottom (czb(k),
  ! interface k-1) values of b_ref for its vertical term, floored (imex_cz_split)
  real(kind=8), allocatable, dimension(:,:,:) :: ad_czt, ad_czb
  integer(kind=4) :: nbgrad = 0                  ! b_ref builds (IMEX_BGRAD line cadence)
  ! N2 factors: ad_n2k in the kernels of D, D^T and diag(D D^T) (1, or 1/sqrt(s) with
  ! the taper), ad_n2t the cell N2 (floored); ad_n2c is the weight of the rhs and of the
  ! diagonal term of M (1/N2, see imex_eta_setup)
  real(kind=8), allocatable, dimension(:,:,:) :: ad_n2k, ad_n2t, ad_n2o
  ! (SL_EOSB) imex_eos = 2, allocated at first use: eos_ns, eos_n1 the column's adiabatic and rho1 N2 before the floor
  ! (imex_eos_build; with halos; kept between rebuilds as bref_sav is, and in the restart file); eos_sq = act sqrt(s),
  ! eos_c1s = eos_c1r = 1/N1ref (imex_eos_setup2, at every operator setup)
  real(kind=8), allocatable, dimension(:,:,:) :: eos_ns, eos_n1, eos_sq, eos_c1s, eos_c1r
  logical :: eta_old = .false.
  ! imex_corr_adv_clip > 0 (imex_corr_adv = 1): the largest |X| of each cell (adj_diag; allocated only then),
  ! and this rank's clipped and active cell-steps since the last IMEX_CLIP line (imex_verbose >= 1)
  real(kind=8), allocatable, dimension(:,:,:) :: ad_xc
  real(kind=8) :: xc_cnt(2) = 0._8
  ! (SL_FD12) imex_corr_bt = 3 (allocated at first use): u, v (nnew) kept before pass 0 (imex_fd_keep), pass 0's
  ! solution (dump field 423), the feed on the faces [m4 s-2]; the statistics kept before pass 0, and pass 0's own
  ! counts since the run started (solves, iterations, largest, unconverged)
  real(kind=8), allocatable, dimension(:,:,:) :: fd_ku, fd_kv, fd_eta0
  real(kind=8), allocatable, dimension(:,:)   :: fd_fu, fd_fv
  ! (SL_FD12B) the surface term taken out of the feed, s_u, s_v [m4 s-2] (dump 424, 425 and the IMEX_FEED line only)
  real(kind=8), allocatable, dimension(:,:)   :: fd_su, fd_sv
  integer(kind=4) :: fd_sv_n = 0, fd_sv_it = 0, fd_sv_itmax = 0, fd_sv_bad = 0, fd_sv_duloc(3) = 0
  real(kind=8) :: fd_sv_dp = 0._8, fd_sv_du = 0._8, fd_sv_xc(2) = 0._8
  integer(kind=4) :: fd_n = 0, fd_it = 0, fd_itmax = 0, fd_bad = 0
  real(kind=8), allocatable, dimension(:,:,:) :: bref_sav  ! last b_ref (reused until the next rebuild; exact restart)
  integer(kind=4) :: bref_last = -100000000        ! step of the last b_ref build
  ! Exposure of the stale b_ref (imex_bref_trigger; bre_weights, imex_bref_exposure). bre_c(i,j,k,m): the weight of
  ! the centred rho_b difference of cell k in E of mode m (0 in inactive and open-edge columns), bre_er(i,j,m) the
  ! b_ref part, bre_h0 the operator's Hz(nz), bre_w2 the mode's W^2; all from the
  ! operator's arrays at its setup, so imex_rst_replay rebuilds them. bre_xinf: x_inf (check_settings). The largest
  ! E of the domain (the same on every rank) since the last IMEX line (1), since the last b_ref rebuild (2) and in
  ! the run (3): bre_tv value, bre_ts step, bre_ta b_ref age [steps]; bre_tl its global i, j, mode and W^2 on the
  ! rank that held it, -huge elsewhere. bre_ndem: demands, bre_nreb: rebuilds after the run's first (since the run
  ! started; not in the restart file); bre_dem: the next rebuild is a demand's, bre_dage its b_ref age [steps]
  real(kind=8), allocatable, dimension(:,:,:,:) :: bre_c
  real(kind=8), allocatable, dimension(:,:,:) :: bre_w2, bre_er
  real(kind=8), allocatable, dimension(:,:) :: bre_h0
  real(kind=8) :: bre_xinf = 1._8
  real(kind=8) :: bre_tv(3) = -huge(1._8), bre_tl(4,3) = -huge(1._8)
  integer(kind=4) :: bre_ts(3) = 0, bre_ta(3) = 0, bre_ndem = 0, bre_nreb = 0, bre_dage = 0
  logical :: bre_dem = .false.
  logical :: act_exchanged = .false.               ! ad_act (static) has its halos
  ! imex_setup_lag = 1: Hz (with halos) and the face-thickness sums rshu, rshv of the last
  ! b_ref rebuild step, read by the operator, the Jacobi diagonal and the PCG inner products
  logical :: lag_on = .false.
  ! imex_pcg_start > 0: the stage solutions in place (slot cur of each stage holds the last one),
  ! imex_pcg_start = 2: act/diag(M) per stage with the coef_version and c2 it was made for
  real(kind=8), allocatable, dimension(:,:,:,:,:) :: ps_h
  real(kind=8), allocatable, dimension(:,:,:,:)   :: ps_dinv
  integer(kind=4) :: pcg_start = 0                ! imex_pcg_start in effect (check_settings)
  integer(kind=4) :: ps_cur(2) = 1, ps_nh(2) = 0, ps_dver(2) = -1
  real(kind=8) :: ps_dc2(2) = -1._8
  ! imex_pcg_start = 3: M x of each stage's last solution (b - r at its end, interior) with the
  ! coef_version and c2 of that solve
  real(kind=8), allocatable, dimension(:,:,:,:)   :: ps_mx
  integer(kind=4) :: ps_mver(2) = -1
  real(kind=8) :: ps_mc2(2) = -1._8
  ! imex_pcg_fused = 1 (pf_on; imex_pcgf8, imex_pcgf4): solver storage kind pf_prec; FP64 set rczk = -act/n2k
  ! (with halos), wr = darea hv/n2c, dt = act/(darea hv diag(M)) per stage; FP32 set (pf_prec = 4): the same
  ! and czt, czb, cu, cv, hv (with halos) as real(4), the projection sums pf_ru4, pf_rv4 of the real(4) face
  ! thicknesses, and the vectors z, p, q; pf_q0 W M x0 (FP64); pf_chk (imex_verbose >= 2): IMEX_PCHK line
  ! (true FP64 residual of each solve)
  logical :: pf_on = .false., pf_chk = .false.
  ! rh_on (imex_verbose >= 2): IMEX_RH line per stage solve; rh_res(it) the <r,z> of iteration it
  ! (imex_pcg_sc, imex_pcgf8, imex_pcgf4; rh_n = imex_maxit entries)
  logical :: rh_on = .false.
  integer(kind=4) :: rh_n = 0
  real(kind=8), allocatable :: rh_res(:)
  ! imex_stage_fused = 1 in effect (sf_on); the pending x update handed from imex_pcgf8/4 (pre mode)
  ! to imex_sf_fin8/4, and the start-up sums from imex_sf_rhs8/4
  logical :: sf_on = .false., sf_pend = .false.
  ! work arrays allocated only where used (check_settings, init_arrays_imex_igw): wa_grad the
  ! self-tests' (rsh, dzx, dzy, wk_dz, wk_div: imex_project, imex_grad, imex_gradT);
  ! wa_unf those of the stage path without imex_stage_fused, of its diagnostics and of the self-tests
  ! (wk_fu, wk_fv, wk_b, wk_dp, wk_gx, wk_gy, ad_fu, ad_fv, ad_uf, ad_vf, ad_zc, ad_dbar)
  logical :: wa_grad = .true., wa_unf = .true.
  real(kind=8) :: sf_alpha = 0._8, sf_loc(2) = 0._8
  integer(kind=4) :: pf_prec = 8
  integer(kind=4) :: pf_cver8 = -1, pf_cver4 = -1, pf_dver8(2) = -1, pf_dver4(2) = -1
  real(kind=8) :: pf_dc28(2) = -1._8, pf_dc24(2) = -1._8
  real(kind=8), allocatable, dimension(:,:,:)   :: pf_rczk8, pf_wr8, pf_q0
  real(kind=8), allocatable, dimension(:,:,:,:) :: pf_dinv8
  real(kind=4), allocatable, dimension(:,:,:)   :: pf_rczk4, pf_wr4, pf_czt4, pf_czb4, pf_cu4, pf_cv4, pf_hz4,&
  &                                                pf_z4, pf_p4, pf_q4
  real(kind=4), allocatable, dimension(:,:,:,:) :: pf_dinv4
  real(kind=8), allocatable, dimension(:,:)     :: pf_ru4, pf_rv4
  real(kind=8), allocatable, dimension(:,:,:) :: hz_op
  real(kind=8), allocatable, dimension(:,:)   :: rshu_op, rshv_op
  ! reciprocal for the Jacobi preconditioner (multiplications only, so a cell's result does
  ! not depend on how a loop is split or vectorized): dinv = act/(1/n2c + c2 dd) for c2 = dinv_c2
  real(kind=8), allocatable, dimension(:,:,:) :: dinv
  integer(kind=4) :: dinv_version = -1
  real(kind=8) :: dinv_c2 = -1._8
  real(kind=8), allocatable, dimension(:,:,:) :: ad_n2raw   ! N2 of b_ref before its floor (taper)
  real(kind=8) :: tmr(10) = 0._8, tlast = 0._8      ! cost breakdown (imex_tlap, imex_tm_print)
  ! fine cost breakdown (tq_start, tq_mark; IMEX_COST2 line at the end of the run)
  ! 36-44 split pcg_warm_ovh: the preconditioner build's switch histogram, column modes, K and mass
  ! part, probe and lines (pcm_build), the stage parts (pcm_stage), the FP64 and FP32 coefficient sets and the
  ! warm start's operator application (imex_stage_sf); pcg_warm_ovh keeps the rest
  integer(kind=4), parameter :: ntq = 44
  real(kind=8) :: tq(ntq) = 0._8, tq_t0 = 0._8
  character(len=14), parameter :: tq_name(ntq) = [character(len=14) :: 'setup_geom', 'adj_mean_rho',&
  &  'adj_bb_exch', 'bref_sort', 'bref_smooth', 'bref_floor', 'adj_n2c_en2', 'eta_setup1', 'bcoef',&
  &  'adj_diag', 'eta_setup2', 'stage_exch_uv', 'rhs_pred', 'rhs_corr', 'scale_b', 'pcg_warm_ovh',&
  &  'pcg_init', 'correct', 'stage_end', 'pg_combine', 'ptr_exch_uv', 'ptr_btfix', 'ptr_build', 'ptr_exch_flx',&
  &  'ptr_omega', 'shift_levels', 'obc_pre', 'pcg_exch', 'pcg_allred', 'pcg_op', 'pcg_pc', 'pcg_vec', 'corr_advb',&
  &  'bref_expo', 'bref_expo_red', 'pcm_hist', 'pcm_cmodes', 'pcm_kmass', 'pcm_probe', 'pcm_lines',&
  &  'pcm_stage', 'pf_setup8', 'pf_setup4', 'warm_op']
  real(kind=8) :: pcm_napp = 0._8                 ! the probe's operator applications (rank 0's count)
  ! per solve of imex_pcgf4: the iteration's alpha and beta (the Lanczos tridiagonal of the
  ! preconditioned operator), cn_m of them; imex_solve_line prints its extreme eigenvalues (IMEX_COND)
  integer(kind=4), parameter :: cn_nmax = 256
  real(kind=8) :: cn_al(cn_nmax) = 0._8, cn_be(cn_nmax) = 0._8
  integer(kind=4) :: cn_m = 0
  ! Timing of the operator and preconditioner applications (imex_solve_line: per solve, from the
  ! snapshot sv_t); cb_tbuild (the build time of the removed 'column' preconditioner) stays 0 and
  ! keeps the IMEX_SOLVE line's 'col build' field
  real(kind=8) :: cb_tbuild = 0._8
  real(kind=8) :: op_tapply = 0._8, op_napply = 0._8, pc_tapply = 0._8, pc_napply = 0._8, sv_t(5) = 0._8
  real(kind=8), allocatable, dimension(:,:,:) :: ad_zc, ad_dbar, ad_fu, ad_fv, ad_uf, ad_vf
  real(kind=8), allocatable, dimension(:,:)   :: ad_act
  ! Exact restart (EXACT_RESTART; imex_rst_def/wrt/wrt_scal/get, imex_rst_replay): the state the next
  ! step reads, in the restart file. rst_read: read from the initial file (the first
  ! step is an ordinary step); rst_pend: imex_rst_replay due at the first imex_step_setup; rst_replay:
  ! imex_adj_setup called by imex_rst_replay (b_ref from bref_sav, no rescale of the memory terms);
  ! rst_mvalid: the stored M x of a stage's last solve applies to the replayed operator.
  integer(kind=4), parameter :: rst_nsc = 17
  ! imex_pcg_start = 0 warm-start history (imex_pcg_warm): the last solution (pw_h1) per stage,
  ! with halos, and the number stored (pw_nh)
  real(kind=8), allocatable, dimension(:,:,:,:) :: pw_h1
  integer(kind=4) :: pw_nh(2) = 0
  ! imex_redu = 1 (redu_on): per-column partial sums rd_c(i,j,s) of up to rd_ms global sums (k ascending,
  ! interior columns), added by rd_sum as rd_ni integer(8) digits of rd_nbit bits each (scales rd_pr(p) =
  ! 2^(rd_nbit (3-p)), i.e. 2^92 down to 2^-138): integer addition is exact and associative, so the sum
  ! does not depend on the tiling, the rank count or the reduction order (MOM6 reproducing sums)
  logical :: redu_on = .false.
  integer(kind=4), parameter :: rd_ms = 3, rd_ni = 6, rd_nbit = 46
  real(kind=8), allocatable, dimension(:,:,:) :: rd_c
  logical :: rst_read = .false., rst_pend = .false., rst_replay = .false.
  integer(kind=4) :: rst_mvalid(2) = 0
  ! Startup self-test bookkeeping
  logical :: selftest_done = .false.
  real(kind=8) :: t_step_start = 0._8, t_selftest_solve = 0._8
  ! imex_obc_mode = 'modal' (imex_obc_modal; obm_* routines). Edges e = 1 W, 2 E, 3 S, 4 N of this tile
  ! that are open physical edges (ob_edge); per face column l along the edge (j for W, E; i for S, N),
  ! built with b_ref (obm_build, end of imex_adj_setup): ob_act 1 on active faces, ob_w = hf/H (hf the
  ! face thickness of the operator, H its sum), ob_hn = dn hf (the face's transport factor), the modes
  ! ob_phi (sum_k hf phi^2 = H) with speeds ob_c, ob_a = y_m - y_rem and ob_yr = y_rem (the admittance
  ! Y g = y_rem (g - <g>) + sum_m ob_a phi_m <phi_m, g>, <.> the hf-weighted mean), ob_kd the Jacobi
  ! diagonal of the boundary term per unit theta dt (cells next to the faces, zero elsewhere), ob_ub the
  ! stage's face velocity (obm_explicit, obm_correct; written by imex_obc_faces)
  logical, public, protected :: imex_obc_modal = .false.
  logical :: obm_supported = .false.               ! the configuration supports 'modal' (check_settings)
  ! imex_obc_tref > 0: the reference ob_mr(nz, l, e) (baroclinic, cell-column pressure difference units
  ! m2/s2) and whether it holds a value (ob_mr_ok; else obm_explicit initializes it with the current
  ! mismatch); ob_rstm: imex_obcm as read from the restart file (at the faces' ghost cells), copied into
  ! ob_mr at the first obm_explicit
  ! ob_mn: predictor updates of m since it was set (1 = set to d; the ramped
  ! weight max(w, 1/ob_mn); imex_rst_scal(17); 0: not set)
  logical :: ob_mr_ok = .false.
  real(kind=8), allocatable, dimension(:,:,:) :: ob_mr, ob_rstm
  integer(kind=4) :: ob_mn = 0
  real(kind=8), parameter :: obm_tramp = 86400._8   ! floor [s] of the reference filter's time scale in the
                                                    ! ramped start (obm_explicit)
  real(kind=8), parameter :: obm_q0min = 0.2_8      ! smallest accepted imex_obc_q0 > 0 (admittances <= 5/c_m;
                                                    ! see the key description)
  logical :: ob_edge(4) = .false.
  integer(kind=4) :: ob_m = 0, ob_l0 = 0, ob_l1 = -1, ob_nbuild = 0
  real(kind=8), parameter :: ob_sgn(4) = [-1._8, 1._8, -1._8, 1._8]
  real(kind=8), allocatable, dimension(:,:)     :: ob_act, ob_yr
  real(kind=8), allocatable, dimension(:,:,:)   :: ob_w, ob_hn, ob_a, ob_c, ob_ub, ob_kd
  real(kind=8), allocatable, dimension(:,:,:,:) :: ob_phi
  ! obm_modes: shifts per bracket and pass of the multisection (a device thread per
  ! column may take 1: fewer divisions, more passes)
  integer(kind=4), parameter :: obm_nsec = 3
  ! imex_pc = 'modes' (pcm_on; section 'mode-split', pcm_*). Per b_ref rebuild (coef_version pcm_ver): pcm_phi the
  ! K = pcm_k fastest modes of each column in the solver's unknown (wr-orthonormal, wr = darea hv/n2c, rounded to
  ! FP32, held in real(8), with halos), pcm_act their activity, pcm_cm/pcm_ci/pcm_cb the 2-D operator Phi_m^T A Phi_m
  ! (A = W M, W = darea hv) in three parts: mass (centre), interior per unit c2 (centre, east, north; with halos),
  ! 'modal' faces per unit sqrt(c2) (centre); pcm_cmax the largest mode speeds. Per stage s and c2 (pcm_sver,
  ! pcm_sc2): pcm_dki = act/d_K (d_K the deflated diagonal of M), pcm_gi = (Phi^T W d_K Phi)^-1 per column, and the
  ! three V-cycle levels of each mode (pools pcm_e, pcm_cw, pcm_cs, pcm_di at offsets pcm_off(l), each
  ! (0:nx+1, 0:ny+1), the format of implicit_fs_mod's mg_* kernels); work: pcm_x, pcm_b, pcm_r (pools per mode),
  ! pcm_rc (rhs per mode), pcm_a (V-cycle result per mode), pcm_v, pcm_y (probe vectors); pcm_ffx/y the coarse face
  ! factors of levels 1, 2 (implicit_fs_mod's 'width' rule)
  logical :: pcm_on = .false.
  integer(kind=4), parameter :: pcm_nl = 3
  integer(kind=4) :: pcm_k = 0, pcm_ver = -1, pcm_sver(2) = -1, pcm_nbuild = 0, pcm_ntot = 0, pcm_ncorr = 0
  integer(kind=4) :: pcm_kmax = 0                  ! modes built per column (allocation), pcm_k <= pcm_kmax in use
  integer(kind=4) :: pcm_lev = 3                   ! V-cycle levels in use (pcm_build): 2 while the median mode-1
                                                   ! Courant number is <= pcm_cou_l3, else 3 (PRECOND_SCOPE sec. 4.3
                                                   ! reading 7: two levels are enough up to L^2 of about 3)
  real(kind=8), parameter :: pcm_cou_l3 = 1.5_8
  real(kind=4), allocatable, dimension(:,:,:,:) :: pcm_phi4   ! pcm_phi as real(4) (imex_pf_op4, imex_pf_up4)
  real(kind=8) :: pcm_sc2(2) = -1._8, pcm_tbuild = 0._8
  integer(kind=4) :: pcm_nx(0:pcm_nl-1) = 0, pcm_ny(0:pcm_nl-1) = 0, pcm_off(0:pcm_nl-1) = 0
  real(kind=8), allocatable, dimension(:,:,:,:)   :: pcm_phi, pcm_ci, pcm_dki, pcm_y
  real(kind=8), allocatable, dimension(:,:,:)     :: pcm_act, pcm_cm, pcm_cb, pcm_v, pcm_rc, pcm_a
  real(kind=8), allocatable, dimension(:,:,:,:,:) :: pcm_gi
  real(kind=8), allocatable, dimension(:,:,:)     :: pcm_e, pcm_cw, pcm_cs, pcm_di
  real(kind=8), allocatable, dimension(:)         :: pcm_ffx1, pcm_ffy1, pcm_ffx2, pcm_ffy2
  real(kind=8), allocatable, dimension(:,:)       :: pcm_x, pcm_b, pcm_r
  real(kind=8), allocatable, dimension(:)         :: pcm_cmax
  integer(kind=4) :: pcm_nprev(2) = 1              ! iterations of the stage's last fused 'modes' solve (early test)
  ! cost of the fused 'modes' application per rank [s] (IMEX_PCMT lines at the end of the run, pcm_tm_print):
  ! 1 update sweeps, 2 pcm_post, 3 first V-cycle exchanges, 4 other V-cycle exchanges, 5 V-cycles, 6 post loop,
  ! 7 pcm_zadd, 8 early stopping reductions, 9 V-cycle count, 10 operator sweeps p = z, 11 operator sweeps p = z + bp
  integer(kind=4), parameter :: pcm_ntm = 11
  real(kind=8) :: pcm_tm(pcm_ntm) = 0._8
  logical :: pcm_vfirst = .false.                  ! the next pcm_exchk is the V-cycle's first

contains

  !----------------------------------------------------------------------
  subroutine read_nml_imex_igw
    ! Read the IMEX_IGW_SETTINGS section of the namelist file (required in every run) and its
    ! required switch imex_igw. With imex_igw = .true.: check the weights and derive the per-stage
    ! weights from them. With .false.: the other keys are read (unknown or removed keys stop the
    ! run, as with .true.) and ignored, with a note.
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use namelist_open_mod, only: open_namelist_file
    use error_handling_mod, only: error_log
    use param, only: mynode
    implicit none
    integer(kind=4) :: namelist_unit, ios
    character(len=17) :: sr_name = "read_nml_imex_igw"
    character(len=200) :: msg
    character(len=1024) :: found
    logical :: imex_igw    ! the switch: .true. the IMEX step, .false. the stock step (imex_on)
    logical :: first, has_key
    namelist /IMEX_IGW_SETTINGS/ imex_igw,&
    &  imex_theta_p, imex_phi, imex_theta_c, imex_mu, imex_nu, imex_rho,&
    &  imex_am3_crv, imex_tol_pred, imex_tol_corr, imex_maxit,&
    &  imex_verbose, imex_solver_enabled, imex_allow_explicit, imex_selftest,&
    &  imex_n2_ref, imex_n2_taper, imex_warm,&
    &  imex_bref_hours, imex_bref_trigger, imex_setup_lag, imex_pcg_start, imex_pcg_fused, imex_solver_prec,&
    &  imex_stage_fused,&
    &  imex_redu, imex_rst_state, imex_mix_split, imex_corr_adv, imex_corr_adv_clip, imex_corr_adv_vimp,&
    &  imex_obc_mode, imex_obc_nmodes, imex_obc_q0, imex_obc_tref,&
    &  imex_obc_mprint, imex_obc_cmin, imex_pc, imex_pc_modes, imex_pc_dump, imex_pc_cou_on, imex_pc_cou_k,&
    &  imex_pc_smoother, imex_pc_levels, imex_pc_ncoarse, imex_corr_bt, imex_eos,&
    &  imex_diag_level, imex_pc_direct

    call open_namelist_file(namelist_unit)
    rewind(namelist_unit)
    msg = '' ; found = ''
    imex_igw = .false.
    read (unit=namelist_unit, nml=IMEX_IGW_SETTINGS, iostat=ios, iomsg=msg)
    has_key = .true.
    if (ios == 0) then
      ! imex_igw has no default: read the group again from the other start value; a key left out
      ! keeps the start value, so the two reads differ only then
      first = imex_igw
      imex_igw = .true.
      rewind(namelist_unit)
      read (unit=namelist_unit, nml=IMEX_IGW_SETTINGS, iostat=ios, iomsg=msg)
      has_key = imex_igw .eqv. first
    end if
    if (ios /= 0 .and. ios /= iostat_end) call removed_keys_set(namelist_unit, found)
    if (ios == 0 .and. has_key .and. .not. imex_igw) call other_keys_set(namelist_unit, found)
    close(namelist_unit)
    if (ios == iostat_end) then
      call error_log%raise_global(&
      &context=module_name//"/"//sr_name,&
      &info="the namelist file has no IMEX_IGW_SETTINGS section, which every namelist needs: add"&
      &//" &IMEX_IGW_SETTINGS imex_igw = .false. / (stock baroclinic step), or the group with"&
      &//" imex_igw = .true. (IMEX internal-wave step); see src/namelist.nml")
      return
    else if (ios /= 0 .and. len_trim(found) > 0) then
      call error_log%raise_global(&
      &context=module_name//"/"//sr_name,&
      &info="could not read the IMEX_IGW_SETTINGS section of the namelist file ("//trim(msg)//"). It sets"&
      &//" keys that were removed (2026-11-13; their former defaults are now fixed): "//trim(found)&
      &//". Delete them from the namelist: src/namelist.nml (section IMEX_IGW_SETTINGS) gives a sed"&
      &//" line that does it")
      return
    else if (ios /= 0) then
      call error_log%raise_global(&
      &context=module_name//"/"//sr_name,&
      &info="could not read the IMEX_IGW_SETTINGS section of the namelist file ("//trim(msg)//")")
      return
    else if (.not. has_key) then
      call error_log%raise_global(&
      &context=module_name//"/"//sr_name,&
      &info="the IMEX_IGW_SETTINGS section of the namelist file has no imex_igw, which is required:"&
      &//" set imex_igw = .true. (IMEX internal-wave step) or"&
      &//" imex_igw = .false. (stock baroclinic step)")
      return
    end if

    imex_on = imex_igw
    if (imex_on) then
      call check_settings(module_name//"/"//sr_name)
      call set_derived_weights
      if (mynode == 0) call print_settings
    else if (mynode == 0) then
      write(*,'(/1x,A)') 'IMEX_IGW: off (imex_igw = .false.)'
      if (len_trim(found) > 0) write(*,'(3x,A)') 'the other keys of IMEX_IGW_SETTINGS are ignored: '//trim(found)
    end if
  end subroutine read_nml_imex_igw

  !----------------------------------------------------------------------
  subroutine removed_keys_set(unit, found)
    ! After a failed read: the removed keys (removed_keys) that the namelist file's IMEX_IGW_SETTINGS
    ! group sets, as a comma-separated list (empty if none). A key counts where it starts an entry
    ! (after blanks or a comma) and is followed by '=' or '(' (comments after '!' are skipped)
    implicit none
    integer(kind=4), intent(in) :: unit
    character(len=*), intent(out) :: found
    character(len=1024) :: ln
    integer(kind=4) :: ios, k, p, q, c, n
    logical :: ingrp, last, hit(n_removed)

    found = '' ; hit = .false. ; ingrp = .false.
    rewind(unit)
    do
      read(unit, '(A)', iostat=ios) ln
      if (ios /= 0) exit
      c = index(ln, '!')
      if (c > 0) ln(c:) = ' '
      do p=1,len_trim(ln)                       ! lower case
        c = iachar(ln(p:p))
        if (c >= iachar('A') .and. c <= iachar('Z')) ln(p:p) = achar(c + 32)
      enddo
      if (.not. ingrp) then                     ! the group starts (entries may follow on the line)
        p = index(ln, '&imex_igw_settings')
        if (p == 0) cycle
        ingrp = .true.
        ln = ln(p+18:)
      end if
      last = index(ln, '/') > 0                 ! the group ends on this line
      if (last) ln(index(ln, '/'):) = ' '
      do k=1,n_removed
        n = len_trim(removed_keys(k))
        p = 0
        do
          q = index(ln(p+1:), trim(removed_keys(k)))
          if (q == 0) exit
          p = p + q                                   ! the key starts at p
          if (p > 1) then
            if (ln(p-1:p-1) /= ' ' .and. ln(p-1:p-1) /= ',') cycle
          end if
          c = verify(ln(p+n:), ' ')                   ! the first non-blank after it
          if (c == 0) cycle
          if (ln(p+n+c-1:p+n+c-1) == '=' .or. ln(p+n+c-1:p+n+c-1) == '(') hit(k) = .true.
        enddo
      enddo
      if (last) exit
    enddo
    do k=1,n_removed
      if (.not. hit(k)) cycle
      if (len_trim(found) > 0) then
        found = trim(found)//', '//trim(removed_keys(k))
      else
        found = trim(removed_keys(k))
      end if
    enddo
  end subroutine removed_keys_set

  !----------------------------------------------------------------------
  subroutine other_keys_set(unit, found)
    ! The keys other than imex_igw that the namelist file's IMEX_IGW_SETTINGS group sets, as a
    ! comma-separated list (empty if none; for the note that a run with imex_igw = .false. ignores
    ! them). A key is the name before an '=' (and its subscript, if any) outside quoted strings;
    ! comments after '!' are skipped
    implicit none
    integer(kind=4), intent(in) :: unit
    character(len=*), intent(out) :: found
    character(len=1024) :: ln
    character(len=64) :: key
    character(len=1) :: q
    integer(kind=4) :: ios, p, c, e, b, depth
    logical :: ingrp, last

    found = '' ; ingrp = .false.
    rewind(unit)
    do
      read(unit, '(A)', iostat=ios) ln
      if (ios /= 0) exit
      q = ' '
      do p=1,len_trim(ln)                       ! blank quoted strings, cut the comment, lower case
        if (q /= ' ') then
          if (ln(p:p) == q) q = ' '
          ln(p:p) = ' '
        else if (ln(p:p) == "'" .or. ln(p:p) == '"') then
          q = ln(p:p)
          ln(p:p) = ' '
        else if (ln(p:p) == '!') then
          ln(p:) = ' '
          exit
        else
          c = iachar(ln(p:p))
          if (c >= iachar('A') .and. c <= iachar('Z')) ln(p:p) = achar(c + 32)
        end if
      enddo
      if (.not. ingrp) then                     ! the group starts (entries may follow on the line)
        p = index(ln, '&imex_igw_settings')
        if (p == 0) cycle
        ingrp = .true.
        ln = ln(p+18:)
      end if
      last = index(ln, '/') > 0                 ! the group ends on this line
      if (last) ln(index(ln, '/'):) = ' '
      e = 0
      do
        p = index(ln(e+1:), '=')
        if (p == 0) exit
        e = e + p                               ! an '=' at e: the key ends before it
        b = e - 1
        do while (b > 0)                        ! blanks
          if (ln(b:b) /= ' ') exit
          b = b - 1
        enddo
        if (b > 0) then                         ! a subscript
          if (ln(b:b) == ')') then
            depth = 0
            do while (b > 0)
              if (ln(b:b) == ')') depth = depth + 1
              if (ln(b:b) == '(') depth = depth - 1
              b = b - 1
              if (depth == 0) exit
            enddo
            do while (b > 0)
              if (ln(b:b) /= ' ') exit
              b = b - 1
            enddo
          end if
        end if
        p = b                                   ! the name ends at b
        do while (p > 0)
          c = iachar(ln(p:p))
          if (.not. (ln(p:p) == '_' .or. (c >= iachar('a') .and. c <= iachar('z'))&
          &          .or. (c >= iachar('0') .and. c <= iachar('9')))) exit
          p = p - 1
        enddo
        if (p == b) cycle
        key = ln(p+1:b)
        if (trim(key) == 'imex_igw') cycle
        if (index(', '//trim(found)//',', ', '//trim(key)//',') > 0) cycle
        if (len_trim(found) + len_trim(key) + 2 > len(found)) cycle
        if (len_trim(found) > 0) then
          found = trim(found)//', '//trim(key)
        else
          found = trim(key)
        end if
      enddo
      if (last) exit
    enddo
  end subroutine other_keys_set

  !----------------------------------------------------------------------
  subroutine check_settings(context)
    ! Constraints on the weights and the allowed values of the keys. A violation is raised globally;
    ! roms_init's abort_check stops the run before the first step.
    use error_handling_mod, only: error_log
    use numerics_settings_mod, only: nonlin_eos
    implicit none
    character(len=*), intent(in) :: context
    real(kind=8), parameter :: tol = 1.e-12_8
    character(len=1024) :: info
    real(kind=8) :: theta_min

    if (abs(imex_theta_c + 0.5_8*imex_mu - imex_rho - 0.5_8) > tol) then
      write(info,'(A,ES22.14,A)') 'imex_theta_c + imex_mu/2 - imex_rho = ',&
      &imex_theta_c + 0.5_8*imex_mu - imex_rho,&
      &' must be 1/2 (corrector centred at n+1/2)'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    if (abs(imex_theta_c + imex_mu + imex_nu + imex_rho - 1._8) > tol) then
      write(info,'(A,ES22.14,A)') 'imex_theta_c + imex_mu + imex_nu + imex_rho = ',&
      &imex_theta_c + imex_mu + imex_nu + imex_rho, ' must be 1'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    ! theta_p < 0.5 is unstable with advection; verified members have
    ! theta_c in [0.5, 0.7]. imex_allow_explicit (tests) relaxes both to [0, 1].
    theta_min = merge(0._8, 0.5_8, imex_allow_explicit)
    call check_range('imex_theta_p', imex_theta_p, theta_min, 1._8)
    call check_range('imex_theta_c', imex_theta_c, theta_min, 1._8)
    call check_range('imex_phi', imex_phi, 0._8, 1._8)
    call check_range('imex_nu', imex_nu, 0._8, 1._8)
    call check_range('imex_rho', imex_rho, 0._8, 0.5_8)
    call check_range('imex_mu', imex_mu, -0.5_8, 1._8)   ! negative in set B'
    if (imex_verbose < 0 .or. imex_verbose > 2) then
      write(info,'(A,I0,A)') 'imex_verbose = ', imex_verbose, ' must be 0, 1 or 2'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    if (imex_pc_direct < 0 .or. imex_pc_direct > 1) then        ! (SL_BR1, R1)
      write(info,'(A,I0,A)') 'imex_pc_direct = ', imex_pc_direct, ' must be 0 or 1'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    if (imex_diag_level < -1 .or. imex_diag_level > 3) then
      write(info,'(A,I0,A)') 'imex_diag_level = ', imex_diag_level, ' must be -1 (not set), 0, 1, 2 or 3'
      call error_log%raise_global(context=context, info=trim(info))
    else if (imex_diag_level >= 0) then
      imex_dlev = imex_diag_level
      imex_verbose = 1                                            ! levels 1, 2
      if (imex_diag_level == 0) imex_verbose = 0
      if (imex_diag_level == 3) imex_verbose = 2
    end if
    if (imex_mix_split < 0 .or. imex_mix_split > 2) then
      write(info,'(A,I0,A)') 'imex_mix_split = ', imex_mix_split, ' must be 0, 1 or 2'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    if (imex_corr_adv < 0 .or. imex_corr_adv > 1) then
      write(info,'(A,I0,A)') 'imex_corr_adv = ', imex_corr_adv, ' must be 0 or 1'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    if (imex_corr_adv_clip < 0._8) then
      write(info,'(A,ES12.4,A)') 'imex_corr_adv_clip = ', imex_corr_adv_clip, ' must be >= 0 (0: off)'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    if (imex_corr_adv_vimp < 0 .or. imex_corr_adv_vimp > 1) then
      write(info,'(A,I0,A)') 'imex_corr_adv_vimp = ', imex_corr_adv_vimp, ' must be 0 or 1'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    if (imex_corr_bt /= 0 .and. imex_corr_bt /= 3) then      ! (SL_FD12; the free surface: init_arrays_imex_igw)
      write(info,'(A,I0,A)') 'imex_corr_bt = ', imex_corr_bt, ' must be 0 or 3 (1 and 2 were test values, not carried)'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    if (imex_corr_bt == 3 .and. (imex_corr_adv /= 1 .or. imex_mix_split /= 2)) then      ! (SL_FD12)
      write(info,'(A)') 'imex_corr_bt = 3 needs imex_corr_adv = 1 and imex_mix_split = 2'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    if (imex_corr_bt == 3 .and. imex_eos /= 2) call error_log%raise_global(context=context,&
    &info='imex_corr_bt = 3 needs imex_eos = 2 (its pass-1 X is imex_advb_rhs_eos_bt)')
    if (imex_eos /= 0 .and. imex_eos /= 2) then      ! (SL_KAPPA)
      write(info,'(A,I0,A)') 'imex_eos = ', imex_eos, ' must be 0 or 2 (1 was a test value, not carried)'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    ! (SL_PORT1, dev #514: SPLIT_EOS retired; eos = 'nonlinear' always has the split form rho1 + qp1 |z| ...)
    if (imex_eos >= 1 .and. .not. nonlin_eos) call error_log%raise_global(context=context,&
    &info="imex_eos = 2 needs eos = 'nonlinear' (NUMERICS_SETTINGS), the split form rho1")
    if (imex_eos >= 1 .and. imex_selftest /= 0) call error_log%raise_global(context=context,&
    &info='imex_eos = 2 is not supported with imex_selftest /= 0')
    if (imex_eos >= 1 .and. imex_n2_ref <= 0._8) call error_log%raise_global(context=context,&
    &info='imex_eos = 2 needs imex_n2_ref > 0 (the floor of N_c and N_1s)')
    if (imex_bref_trigger < 0._8) then
      write(info,'(A,ES12.4,A)') 'imex_bref_trigger = ', imex_bref_trigger, ' must be >= 0 (0: no on-demand rebuild)'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    bre_xinf = bre_model_xinf()                      ! (the weights' range checks above make it finite)
    if (imex_selftest /= 0 .and. imex_selftest /= 1) then
      write(info,'(A,I0,A)') 'imex_selftest = ', imex_selftest, ' must be 0 (none) or 1 (elliptic solver)'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    if (imex_n2_ref < 0._8 .or. imex_n2_taper < 0._8) call error_log%raise_global(context=context,&
    &info="imex_n2_ref and imex_n2_taper must be >= 0")
    if (imex_warm < 0 .or. imex_warm > 1) call error_log%raise_global(context=context,&
    &info="imex_warm must be 0 or 1")
    if (imex_bref_hours <= 0._8) call error_log%raise_global(context=context,&
    &info="imex_bref_hours must be positive")
    if (imex_setup_lag < 0 .or. imex_setup_lag > 1) call error_log%raise_global(context=context,&
    &info="imex_setup_lag must be 0 or 1")
    ! imex_setup_lag = 1 without the self-test; otherwise 0 (print_settings)
    lag_on = (imex_setup_lag == 1) .and. imex_selftest == 0
    if (imex_pcg_start < 0 .or. imex_pcg_start > 3) call error_log%raise_global(context=context,&
    &info="imex_pcg_start must be 0, 1, 2 or 3")
    pcg_start = imex_pcg_start
    if (imex_pcg_fused < 0 .or. imex_pcg_fused > 1) call error_log%raise_global(context=context,&
    &info="imex_pcg_fused must be 0 or 1")
    if (imex_solver_prec /= 4 .and. imex_solver_prec /= 8) call error_log%raise_global(context=context,&
    &info="imex_solver_prec must be 8 or 4")
    ! imex_pcg_fused = 1 with imex_pcg_start >= 2; otherwise 0
    pf_on = (imex_pcg_fused == 1) .and. pcg_start >= 2
    pf_prec = 8
    if (pf_on .and. imex_solver_prec == 4) pf_prec = 4
    pf_chk = pf_on .and. imex_verbose >= 2           ! (one FP64 operator application and a reduction per solve;
                                                     ! a check only: the solution and the step are unchanged)
    rh_on = imex_verbose >= 2                        ! IMEX_RH (scalars of the solve; the step is unchanged)
    if (rh_on .and. .not. allocated(rh_res)) then
      rh_n = imex_maxit
      allocate( rh_res(rh_n) ) ; rh_res = 0._8
    end if
    if (imex_stage_fused < 0 .or. imex_stage_fused > 1) call error_log%raise_global(context=context,&
    &info="imex_stage_fused must be 0 or 1")
    ! imex_stage_fused = 1 with the fused solve, theta_p, theta_c > 0 and the solver enabled; otherwise 0
    sf_on = (imex_stage_fused == 1) .and. pf_on .and. imex_theta_p > 0._8 .and. imex_theta_c > 0._8 .and.&
    &       imex_solver_enabled
    ! work arrays of the self-test (wa_grad) and of the stage path without sf_on, pf_chk and the self-test
    ! (wa_unf)
    wa_grad = (imex_selftest /= 0)
    wa_unf = (.not. sf_on) .or. pf_chk .or. (imex_selftest /= 0)
    if (imex_redu < 0 .or. imex_redu > 1) call error_log%raise_global(context=context,&
    &info="imex_redu must be 0 or 1")
    if (imex_rst_state < 0 .or. imex_rst_state > 1) call error_log%raise_global(context=context,&
    &info="imex_rst_state must be 0 or 1")
    ! imex_redu = 1 with the stage solves of imex_pcg_start >= 1; otherwise 0 (print_settings)
    redu_on = (imex_redu == 1) .and. pcg_start >= 1
    if (trim(imex_obc_mode) /= 'fixed' .and. trim(imex_obc_mode) /= 'modal' .and. trim(imex_obc_mode) /= 'auto')&
    &  call error_log%raise_global(context=context, info="imex_obc_mode = '"//trim(imex_obc_mode)//"' must be"&
    &//" 'fixed', 'modal' or 'auto'")
    ! what 'modal' needs: the solves (the faces live in the operator's fused kernels and the Jacobi
    ! diagonal), a stage-solve start other than 1, an open edge and the external velocity and density
    ! (use_m3_boundary_data, use_t_boundary_data)
    obm_supported = imex_solver_enabled .and. imex_pcg_start /= 1
    if (.not.use_m3_boundary_data .or. .not.use_t_boundary_data .or. .not.any_open_side) obm_supported = .false.
    if (trim(imex_obc_mode) == 'auto') then
      imex_obc_modal = obm_supported
    else
      imex_obc_modal = (trim(imex_obc_mode) == 'modal')
    end if
    if (trim(imex_obc_mode) == 'modal' .and. .not. obm_supported) call error_log%raise_global(context=context,&
    &info="imex_obc_mode = 'modal' needs the solver enabled, imex_pcg_start /= 1, an open edge,"&
    &//" use_m3_boundary_data and use_t_boundary_data")
    if (imex_obc_modal .and. (imex_obc_nmodes < 1 .or. imex_obc_nmodes > 20 .or. (imex_obc_q0 /= 0._8 .and.&
    &   (imex_obc_q0 < obm_q0min .or. imex_obc_q0 > 1._8)) .or. imex_obc_tref < 0._8 .or. imex_obc_mprint < 0))&
    &   call error_log%raise_global(context=context, info="imex_obc_nmodes must be in 1..20, imex_obc_q0 0 (off)"&
    &//" or in [0.2, 1] (the admittances are divided by q0), imex_obc_tref >= 0 and imex_obc_mprint >= 0")
    if (imex_obc_cmin < 0._8) call error_log%raise_global(context=context, info="imex_obc_cmin must be >= 0")
    if (trim(imex_pc) /= 'jacobi' .and. trim(imex_pc) /= 'modes') call error_log%raise_global(context=context,&
    &  info="imex_pc = '"//trim(imex_pc)//"' must be 'jacobi' or 'modes'")
    pcm_on = (trim(imex_pc) == 'modes')
    ! 'modes' (the default): the fused stage solve (imex_pcg_fused = 1, both storage kinds, with or without
    ! imex_stage_fused; imex_redu 0 or 1) or the unfused reference (imex_pcg_fused = 0, imex_redu = 0);
    ! imex_pcg_start 2 or 3, no self-test. The other solver settings are diagnostics: they stop here with a pointer
    ! to imex_pc = 'jacobi' (no silent fallback, so a run never uses another preconditioner than it asked for)
    if (pcm_on .and. (pcg_start < 2 .or. (redu_on .and. .not. pf_on) .or. imex_selftest /= 0))&
    &  call error_log%raise_global(context=context,&
    &  info="imex_pc = 'modes' (the default) does not support imex_pcg_start 0 or 1, imex_selftest = 1 or"&
    &//" imex_redu = 1 with imex_pcg_fused = 0: set imex_pc = 'jacobi' in IMEX_IGW_SETTINGS for these settings")
    if (pcm_on .and. (imex_pc_modes < 0 .or. imex_pc_modes > 4 .or. imex_pc_dump < 0 .or. imex_pc_cou_on < 0._8&
    &   .or. imex_pc_cou_k < 0._8 .or. (trim(imex_pc_smoother) /= 'rbgs' .and. trim(imex_pc_smoother) /= 'jacobi')&
    &   .or. (imex_pc_levels /= 0 .and. imex_pc_levels /= 2 .and. imex_pc_levels /= 3) .or. imex_pc_ncoarse < 1&
    &   .or. imex_pc_ncoarse > 2))&
    &  call error_log%raise_global(context=context,&
    &  info="imex_pc = 'modes' needs imex_pc_modes in 0..4, imex_pc_dump >= 0, imex_pc_cou_on, imex_pc_cou_k >= 0,"&
    &//" imex_pc_smoother 'rbgs' or 'jacobi', imex_pc_levels 0, 2 or 3 and imex_pc_ncoarse 1 or 2")
    if (imex_theta_p + imex_phi > 1._8 + tol) then
      write(info,'(A,ES22.14,A)') 'imex_theta_p + imex_phi = ',&
      &imex_theta_p + imex_phi, ' must be <= 1'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    if (imex_am3_crv < -tol .or. imex_am3_crv > 1._8/6._8 + tol) then
      write(info,'(A,ES22.14,A)') 'imex_am3_crv = ', imex_am3_crv,&
      &' must lie in [0, 1/6] (gamma = imex_am3_crv/2 in [0, 1/12])'
      call error_log%raise_global(context=context, info=trim(info))
    end if
    if (imex_tol_pred <= 0._8 .or. imex_tol_corr <= 0._8 .or. imex_maxit < 1) then
      call error_log%raise_global(context=context, info=&
      &'imex_tol_pred, imex_tol_corr and imex_maxit must be positive')
    end if

  contains

    subroutine check_range(name, val, lo, hi)
      character(len=*), intent(in) :: name
      real(kind=8), intent(in) :: val, lo, hi
      if (val < lo - tol .or. val > hi + tol) then
        write(info,'(A,A,ES22.14,A,F6.3,A,F6.3,A)') name, ' = ', val,&
        &' must lie in [', lo, ',', hi, ']'
        call error_log%raise_global(context=context, info=trim(info))
      end if
    end subroutine check_range
  end subroutine check_settings

  !----------------------------------------------------------------------
  subroutine set_derived_weights
    ! Per-stage weights for a regular step and for the first step of a
    ! run. The consumers get them through imex_begin_step.
    use scalars, only: AM3_crv
    implicit none
    real(kind=8) :: phi_1st, nu_1st

    AM3_crv = imex_am3_crv      ! the predictor's step (1-AM3_crv)*dt: pre_step3d, omega

    wpg_pred_reg  = [imex_theta_p + imex_phi, 1._8 - imex_theta_p - imex_phi]
    wflx_pred_reg = [imex_theta_p, imex_phi, 1._8 - imex_theta_p - imex_phi]
    wpg_corr_reg  = [imex_theta_c + imex_mu, imex_nu, imex_rho]
    wflx_corr_reg = [imex_theta_c, imex_mu, imex_nu, imex_rho]

    phi_1st = 1._8 - imex_theta_p
    nu_1st  = 1._8 - imex_theta_c - imex_mu
    wpg_pred_1st  = [1._8, 0._8]
    wflx_pred_1st = [imex_theta_p, phi_1st, 0._8]
    wpg_corr_1st  = [imex_theta_c + imex_mu, nu_1st, 0._8]
    wflx_corr_1st = [imex_theta_c, imex_mu, nu_1st, 0._8]

    wrhs_corr_reg = wflx_corr_reg
    wrhs_corr_1st = wflx_corr_1st

    wpg_pred = wpg_pred_1st ; wflx_pred = wflx_pred_1st
    wpg_corr = wpg_corr_1st ; wflx_corr = wflx_corr_1st ; wrhs_corr = wrhs_corr_1st
  end subroutine set_derived_weights

  !----------------------------------------------------------------------
  subroutine print_settings
    implicit none
    write(*,'(/1x,A)') 'IMEX_IGW: on (imex_igw = .true.), implicit internal-wave terms'
    write(*,'(3x,A,3F10.5)') 'predictor theta_p, phi, 1-theta_p-phi   =',&
    &imex_theta_p, imex_phi, 1._8 - imex_theta_p - imex_phi
    write(*,'(3x,A,4F10.5)') 'corrector theta_c, mu, nu, rho          =',&
    &imex_theta_c, imex_mu, imex_nu, imex_rho
    write(*,'(3x,A,4F10.5)') 'corrector transport (n+1, *, n, n-1)    =', wflx_corr_reg
    write(*,'(3x,A,F18.15)') 'imex_am3_crv =', imex_am3_crv
    write(*,'(3x,A,ES10.3,A,ES10.3,A,I4)') 'imex_tol_pred =', imex_tol_pred, '  imex_tol_corr =', imex_tol_corr,&
    &'  imex_maxit =', imex_maxit
    write(*,'(3x,A,L2,A,L2,A,I2)') 'imex_solver_enabled =', imex_solver_enabled,&
    &'  imex_allow_explicit =', imex_allow_explicit, '  imex_selftest =', imex_selftest
    write(*,'(3x,A,I2,A,I2,A,I2)') 'imex_verbose =', imex_verbose, '  imex_warm =', imex_warm,&
    &'  imex_mix_split =', imex_mix_split
    if (imex_diag_level >= 0) write(*,'(3x,A,I2,A)') 'imex_diag_level =', imex_diag_level, ' (the'&
    &//' diagnostics level of IMEX, SL and the free surface; imex_verbose, sl_diag, fs_verbose follow it)'
    if (imex_pc_direct /= 0) write(*,'(3x,A,I2,A)') 'imex_pc_direct =', imex_pc_direct, ' (SL_BR1, R1: the 2-D mode'&
    &//' operators assembled directly, not probed)'
    write(*,'(3x,A,ES10.2)') "unknown eta = db/N2, operator N2 + c D_b D_b^T;  imex_n2_taper =", imex_n2_taper
    if (imex_corr_adv == 1) write(*,'(3x,A)') 'imex_corr_adv = 1: corrector rhs with the step''s advective'&
    &//' buoyancy change'
    if (imex_corr_adv == 1) write(*,'(3x,A,F7.3,A)') 'imex_corr_adv_clip =', imex_corr_adv_clip,&
    &' (largest Courant number of the face velocity X commands in a cell; 0 off)'
    if (imex_corr_adv == 1) write(*,'(3x,A,I2,A)') 'imex_corr_adv_vimp =', imex_corr_adv_vimp,&
    &' (X above vertical Courant number 1: 0 zero; 1 the tracer step''s implicit estimate)'
    if (imex_corr_adv /= 1 .and. imex_corr_adv_vimp == 1) write(*,'(3x,A)') 'imex_corr_adv_vimp = 1 has no'&
    &//' effect with imex_corr_adv = 0'
    if (imex_corr_bt == 3) write(*,'(3x,A,I2,A)') 'imex_corr_bt =', imex_corr_bt, ' (SL_FD12 test key: the two-way'&
    &//' pass: pass 0''s implicit force fed to the barotropic step, then 1''s solve; SL_BLOOP.md sec. 5)'
    if (imex_eos == 2) write(*,'(3x,A,I2,A)') 'imex_eos =', imex_eos, ' (SL_KAPPA test key: the operator''s N2'&
    &//' kappa N1ref, every coupling scaled by kappa = N_c/N_1s, the equation-of-state factor alone)'
    if (imex_obc_modal) write(*,'(3x,A,A,A,I3,A,F7.4,A,F10.1,A)') "imex_obc_mode = '",&
    &trim(imex_obc_mode), "' -> 'modal': imex_obc_nmodes =", imex_obc_nmodes, '  imex_obc_q0 =', imex_obc_q0,&
    &'  imex_obc_tref =', imex_obc_tref, ' s'
    if (imex_obc_modal .and. imex_obc_q0 > 0._8) write(*,'(3x,A,F7.4,A,F7.4,A)') 'imex_obc_q0: admittances'&
    &//' 1/(q0 c_m), factor', 1._8/imex_obc_q0, ', exact at normal incidence for omega0/f =',&
    &1._8/sqrt(1._8 - min(imex_obc_q0, 0.9999_8)**2), ' (q0 = 1: any frequency far above f)'
    if (imex_obc_modal .and. imex_obc_cmin > 0._8) write(*,'(3x,A,F8.4,A)') 'imex_obc_cmin =',&
    &imex_obc_cmin, ' m/s (cap on the admittances, 1/cmin)'
    if (.not. imex_obc_modal) write(*,'(3x,A,A,A)') "imex_obc_mode = '", trim(imex_obc_mode), "' -> 'fixed'"
    write(*,'(3x,A,I3,A,ES10.2,A)') "b_ref: smoothing passes", imex_bref_smooth, '  imex_n2_ref =', imex_n2_ref,&
    &" (floor on the operator's vertical coefficients)"
    write(*,'(3x,A,F7.3,A,I2)') 'imex_bref_hours =', imex_bref_hours, '  imex_setup_lag =', merge(1, 0, lag_on)
    write(*,'(3x,A,F7.4,A,F7.4,A,F7.4,A,F5.2,A)') 'imex_bref_trigger =', imex_bref_trigger, ' (0: off): b_ref also'&
    &//' rebuilt when the exposure E = e/x_inf exceeds it, x_inf =', bre_xinf, ' for these weights (e >',&
    &imex_bref_trigger*bre_xinf, '), at ages >=', imex_bref_minhours, ' h'
    if (imex_setup_lag == 1 .and. .not. lag_on) write(*,'(3x,A)') 'imex_setup_lag = 1 is not supported with'&
    &//' the self-test: coefficients every step (0)'
    write(*,'(3x,A,I2,A,I2,A,I2)') 'imex_pcg_start =', pcg_start, '  imex_pcg_fused =', merge(1, 0, pf_on),&
    &'  imex_solver_prec =', pf_prec
    if (imex_pcg_fused == 1 .and. .not. pf_on) write(*,'(3x,A)') "imex_pcg_fused = 1 needs imex_pcg_start >= 2:"&
    &//" imex_pcg_fused = 0"
    if (imex_solver_prec /= pf_prec) write(*,'(3x,A)') 'imex_solver_prec = 4 needs imex_pcg_fused = 1 in effect:'&
    &//' imex_solver_prec = 8'
    write(*,'(3x,A,I2)') 'imex_stage_fused =', merge(1, 0, sf_on)
    if (imex_stage_fused == 1 .and. .not. sf_on) write(*,'(3x,A)') 'imex_stage_fused = 1 needs imex_pcg_fused = 1'&
    &//' in effect, theta_p, theta_c > 0 and the solver enabled: imex_stage_fused = 0'
    write(*,'(3x,A,I2,A,I2)') 'imex_redu =', merge(1, 0, redu_on), '  imex_rst_state =', imex_rst_state
    if (pcm_on) write(*,'(3x,A,I2,A,2F6.2,A,A,A,L2)') "imex_pc = 'modes': mode-split preconditioner, imex_pc_modes =",&
    &imex_pc_modes, ' (0 automatic; thresholds on/K', imex_pc_cou_on, imex_pc_cou_k, '), smoother ',&
    &trim(imex_pc_smoother), ', fused', pf_on
    if (.not. pcm_on) write(*,'(3x,A)') "imex_pc = 'jacobi': Jacobi preconditioner"
    if (imex_redu == 1 .and. .not. redu_on) write(*,'(3x,A)') 'imex_redu = 1 needs imex_pcg_start >= 1 in'&
    &//' effect: imex_redu = 0'
    if (imex_allow_explicit) write(*,'(3x,A)')&
    &'WARNING: imex_allow_explicit = .true. relaxes theta_p, theta_c >= 0.5; for tests only.'
    write(*,*)
  end subroutine print_settings

  !----------------------------------------------------------------------
  subroutine init_arrays_imex_igw
    ! Allocate the PG stores and the n-1 velocity (zero until the first
    ! step initializes them from level n). Called per tile from
    ! init_arrays_tile, hence the allocated() guards.
    use param, only: lm, mm, nz
    use implicit_fs_mod, only: fs_on, fs_diag_set
    use error_handling_mod, only: error_log
    implicit none

    ! here and not in check_settings: the IMPLICIT_FS group is read after IMEX_IGW_SETTINGS
    if (imex_diag_level >= 0) call fs_diag_set(imex_diag_level)
    if (imex_corr_bt == 3 .and. .not. fs_on) then                                         ! (SL_FD12)
      call error_log%raise_global(context=module_name//"/init_arrays_imex_igw",&
      &info="imex_corr_bt = 3 needs the implicit free surface (fs_mode = 'implicit')")
      call error_log%abort_check()
    end if
    if (.not. allocated(pg_nm1_u)) then
      allocate( pg_nm1_u(GLOBAL_2D_ARRAY,nz) ); pg_nm1_u = 0._8
    end if
    if (.not. allocated(pg_nm1_v)) then
      allocate( pg_nm1_v(GLOBAL_2D_ARRAY,nz) ); pg_nm1_v = 0._8
    end if
    if (.not. allocated(pg_n_u)) then
      allocate( pg_n_u(GLOBAL_2D_ARRAY,nz) ); pg_n_u = 0._8
    end if
    if (.not. allocated(pg_n_v)) then
      allocate( pg_n_v(GLOBAL_2D_ARRAY,nz) ); pg_n_v = 0._8
    end if
    if (.not. allocated(pg_star_u)) then
      allocate( pg_star_u(GLOBAL_2D_ARRAY,nz) ); pg_star_u = 0._8
    end if
    if (.not. allocated(pg_star_v)) then
      allocate( pg_star_v(GLOBAL_2D_ARRAY,nz) ); pg_star_v = 0._8
    end if
    if (.not. allocated(u_nm1)) then
      allocate( u_nm1(GLOBAL_2D_ARRAY,nz) ); u_nm1 = 0._8
    end if
    if (.not. allocated(v_nm1)) then
      allocate( v_nm1(GLOBAL_2D_ARRAY,nz) ); v_nm1 = 0._8
    end if
    ! Elliptic solver (zero-initialized: ghost rows at physical edges are
    ! never written and stay zero, which is the Dirichlet value). The work
    ! arrays of the test modes only where those are selected (wa_grad, wa_unf).
    if (.not. allocated(cx)) then
      allocate( cx(GLOBAL_2D_ARRAY) ); cx = 0._8
      allocate( cy(GLOBAL_2D_ARRAY) ); cy = 0._8
      allocate( cxo(GLOBAL_2D_ARRAY), cyo(GLOBAL_2D_ARRAY) ); cxo = 0._8 ; cyo = 0._8
      allocate( act(GLOBAL_2D_ARRAY) ); act = 0._8
      allocate( darea(GLOBAL_2D_ARRAY) ); darea = 0._8
      allocate( wk_r(GLOBAL_2D_ARRAY,nz) ); wk_r = 0._8
      allocate( wk_z(GLOBAL_2D_ARRAY,nz) ); wk_z = 0._8
      allocate( wk_p(GLOBAL_2D_ARRAY,nz) ); wk_p = 0._8
      allocate( wk_q(GLOBAL_2D_ARRAY,nz) ); wk_q = 0._8
      allocate( dps(GLOBAL_2D_ARRAY,nz) ); dps = 0._8
      allocate( dpw(GLOBAL_2D_ARRAY,nz) ); dpw = 0._8
      allocate( wk_r0(GLOBAL_2D_ARRAY,nz) ); wk_r0 = 0._8
      allocate( dza(GLOBAL_2D_ARRAY,nz) ); dza = 0._8
      allocate( ad_bb(GLOBAL_2D_ARRAY,nz), ad_n2c(GLOBAL_2D_ARRAY,nz), ad_en2(GLOBAL_2D_ARRAY,nz),&
      &         ad_cz(GLOBAL_2D_ARRAY,0:nz), ad_cu(GLOBAL_2D_ARRAY,nz), ad_cv(GLOBAL_2D_ARRAY,nz),&
      &         ad_dd(GLOBAL_2D_ARRAY,nz), ad_act(GLOBAL_2D_ARRAY),&
      &         ad_n2k(GLOBAL_2D_ARRAY,nz), ad_n2t(GLOBAL_2D_ARRAY,nz) )
      ad_bb = 0._8 ; ad_n2c = 1._8 ; ad_en2 = 0._8 ; ad_cz = 0._8 ; ad_cu = 0._8 ; ad_cv = 0._8
      allocate( ad_czt(GLOBAL_2D_ARRAY,nz), ad_czb(GLOBAL_2D_ARRAY,nz) ) ; ad_czt = 0._8 ; ad_czb = 0._8
      ad_n2k = 1._8 ; ad_n2t = 1._8
      ad_dd = 0._8 ; ad_act = 0._8
      if (wa_grad) then                     ! the self-tests only
        allocate( dzx(GLOBAL_2D_ARRAY,nz) ); dzx = 0._8
        allocate( dzy(GLOBAL_2D_ARRAY,nz) ); dzy = 0._8
        allocate( wk_dz(GLOBAL_2D_ARRAY,nz) ); wk_dz = 0._8
        allocate( wk_div(GLOBAL_2D_ARRAY,nz) ); wk_div = 0._8
        allocate( rsh(GLOBAL_2D_ARRAY) ); rsh = 0._8
      end if
      if (wa_unf) then                      ! stage path without imex_stage_fused, diagnostics, self-tests
        allocate( wk_fu(GLOBAL_2D_ARRAY,nz) ); wk_fu = 0._8
        allocate( wk_fv(GLOBAL_2D_ARRAY,nz) ); wk_fv = 0._8
        allocate( wk_b(GLOBAL_2D_ARRAY,nz) ); wk_b = 0._8
        allocate( wk_dp(GLOBAL_2D_ARRAY,nz) ); wk_dp = 0._8
        allocate( wk_gx(GLOBAL_2D_ARRAY,nz) ); wk_gx = 0._8
        allocate( wk_gy(GLOBAL_2D_ARRAY,nz) ); wk_gy = 0._8
        allocate( ad_zc(GLOBAL_2D_ARRAY,nz), ad_dbar(GLOBAL_2D_ARRAY,nz), ad_fu(GLOBAL_2D_ARRAY,nz),&
        &         ad_fv(GLOBAL_2D_ARRAY,nz), ad_uf(GLOBAL_2D_ARRAY,nz), ad_vf(GLOBAL_2D_ARRAY,nz) )
        ad_zc = 0._8 ; ad_dbar = 0._8 ; ad_fu = 0._8 ; ad_fv = 0._8 ; ad_uf = 0._8 ; ad_vf = 0._8
      end if
      allocate( rshu(GLOBAL_2D_ARRAY) ); rshu = 0._8
      allocate( rshv(GLOBAL_2D_ARRAY) ); rshv = 0._8
      allocate( rd_c(GLOBAL_2D_ARRAY,rd_ms) ); rd_c = 0._8
    end if
  end subroutine init_arrays_imex_igw

  !----------------------------------------------------------------------
  subroutine imex_begin_step
    ! Called at the start of roms_step: select this step's weights. On the
    ! first step of a run (cold start, or any restart: the n-1 fields are
    ! not in the restart file yet) use the first-step weights (the *_reg sets)
    ! and set u_nm1, v_nm1 to level n (pg_nm1 has zero weight on that step).
    use scalars, only: iic, ntstart, forw_start, nstp
    use ocean_vars, only: u, v
    use timers, only: reg_tic, reg_toc, rg_imex_selftest
    use mpi_f08, only: mpi_wtime
    implicit none

    if (imex_selftest /= 0 .and. .not. selftest_done) then  ! once, on the model state after init
      call reg_tic(rg_imex_selftest)
      call imex_selftest_adj
      call reg_toc(rg_imex_selftest)
      selftest_done = .true.
    end if
    t_step_start = mpi_wtime()

    ! (exact restart with the IMEX state read, rst_read: an ordinary step; u^n-1 is the restart's
    ! earlier record, in slot 3-nstp, pg_nm1 and the solver state come from the file)
    first_step = ((iic == ntstart) .and. .not. rst_read) .or. (FIRST_TIME_STEP)
    if (first_step) then
      wpg_pred = wpg_pred_1st ; wflx_pred = wflx_pred_1st
      wpg_corr = wpg_corr_1st ; wflx_corr = wflx_corr_1st ; wrhs_corr = wrhs_corr_1st
      u_nm1 = u(:,:,:,nstp)
      v_nm1 = v(:,:,:,nstp)
    else
      wpg_pred = wpg_pred_reg ; wflx_pred = wflx_pred_reg
      wpg_corr = wpg_corr_reg ; wflx_corr = wflx_corr_reg ; wrhs_corr = wrhs_corr_reg
      if (iic == ntstart) then                ! rst_read
        u_nm1 = u(:,:,:,3-nstp)
        v_nm1 = v(:,:,:,3-nstp)
      end if
    end if
  end subroutine imex_begin_step

  !----------------------------------------------------------------------
  subroutine imex_pg_store_combine(stage, istr,iend,jstr,jend, ru,rv)
    ! Called at the end of prsgrd_tile: store the PG just computed as this
    ! stage's level (n in the predictor, * in the corrector) and replace
    ! ru, rv by the weighted explicit combination of the stored levels.
    ! ru, rv are prsgrd's private_scratch arrays, valid on istrU:iend x
    ! jstr:jend (u) and istr:iend x jstrV:jend (v).
    use param, only: ieast, iwest, jnorth, jsouth, np_xi, np_eta, nz
    use dimensions, only: inode, jnode
    use ocean_vars, only: hz
    implicit none
    integer(kind=4), intent(in) :: stage, istr, iend, jstr, jend
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY,nz), intent(inout) :: ru, rv
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY) :: scu, sru, shu, scv, srv, shv
    integer(kind=4) :: i, j, k

#include "compute_auxiliary_bounds.h"

    call tq_start
    ! Row by row (one pass through memory): per row j, store, combine and (in the same pass)
    ! the column sums of the current level, of the combination and of the face thickness
    ! (k ascending); then, while the row is in cache, ru += Hz_u (S_current - S_combined)/sum
    ! Hz_u (the IMEX weights act on the baroclinic part only: the depth mean of ru is the
    ! current stage's). On the first step wpg_pred = (1, 0) and wpg_corr(3) = 0: pg_nm1
    ! (zero-initialized) does not enter; imex_shift_levels sets it.
    do j=jstr,jend
      do i=istrU,iend
        scu(i,j) = 0._8 ; sru(i,j) = 0._8 ; shu(i,j) = 0._8
      enddo
      if (stage == imex_stage_pred) then
        do k=1,nz
          do i=istrU,iend
            pg_n_u(i,j,k) = ru(i,j,k)
            ru(i,j,k) = wpg_pred(1)*pg_n_u(i,j,k) + wpg_pred(2)*pg_nm1_u(i,j,k)
            scu(i,j) = scu(i,j) + pg_n_u(i,j,k)
            sru(i,j) = sru(i,j) + ru(i,j,k)
            shu(i,j) = shu(i,j) + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))
          enddo
        enddo
      else
        do k=1,nz
          do i=istrU,iend
            pg_star_u(i,j,k) = ru(i,j,k)
            ru(i,j,k) = wpg_corr(1)*pg_star_u(i,j,k) + wpg_corr(2)*pg_n_u(i,j,k)&
            &         + wpg_corr(3)*pg_nm1_u(i,j,k)
            scu(i,j) = scu(i,j) + pg_star_u(i,j,k)
            sru(i,j) = sru(i,j) + ru(i,j,k)
            shu(i,j) = shu(i,j) + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))
          enddo
        enddo
      end if
      do i=istrU,iend
        scu(i,j) = (scu(i,j) - sru(i,j))/shu(i,j)
      enddo
      do k=1,nz
        do i=istrU,iend
          ru(i,j,k) = ru(i,j,k) + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*scu(i,j)
        enddo
      enddo
    enddo
    do j=jstrV,jend
      do i=istr,iend
        scv(i,j) = 0._8 ; srv(i,j) = 0._8 ; shv(i,j) = 0._8
      enddo
      if (stage == imex_stage_pred) then
        do k=1,nz
          do i=istr,iend
            pg_n_v(i,j,k) = rv(i,j,k)
            rv(i,j,k) = wpg_pred(1)*pg_n_v(i,j,k) + wpg_pred(2)*pg_nm1_v(i,j,k)
            scv(i,j) = scv(i,j) + pg_n_v(i,j,k)
            srv(i,j) = srv(i,j) + rv(i,j,k)
            shv(i,j) = shv(i,j) + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
          enddo
        enddo
      else
        do k=1,nz
          do i=istr,iend
            pg_star_v(i,j,k) = rv(i,j,k)
            rv(i,j,k) = wpg_corr(1)*pg_star_v(i,j,k) + wpg_corr(2)*pg_n_v(i,j,k)&
            &         + wpg_corr(3)*pg_nm1_v(i,j,k)
            scv(i,j) = scv(i,j) + pg_star_v(i,j,k)
            srv(i,j) = srv(i,j) + rv(i,j,k)
            shv(i,j) = shv(i,j) + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
          enddo
        enddo
      end if
      do i=istr,iend
        scv(i,j) = (scv(i,j) - srv(i,j))/shv(i,j)
      enddo
      do k=1,nz
        do i=istr,iend
          rv(i,j,k) = rv(i,j,k) + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*scv(i,j)
        enddo
      enddo
    enddo
    call tq_mark(20)
  end subroutine imex_pg_store_combine

  !----------------------------------------------------------------------
  subroutine imex_pg_nm1_add(eu, ev)
    ! SL_ADV, before the corrector's prsgrd: pg_nm1 += the swept part of the carried n-1 momentum
    ! increment (sl_adv_mod's sl_eu, sl_ev, Hz-weighted as pg). pg_nm1 is not read after the
    ! corrector's combination (imex_shift_levels recycles its storage; the restart writes pg_n).
    use param, only: nz, lm, mm
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: eu, ev
    pg_nm1_u = pg_nm1_u + eu
    pg_nm1_v = pg_nm1_v + ev
  end subroutine imex_pg_nm1_add

  !----------------------------------------------------------------------
  subroutine imex_solve_stage(stage, dtau, cfbak)
    ! Elliptic correction of a stage. Called by all
    ! ranks.
    ! Predictor: from pre_step3d after the momentum predictor's vertical
    !   solve and before rivers and open-boundary values; u,v(nnew) are
    !   u*_expl [m/s]; dtau, cfbak are the predictor's step and LF-AM3
    !   memory weight (dt/2 and 0 on a first step).
    !     r0 = P[Flx_pred_expl, dtau] - cfbak dpw,  c2 = (theta_p dtau)^2
    !     u* += du,  du = -theta_p dtau grad(dp), Hz_u-weighted depth mean removed
    !     dps := dp  (linearized p* - p^n)
    ! Corrector: from step3d_uv1 after the vertical-mixing loop; u,v(nnew)
    !   are Hz_u u^n+1_expl.
    !     r0 = P[Flx_corr_expl, dt] - dps,          c2 = (theta_c dt)^2
    !     u(nnew) += Hz_u du,  du = -theta_c dt grad(dp), depth mean removed
    !     dpw := dps + dp  (linearized p^n+1 - p^n, next step's memory term)
    ! With c2 = 0 (no implicit weight) the solution is r0 itself (projected)
    ! and there is no correction.
    ! Both: b = -L_z r0 (A at c2 = 0), A dp = b by imex_pcg. Transports are
    ! projected (no Hz_u-weighted column mean), so W(top) = 0.
    ! In the code (adjoint form) buoyancy stands for pressure: P[Flx,
    ! dt_s] -> dt_s R(Flx) (the model's linearized buoyancy increment,
    ! N2 D), dp -> db, the solve (I + c2 N2 D D^T) db = r0 and du = -theta
    ! dt_s D^T db (imex_adj_*); dps, dpw hold buoyancy increments.
    use scalars, only: dt, nnew, nstp
    use param, only: nz
    use ocean_vars, only: u, v
    use roms_mpi, only: exchange_xxx
    use timers, only: reg_tic, reg_toc, rg_imex_solve_pred, rg_imex_solve_corr
    use mpi_f08, only: mpi_wtime
    implicit none
    integer(kind=4), intent(in) :: stage
    real(kind=8), intent(in), optional :: dtau, cfbak
    real(kind=8) :: c2, dts, theta, tol, cb, resid, tsv
    integer(kind=4) :: iters, rg, is, i, j, k

    if (.not. imex_solver_enabled) return
    rg = merge(rg_imex_solve_pred, rg_imex_solve_corr, stage == imex_stage_pred)
    call reg_tic(rg)
    call tq_start
    call imex_tlap(0)
    call imex_step_setup                    ! per step: computed by the first solve
    call imex_tlap(2)
    if (stage == imex_stage_corr .and. imex_corr_bt == 3 .and. fd_pass == 1) call imex_bt_faces   ! (SL_FD12) pass 1:
                                                                            ! rshu, rshv with Hz^n+1 (SL_FIX9)
    if (stage == imex_stage_corr .and. .not. fd_p0) then      ! the stale-b_ref exposure E; the on-demand rebuild
      ! (SL_FD12: once a step, on pass 1 only)
      call imex_bref_exposure                ! (timers bref_expo, bref_expo_red)
    end if
    if (imex_corr_adv == 1) then            ! the step's advective buoyancy change in the corrector rhs
      if (stage == imex_stage_pred) then
        call imex_advb_save                 ! rho_b at level n
      else if (imex_corr_bt == 3 .and. fd_pass == 1 .and. imex_eos >= 1) then
        call imex_advb_rhs_eos_bt(dt)       ! (SL_FD12) pass 1: imex_advb_rhs_eos's X with the depth-mean transport
                                            ! difference (SL_FIX9)
      else if (imex_eos >= 1) then
        call imex_advb_rhs_eos(dt)          ! (SL_EOSB) the same with rho1's changes as displacements (SL_KAPPA: 2 too)
      else
        call imex_advb_rhs(dt)              ! advb_mem = dps - X, the corrector's memory term
      end if
      call tq_mark(33)
    end if
    if (sf_on) then                         ! imex_stage_fused: rhs, solve and correction in imex_stage_sf
      if (stage == imex_stage_pred) then
        is = 1
        dts = dt ; cb = 0._8
        if (present(dtau)) dts = dtau
        if (present(cfbak)) cb = cfbak
        theta = imex_theta_p ; tol = imex_tol_pred
        if (imex_obc_modal) call obm_explicit(stage)      ! 'modal': explicit face values (imex_obc_pre)
        call imex_obc_pre   ! OBC values of the explicit u*
        call tq_mark(27)
      else
        is = 2
        dts = dt ; cb = 1._8
        theta = imex_theta_c ; tol = imex_tol_corr
        if (imex_obc_modal) call obm_explicit(stage)      ! 'modal': explicit face values (rhs bfix)
        call tq_mark(19)
      end if
      call exchange_xxx(u(:,:,:,nnew), v(:,:,:,nnew), 1, .false.)   ! faces iend+1, jend+1 only
      call tq_mark(12)
      call imex_tlap(1)
      c2 = (theta*dts)**2
      tsv = mpi_wtime() ; sv_t = [op_tapply, op_napply, pc_tapply, pc_napply, cb_tbuild]
      call imex_stage_sf(is, dts, cb, c2, theta*dts, tol, iters, resid)
      if (imex_obc_modal) call obm_correct(ps_h(:,:,:,ps_cur(is),is))   ! 'modal': face increments
      if (imex_verbose >= 1 .and. imex_dlev >= 2) call imex_solve_line(merge(imex_stage_fd0, is, fd_p0), iters,&
      &                                           resid, mpi_wtime() - tsv)   ! (SL_FD12: pass 0 as stage 3)
      call imex_tlap(5)
      st_n(is) = st_n(is) + 1
      st_it(is) = st_it(is) + iters
      st_itmax(is) = max(st_itmax(is), iters)
      if (resid > tol) st_bad = st_bad + 1
      if (imex_verbose >= 2) then               ! (diagnostics line only)
        do k=1,nz
          do j=jb0,jb1
            do i=ib0,ib1
              st_dp(is) = max(st_dp(is), abs(ps_h(i,j,k,ps_cur(is),is)))
            enddo
          enddo
        enddo
      end if
      call imex_tlap(6)
      call tq_mark(19)
      call reg_toc(rg)
      return
    end if
    wk_r0 = 0._8

    if (stage == imex_stage_pred) then
      is = 1
      dts = dt ; cb = 0._8
      if (present(dtau)) dts = dtau
      if (present(cfbak)) cb = cfbak
      theta = imex_theta_p ; tol = imex_tol_pred
      if (imex_obc_modal) call obm_explicit(stage)      ! 'modal': explicit face values (imex_obc_pre)
      call imex_obc_pre   ! OBC values of the explicit u*
      call tq_mark(27)
      call exchange_xxx(u(:,:,:,nnew), v(:,:,:,nnew), 1, .false.)   ! faces iend+1, jend+1 only
      call tq_mark(12)
      call imex_rhs_transport(wflx_pred, u(:,:,:,nnew), u(:,:,:,nstp), u_nm1,&
      &                       v(:,:,:,nnew), v(:,:,:,nstp), v_nm1)
      call imex_stage_increment(dts)   ! (closed faces zeroed in imex_rhs_transport)
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            wk_r0(i,j,k) = wk_r0(i,j,k) - cb*dpw(i,j,k)
          enddo
        enddo
      enddo
      call tq_mark(13)
    else
      is = 2
      dts = dt
      theta = imex_theta_c ; tol = imex_tol_corr
      if (imex_obc_modal) call obm_explicit(stage)      ! 'modal': explicit face values (rhs bfix)
      call tq_mark(19)
      call exchange_xxx(u(:,:,:,nnew), v(:,:,:,nnew), 1, .false.)   ! faces iend+1, jend+1 only
      call tq_mark(12)
      ! Flx_corr_expl = theta_c dn_u u(nnew) + Hz_u dn_u (mu u* + nu u^n + rho u^n-1)
      call imex_rhs_transport(wrhs_corr(2:4), u(:,:,:,3), u(:,:,:,nstp), u_nm1,&
      &                       v(:,:,:,3), v(:,:,:,nstp), v_nm1,&
      &                       wrhs_corr(1), u(:,:,:,nnew), v(:,:,:,nnew))
      call imex_stage_increment(dts)   ! (closed faces zeroed in imex_rhs_transport)
      if (imex_corr_adv == 1) then     ! memory term dps - X (imex_advb_rhs)
        do k=1,nz
          do j=jb0,jb1
            do i=ib0,ib1
              wk_r0(i,j,k) = wk_r0(i,j,k) - advb_mem(i,j,k)
            enddo
          enddo
        enddo
      else
        do k=1,nz
          do j=jb0,jb1
            do i=ib0,ib1
              wk_r0(i,j,k) = wk_r0(i,j,k) - dps(i,j,k)
            enddo
          enddo
        enddo
      end if
      call tq_mark(14)
    end if

    call imex_tlap(1)
    c2 = (theta*dts)**2
      if (c2 > 0._8) then
        if (pcg_start == 0) then   ! (imex_pcg_s scales r0 itself)
        do k=1,nz
          do j=jb0,jb1
            do i=ib0,ib1
              wk_b(i,j,k) = act(i,j)*wk_r0(i,j,k)/ad_n2c(i,j,k)
            enddo
          enddo
        enddo
        end if
        call tq_mark(15)
        tsv = mpi_wtime() ; sv_t = [op_tapply, op_napply, pc_tapply, pc_napply, cb_tbuild]
        if (pcg_start > 0) then
          call imex_pcg_s(is, wk_r0, c2, tol, imex_maxit, iters, resid)
        else if (imex_warm > 0) then
          call imex_pcg_warm(is, wk_b, wk_dp, c2, tol, imex_maxit, iters, resid)
        else
          call imex_pcg(wk_b, wk_dp, c2, tol, imex_maxit, iters, resid)
        end if
        if (imex_verbose >= 1 .and. imex_dlev >= 2) call imex_solve_line(merge(imex_stage_fd0, is, fd_p0), iters,&
        &                                           resid, mpi_wtime() - tsv)   ! (SL_FD12: pass 0 as stage 3)
        call imex_tlap(4)
        call imex_tlap(6)
        call tq_mark(16)
        call imex_correct_fused(stage, theta*dts)
        if (imex_obc_modal) call obm_correct(wk_dp)       ! 'modal': face increments
        call tq_mark(18)
        call imex_tlap(5)
      else
        wk_dp = wk_r0
        iters = 0 ; resid = 0._8
      end if
    if (stage == imex_stage_pred) then
      dps = wk_dp
    else
      dpw = dps + wk_dp
    end if

    st_n(is) = st_n(is) + 1
    st_it(is) = st_it(is) + iters
    st_itmax(is) = max(st_itmax(is), iters)
    if (resid > tol) st_bad = st_bad + 1
    if (imex_verbose >= 2) then               ! (diagnostics line only)
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            st_dp(is) = max(st_dp(is), abs(wk_dp(i,j,k)))
          enddo
        enddo
      enddo
    end if
    call imex_tlap(6)
    call tq_mark(19)
    call reg_toc(rg)
  end subroutine imex_solve_stage


  !----------------------------------------------------------------------
  subroutine imex_rhs_transport(w, ua, ub, uc, va, vb, vc, wm, um, vm)
    ! Projected rhs transports on the faces of the tile's cells into
    ! wk_fu (u-faces ib0:ib1+1 x jb0:jb1) and wk_fv (v-faces ib0:ib1 x
    ! jb0:jb1+1):  F = Hz_u dn_u (w1 ua + w2 ub + w3 uc) [+ wm dn_u um],
    ! ua..uc velocities [m/s], um (optional) Hz_u-weighted momentum; then
    ! F -= Hz_u sum_k(F)/sum_k(Hz_u) (no column mean: W(top) = 0).
    ! Velocities need current halos at the faces ib1+1, jb1+1.
    use param, only: lm, mm, nz
    use grid, only: dn_u, dm_v
    use ocean_vars, only: hz
    implicit none
    real(kind=8), intent(in) :: w(3)
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: ua, ub, uc, va, vb, vc
    real(kind=8), intent(in), optional :: wm
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in), optional :: um, vm
    real(kind=8), dimension(GLOBAL_2D_ARRAY) :: sf
    real(kind=8) :: wmom
    integer(kind=4) :: i, j, k
    logical :: mom

    mom = present(wm)
    wmom = 0._8
    if (mom) wmom = wm

    sf = 0._8
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          wk_fu(i,j,k) = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)&
          &*( w(1)*ua(i,j,k) + w(2)*ub(i,j,k) + w(3)*uc(i,j,k) )
        enddo
        if (mom) then
          do i=ib0,ib1+1
            wk_fu(i,j,k) = wk_fu(i,j,k) + wmom*dn_u(i,j)*um(i,j,k)
          enddo
        end if
        do i=ib0,ib1+1
          sf(i,j) = sf(i,j) + wk_fu(i,j,k)
        enddo
      enddo
    enddo
    ! corrector: at open-boundary faces u(nnew) still
    ! holds u^n-1 [m/s], not Hz_u u; the momentum term takes Hz_u u* instead
    if (mom) then
      do k=1,nz
        do j=jb0,jb1
          if (w_edge) call bfix_u(ib0, j, k)
          if (e_edge) call bfix_u(ib1+1, j, k)
        enddo
      enddo
    end if
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          if (cx(i,j) > 0._8) then           ! closed faces: zero
            wk_fu(i,j,k) = wk_fu(i,j,k) - 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*sf(i,j)*rshu(i,j)
          else
            wk_fu(i,j,k) = 0._8
          end if
        enddo
      enddo
    enddo

    sf = 0._8
    do k=1,nz
      do j=jb0,jb1+1
        do i=ib0,ib1
          wk_fv(i,j,k) = 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*dm_v(i,j)&
          &*( w(1)*va(i,j,k) + w(2)*vb(i,j,k) + w(3)*vc(i,j,k) )
        enddo
        if (mom) then
          do i=ib0,ib1
            wk_fv(i,j,k) = wk_fv(i,j,k) + wmom*dm_v(i,j)*vm(i,j,k)
          enddo
        end if
        do i=ib0,ib1
          sf(i,j) = sf(i,j) + wk_fv(i,j,k)
        enddo
      enddo
    enddo
    if (mom) then
      do k=1,nz
        do i=ib0,ib1
          if (s_edge) call bfix_v(i, jb0, k)
          if (n_edge) call bfix_v(i, jb1+1, k)
        enddo
      enddo
    end if
    do k=1,nz
      do j=jb0,jb1+1
        do i=ib0,ib1
          if (cy(i,j) > 0._8) then
            wk_fv(i,j,k) = wk_fv(i,j,k) - 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*sf(i,j)*rshv(i,j)
          else
            wk_fv(i,j,k) = 0._8
          end if
        enddo
      enddo
    enddo
  contains
    subroutine bfix_u(ii, jj, kk)
      ! ('modal': the face's explicit value obm_explicit instead of u*)
      integer(kind=4), intent(in) :: ii, jj, kk
      real(kind=8) :: d
      if (imex_obc_modal) then
        d = wmom*dn_u(ii,jj)*( 0.5_8*(Hz(ii,jj,kk)+Hz(ii-1,jj,kk))*obm_face_val(ii, jj, kk, 1, ua(ii,jj,kk))&
        &  - um(ii,jj,kk) )
      else
        d = wmom*dn_u(ii,jj)*( 0.5_8*(Hz(ii,jj,kk)+Hz(ii-1,jj,kk))*ua(ii,jj,kk) - um(ii,jj,kk) )
      end if
      wk_fu(ii,jj,kk) = wk_fu(ii,jj,kk) + d ; sf(ii,jj) = sf(ii,jj) + d
    end subroutine bfix_u
    subroutine bfix_v(ii, jj, kk)
      integer(kind=4), intent(in) :: ii, jj, kk
      real(kind=8) :: d
      if (imex_obc_modal) then
        d = wmom*dm_v(ii,jj)*( 0.5_8*(Hz(ii,jj,kk)+Hz(ii,jj-1,kk))*obm_face_val(ii, jj, kk, 2, va(ii,jj,kk))&
        &  - vm(ii,jj,kk) )
      else
        d = wmom*dm_v(ii,jj)*( 0.5_8*(Hz(ii,jj,kk)+Hz(ii,jj-1,kk))*va(ii,jj,kk) - vm(ii,jj,kk) )
      end if
      wk_fv(ii,jj,kk) = wk_fv(ii,jj,kk) + d ; sf(ii,jj) = sf(ii,jj) + d
    end subroutine bfix_v
  end subroutine imex_rhs_transport

  !----------------------------------------------------------------------
  subroutine imex_stage_increment(dts)
    ! wk_r0 += the linearized increment of the stage transport (wk_fu, wk_fv)
    ! over dts: buoyancy dts R(F) = dts N2 D(F) on the active cells.
    ! (the vertical term with each cell's floored interface values czt, czb: imex_cz_split)
    use param, only: nz
    implicit none
    real(kind=8), intent(in) :: dts
    real(kind=8) :: wm(ib0:ib1), w, d
    integer(kind=4) :: i, j, k
    ! D(F) row by row with the vertical recursion over k outermost per row
    ! (the i loops vectorize), accumulated into wk_r0 directly (no wk_q pass)
    do j=jb0,jb1
      wm = 0._8
      do k=1,nz
        do i=ib0,ib1
          w = 0._8
          if (k < nz) w = wm(i) - ( wk_fu(i+1,j,k)-wk_fu(i,j,k) + wk_fv(i,j+1,k)-wk_fv(i,j,k) )
          d = -ad_en2(i,j,k)*( ad_cu(i+1,j,k)*wk_fu(i+1,j,k) - ad_cu(i,j,k)*wk_fu(i,j,k)&
          &  + ad_cv(i,j+1,k)*wk_fv(i,j+1,k) - ad_cv(i,j,k)*wk_fv(i,j,k)&
          &  + ad_czt(i,j,k)*w - ad_czb(i,j,k)*wm(i) )
          wm(i) = w
          wk_r0(i,j,k) = wk_r0(i,j,k) + act(i,j)*dts*ad_n2c(i,j,k)*d
        enddo
      enddo
    enddo
  end subroutine imex_stage_increment

  !----------------------------------------------------------------------
  subroutine imex_advb_stats(c1, rhob, loc, xm, xl)
    ! imex_verbose >= 2, after the loops of imex_advb_rhs_b / _eos / _eos_bt: the
    ! IMEX_ADVB line's sums over the active cells (NW^2, X^2, dps^2, count) and the largest |X| with its global
    ! cell, with X = dps - advb_mem (the vimp_col cells' X too) and NW = c1 ga (rho_b - rho_b^n) - dps (c1 = ad_n2c,
    ! or eos_c1s for the eos routines); in the loops' cell order (j, i, k). Reads only (diagnostics); its own
    ! routine so that the loops' routines compile as before
    !DIR$ ATTRIBUTES NOINLINE :: imex_advb_stats
    use param, only: lm, mm, nz, isw_corn, jsw_corn
    use scalars, only: g, rho0
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: c1, rhob
    real(kind=8), intent(inout) :: loc(4), xm
    integer(kind=4), intent(inout) :: xl(3)
    real(kind=8) :: ga, nw, x
    integer(kind=4) :: i, j, k
    ga = -g/rho0
    do j=jb0,jb1
      do i=ib0,ib1
        if (act(i,j) <= 0._8) cycle
        do k=1,nz
          nw = c1(i,j,k)*ga*(rhob(i,j,k) - advb_rn(i,j,k)) - dps(i,j,k)
          x = dps(i,j,k) - advb_mem(i,j,k)
          loc(1) = loc(1) + nw*nw ; loc(2) = loc(2) + x*x ; loc(3) = loc(3) + dps(i,j,k)**2
          loc(4) = loc(4) + 1._8
          if (abs(x) > xm) then
            xm = abs(x) ; xl = [isw_corn + i, jsw_corn + j, k]
          end if
        enddo
      enddo
    enddo
  end subroutine imex_advb_stats

  !----------------------------------------------------------------------
  subroutine imex_advb_save
    ! eos = 'nonlinear': rho_b is rho1; eos = 'linear': rho (imex_advb_save_b)
    use eos_vars, only: rho1, rho
    use numerics_settings_mod, only: nonlin_eos
    implicit none
    if (nonlin_eos) then
      call imex_advb_save_b(rho1)
    else
      call imex_advb_save_b(rho)
    endif
  end subroutine imex_advb_save

  subroutine imex_advb_save_b(rhob)
    ! imex_corr_adv = 1, predictor solve: advb_rn := rho_b at level n (rho1 for eos = 'nonlinear', rho
    ! for 'linear'; main.F90 overwrites it with rho(nrhs = 3) after set_HUV1), for b* - b^n in
    ! imex_advb_rhs. Interior only.
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: rhob   ! rho1 or rho (imex_advb_save)
    integer(kind=4) :: i, j, k
    if (.not. allocated(advb_rn)) then
      allocate( advb_rn(GLOBAL_2D_ARRAY,nz), advb_bs(GLOBAL_2D_ARRAY,nz), advb_mem(GLOBAL_2D_ARRAY,nz) )
      advb_rn = 0._8 ; advb_bs = 0._8 ; advb_mem = 0._8
    end if
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          advb_rn(i,j,k) = rhob(i,j,k)
        enddo
      enddo
    enddo
  end subroutine imex_advb_save_b

  !----------------------------------------------------------------------
  subroutine imex_advb_rhs(dts)
    ! eos = 'nonlinear': rho_b is rho1; eos = 'linear': rho (imex_advb_rhs_b)
    use eos_vars, only: rho1, rho
    use numerics_settings_mod, only: nonlin_eos
    implicit none
    real(kind=8), intent(in) :: dts
    if (nonlin_eos) then
      call imex_advb_rhs_b(dts, rho1)
    else
      call imex_advb_rhs_b(dts, rho)
    endif
  end subroutine imex_advb_rhs

  subroutine imex_advb_rhs_b(dts, rhob)
    ! imex_corr_adv = 1, corrector solve (before its rhs): advb_mem := dps - X, the memory term that replaces
    ! dps in the corrector rhs (r0 = dt R(F_corr_expl) - advb_mem), with (eta units, eta = db/N2)
    !   X  = sqrt(s) act [ n2c dts (A(b*; F, W) - A(b_ref; PF, W_PF)) - NW ],   NW = n2c (b* - b^n) - dps.
    ! b = -g rho_b/rho0 (as b_ref); b* from rho_b(nrhs = 3) (rho_eos after set_HUV1), b^n from imex_advb_save.
    ! A(q; F, W) = the rate of change of q by the tracer corrector's advection in advective form,
    !   -pm pn/Hz sum_faces F (q_face - q_cell), q_face the UP3 face value of compute_horiz_tracer_fluxes.h
    !   (masked differences, edge extrapolation at physical edges, the inflow correction at open edges) and the
    !   thickness-aware U3 interface value of advection.F90 (t_vadv_up3); a constant q has A = 0.
    ! F = FlxU, FlxV (set_HUV1, level n+1/2; land and river faces left out through umask, vmask: a volume
    !   source enters with the cell's own b), W = We + Wi (omega after set_HUV1). Where the vertical Courant
    !   number dts pm pn |W|/min(Hz(k), Hz(k+1)) at either interface of a cell exceeds advb_czmax (1), on any
    !   step, the explicit U3 estimate overshoots (the tracer steps advect that part implicitly; on the
    !   Sargasso Sea an open-edge corner with vertical Courant numbers of 3-8 at the start of a run blew up
    !   within 4 steps from 2320 s with it). There, by imex_corr_adv_vimp:
    !   0: X = 0, so the implicit level stays b* + db as without the key (the stock loop below);
    !   1: X from b2, the tracer step's own estimate of b at n+1 (vimp_col, after the stock loop): b1 = b^n
    !      advanced by the explicit part (UP3 faces, U3 interfaces with We), then b2 from b1 by the implicit
    !      first-order upwind step with Wi, X = sqrt(s) act [ n2c (b2 - b* - dts A(b_ref; PF, W_PF)) + dps ].
    !      b2 lies within the column range of b1, but X is not bounded by that, by design: A(b_ref; PF, W_PF)
    !      is linear at any Courant number, as is the response that the solver adds, and X takes the excess
    !      out again.
    !   See docs/model_settings/implicit_internal_waves.md (imex_corr_adv_vimp).
    ! PF = F with its column mean removed per face as imex_rhs_transport does (closed faces 0), W_PF its
    !   column recursion (0 at the bottom and the top): A(b_ref; PF, W_PF) is the UP3 counterpart of the wave
    !   response R that the rhs carries with the IMEX weights, so X holds the advection of b* - b_ref by the
    !   whole flow and of b_ref by the depth-mean part of the flow, less the predictor's non-wave change NW.
    ! sqrt(s) = 1/ad_n2k (imex_n2_taper): a tapered cell gets X scaled as its wave forcing is.
    ! imex_corr_adv_clip > 0: |X| <= ad_xc, the cell's cap (adj_diag in imex_adj_setup).
    ! imex_verbose >= 2: one IMEX_ADVB line per step (rank 0): rms of NW, of X and of dps, max |X|; and where
    ! (global i, j, k; from the rank that holds it); with imex_corr_adv_vimp = 1 also an IMEX_VIMP line, the
    ! number of active cells that took X from vimp_col.
    !DIR$ ATTRIBUTES NOINLINE :: imex_advb_rhs_b
    use param, only: lm, mm, nz, mynode, ocean_grid_comm, isw_corn, jsw_corn
    use scalars, only: g, rho0, iic
    use ocean_vars, only: hz, flxu, flxv, we, wi
    use grid, only: pm, pn
    use grid, only: umask, vmask
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum, mpi_max
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: rhob   ! rho1 or rho (imex_advb_rhs)
    real(kind=8), intent(in) :: dts
    real(kind=8), allocatable, save :: fxs(:,:), fus(:,:), fxr(:,:), fur(:,:), fes(:,:,:), fvs(:,:,:),&
    &                                  fer(:,:,:), fvr(:,:,:), dd(:), cv(:)
    integer(kind=4), save :: na0 = 0, na1 = -1
    real(kind=8), parameter :: c6 = 0.1666666666666666_8
    real(kind=8), parameter :: advb_czmax = 1._8   ! vertical Courant number above which X = 0
    real(kind=8) :: ga, sf, hf, mk, rh(nz), cp(nz), cm(nz), qs(nz), qr(nz), ws(0:nz), wr(0:nz), fzs(0:nz),&
    &               fzr(0:nz), cz(0:nz), as, ar, rt, nw, x, hk, hkp, hkm, hkp2, loc(4), glob(4), xm, xmg
    real(kind=8) :: nv, nvg                         ! imex_corr_adv_vimp = 1: cells that took X from vimp_col
    integer(kind=4) :: i, j, k, i0, i1, s0, s1, st, ierr, xl(3)
    logical :: clip
    if (.not. allocated(fxs) .or. na0 /= ib0 .or. na1 /= ib1) then
      if (allocated(fxs)) deallocate(fxs, fus, fxr, fur, fes, fvs, fer, fvr, dd, cv)
      allocate( fxs(ib0:ib1+1,nz), fus(ib0:ib1+1,nz), fxr(ib0:ib1+1,nz), fur(ib0:ib1+1,nz),&
      &         fes(ib0:ib1,nz,2), fvs(ib0:ib1,nz,2), fer(ib0:ib1,nz,2), fvr(ib0:ib1,nz,2), dd(ib0-2:ib1+3),&
      &         cv(ib0-2:ib1+2) )
      na0 = ib0 ; na1 = ib1
    end if
    ga = -g/rho0
    ! b* on the owned cells and the ghost row/column at physical edges (rho_eos fills it from the
    ! boundary tracers), then the halos
    i0 = ib0 ; i1 = ib1 ; s0 = jb0 ; s1 = jb1
    if (w_edge) i0 = ib0-1
    if (e_edge) i1 = ib1+1
    if (s_edge) s0 = jb0-1
    if (n_edge) s1 = jb1+1
    do k=1,nz
      do j=s0,s1
        do i=i0,i1
          advb_bs(i,j,k) = ga*rhob(i,j,k)
        enddo
      enddo
    enddo
    call exchange_xxx(advb_bs)
    loc = 0._8 ; xm = 0._8 ; xl = 0 ; nv = 0._8
    clip = allocated(ad_xc)
    s0 = 1 ; s1 = 2
    call vrow(jb0, s0)
    do j=jb0,jb1
      call vrow(j+1, s1)
      call urow(j)
      do i=ib0,ib1
        ! column: transports W (b*) and W_PF (b_ref), U3 coefficients (advection.F90)
        ws(0) = 0._8 ; ws(nz) = 0._8 ; wr(0) = 0._8 ; wr(nz) = 0._8
        do k=1,nz-1
          wr(k) = wr(k-1) - ( fur(i+1,k)-fur(i,k) + fvr(i,k,s1)-fvr(i,k,s0) )
          hk = Hz(i,j,k) ; hkp = Hz(i,j,k+1)
          hkm = hk ; if (k >= 2) hkm = Hz(i,j,k-1)
          hkp2 = hkp ; if (k <= nz-2) hkp2 = Hz(i,j,k+2)
          rh(k) = 1._8/max(hk+hkp, 1.d-30)
          cp(k) = hk*hkp/max(hkm+hk+hkp, 1.d-30)
          cm(k) = hk*hkp/max(hk+hkp+hkp2, 1.d-30)
        enddo
        cz(0) = 0._8 ; cz(nz) = 0._8        ! vertical Courant number at the interfaces
        do k=1,nz-1
          ws(k) = We(i,j,k) + Wi(i,j,k)
          cz(k) = dts*pm(i,j)*pn(i,j)*abs(ws(k))/min(Hz(i,j,k), Hz(i,j,k+1))
        enddo
        do k=1,nz
          qs(k) = advb_bs(i,j,k) ; qr(k) = ad_bb(i,j,k)
        enddo
        call u3col(qs, ws, fzs)
        call u3col(qr, wr, fzr)
        do k=1,nz
          as = fxs(i+1,k) - qs(k)*fus(i+1,k) - fxs(i,k) + qs(k)*fus(i,k)&
          &  + fes(i,k,s1) - qs(k)*fvs(i,k,s1) - fes(i,k,s0) + qs(k)*fvs(i,k,s0)&
          &  + fzs(k) - qs(k)*ws(k) - fzs(k-1) + qs(k)*ws(k-1)
          ar = fxr(i+1,k) - qr(k)*fur(i+1,k) - fxr(i,k) + qr(k)*fur(i,k)&
          &  + fer(i,k,s1) - qr(k)*fvr(i,k,s1) - fer(i,k,s0) + qr(k)*fvr(i,k,s0)&
          &  + fzr(k) - qr(k)*wr(k) - fzr(k-1) + qr(k)*wr(k-1)
          rt = -pm(i,j)*pn(i,j)/Hz(i,j,k)*(as - ar)
          if (advb_sl) rt = rt + advb_slrt(i,j,k)       ! SL_ADV: the swept-volume change
          nw = ad_n2c(i,j,k)*ga*(rhob(i,j,k) - advb_rn(i,j,k)) - dps(i,j,k)
          x = act(i,j)/ad_n2k(i,j,k)*( ad_n2c(i,j,k)*dts*rt - nw )
          if (max(cz(k-1), cz(k)) > advb_czmax) x = 0._8   ! no explicit estimate (see above)
          if (clip) then                                   ! imex_corr_adv_clip
            if (abs(x) > ad_xc(i,j,k)) then
              x = sign(ad_xc(i,j,k), x) ; xc_cnt(1) = xc_cnt(1) + 1._8
            end if
            xc_cnt(2) = xc_cnt(2) + act(i,j)
          end if
          advb_mem(i,j,k) = dps(i,j,k) - x
          if (advb_lstat >= 2 .and. act(i,j) > 0._8) then   ! never taken: see advb_lstat
            loc(1) = loc(1) + nw*nw ; loc(2) = loc(2) + x*x ; loc(3) = loc(3) + dps(i,j,k)**2
            loc(4) = loc(4) + 1._8
            if (abs(x) > xm) then
              xm = abs(x) ; xl = [isw_corn + i, jsw_corn + j, k]
            end if
          end if
        enddo
        if (imex_corr_adv_vimp == 1) call vimp_col     ! the cells above advb_czmax (X = 0 so far)
      enddo
      st = s0 ; s0 = s1 ; s1 = st
    enddo
    if (imex_verbose >= 2) then
      call imex_advb_stats(ad_n2c, rhob, loc, xm, xl)  ! the line's statistics, after the loops that form X
      call mpi_allreduce(loc, glob, 4, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      call mpi_allreduce(xm, xmg, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
      glob(4) = max(glob(4), 1._8)
      if (mynode == 0) write(*,'(1x,A,I8,4ES12.4)') 'IMEX_ADVB step, rms NW, rms X, rms dps, max|X|:', iic,&
      &  sqrt(glob(1)/glob(4)), sqrt(glob(2)/glob(4)), sqrt(glob(3)/glob(4)), xmg
      if (xm == xmg .and. xmg > 0._8) write(*,'(1x,A,I8,A,3I5)') 'IMEX_ADVB step', iic, ' max|X| at (i,j,k)', xl
    end if
    if (imex_verbose >= 2 .and. imex_corr_adv_vimp == 1) then
      call mpi_allreduce(nv, nvg, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      if (mynode == 0) write(*,'(1x,A,I8,A,F12.0)') 'IMEX_VIMP step', iic, ' cells with X from vimp_col:', nvg
    end if
  contains
    subroutine vimp_col
      ! imex_corr_adv_vimp = 1, column (i, j) after the stock loop (its values for this column: qs, qr, wr, fzr,
      ! cz, rh, cp, cm; the face fluxes of row j in slots s0, s1). In the cells with an interface above
      ! advb_czmax, where the stock loop set X = 0, X from b2, the tracer step's estimate of b at n+1:
      !   b1 = b^n - c/Hz [UP3 faces and U3 interfaces with We of b*, advective form],   c = dts pm pn,
      !   Hz b2(k) + c [ min(Wi(k), 0) (b2(k+1) - b2(k)) + max(Wi(k-1), 0) (b2(k) - b2(k-1)) ] = Hz b1(k),
      ! the advective form of the tracer corrector's implicit vertical step (rows sum to Hz with non-positive
      ! off-diagonals: b2 stays within the column range of b1); X = sqrt(s) act [ n2c (b2 - b* - dts
      ! A(b_ref; PF, W_PF)) + dps ], clipped as in the stock loop (which has counted the cell)
      real(kind=8) :: wec(0:nz), fze(0:nz), b2(nz), tlo(nz), tup(nz), tdg(nz), cc, ase, arr, bet, xv
      integer(kind=4) :: kk
      if (maxval(cz) <= advb_czmax) return
      wec(0) = 0._8 ; wec(nz) = 0._8
      do kk=1,nz-1
        wec(kk) = We(i,j,kk)
      enddo
      call u3col(qs, wec, fze)
      cc = dts*pm(i,j)*pn(i,j)
      do kk=1,nz
        ase = fxs(i+1,kk) - qs(kk)*fus(i+1,kk) - fxs(i,kk) + qs(kk)*fus(i,kk)&
        &   + fes(i,kk,s1) - qs(kk)*fvs(i,kk,s1) - fes(i,kk,s0) + qs(kk)*fvs(i,kk,s0)&
        &   + fze(kk) - qs(kk)*wec(kk) - fze(kk-1) + qs(kk)*wec(kk-1)
        b2(kk) = ga*advb_rn(i,j,kk) - cc/Hz(i,j,kk)*ase
        if (advb_sl) b2(kk) = b2(kk) + dts*advb_slrt(i,j,kk)   ! SL_ADV: the swept-volume change
        tlo(kk) = 0._8 ; tup(kk) = 0._8
        if (kk > 1) tlo(kk) = -cc*max(Wi(i,j,kk-1), 0._8)
        if (kk < nz) tup(kk) = cc*min(Wi(i,j,kk), 0._8)
        tdg(kk) = Hz(i,j,kk) - tlo(kk) - tup(kk)
        b2(kk) = Hz(i,j,kk)*b2(kk)
      enddo
      do kk=2,nz                                     ! tridiagonal solve (Thomas)
        bet = tlo(kk)/tdg(kk-1)
        tdg(kk) = tdg(kk) - bet*tup(kk-1)
        b2(kk) = b2(kk) - bet*b2(kk-1)
      enddo
      b2(nz) = b2(nz)/tdg(nz)
      do kk=nz-1,1,-1
        b2(kk) = (b2(kk) - tup(kk)*b2(kk+1))/tdg(kk)
      enddo
      do kk=1,nz
        if (max(cz(kk-1), cz(kk)) <= advb_czmax) cycle
        arr = fxr(i+1,kk) - qr(kk)*fur(i+1,kk) - fxr(i,kk) + qr(kk)*fur(i,kk)&
        &   + fer(i,kk,s1) - qr(kk)*fvr(i,kk,s1) - fer(i,kk,s0) + qr(kk)*fvr(i,kk,s0)&
        &   + fzr(kk) - qr(kk)*wr(kk) - fzr(kk-1) + qr(kk)*wr(kk-1)
        xv = act(i,j)/ad_n2k(i,j,kk)*( ad_n2c(i,j,kk)*(b2(kk) - qs(kk) + dts*pm(i,j)*pn(i,j)/Hz(i,j,kk)*arr)&
        &    + dps(i,j,kk) )
        if (clip) then                                 ! imex_corr_adv_clip
          if (abs(xv) > ad_xc(i,j,kk)) then
            xv = sign(ad_xc(i,j,kk), xv) ; xc_cnt(1) = xc_cnt(1) + 1._8
          end if
        end if
        advb_mem(i,j,kk) = dps(i,j,kk) - xv
        nv = nv + act(i,j)
        if (advb_lstat >= 2 .and. act(i,j) > 0._8) then   ! never taken: see advb_lstat
          loc(2) = loc(2) + xv*xv
          if (abs(xv) > xm) then
            xm = abs(xv) ; xl = [isw_corn + i, jsw_corn + j, kk]
          end if
        end if
      enddo
    end subroutine vimp_col
    subroutine urow(jj)
      ! u-faces ib0:ib1+1 of row jj: b* flux fxs with F = FlxU (fus), b_ref flux fxr with PF (fur)
      integer(kind=4), intent(in) :: jj
      integer(kind=4) :: ii, kk
      do ii=ib0,ib1+1                       ! PF: column mean removed (imex_rhs_transport)
        sf = 0._8
        do kk=1,nz
          sf = sf + FlxU(ii,jj,kk)
        enddo
        do kk=1,nz
          mk = 1._8
          mk = umask(ii,jj)
          fus(ii,kk) = FlxU(ii,jj,kk)*mk
          fur(ii,kk) = 0._8
          if (cx(ii,jj) > 0._8) fur(ii,kk) = FlxU(ii,jj,kk) - 0.5_8*(Hz(ii,jj,kk)+Hz(ii-1,jj,kk))*sf*rshu(ii,jj)
        enddo
      enddo
      do kk=1,nz
        call uflux(jj, kk, advb_bs, fus(:,kk), fxs(:,kk))
        call uflux(jj, kk, ad_bb, fur(:,kk), fxr(:,kk))
      enddo
    end subroutine urow
    subroutine uflux(jj, kk, q, f, fx)
      ! UP3 flux at the u-faces of row jj, level kk (compute_horiz_tracer_fluxes.h, UPSTREAM_TS)
      integer(kind=4), intent(in) :: jj, kk
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: q
      real(kind=8), intent(in) :: f(ib0:ib1+1)
      real(kind=8), intent(out) :: fx(ib0:ib1+1)
      integer(kind=4) :: ii, ia, ib
      ia = ib0-1 ; ib = ib1+2
      if (w_edge) ia = ib0
      if (e_edge) ib = ib1+1
      do ii=ia,ib                           ! masked differences at the faces
        mk = 1._8
        mk = umask(ii,jj)
        dd(ii) = (q(ii,jj,kk) - q(ii-1,jj,kk))*mk
      enddo
      if (w_edge) dd(ib0-1) = dd(ib0)
      if (e_edge) dd(ib1+2) = dd(ib1+1)
      if (upstream_ts_land_curv) then       ! two copies of the loop: no test inside
        do ii=ib0-1,ib1+1                   ! curvature at the cells
          cv(ii) = dd(ii+1) - dd(ii)
          cv(ii) = cv(ii)*umask(ii,jj)*umask(ii+1,jj)
        enddo
      else
      do ii=ib0-1,ib1+1                     ! curvature at the cells
        cv(ii) = dd(ii+1) - dd(ii)
      enddo
      end if
      do ii=ib0,ib1+1
        fx(ii) = 0.5_8*(q(ii,jj,kk)+q(ii-1,jj,kk))*f(ii) - c6*( cv(ii-1)*max(f(ii),0._8) + cv(ii)*min(f(ii),0._8) )
      enddo
      if (obc_west) then
        if (w_edge) fx(ib0) = fx(ib0) + 0.5_8*(q(ib0-1,jj,kk)-q(ib0,jj,kk))*max(f(ib0),0._8)
      endif
      if (obc_east) then
        if (e_edge) fx(ib1+1) = fx(ib1+1) + 0.5_8*(q(ib1+1,jj,kk)-q(ib1,jj,kk))*min(f(ib1+1),0._8)
      endif
    end subroutine uflux
    subroutine vrow(jf, sl)
      ! v-faces of face row jf (cells jf-1, jf), into slot sl: b* flux fes with F = FlxV (fvs), b_ref flux fer
      ! with PF (fvr)
      integer(kind=4), intent(in) :: jf, sl
      integer(kind=4) :: ii, kk, jm, jp
      do ii=ib0,ib1                         ! PF: column mean removed (imex_rhs_transport)
        sf = 0._8
        do kk=1,nz
          sf = sf + FlxV(ii,jf,kk)
        enddo
        do kk=1,nz
          mk = 1._8
          mk = vmask(ii,jf)
          fvs(ii,kk,sl) = FlxV(ii,jf,kk)*mk
          fvr(ii,kk,sl) = 0._8
          if (cy(ii,jf) > 0._8) fvr(ii,kk,sl) = FlxV(ii,jf,kk) - 0.5_8*(Hz(ii,jf,kk)+Hz(ii,jf-1,kk))*sf*rshv(ii,jf)
        enddo
      enddo
      ! the differences at the faces jf-1 and jf+1, clamped to [jb0, jb1+1] at physical edges
      ! (the tracer code's extrapolation FE(jstr-1) = FE(jstr), FE(jend+2) = FE(jend+1))
      jm = jf-1 ; jp = jf+1
      if (s_edge) jm = max(jm, jb0)
      if (n_edge) jp = min(jp, jb1+1)
      do kk=1,nz
        do ii=ib0,ib1
          fes(ii,kk,sl) = vfx(advb_bs, fvs(ii,kk,sl), ii, jf, jm, jp, kk)
          fer(ii,kk,sl) = vfx(ad_bb, fvr(ii,kk,sl), ii, jf, jm, jp, kk)
        enddo
      enddo
    end subroutine vrow
    function vfx(q, ff, ii, jf, jm, jp, kk) result(fe)
      ! UP3 flux of q at v-face (ii, jf), level kk (compute_horiz_tracer_fluxes.h, UPSTREAM_TS)
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: q
      real(kind=8), intent(in) :: ff
      integer(kind=4), intent(in) :: ii, jf, jm, jp, kk
      real(kind=8) :: fe, m0, mmm, mmp, d0, dm, dp, cl, cr
      m0 = 1._8 ; mmm = 1._8 ; mmp = 1._8
      m0 = vmask(ii,jf) ; mmm = vmask(ii,jm) ; mmp = vmask(ii,jp)
      d0 = (q(ii,jf,kk) - q(ii,jf-1,kk))*m0
      dm = (q(ii,jm,kk) - q(ii,jm-1,kk))*mmm
      dp = (q(ii,jp,kk) - q(ii,jp-1,kk))*mmp
      cl = d0 - dm                          ! curvature at cell jf-1
      cr = dp - d0                          ! curvature at cell jf
      if (upstream_ts_land_curv) then
        cl = cl*vmask(ii,jf-1)*m0 ; cr = cr*m0*vmask(ii,jf+1)
      end if
      fe = 0.5_8*(q(ii,jf,kk)+q(ii,jf-1,kk))*ff - c6*( cl*max(ff,0._8) + cr*min(ff,0._8) )
      if (obc_south) then
        if (s_edge .and. jf == jb0) fe = fe + 0.5_8*(q(ii,jb0-1,kk)-q(ii,jb0,kk))*max(ff,0._8)
      endif
      if (obc_north) then
        if (n_edge .and. jf == jb1+1) fe = fe + 0.5_8*(q(ii,jb1+1,kk)-q(ii,jb1,kk))*min(ff,0._8)
      endif
    end function vfx
    subroutine u3col(q, w, fz)
      ! thickness-aware U3 vertical fluxes of one column (advection.F90, t_vadv_up3), rh, cp, cm set
      real(kind=8), intent(in) :: q(nz), w(0:nz)
      real(kind=8), intent(out) :: fz(0:nz)
      real(kind=8) :: dl(0:nz), tl, tpl, tmn
      integer(kind=4) :: kk
      dl(0) = 0._8 ; dl(nz) = 0._8
      do kk=1,nz-1
        dl(kk) = (q(kk+1) - q(kk))*rh(kk)
      enddo
      fz(0) = 0._8 ; fz(nz) = 0._8
      do kk=1,nz-1
        tl = (Hz(i,j,kk+1)*q(kk) + Hz(i,j,kk)*q(kk+1))*rh(kk)
        tpl = tl - cp(kk)*(dl(kk) - dl(kk-1))
        tmn = tl - cm(kk)*(dl(kk+1) - dl(kk))
        fz(kk) = tpl*max(w(kk),0._8) + tmn*min(w(kk),0._8)
      enddo
    end subroutine u3col
  end subroutine imex_advb_rhs_b

  !----------------------------------------------------------------------
  subroutine imex_bt_faces
    ! (SL_FIX9) imex_corr_bt = 3, pass 1 (the barotropic step has made Hz^n+1): rshu, rshv = 1/sum_k (face
    ! thickness) again with the current Hz, as imex_step_setup makes them at the predictor with Hz^n (its loops), so
    ! that the projections of the solve (rhs transports, PF, the correction's depth mean) are exact with Hz^n+1.
    ! rshu_op, rshv_op, hz_op (imex_setup_lag) are not touched
    !DIR$ ATTRIBUTES NOINLINE :: imex_bt_faces
    use ocean_vars, only: hz
    use param, only: nz
    implicit none
    integer(kind=4) :: i, j, k
    rshu = 0._8 ; rshv = 0._8
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          rshu(i,j) = rshu(i,j) + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))
        enddo
      enddo
      do j=jb0,jb1+1
        do i=ib0,ib1
          rshv(i,j) = rshv(i,j) + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
        enddo
      enddo
    enddo
    do j=jb0,jb1
      do i=ib0,ib1+1
        rshu(i,j) = 1._8/rshu(i,j)
      enddo
    enddo
    do j=jb0,jb1+1
      do i=ib0,ib1
        rshv(i,j) = 1._8/rshv(i,j)
      enddo
    enddo
  end subroutine imex_bt_faces

  !----------------------------------------------------------------------
  subroutine imex_advb_rhs_eos(dts)
    ! (SL_EOSB) imex_eos = 1: a copy of imex_advb_rhs (see there) in which X takes rho1's changes as displacements
    ! (SL_ADIAB.md sec. 6c.1): the state's terms over N_1s (eos_c1s), the reference's wave term over N1ref (eos_c1r),
    ! the taper as act sqrt(s) (eos_sq, before the scaling by R):
    !   X = sqrt(s) act { dts [A(b*; F, W) + slrt]/N_1s - dts A(b_ref; PF, W_PF)/N1ref - [(b* - b^n)/N_1s - dps] },
    ! and in a cell taken from vimp_col X = sqrt(s) act { (b2 - b*)/N_1s - dts A(b_ref; PF, W_PF)/N1ref + dps }.
    ! The cz test, the clip, advb_mem and the lines as imex_advb_rhs. Nothing else differs.
    ! (SL_KAPPA) imex_eos = 2 too, with eos_c1s = eos_c1r = 1/N1ref (imex_eos_setup2): imex_advb_rhs's X in exact
    ! arithmetic, which imex_advb_rhs itself would not give there (its act/ad_n2k carries kappa onto dps).
    !DIR$ ATTRIBUTES NOINLINE :: imex_advb_rhs_eos
    use eos_vars, only: rhob => rho1   ! (SL_PORT1: imex_eos 2 needs eos = 'nonlinear', where rho_b is rho1; was SPLIT_EOS)
    use param, only: lm, mm, nz, mynode, ocean_grid_comm, isw_corn, jsw_corn
    use scalars, only: g, rho0, iic
    use ocean_vars, only: hz, flxu, flxv, we, wi
    use grid, only: pm, pn
    use grid, only: umask, vmask
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum, mpi_max
    implicit none
    real(kind=8), intent(in) :: dts
    real(kind=8), allocatable, save :: fxs(:,:), fus(:,:), fxr(:,:), fur(:,:), fes(:,:,:), fvs(:,:,:),&
    &                                  fer(:,:,:), fvr(:,:,:), dd(:), cv(:)
    integer(kind=4), save :: na0 = 0, na1 = -1
    real(kind=8), parameter :: c6 = 0.1666666666666666_8
    real(kind=8), parameter :: advb_czmax = 1._8   ! vertical Courant number above which X = 0
    real(kind=8) :: ga, sf, hf, mk, rh(nz), cp(nz), cm(nz), qs(nz), qr(nz), ws(0:nz), wr(0:nz), fzs(0:nz),&
    &               fzr(0:nz), cz(0:nz), as, ar, rs, rr, nw, x, hk, hkp, hkm, hkp2, loc(4), glob(4), xm, xmg
    real(kind=8) :: nv, nvg                         ! imex_corr_adv_vimp = 1: cells that took X from vimp_col
    integer(kind=4) :: i, j, k, i0, i1, s0, s1, st, ierr, xl(3)
    logical :: clip
    if (.not. allocated(fxs) .or. na0 /= ib0 .or. na1 /= ib1) then
      if (allocated(fxs)) deallocate(fxs, fus, fxr, fur, fes, fvs, fer, fvr, dd, cv)
      allocate( fxs(ib0:ib1+1,nz), fus(ib0:ib1+1,nz), fxr(ib0:ib1+1,nz), fur(ib0:ib1+1,nz),&
      &         fes(ib0:ib1,nz,2), fvs(ib0:ib1,nz,2), fer(ib0:ib1,nz,2), fvr(ib0:ib1,nz,2), dd(ib0-2:ib1+3),&
      &         cv(ib0-2:ib1+2) )
      na0 = ib0 ; na1 = ib1
    end if
    ga = -g/rho0
    ! b* on the owned cells and the ghost row/column at physical edges (rho_eos fills it from the
    ! boundary tracers), then the halos
    i0 = ib0 ; i1 = ib1 ; s0 = jb0 ; s1 = jb1
    if (w_edge) i0 = ib0-1
    if (e_edge) i1 = ib1+1
    if (s_edge) s0 = jb0-1
    if (n_edge) s1 = jb1+1
    do k=1,nz
      do j=s0,s1
        do i=i0,i1
          advb_bs(i,j,k) = ga*rhob(i,j,k)
        enddo
      enddo
    enddo
    call exchange_xxx(advb_bs)
    loc = 0._8 ; xm = 0._8 ; xl = 0 ; nv = 0._8
    clip = allocated(ad_xc)
    s0 = 1 ; s1 = 2
    call vrow(jb0, s0)
    do j=jb0,jb1
      call vrow(j+1, s1)
      call urow(j)
      do i=ib0,ib1
        ! column: transports W (b*) and W_PF (b_ref), U3 coefficients (advection.F90)
        ws(0) = 0._8 ; ws(nz) = 0._8 ; wr(0) = 0._8 ; wr(nz) = 0._8
        do k=1,nz-1
          wr(k) = wr(k-1) - ( fur(i+1,k)-fur(i,k) + fvr(i,k,s1)-fvr(i,k,s0) )
          hk = Hz(i,j,k) ; hkp = Hz(i,j,k+1)
          hkm = hk ; if (k >= 2) hkm = Hz(i,j,k-1)
          hkp2 = hkp ; if (k <= nz-2) hkp2 = Hz(i,j,k+2)
          rh(k) = 1._8/max(hk+hkp, 1.d-30)
          cp(k) = hk*hkp/max(hkm+hk+hkp, 1.d-30)
          cm(k) = hk*hkp/max(hk+hkp+hkp2, 1.d-30)
        enddo
        cz(0) = 0._8 ; cz(nz) = 0._8        ! vertical Courant number at the interfaces
        do k=1,nz-1
          ws(k) = We(i,j,k) + Wi(i,j,k)
          cz(k) = dts*pm(i,j)*pn(i,j)*abs(ws(k))/min(Hz(i,j,k), Hz(i,j,k+1))
        enddo
        do k=1,nz
          qs(k) = advb_bs(i,j,k) ; qr(k) = ad_bb(i,j,k)
        enddo
        call u3col(qs, ws, fzs)
        call u3col(qr, wr, fzr)
        do k=1,nz
          as = fxs(i+1,k) - qs(k)*fus(i+1,k) - fxs(i,k) + qs(k)*fus(i,k)&
          &  + fes(i,k,s1) - qs(k)*fvs(i,k,s1) - fes(i,k,s0) + qs(k)*fvs(i,k,s0)&
          &  + fzs(k) - qs(k)*ws(k) - fzs(k-1) + qs(k)*ws(k-1)
          ar = fxr(i+1,k) - qr(k)*fur(i+1,k) - fxr(i,k) + qr(k)*fur(i,k)&
          &  + fer(i,k,s1) - qr(k)*fvr(i,k,s1) - fer(i,k,s0) + qr(k)*fvr(i,k,s0)&
          &  + fzr(k) - qr(k)*wr(k) - fzr(k-1) + qr(k)*wr(k-1)
          rs = -pm(i,j)*pn(i,j)/Hz(i,j,k)*as                 ! (SL_EOSB) the state's rate, A(b*; F, W)
          if (advb_sl) rs = rs + advb_slrt(i,j,k)       ! SL_ADV: the swept-volume change
          rr = pm(i,j)*pn(i,j)/Hz(i,j,k)*ar                  ! (SL_EOSB) -A(b_ref; PF, W_PF)
          nw = eos_c1s(i,j,k)*ga*(rhob(i,j,k) - advb_rn(i,j,k)) - dps(i,j,k)
          x = eos_sq(i,j,k)*( dts*(eos_c1s(i,j,k)*rs + eos_c1r(i,j,k)*rr) - nw )
          if (max(cz(k-1), cz(k)) > advb_czmax) x = 0._8   ! no explicit estimate (see above)
          if (clip) then                                   ! imex_corr_adv_clip
            if (abs(x) > ad_xc(i,j,k)) then
              x = sign(ad_xc(i,j,k), x) ; xc_cnt(1) = xc_cnt(1) + 1._8
            end if
            xc_cnt(2) = xc_cnt(2) + act(i,j)
          end if
          advb_mem(i,j,k) = dps(i,j,k) - x
          if (advb_lstat >= 2 .and. act(i,j) > 0._8) then   ! (SL_PBB) never taken: see advb_lstat
            loc(1) = loc(1) + nw*nw ; loc(2) = loc(2) + x*x ; loc(3) = loc(3) + dps(i,j,k)**2
            loc(4) = loc(4) + 1._8
            if (abs(x) > xm) then
              xm = abs(x) ; xl = [isw_corn + i, jsw_corn + j, k]
            end if
          end if
        enddo
        if (imex_corr_adv_vimp == 1) call vimp_col     ! the cells above advb_czmax (X = 0 so far)
      enddo
      st = s0 ; s0 = s1 ; s1 = st
    enddo
    if (imex_verbose >= 2) then
      call imex_advb_stats(eos_c1s, rhob, loc, xm, xl)  ! (SL_PBB) the line's statistics, after the loops that form X
      call mpi_allreduce(loc, glob, 4, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      call mpi_allreduce(xm, xmg, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
      glob(4) = max(glob(4), 1._8)
      if (mynode == 0) write(*,'(1x,A,I8,4ES12.4)') 'IMEX_ADVB step, rms NW, rms X, rms dps, max|X|:', iic,&
      &  sqrt(glob(1)/glob(4)), sqrt(glob(2)/glob(4)), sqrt(glob(3)/glob(4)), xmg
      if (xm == xmg .and. xmg > 0._8) write(*,'(1x,A,I8,A,3I5)') 'IMEX_ADVB step', iic, ' max|X| at (i,j,k)', xl
    end if
    if (imex_verbose >= 2 .and. imex_corr_adv_vimp == 1) then
      call mpi_allreduce(nv, nvg, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      if (mynode == 0) write(*,'(1x,A,I8,A,F12.0)') 'IMEX_VIMP step', iic, ' cells with X from vimp_col:', nvg
    end if
  contains
    subroutine vimp_col
      ! imex_corr_adv_vimp = 1, column (i, j) after the stock loop (its values for this column: qs, qr, wr, fzr,
      ! cz, rh, cp, cm; the face fluxes of row j in slots s0, s1). In the cells with an interface above
      ! advb_czmax, where the stock loop set X = 0, X from b2, the tracer step's estimate of b at n+1:
      !   b1 = b^n - c/Hz [UP3 faces and U3 interfaces with We of b*, advective form],   c = dts pm pn,
      !   Hz b2(k) + c [ min(Wi(k), 0) (b2(k+1) - b2(k)) + max(Wi(k-1), 0) (b2(k) - b2(k-1)) ] = Hz b1(k),
      ! the advective form of the tracer corrector's implicit vertical step (rows sum to Hz with non-positive
      ! off-diagonals: b2 stays within the column range of b1); X = sqrt(s) act [ (b2 - b*)/N_1s - dts
      ! A(b_ref; PF, W_PF)/N1ref + dps ] (SL_EOSB), clipped as in the stock loop (which has counted the cell)
      real(kind=8) :: wec(0:nz), fze(0:nz), b2(nz), tlo(nz), tup(nz), tdg(nz), cc, ase, arr, bet, xv
      integer(kind=4) :: kk
      if (maxval(cz) <= advb_czmax) return
      wec(0) = 0._8 ; wec(nz) = 0._8
      do kk=1,nz-1
        wec(kk) = We(i,j,kk)
      enddo
      call u3col(qs, wec, fze)
      cc = dts*pm(i,j)*pn(i,j)
      do kk=1,nz
        ase = fxs(i+1,kk) - qs(kk)*fus(i+1,kk) - fxs(i,kk) + qs(kk)*fus(i,kk)&
        &   + fes(i,kk,s1) - qs(kk)*fvs(i,kk,s1) - fes(i,kk,s0) + qs(kk)*fvs(i,kk,s0)&
        &   + fze(kk) - qs(kk)*wec(kk) - fze(kk-1) + qs(kk)*wec(kk-1)
        b2(kk) = ga*advb_rn(i,j,kk) - cc/Hz(i,j,kk)*ase
        if (advb_sl) b2(kk) = b2(kk) + dts*advb_slrt(i,j,kk)   ! SL_ADV: the swept-volume change
        tlo(kk) = 0._8 ; tup(kk) = 0._8
        if (kk > 1) tlo(kk) = -cc*max(Wi(i,j,kk-1), 0._8)
        if (kk < nz) tup(kk) = cc*min(Wi(i,j,kk), 0._8)
        tdg(kk) = Hz(i,j,kk) - tlo(kk) - tup(kk)
        b2(kk) = Hz(i,j,kk)*b2(kk)
      enddo
      do kk=2,nz                                     ! tridiagonal solve (Thomas)
        bet = tlo(kk)/tdg(kk-1)
        tdg(kk) = tdg(kk) - bet*tup(kk-1)
        b2(kk) = b2(kk) - bet*b2(kk-1)
      enddo
      b2(nz) = b2(nz)/tdg(nz)
      do kk=nz-1,1,-1
        b2(kk) = (b2(kk) - tup(kk)*b2(kk+1))/tdg(kk)
      enddo
      do kk=1,nz
        if (max(cz(kk-1), cz(kk)) <= advb_czmax) cycle
        arr = fxr(i+1,kk) - qr(kk)*fur(i+1,kk) - fxr(i,kk) + qr(kk)*fur(i,kk)&
        &   + fer(i,kk,s1) - qr(kk)*fvr(i,kk,s1) - fer(i,kk,s0) + qr(kk)*fvr(i,kk,s0)&
        &   + fzr(kk) - qr(kk)*wr(kk) - fzr(kk-1) + qr(kk)*wr(kk-1)
        xv = eos_sq(i,j,kk)*( eos_c1s(i,j,kk)*(b2(kk) - qs(kk)) + eos_c1r(i,j,kk)*dts*pm(i,j)*pn(i,j)/Hz(i,j,kk)*arr&
        &    + dps(i,j,kk) )
        if (clip) then                                 ! imex_corr_adv_clip
          if (abs(xv) > ad_xc(i,j,kk)) then
            xv = sign(ad_xc(i,j,kk), xv) ; xc_cnt(1) = xc_cnt(1) + 1._8
          end if
        end if
        advb_mem(i,j,kk) = dps(i,j,kk) - xv
        nv = nv + act(i,j)
        if (advb_lstat >= 2 .and. act(i,j) > 0._8) then   ! (SL_PBB) never taken: see advb_lstat
          loc(2) = loc(2) + xv*xv
          if (abs(xv) > xm) then
            xm = abs(xv) ; xl = [isw_corn + i, jsw_corn + j, kk]
          end if
        end if
      enddo
    end subroutine vimp_col
    subroutine urow(jj)
      ! u-faces ib0:ib1+1 of row jj: b* flux fxs with F = FlxU (fus), b_ref flux fxr with PF (fur)
      integer(kind=4), intent(in) :: jj
      integer(kind=4) :: ii, kk
      do ii=ib0,ib1+1                       ! PF: column mean removed (imex_rhs_transport)
        sf = 0._8
        do kk=1,nz
          sf = sf + FlxU(ii,jj,kk)
        enddo
        do kk=1,nz
          mk = 1._8
          mk = umask(ii,jj)
          fus(ii,kk) = FlxU(ii,jj,kk)*mk
          fur(ii,kk) = 0._8
          if (cx(ii,jj) > 0._8) fur(ii,kk) = FlxU(ii,jj,kk) - 0.5_8*(Hz(ii,jj,kk)+Hz(ii-1,jj,kk))*sf*rshu(ii,jj)
        enddo
      enddo
      do kk=1,nz
        call uflux(jj, kk, advb_bs, fus(:,kk), fxs(:,kk))
        call uflux(jj, kk, ad_bb, fur(:,kk), fxr(:,kk))
      enddo
    end subroutine urow
    subroutine uflux(jj, kk, q, f, fx)
      ! UP3 flux at the u-faces of row jj, level kk (compute_horiz_tracer_fluxes.h, UPSTREAM_TS)
      integer(kind=4), intent(in) :: jj, kk
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: q
      real(kind=8), intent(in) :: f(ib0:ib1+1)
      real(kind=8), intent(out) :: fx(ib0:ib1+1)
      integer(kind=4) :: ii, ia, ib
      ia = ib0-1 ; ib = ib1+2
      if (w_edge) ia = ib0
      if (e_edge) ib = ib1+1
      do ii=ia,ib                           ! masked differences at the faces
        mk = 1._8
        mk = umask(ii,jj)
        dd(ii) = (q(ii,jj,kk) - q(ii-1,jj,kk))*mk
      enddo
      if (w_edge) dd(ib0-1) = dd(ib0)
      if (e_edge) dd(ib1+2) = dd(ib1+1)
      do ii=ib0-1,ib1+1                     ! curvature at the cells
        cv(ii) = dd(ii+1) - dd(ii)
      enddo
      if (upstream_ts_land_curv) then       ! (SL_PORT1: was the cpp key UPSTREAM_TS_LAND_CURV, retired on dev)
        do ii=ib0-1,ib1+1
          cv(ii) = cv(ii)*umask(ii,jj)*umask(ii+1,jj)
        enddo
      end if
      do ii=ib0,ib1+1
        fx(ii) = 0.5_8*(q(ii,jj,kk)+q(ii-1,jj,kk))*f(ii) - c6*( cv(ii-1)*max(f(ii),0._8) + cv(ii)*min(f(ii),0._8) )
      enddo
      ! (SL_PORT1: obc_west, obc_east of OPEN_BOUNDARY_SETTINGS were the cpp keys OBC_WEST, OBC_EAST)
      if (obc_west .and. w_edge) fx(ib0) = fx(ib0) + 0.5_8*(q(ib0-1,jj,kk)-q(ib0,jj,kk))*max(f(ib0),0._8)
      if (obc_east .and. e_edge) fx(ib1+1) = fx(ib1+1) + 0.5_8*(q(ib1+1,jj,kk)-q(ib1,jj,kk))*min(f(ib1+1),0._8)
    end subroutine uflux
    subroutine vrow(jf, sl)
      ! v-faces of face row jf (cells jf-1, jf), into slot sl: b* flux fes with F = FlxV (fvs), b_ref flux fer
      ! with PF (fvr)
      integer(kind=4), intent(in) :: jf, sl
      integer(kind=4) :: ii, kk, jm, jp
      do ii=ib0,ib1                         ! PF: column mean removed (imex_rhs_transport)
        sf = 0._8
        do kk=1,nz
          sf = sf + FlxV(ii,jf,kk)
        enddo
        do kk=1,nz
          mk = 1._8
          mk = vmask(ii,jf)
          fvs(ii,kk,sl) = FlxV(ii,jf,kk)*mk
          fvr(ii,kk,sl) = 0._8
          if (cy(ii,jf) > 0._8) fvr(ii,kk,sl) = FlxV(ii,jf,kk) - 0.5_8*(Hz(ii,jf,kk)+Hz(ii,jf-1,kk))*sf*rshv(ii,jf)
        enddo
      enddo
      ! the differences at the faces jf-1 and jf+1, clamped to [jb0, jb1+1] at physical edges
      ! (the tracer code's extrapolation FE(jstr-1) = FE(jstr), FE(jend+2) = FE(jend+1))
      jm = jf-1 ; jp = jf+1
      if (s_edge) jm = max(jm, jb0)
      if (n_edge) jp = min(jp, jb1+1)
      do kk=1,nz
        do ii=ib0,ib1
          fes(ii,kk,sl) = vfx(advb_bs, fvs(ii,kk,sl), ii, jf, jm, jp, kk)
          fer(ii,kk,sl) = vfx(ad_bb, fvr(ii,kk,sl), ii, jf, jm, jp, kk)
        enddo
      enddo
    end subroutine vrow
    function vfx(q, ff, ii, jf, jm, jp, kk) result(fe)
      ! UP3 flux of q at v-face (ii, jf), level kk (compute_horiz_tracer_fluxes.h, UPSTREAM_TS)
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: q
      real(kind=8), intent(in) :: ff
      integer(kind=4), intent(in) :: ii, jf, jm, jp, kk
      real(kind=8) :: fe, m0, mmm, mmp, d0, dm, dp, cl, cr
      m0 = 1._8 ; mmm = 1._8 ; mmp = 1._8
      m0 = vmask(ii,jf) ; mmm = vmask(ii,jm) ; mmp = vmask(ii,jp)
      d0 = (q(ii,jf,kk) - q(ii,jf-1,kk))*m0
      dm = (q(ii,jm,kk) - q(ii,jm-1,kk))*mmm
      dp = (q(ii,jp,kk) - q(ii,jp-1,kk))*mmp
      cl = d0 - dm                          ! curvature at cell jf-1
      cr = dp - d0                          ! curvature at cell jf
      if (upstream_ts_land_curv) then       ! (SL_PORT1: was the cpp key UPSTREAM_TS_LAND_CURV, retired on dev)
        cl = cl*vmask(ii,jf-1)*m0 ; cr = cr*m0*vmask(ii,jf+1)
      end if
      fe = 0.5_8*(q(ii,jf,kk)+q(ii,jf-1,kk))*ff - c6*( cl*max(ff,0._8) + cr*min(ff,0._8) )
      ! (SL_PORT1: obc_south, obc_north of OPEN_BOUNDARY_SETTINGS were the cpp keys OBC_SOUTH, OBC_NORTH)
      if (obc_south .and. s_edge .and. jf == jb0) fe = fe + 0.5_8*(q(ii,jb0-1,kk)-q(ii,jb0,kk))*max(ff,0._8)
      if (obc_north .and. n_edge .and. jf == jb1+1) fe = fe + 0.5_8*(q(ii,jb1+1,kk)-q(ii,jb1,kk))*min(ff,0._8)
    end function vfx
    subroutine u3col(q, w, fz)
      ! thickness-aware U3 vertical fluxes of one column (advection.F90, t_vadv_up3), rh, cp, cm set
      real(kind=8), intent(in) :: q(nz), w(0:nz)
      real(kind=8), intent(out) :: fz(0:nz)
      real(kind=8) :: dl(0:nz), tl, tpl, tmn
      integer(kind=4) :: kk
      dl(0) = 0._8 ; dl(nz) = 0._8
      do kk=1,nz-1
        dl(kk) = (q(kk+1) - q(kk))*rh(kk)
      enddo
      fz(0) = 0._8 ; fz(nz) = 0._8
      do kk=1,nz-1
        tl = (Hz(i,j,kk+1)*q(kk) + Hz(i,j,kk)*q(kk+1))*rh(kk)
        tpl = tl - cp(kk)*(dl(kk) - dl(kk-1))
        tmn = tl - cm(kk)*(dl(kk+1) - dl(kk))
        fz(kk) = tpl*max(w(kk),0._8) + tmn*min(w(kk),0._8)
      enddo
    end subroutine u3col
  end subroutine imex_advb_rhs_eos

  !----------------------------------------------------------------------
  subroutine imex_advb_bt_eos(dts)
    ! (SL_FD12, tree fd12; SL_FIX9, SL_N3AMP.md sec. 6) imex_corr_bt = 3 with imex_eos = 2, from imex_advb_rhs_eos_bt
    ! once b* (advb_bs) has its halos: the term of X [eta units] that the depth-mean transport difference makes, with
    ! the factor of imex_advb_rhs_eos's state term, eos_sq eos_c1s (= act sqrt(s)/N1ref with imex_eos 2):
    !   advb_btx = eos_sq eos_c1s dts A_c(b*; dFm, dWm),
    ! A_c the centred advective change in advective form with imex_bcoef's face and interface values of b* (a
    ! uniform b* gives 0); dFm = Hz_f (DU_avg2 - sum_k FlxU)/sum_k Hz_f per open u-face (v likewise; umask, vmask as
    ! imex_advb_rhs's urow), FlxU set_HUV1's and DU_avg2 the barotropic step's of this step; dWm its omega: div
    ! recursion with the column's surplus spread over Hz, 0 at the bottom and the top. rshu, rshv (imex_bt_faces) are
    ! 1/sum_k Hz_f. DU_avg2, DV_avg2 are copied and exchanged: the barotropic step sets them on the tile's own faces
    ! (and on open edges), not on the neighbour's face ib1+1, jb1+1. (Tree fd8's imex_advb_bt, the same term with
    ! act/ad_n2k ad_n2c for imex_eos 0, is not carried.)
    !DIR$ ATTRIBUTES NOINLINE :: imex_advb_bt_eos
    use param, only: lm, mm, nz
    use ocean_vars, only: hz, flxu, flxv
    use coupling, only: du_avg2, dv_avg2
    use grid, only: pm, pn
    use grid, only: umask, vmask
    use roms_mpi, only: exchange_xxx
    implicit none
    real(kind=8), intent(in) :: dts
    real(kind=8) :: sf, mk, sd, sh, wm, wp, q, a, fw(nz), fe(nz), fs(nz), fn(nz)
    integer(kind=4) :: i, j, k, i1, j1
    if (.not. allocated(advb_btx)) then
      allocate( advb_btx(GLOBAL_2D_ARRAY,nz), bt_cu(GLOBAL_2D_ARRAY,nz), bt_cv(GLOBAL_2D_ARRAY,nz),&
      &         bt_cz(GLOBAL_2D_ARRAY,0:nz), bt_ru(GLOBAL_2D_ARRAY), bt_rv(GLOBAL_2D_ARRAY),&
      &         bt_du(GLOBAL_2D_ARRAY), bt_dv(GLOBAL_2D_ARRAY) )
      advb_btx = 0._8 ; bt_cu = 0._8 ; bt_cv = 0._8 ; bt_cz = 0._8 ; bt_ru = 0._8 ; bt_rv = 0._8
      bt_du = 0._8 ; bt_dv = 0._8
    end if
    call imex_bcoef(advb_bs, bt_cu, bt_cv, bt_cz)
    i1 = ib1 ; j1 = jb1
    if (e_edge) i1 = ib1+1
    if (n_edge) j1 = jb1+1
    do j=jb0,jb1
      do i=ib0,i1
        bt_du(i,j) = du_avg2(i,j)
      enddo
    enddo
    do j=jb0,j1
      do i=ib0,ib1
        bt_dv(i,j) = dv_avg2(i,j)
      enddo
    enddo
    call exchange_xxx(bt_du, bt_dv)
    do j=jb0,jb1                                  ! u-faces: the difference over the face's thickness
      do i=ib0,ib1+1
        sf = 0._8
        do k=1,nz
          sf = sf + FlxU(i,j,k)
        enddo
        mk = 1._8
        mk = umask(i,j)
        bt_ru(i,j) = 0._8
        if (cx(i,j) > 0._8) bt_ru(i,j) = (bt_du(i,j) - sf)*rshu(i,j)*mk
      enddo
    enddo
    do j=jb0,jb1+1                                ! v-faces
      do i=ib0,ib1
        sf = 0._8
        do k=1,nz
          sf = sf + FlxV(i,j,k)
        enddo
        mk = 1._8
        mk = vmask(i,j)
        bt_rv(i,j) = 0._8
        if (cy(i,j) > 0._8) bt_rv(i,j) = (bt_dv(i,j) - sf)*rshv(i,j)*mk
      enddo
    enddo
    do j=jb0,jb1
      do i=ib0,ib1
        sd = 0._8 ; sh = 0._8
        do k=1,nz
          fw(k) = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*bt_ru(i,j)
          fe(k) = 0.5_8*(Hz(i+1,j,k)+Hz(i,j,k))*bt_ru(i+1,j)
          fs(k) = 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*bt_rv(i,j)
          fn(k) = 0.5_8*(Hz(i,j+1,k)+Hz(i,j,k))*bt_rv(i,j+1)
          sd = sd + (fe(k)-fw(k)+fn(k)-fs(k)) ; sh = sh + Hz(i,j,k)
        enddo
        wm = 0._8
        do k=1,nz
          wp = 0._8
          if (k < nz) wp = wm - (fe(k)-fw(k)+fn(k)-fs(k)) + Hz(i,j,k)*sd/sh
          q = advb_bs(i,j,k)
          a = fe(k)*(bt_cu(i+1,j,k)-q) - fw(k)*(bt_cu(i,j,k)-q) + fn(k)*(bt_cv(i,j+1,k)-q) - fs(k)*(bt_cv(i,j,k)-q)&
          & + (bt_cz(i,j,k)-q)*wp - (bt_cz(i,j,k-1)-q)*wm
          advb_btx(i,j,k) = eos_sq(i,j,k)*eos_c1s(i,j,k)*dts*(-pm(i,j)*pn(i,j)/Hz(i,j,k)*a)
          wm = wp
        enddo
      enddo
    enddo
  end subroutine imex_advb_bt_eos

  !----------------------------------------------------------------------
  subroutine imex_advb_rhs_eos_bt(dts)
    ! (SL_FD12, tree fd12) imex_corr_bt = 3 with imex_eos = 2, pass 1: a copy of imex_advb_rhs_eos (see there) in
    ! which X takes advb_btx (imex_advb_bt_eos): in the stock loop before
    ! the cz test and the clip, in vimp_col before the clip. Its own routine, so that the statements of
    ! imex_advb_rhs_eos, which imex_corr_bt 0 and pass 0 run, stay compiled from tree fd11's source.
    !DIR$ ATTRIBUTES NOINLINE :: imex_advb_rhs_eos_bt
    use eos_vars, only: rhob => rho1   ! (SL_PORT1: imex_eos 2 needs eos = 'nonlinear', where rho_b is rho1; was SPLIT_EOS)
    use param, only: lm, mm, nz, mynode, ocean_grid_comm, isw_corn, jsw_corn
    use scalars, only: g, rho0, iic
    use ocean_vars, only: hz, flxu, flxv, we, wi
    use grid, only: pm, pn
    use grid, only: umask, vmask
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum, mpi_max
    implicit none
    real(kind=8), intent(in) :: dts
    real(kind=8), allocatable, save :: fxs(:,:), fus(:,:), fxr(:,:), fur(:,:), fes(:,:,:), fvs(:,:,:),&
    &                                  fer(:,:,:), fvr(:,:,:), dd(:), cv(:)
    integer(kind=4), save :: na0 = 0, na1 = -1
    real(kind=8), parameter :: c6 = 0.1666666666666666_8
    real(kind=8), parameter :: advb_czmax = 1._8   ! vertical Courant number above which X = 0
    real(kind=8) :: ga, sf, hf, mk, rh(nz), cp(nz), cm(nz), qs(nz), qr(nz), ws(0:nz), wr(0:nz), fzs(0:nz),&
    &               fzr(0:nz), cz(0:nz), as, ar, rs, rr, nw, x, hk, hkp, hkm, hkp2, loc(4), glob(4), xm, xmg
    real(kind=8) :: nv, nvg                         ! imex_corr_adv_vimp = 1: cells that took X from vimp_col
    integer(kind=4) :: i, j, k, i0, i1, s0, s1, st, ierr, xl(3)
    logical :: clip
    if (.not. allocated(fxs) .or. na0 /= ib0 .or. na1 /= ib1) then
      if (allocated(fxs)) deallocate(fxs, fus, fxr, fur, fes, fvs, fer, fvr, dd, cv)
      allocate( fxs(ib0:ib1+1,nz), fus(ib0:ib1+1,nz), fxr(ib0:ib1+1,nz), fur(ib0:ib1+1,nz),&
      &         fes(ib0:ib1,nz,2), fvs(ib0:ib1,nz,2), fer(ib0:ib1,nz,2), fvr(ib0:ib1,nz,2), dd(ib0-2:ib1+3),&
      &         cv(ib0-2:ib1+2) )
      na0 = ib0 ; na1 = ib1
    end if
    ga = -g/rho0
    ! b* on the owned cells and the ghost row/column at physical edges (rho_eos fills it from the
    ! boundary tracers), then the halos
    i0 = ib0 ; i1 = ib1 ; s0 = jb0 ; s1 = jb1
    if (w_edge) i0 = ib0-1
    if (e_edge) i1 = ib1+1
    if (s_edge) s0 = jb0-1
    if (n_edge) s1 = jb1+1
    do k=1,nz
      do j=s0,s1
        do i=i0,i1
          advb_bs(i,j,k) = ga*rhob(i,j,k)
        enddo
      enddo
    enddo
    call exchange_xxx(advb_bs)
    call imex_advb_bt_eos(dts)                    ! (SL_FD12) advb_btx
    loc = 0._8 ; xm = 0._8 ; xl = 0 ; nv = 0._8
    clip = allocated(ad_xc)
    s0 = 1 ; s1 = 2
    call vrow(jb0, s0)
    do j=jb0,jb1
      call vrow(j+1, s1)
      call urow(j)
      do i=ib0,ib1
        ! column: transports W (b*) and W_PF (b_ref), U3 coefficients (advection.F90)
        ws(0) = 0._8 ; ws(nz) = 0._8 ; wr(0) = 0._8 ; wr(nz) = 0._8
        do k=1,nz-1
          wr(k) = wr(k-1) - ( fur(i+1,k)-fur(i,k) + fvr(i,k,s1)-fvr(i,k,s0) )
          hk = Hz(i,j,k) ; hkp = Hz(i,j,k+1)
          hkm = hk ; if (k >= 2) hkm = Hz(i,j,k-1)
          hkp2 = hkp ; if (k <= nz-2) hkp2 = Hz(i,j,k+2)
          rh(k) = 1._8/max(hk+hkp, 1.d-30)
          cp(k) = hk*hkp/max(hkm+hk+hkp, 1.d-30)
          cm(k) = hk*hkp/max(hk+hkp+hkp2, 1.d-30)
        enddo
        cz(0) = 0._8 ; cz(nz) = 0._8        ! vertical Courant number at the interfaces
        do k=1,nz-1
          ws(k) = We(i,j,k) + Wi(i,j,k)
          cz(k) = dts*pm(i,j)*pn(i,j)*abs(ws(k))/min(Hz(i,j,k), Hz(i,j,k+1))
        enddo
        do k=1,nz
          qs(k) = advb_bs(i,j,k) ; qr(k) = ad_bb(i,j,k)
        enddo
        call u3col(qs, ws, fzs)
        call u3col(qr, wr, fzr)
        do k=1,nz
          as = fxs(i+1,k) - qs(k)*fus(i+1,k) - fxs(i,k) + qs(k)*fus(i,k)&
          &  + fes(i,k,s1) - qs(k)*fvs(i,k,s1) - fes(i,k,s0) + qs(k)*fvs(i,k,s0)&
          &  + fzs(k) - qs(k)*ws(k) - fzs(k-1) + qs(k)*ws(k-1)
          ar = fxr(i+1,k) - qr(k)*fur(i+1,k) - fxr(i,k) + qr(k)*fur(i,k)&
          &  + fer(i,k,s1) - qr(k)*fvr(i,k,s1) - fer(i,k,s0) + qr(k)*fvr(i,k,s0)&
          &  + fzr(k) - qr(k)*wr(k) - fzr(k-1) + qr(k)*wr(k-1)
          rs = -pm(i,j)*pn(i,j)/Hz(i,j,k)*as                 ! (SL_EOSB) the state's rate, A(b*; F, W)
          if (advb_sl) rs = rs + advb_slrt(i,j,k)       ! SL_ADV: the swept-volume change
          rr = pm(i,j)*pn(i,j)/Hz(i,j,k)*ar                  ! (SL_EOSB) -A(b_ref; PF, W_PF)
          nw = eos_c1s(i,j,k)*ga*(rhob(i,j,k) - advb_rn(i,j,k)) - dps(i,j,k)
          x = eos_sq(i,j,k)*( dts*(eos_c1s(i,j,k)*rs + eos_c1r(i,j,k)*rr) - nw )
          x = x + advb_btx(i,j,k)                          ! (SL_FD12) the depth-mean transport difference
          if (max(cz(k-1), cz(k)) > advb_czmax) x = 0._8   ! no explicit estimate (see above)
          if (clip) then                                   ! imex_corr_adv_clip
            if (abs(x) > ad_xc(i,j,k)) then
              x = sign(ad_xc(i,j,k), x) ; xc_cnt(1) = xc_cnt(1) + 1._8
            end if
            xc_cnt(2) = xc_cnt(2) + act(i,j)
          end if
          advb_mem(i,j,k) = dps(i,j,k) - x
          if (advb_lstat >= 2 .and. act(i,j) > 0._8) then   ! (SL_PBB) never taken: see advb_lstat
            loc(1) = loc(1) + nw*nw ; loc(2) = loc(2) + x*x ; loc(3) = loc(3) + dps(i,j,k)**2
            loc(4) = loc(4) + 1._8
            if (abs(x) > xm) then
              xm = abs(x) ; xl = [isw_corn + i, jsw_corn + j, k]
            end if
          end if
        enddo
        if (imex_corr_adv_vimp == 1) call vimp_col     ! the cells above advb_czmax (X = 0 so far)
      enddo
      st = s0 ; s0 = s1 ; s1 = st
    enddo
    if (imex_verbose >= 2) then
      call imex_advb_stats(eos_c1s, rhob, loc, xm, xl)  ! (SL_PBB) the line's statistics, after the loops that form X
      call mpi_allreduce(loc, glob, 4, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      call mpi_allreduce(xm, xmg, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
      glob(4) = max(glob(4), 1._8)
      if (mynode == 0) write(*,'(1x,A,I8,4ES12.4)') 'IMEX_ADVB step, rms NW, rms X, rms dps, max|X|:', iic,&
      &  sqrt(glob(1)/glob(4)), sqrt(glob(2)/glob(4)), sqrt(glob(3)/glob(4)), xmg
      if (xm == xmg .and. xmg > 0._8) write(*,'(1x,A,I8,A,3I5)') 'IMEX_ADVB step', iic, ' max|X| at (i,j,k)', xl
    end if
    if (imex_verbose >= 2 .and. imex_corr_adv_vimp == 1) then
      call mpi_allreduce(nv, nvg, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      if (mynode == 0) write(*,'(1x,A,I8,A,F12.0)') 'IMEX_VIMP step', iic, ' cells with X from vimp_col:', nvg
    end if
  contains
    subroutine vimp_col
      ! imex_corr_adv_vimp = 1, column (i, j) after the stock loop (its values for this column: qs, qr, wr, fzr,
      ! cz, rh, cp, cm; the face fluxes of row j in slots s0, s1). In the cells with an interface above
      ! advb_czmax, where the stock loop set X = 0, X from b2, the tracer step's estimate of b at n+1:
      !   b1 = b^n - c/Hz [UP3 faces and U3 interfaces with We of b*, advective form],   c = dts pm pn,
      !   Hz b2(k) + c [ min(Wi(k), 0) (b2(k+1) - b2(k)) + max(Wi(k-1), 0) (b2(k) - b2(k-1)) ] = Hz b1(k),
      ! the advective form of the tracer corrector's implicit vertical step (rows sum to Hz with non-positive
      ! off-diagonals: b2 stays within the column range of b1); X = sqrt(s) act [ (b2 - b*)/N_1s - dts
      ! A(b_ref; PF, W_PF)/N1ref + dps ] (SL_EOSB), clipped as in the stock loop (which has counted the cell)
      real(kind=8) :: wec(0:nz), fze(0:nz), b2(nz), tlo(nz), tup(nz), tdg(nz), cc, ase, arr, bet, xv
      integer(kind=4) :: kk
      if (maxval(cz) <= advb_czmax) return
      wec(0) = 0._8 ; wec(nz) = 0._8
      do kk=1,nz-1
        wec(kk) = We(i,j,kk)
      enddo
      call u3col(qs, wec, fze)
      cc = dts*pm(i,j)*pn(i,j)
      do kk=1,nz
        ase = fxs(i+1,kk) - qs(kk)*fus(i+1,kk) - fxs(i,kk) + qs(kk)*fus(i,kk)&
        &   + fes(i,kk,s1) - qs(kk)*fvs(i,kk,s1) - fes(i,kk,s0) + qs(kk)*fvs(i,kk,s0)&
        &   + fze(kk) - qs(kk)*wec(kk) - fze(kk-1) + qs(kk)*wec(kk-1)
        b2(kk) = ga*advb_rn(i,j,kk) - cc/Hz(i,j,kk)*ase
        if (advb_sl) b2(kk) = b2(kk) + dts*advb_slrt(i,j,kk)   ! SL_ADV: the swept-volume change
        tlo(kk) = 0._8 ; tup(kk) = 0._8
        if (kk > 1) tlo(kk) = -cc*max(Wi(i,j,kk-1), 0._8)
        if (kk < nz) tup(kk) = cc*min(Wi(i,j,kk), 0._8)
        tdg(kk) = Hz(i,j,kk) - tlo(kk) - tup(kk)
        b2(kk) = Hz(i,j,kk)*b2(kk)
      enddo
      do kk=2,nz                                     ! tridiagonal solve (Thomas)
        bet = tlo(kk)/tdg(kk-1)
        tdg(kk) = tdg(kk) - bet*tup(kk-1)
        b2(kk) = b2(kk) - bet*b2(kk-1)
      enddo
      b2(nz) = b2(nz)/tdg(nz)
      do kk=nz-1,1,-1
        b2(kk) = (b2(kk) - tup(kk)*b2(kk+1))/tdg(kk)
      enddo
      do kk=1,nz
        if (max(cz(kk-1), cz(kk)) <= advb_czmax) cycle
        arr = fxr(i+1,kk) - qr(kk)*fur(i+1,kk) - fxr(i,kk) + qr(kk)*fur(i,kk)&
        &   + fer(i,kk,s1) - qr(kk)*fvr(i,kk,s1) - fer(i,kk,s0) + qr(kk)*fvr(i,kk,s0)&
        &   + fzr(kk) - qr(kk)*wr(kk) - fzr(kk-1) + qr(kk)*wr(kk-1)
        xv = eos_sq(i,j,kk)*( eos_c1s(i,j,kk)*(b2(kk) - qs(kk)) + eos_c1r(i,j,kk)*dts*pm(i,j)*pn(i,j)/Hz(i,j,kk)*arr&
        &    + dps(i,j,kk) )
        xv = xv + advb_btx(i,j,kk)                     ! (SL_FD12) the depth-mean transport difference
        if (clip) then                                 ! imex_corr_adv_clip
          if (abs(xv) > ad_xc(i,j,kk)) then
            xv = sign(ad_xc(i,j,kk), xv) ; xc_cnt(1) = xc_cnt(1) + 1._8
          end if
        end if
        advb_mem(i,j,kk) = dps(i,j,kk) - xv
        nv = nv + act(i,j)
        if (advb_lstat >= 2 .and. act(i,j) > 0._8) then   ! (SL_PBB) never taken: see advb_lstat
          loc(2) = loc(2) + xv*xv
          if (abs(xv) > xm) then
            xm = abs(xv) ; xl = [isw_corn + i, jsw_corn + j, kk]
          end if
        end if
      enddo
    end subroutine vimp_col
    subroutine urow(jj)
      ! u-faces ib0:ib1+1 of row jj: b* flux fxs with F = FlxU (fus), b_ref flux fxr with PF (fur)
      integer(kind=4), intent(in) :: jj
      integer(kind=4) :: ii, kk
      do ii=ib0,ib1+1                       ! PF: column mean removed (imex_rhs_transport)
        sf = 0._8
        do kk=1,nz
          sf = sf + FlxU(ii,jj,kk)
        enddo
        do kk=1,nz
          mk = 1._8
          mk = umask(ii,jj)
          fus(ii,kk) = FlxU(ii,jj,kk)*mk
          fur(ii,kk) = 0._8
          if (cx(ii,jj) > 0._8) fur(ii,kk) = FlxU(ii,jj,kk) - 0.5_8*(Hz(ii,jj,kk)+Hz(ii-1,jj,kk))*sf*rshu(ii,jj)
        enddo
      enddo
      do kk=1,nz
        call uflux(jj, kk, advb_bs, fus(:,kk), fxs(:,kk))
        call uflux(jj, kk, ad_bb, fur(:,kk), fxr(:,kk))
      enddo
    end subroutine urow
    subroutine uflux(jj, kk, q, f, fx)
      ! UP3 flux at the u-faces of row jj, level kk (compute_horiz_tracer_fluxes.h, UPSTREAM_TS)
      integer(kind=4), intent(in) :: jj, kk
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: q
      real(kind=8), intent(in) :: f(ib0:ib1+1)
      real(kind=8), intent(out) :: fx(ib0:ib1+1)
      integer(kind=4) :: ii, ia, ib
      ia = ib0-1 ; ib = ib1+2
      if (w_edge) ia = ib0
      if (e_edge) ib = ib1+1
      do ii=ia,ib                           ! masked differences at the faces
        mk = 1._8
        mk = umask(ii,jj)
        dd(ii) = (q(ii,jj,kk) - q(ii-1,jj,kk))*mk
      enddo
      if (w_edge) dd(ib0-1) = dd(ib0)
      if (e_edge) dd(ib1+2) = dd(ib1+1)
      do ii=ib0-1,ib1+1                     ! curvature at the cells
        cv(ii) = dd(ii+1) - dd(ii)
      enddo
      if (upstream_ts_land_curv) then       ! (SL_PORT1: was the cpp key UPSTREAM_TS_LAND_CURV, retired on dev)
        do ii=ib0-1,ib1+1
          cv(ii) = cv(ii)*umask(ii,jj)*umask(ii+1,jj)
        enddo
      end if
      do ii=ib0,ib1+1
        fx(ii) = 0.5_8*(q(ii,jj,kk)+q(ii-1,jj,kk))*f(ii) - c6*( cv(ii-1)*max(f(ii),0._8) + cv(ii)*min(f(ii),0._8) )
      enddo
      ! (SL_PORT1: obc_west, obc_east of OPEN_BOUNDARY_SETTINGS were the cpp keys OBC_WEST, OBC_EAST)
      if (obc_west .and. w_edge) fx(ib0) = fx(ib0) + 0.5_8*(q(ib0-1,jj,kk)-q(ib0,jj,kk))*max(f(ib0),0._8)
      if (obc_east .and. e_edge) fx(ib1+1) = fx(ib1+1) + 0.5_8*(q(ib1+1,jj,kk)-q(ib1,jj,kk))*min(f(ib1+1),0._8)
    end subroutine uflux
    subroutine vrow(jf, sl)
      ! v-faces of face row jf (cells jf-1, jf), into slot sl: b* flux fes with F = FlxV (fvs), b_ref flux fer
      ! with PF (fvr)
      integer(kind=4), intent(in) :: jf, sl
      integer(kind=4) :: ii, kk, jm, jp
      do ii=ib0,ib1                         ! PF: column mean removed (imex_rhs_transport)
        sf = 0._8
        do kk=1,nz
          sf = sf + FlxV(ii,jf,kk)
        enddo
        do kk=1,nz
          mk = 1._8
          mk = vmask(ii,jf)
          fvs(ii,kk,sl) = FlxV(ii,jf,kk)*mk
          fvr(ii,kk,sl) = 0._8
          if (cy(ii,jf) > 0._8) fvr(ii,kk,sl) = FlxV(ii,jf,kk) - 0.5_8*(Hz(ii,jf,kk)+Hz(ii,jf-1,kk))*sf*rshv(ii,jf)
        enddo
      enddo
      ! the differences at the faces jf-1 and jf+1, clamped to [jb0, jb1+1] at physical edges
      ! (the tracer code's extrapolation FE(jstr-1) = FE(jstr), FE(jend+2) = FE(jend+1))
      jm = jf-1 ; jp = jf+1
      if (s_edge) jm = max(jm, jb0)
      if (n_edge) jp = min(jp, jb1+1)
      do kk=1,nz
        do ii=ib0,ib1
          fes(ii,kk,sl) = vfx(advb_bs, fvs(ii,kk,sl), ii, jf, jm, jp, kk)
          fer(ii,kk,sl) = vfx(ad_bb, fvr(ii,kk,sl), ii, jf, jm, jp, kk)
        enddo
      enddo
    end subroutine vrow
    function vfx(q, ff, ii, jf, jm, jp, kk) result(fe)
      ! UP3 flux of q at v-face (ii, jf), level kk (compute_horiz_tracer_fluxes.h, UPSTREAM_TS)
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: q
      real(kind=8), intent(in) :: ff
      integer(kind=4), intent(in) :: ii, jf, jm, jp, kk
      real(kind=8) :: fe, m0, mmm, mmp, d0, dm, dp, cl, cr
      m0 = 1._8 ; mmm = 1._8 ; mmp = 1._8
      m0 = vmask(ii,jf) ; mmm = vmask(ii,jm) ; mmp = vmask(ii,jp)
      d0 = (q(ii,jf,kk) - q(ii,jf-1,kk))*m0
      dm = (q(ii,jm,kk) - q(ii,jm-1,kk))*mmm
      dp = (q(ii,jp,kk) - q(ii,jp-1,kk))*mmp
      cl = d0 - dm                          ! curvature at cell jf-1
      cr = dp - d0                          ! curvature at cell jf
      if (upstream_ts_land_curv) then       ! (SL_PORT1: was the cpp key UPSTREAM_TS_LAND_CURV, retired on dev)
        cl = cl*vmask(ii,jf-1)*m0 ; cr = cr*m0*vmask(ii,jf+1)
      end if
      fe = 0.5_8*(q(ii,jf,kk)+q(ii,jf-1,kk))*ff - c6*( cl*max(ff,0._8) + cr*min(ff,0._8) )
      ! (SL_PORT1: obc_south, obc_north of OPEN_BOUNDARY_SETTINGS were the cpp keys OBC_SOUTH, OBC_NORTH)
      if (obc_south .and. s_edge .and. jf == jb0) fe = fe + 0.5_8*(q(ii,jb0-1,kk)-q(ii,jb0,kk))*max(ff,0._8)
      if (obc_north .and. n_edge .and. jf == jb1+1) fe = fe + 0.5_8*(q(ii,jb1+1,kk)-q(ii,jb1,kk))*min(ff,0._8)
    end function vfx
    subroutine u3col(q, w, fz)
      ! thickness-aware U3 vertical fluxes of one column (advection.F90, t_vadv_up3), rh, cp, cm set
      real(kind=8), intent(in) :: q(nz), w(0:nz)
      real(kind=8), intent(out) :: fz(0:nz)
      real(kind=8) :: dl(0:nz), tl, tpl, tmn
      integer(kind=4) :: kk
      dl(0) = 0._8 ; dl(nz) = 0._8
      do kk=1,nz-1
        dl(kk) = (q(kk+1) - q(kk))*rh(kk)
      enddo
      fz(0) = 0._8 ; fz(nz) = 0._8
      do kk=1,nz-1
        tl = (Hz(i,j,kk+1)*q(kk) + Hz(i,j,kk)*q(kk+1))*rh(kk)
        tpl = tl - cp(kk)*(dl(kk) - dl(kk-1))
        tmn = tl - cm(kk)*(dl(kk+1) - dl(kk))
        fz(kk) = tpl*max(w(kk),0._8) + tmn*min(w(kk),0._8)
      enddo
    end subroutine u3col
  end subroutine imex_advb_rhs_eos_bt

  !----------------------------------------------------------------------
  subroutine imex_fd_keep
    ! (SL_FD12, tree fd12) imex_corr_bt = 3, from main before pass 0: copies of u, v (nnew) as step3d_uv1 and visc3d
    ! left them (whole arrays, halos included) and of the statistics pass 0 adds to (st_n(2), st_it(2), st_itmax(2),
    ! st_bad, st_dp(2), st_du(2), st_duloc(:,2), the clip count xc_cnt); the pass flag to 0 (imex_solve_stage: pass 0
    ! is the solve without the key, its IMEX_SOLVE line stage 3; no exposure E on pass 0)
    !DIR$ ATTRIBUTES NOINLINE :: imex_fd_keep
    use param, only: lm, mm, nz
    use ocean_vars, only: u, v
    use scalars, only: nnew
    implicit none
    if (.not. allocated(fd_ku)) then
      allocate( fd_ku(GLOBAL_2D_ARRAY,nz), fd_kv(GLOBAL_2D_ARRAY,nz) )
    end if
    ! (SL_OPF, B4's remainder; the fused stage with the real(4) set) pass 0 makes no velocity correction
    ! (imex_sf_fin4), so of u, v (nnew) only the halo ring, which its exchange rewrites, is kept and put back
    hk_p0 = sf_on .and. pf_prec == 4
    if (hk_p0) then
      call fd_ring(1)
    else
    fd_ku = u(:,:,:,nnew) ; fd_kv = v(:,:,:,nnew)
    end if
    fd_sv_n = st_n(2) ; fd_sv_it = st_it(2) ; fd_sv_itmax = st_itmax(2) ; fd_sv_bad = st_bad
    fd_sv_dp = st_dp(2) ; fd_sv_du = st_du(2) ; fd_sv_duloc = st_duloc(:,2) ; fd_sv_xc = xc_cnt
    fd_pass = 0 ; fd_p0 = .true.
  end subroutine imex_fd_keep

  !----------------------------------------------------------------------
  subroutine imex_bt_feed
    ! (SL_FD12, tree fd12; SL_BLOOP.md sec. 4.0 piece 2, sec. 5.1 step 3) imex_corr_bt = 3, from main after pass 0 and
    ! before imex_fd_back: the feed, the depth integral of pass 0's implicit force, which the correction drops (sg of
    ! imex_correct_fused and imex_sf_fin8/4 before its * rshu), in rufrc's units [m4 s-2]:
    !   f_u = -fm theta_c dn_u sum_k Hz_f g (u faces),  f_v = -fm theta_c dm_v sum_k Hz_f g (v faces),
    ! g the raw D^T of pass 0's solution at the face as the correction made it: with imex_stage_fused the solution
    ! slot ps_h(:,:,:,ps_cur(2),2) and the solver's coefficient set (pf_rczk8, ad_czt, ad_czb, ad_cu, ad_cv, or the
    ! real(4) set pf_rczk4, pf_czt4, pf_czb4, pf_cu4, pf_cv4 with imex_solver_prec 4, as imex_sf_fin8/4 read them),
    ! otherwise wk_dp with -ad_act/ad_n2k and ad_czt, ad_czb, ad_cu, ad_cv (imex_correct_fused); the current Hz (Hz^n:
    ! the barotropic step has not run) as there; fm (cxo, cyo > 0), umask, vmask and the faces of the correction (u:
    ! iu0:ib1 x jb0:jb1, v: ib0:ib1 x jv0:jb1); 0 elsewhere. Then fs_feed_set hands it to the barotropic step. Also
    ! keeps pass 0's solution (fd_eta0, dump field 423) and, imex_verbose >= 1, prints the IMEX_FEED line (rank 0):
    ! pass 0's iterations and unconverged solve (0/1) of this step, pass 0's counts since the run started, the
    ! largest |f_u|, |f_v| with their global (i, j), and the sum of f_u^2 + f_v^2 over the faces of the domain
    ! [m8 s-4]. Collective with imex_verbose >= 1 (MPI reductions).
    ! (SL_FD12B, tree fd12b; SL_FEED.md sec. 6.1-6.2) the feed less the surface term T_s, which only b_ref's constant
    ! level makes: per column b_s = ad_bb(nz) (b0; SL_FEED's b1 variant, 2 ad_bb(nz) - czb(nz), is not carried);
    ! per face T_s = b_s(i-1) zr(i-1,nz) - b_s(i) zr(i,nz) (v: rows j-1, j) and hs = sum_k Hz_f (sg's
    ! own thicknesses);
    !   f_u = -fm theta_c dn_u (sg - hs T_s) umask,  s_u = -fm theta_c dn_u hs T_s umask  (v likewise, dm_v),
    ! s_u, s_v (fd_su, fd_sv) for the dump (424, 425) and the log only. The IMEX_FEED line gains at its end the largest
    ! |s_u|, |s_v| with their global (i, j), the sum of s_u^2 + s_v^2, the largest |f_u|, |f_v| over the faces whose two
    ! cells both lie in the two outermost rows or columns next to an open physical edge (OBC_*).
    !DIR$ ATTRIBUTES NOINLINE :: imex_bt_feed
    use param, only: lm, mm, nz, mynode, ocean_grid_comm, isw_corn, jsw_corn
    use grid, only: dn_u, dm_v
    use grid, only: umask, vmask
    use ocean_vars, only: hz
    use scalars, only: iic
    use implicit_fs_mod, only: fs_feed_set
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum, mpi_max, mpi_min, mpi_integer
    implicit none
    real(kind=8), allocatable, save :: zz(:,:,:), dz(:,:,:), cu8(:,:,:), cv8(:,:,:), ct8(:,:,:), cb8(:,:,:)
    real(kind=8), allocatable, save :: bs(:,:)                             ! (SL_FD12B) b_s per column
    integer(kind=4) :: i, j, k, ia, ib, iu0, jv0, sl, ierr, its, bad, lu(2), lv(2), cand(2), gcand(2), igl(4), iglob(4)
    real(kind=8) :: sg, gk, fm, mk, s, um(2), umg(2), sq(1), sqg(1)
    integer(kind=4) :: lsu(2), lsv(2), cs(2), gcs(2), isl(4), isg(4)       ! (SL_FD12B)
    real(kind=8) :: hs, ts, sm(4), smg(4), ssq(1), ssqg(1)                 ! (SL_FD12B)
    logical :: ow, oe, os, onr                                             ! (SL_FD12B) open physical edges
    ia = ib0-1 ; ib = ib1+1
    if (.not. allocated(zz)) then
      allocate( zz(ia:ib,jb0-1:jb1,nz), dz(ia:ib,jb0-1:jb1,nz), cu8(ia:ib,jb0-1:jb1,nz), cv8(ia:ib,jb0-1:jb1,nz),&
      &         ct8(ia:ib,jb0-1:jb1,nz), cb8(ia:ib,jb0-1:jb1,nz) )
      allocate( bs(ia:ib,jb0-1:jb1) )
    end if
    if (.not. allocated(fd_fu)) then
      allocate( fd_fu(GLOBAL_2D_ARRAY), fd_fv(GLOBAL_2D_ARRAY), fd_eta0(GLOBAL_2D_ARRAY,nz) )
      allocate( fd_su(GLOBAL_2D_ARRAY), fd_sv(GLOBAL_2D_ARRAY) )
      fd_eta0 = 0._8
    end if
    fd_fu = 0._8 ; fd_fv = 0._8 ; fd_su = 0._8 ; fd_sv = 0._8
    ! zr of the correction's column sweep and the coefficients, as real(8), on the cells it reads
    if (sf_on) then
      sl = ps_cur(2)
      fd_eta0 = ps_h(:,:,:,sl,2)
      if (pf_prec == 4) then
        ! (SL_OPF, B4's remainder) the real(8) copies of the solver's real(4) coefficients only when the set has
        ! changed since they were made (its version pf_cver4; imex_pf_setup4 rewrites the set only at a new
        ! version), zz every call; conversions and products are exact, so the values are the fused loop's
        do k=1,nz
          do j=jb0-1,jb1
            do i=ia,ib
              zz(i,j,k) = real(pf_rczk4(i,j,k),8)*ps_h(i,j,k,sl,2)
            enddo
          enddo
        enddo
        if (fd_cv4 /= pf_cver4) then
          do k=1,nz
            do j=jb0-1,jb1
              do i=ia,ib
                cu8(i,j,k) = real(pf_cu4(i,j,k),8) ; cv8(i,j,k) = real(pf_cv4(i,j,k),8)
                ct8(i,j,k) = real(pf_czt4(i,j,k),8) ; cb8(i,j,k) = real(pf_czb4(i,j,k),8)
              enddo
            enddo
          enddo
          fd_cv4 = pf_cver4
        end if
      else
        do k=1,nz
          do j=jb0-1,jb1
            do i=ia,ib
              zz(i,j,k) = pf_rczk8(i,j,k)*ps_h(i,j,k,sl,2)
              cu8(i,j,k) = ad_cu(i,j,k) ; cv8(i,j,k) = ad_cv(i,j,k)
              ct8(i,j,k) = ad_czt(i,j,k) ; cb8(i,j,k) = ad_czb(i,j,k)
            enddo
          enddo
        enddo
      end if
    else
      fd_eta0 = wk_dp
      do k=1,nz
        do j=jb0-1,jb1
          do i=ia,ib
            zz(i,j,k) = -ad_act(i,j)*wk_dp(i,j,k)/ad_n2k(i,j,k)
            cu8(i,j,k) = ad_cu(i,j,k) ; cv8(i,j,k) = ad_cv(i,j,k)
            ct8(i,j,k) = ad_czt(i,j,k) ; cb8(i,j,k) = ad_czb(i,j,k)
          enddo
        enddo
      enddo
    end if
    do j=jb0-1,jb1                                ! dbar of each column (col_row)
      do i=ia,ib
        s = 0._8 ; dz(i,j,nz) = 0._8
        do k=nz-1,1,-1
          s = s + ct8(i,j,k)*zz(i,j,k) - cb8(i,j,k+1)*zz(i,j,k+1)
          dz(i,j,k) = -s
        enddo
        bs(i,j) = ad_bb(i,j,nz)                    ! (SL_FD12B) b0
      enddo
    enddo
    iu0 = ib0 ; jv0 = jb0
    if (w_edge) iu0 = ib0+1
    if (s_edge) jv0 = jb0+1
    do j=jb0,jb1                                  ! u-faces
      do i=iu0,ib1
        sg = 0._8 ; hs = 0._8
        do k=1,nz
          gk = cu8(i,j,k)*(zz(i-1,j,k) - zz(i,j,k)) + dz(i-1,j,k) - dz(i,j,k)
          sg = sg + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*gk
          hs = hs + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))
        enddo
        ts = bs(i-1,j)*zz(i-1,j,nz) - bs(i,j)*zz(i,j,nz)
        fm = merge(1._8, 0._8, cxo(i,j) > 0._8)
        mk = 1._8
        mk = umask(i,j)
        fd_su(i,j) = -fm*imex_theta_c*dn_u(i,j)*hs*ts*mk
        fd_fu(i,j) = -fm*imex_theta_c*dn_u(i,j)*(sg - hs*ts)*mk
      enddo
    enddo
    do j=jv0,jb1                                  ! v-faces (rows j-1, j)
      do i=ib0,ib1
        sg = 0._8 ; hs = 0._8
        do k=1,nz
          gk = cv8(i,j,k)*(zz(i,j-1,k) - zz(i,j,k)) + dz(i,j-1,k) - dz(i,j,k)
          sg = sg + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*gk
          hs = hs + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
        enddo
        ts = bs(i,j-1)*zz(i,j-1,nz) - bs(i,j)*zz(i,j,nz)
        fm = merge(1._8, 0._8, cyo(i,j) > 0._8)
        mk = 1._8
        mk = vmask(i,j)
        fd_sv(i,j) = -fm*imex_theta_c*dm_v(i,j)*hs*ts*mk
        fd_fv(i,j) = -fm*imex_theta_c*dm_v(i,j)*(sg - hs*ts)*mk
      enddo
    enddo
    call fs_feed_set(fd_fu, fd_fv)
    if (imex_verbose < 1 .or. imex_dlev < 2) return          ! (SL_PORT1, O1) the line from level 2 on
    ! IMEX_FEED line
    its = st_it(2) - fd_sv_it ; bad = st_bad - fd_sv_bad
    um = 0._8 ; sq = 0._8 ; lu = 0 ; lv = 0
    sm = 0._8 ; ssq = 0._8 ; lsu = 0 ; lsv = 0                        ! (SL_FD12B) s_u, s_v; the edge band
    ! (SL_PORT1: obc_* of OPEN_BOUNDARY_SETTINGS were the cpp keys OBC_WEST, OBC_EAST, OBC_SOUTH, OBC_NORTH)
    ow = obc_west .and. w_edge ; oe = obc_east .and. e_edge ; os = obc_south .and. s_edge ; onr = obc_north .and. n_edge
    do j=jb0,jb1
      do i=iu0,ib1
        sq(1) = sq(1) + fd_fu(i,j)**2
        if (abs(fd_fu(i,j)) > um(1)) then
          um(1) = abs(fd_fu(i,j)) ; lu = [i, j]
        end if
        ssq(1) = ssq(1) + fd_su(i,j)**2
        if (abs(fd_su(i,j)) > sm(1)) then
          sm(1) = abs(fd_su(i,j)) ; lsu = [i, j]
        end if
        if (inb(i-1,j) .and. inb(i,j)) sm(3) = max(sm(3), abs(fd_fu(i,j)))
      enddo
    enddo
    do j=jv0,jb1
      do i=ib0,ib1
        sq(1) = sq(1) + fd_fv(i,j)**2
        if (abs(fd_fv(i,j)) > um(2)) then
          um(2) = abs(fd_fv(i,j)) ; lv = [i, j]
        end if
        ssq(1) = ssq(1) + fd_sv(i,j)**2
        if (abs(fd_sv(i,j)) > sm(2)) then
          sm(2) = abs(fd_sv(i,j)) ; lsv = [i, j]
        end if
        if (inb(i,j-1) .and. inb(i,j)) sm(4) = max(sm(4), abs(fd_fv(i,j)))
      enddo
    enddo
    call mpi_allreduce(um, umg, 2, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    call mpi_allreduce(sq, sqg, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    cand = huge(1)
    if (um(1) == umg(1)) cand(1) = mynode
    if (um(2) == umg(2)) cand(2) = mynode
    call mpi_allreduce(cand, gcand, 2, mpi_integer, mpi_min, ocean_grid_comm, ierr)
    igl = 0
    if (mynode == gcand(1)) igl(1:2) = [isw_corn + lu(1), jsw_corn + lu(2)]
    if (mynode == gcand(2)) igl(3:4) = [isw_corn + lv(1), jsw_corn + lv(2)]
    call mpi_allreduce(igl, iglob, 4, mpi_integer, mpi_sum, ocean_grid_comm, ierr)
    call mpi_allreduce(sm, smg, 4, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)       ! (SL_FD12B)
    call mpi_allreduce(ssq, ssqg, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    cs = huge(1)
    if (sm(1) == smg(1)) cs(1) = mynode
    if (sm(2) == smg(2)) cs(2) = mynode
    call mpi_allreduce(cs, gcs, 2, mpi_integer, mpi_min, ocean_grid_comm, ierr)
    isl = 0
    if (mynode == gcs(1)) isl(1:2) = [isw_corn + lsu(1), jsw_corn + lsu(2)]
    if (mynode == gcs(2)) isl(3:4) = [isw_corn + lsv(1), jsw_corn + lsv(2)]
    call mpi_allreduce(isl, isg, 4, mpi_integer, mpi_sum, ocean_grid_comm, ierr)
    if (mynode == 0) write(*,'(1x,A,I7,A,I4,A,I2,A,I6,A,I8,A,I4,A,I4,A,ES11.3,A,2I5,A,ES11.3,A,2I5,A,ES11.3,'&
    &//'A,ES11.3,A,2I5,A,ES11.3,A,2I5,A,ES11.3,A,ES11.3,A,ES11.3)')&
    &'IMEX_FEED', iic, ' pass0 its', its, ' unconverged', bad, ' | run: pass0 solves', fd_n + 1, ' its', fd_it + its,&
    &' max', max(fd_itmax, its), ' unconverged', fd_bad + bad, ' | max|f_u|', umg(1), ' at', iglob(1:2),&
    &' max|f_v|', umg(2), ' at', iglob(3:4), ' sum f^2', sqg(1),&
    &' | max|s_u|', smg(1), ' at', isg(1:2), ' max|s_v|', smg(2), ' at', isg(3:4), ' sum s^2', ssqg(1),&
    &' | edge2 |f_u|', smg(3), ' |f_v|', smg(4)
  contains
    logical function inb(ic, jc)
      ! (SL_FD12B) cell (ic, jc) lies in the two outermost rows or columns next to an open physical edge
      integer(kind=4), intent(in) :: ic, jc
      inb = (ow .and. ic <= ib0+1) .or. (oe .and. ic >= ib1-1) .or. (os .and. jc <= jb0+1) .or. (onr .and. jc >= jb1-1)
    end function inb
  end subroutine imex_bt_feed

  !----------------------------------------------------------------------
  subroutine imex_fd_back
    ! (SL_FD12, tree fd12) imex_corr_bt = 3, from main after imex_bt_feed: pass 0's correction discarded (u, v (nnew)
    ! := imex_fd_keep's copies, whole arrays, halos included); pass 0's counts moved out of the corrector's statistics
    ! (to fd_n, fd_it, fd_itmax, fd_bad; st_n(2), st_it(2), st_itmax(2), st_bad, st_dp(2), st_du(2), st_duloc(:,2) and
    ! xc_cnt put back), so that the IMEX line and IMEX_CLIP count pass 1 as the corrector's one solve a step; the pass
    ! flag to 1 (imex_solve_stage: pass 1 is the solve after the barotropic step). Not put back, on purpose: the solution slot
    ! (ps_h, ps_cur, ps_nh, ps_mx, ps_mver, ps_mc2), so that pass 1 starts warm from pass 0's solution, and what pass 1
    ! makes again on the same cells before reading it (dpw, advb_mem, ob_ub, the solver's work arrays)
    !DIR$ ATTRIBUTES NOINLINE :: imex_fd_back
    use ocean_vars, only: u, v
    use scalars, only: nnew
    implicit none
    if (hk_p0) then                        ! (SL_OPF, sl_hk2 part 10) the ring back (the interior is unchanged)
      call fd_ring(2)
    else
    u(:,:,:,nnew) = fd_ku ; v(:,:,:,nnew) = fd_kv
    end if
    fd_n = fd_n + (st_n(2) - fd_sv_n) ; fd_it = fd_it + (st_it(2) - fd_sv_it)
    fd_itmax = max(fd_itmax, st_it(2) - fd_sv_it) ; fd_bad = fd_bad + (st_bad - fd_sv_bad)
    st_n(2) = fd_sv_n ; st_it(2) = fd_sv_it ; st_itmax(2) = fd_sv_itmax ; st_bad = fd_sv_bad
    st_dp(2) = fd_sv_dp ; st_du(2) = fd_sv_du ; st_duloc(:,2) = fd_sv_duloc ; xc_cnt = fd_sv_xc
    fd_pass = 1 ; fd_p0 = .false.
  end subroutine imex_fd_back

  !----------------------------------------------------------------------
  subroutine fd_ring(mode)
    ! (SL_OPF, sl_hk2 part 10) mode 1: u, v (nnew) outside the interior 1..lm x 1..mm (the halo ring, where pass 0's
    ! exchange writes, and the physical-edge rows) into fd_ku, fd_kv; mode 2: back into u, v (nnew)
    use param, only: lm, mm
    use ocean_vars, only: u, v
    use scalars, only: nnew
    implicit none
    integer(kind=4), intent(in) :: mode
    integer(kind=4) :: i0, i1, j0, j1
    i0 = lbound(fd_ku,1) ; i1 = ubound(fd_ku,1) ; j0 = lbound(fd_ku,2) ; j1 = ubound(fd_ku,2)
    if (mode == 1) then
      fd_ku(i0:0,:,:) = u(i0:0,:,:,nnew) ; fd_ku(lm+1:i1,:,:) = u(lm+1:i1,:,:,nnew)
      fd_ku(1:lm,j0:0,:) = u(1:lm,j0:0,:,nnew) ; fd_ku(1:lm,mm+1:j1,:) = u(1:lm,mm+1:j1,:,nnew)
      fd_kv(i0:0,:,:) = v(i0:0,:,:,nnew) ; fd_kv(lm+1:i1,:,:) = v(lm+1:i1,:,:,nnew)
      fd_kv(1:lm,j0:0,:) = v(1:lm,j0:0,:,nnew) ; fd_kv(1:lm,mm+1:j1,:) = v(1:lm,mm+1:j1,:,nnew)
    else
      u(i0:0,:,:,nnew) = fd_ku(i0:0,:,:) ; u(lm+1:i1,:,:,nnew) = fd_ku(lm+1:i1,:,:)
      u(1:lm,j0:0,:,nnew) = fd_ku(1:lm,j0:0,:) ; u(1:lm,mm+1:j1,:,nnew) = fd_ku(1:lm,mm+1:j1,:)
      v(i0:0,:,:,nnew) = fd_kv(i0:0,:,:) ; v(lm+1:i1,:,:,nnew) = fd_kv(lm+1:i1,:,:)
      v(1:lm,j0:0,:,nnew) = fd_kv(1:lm,j0:0,:) ; v(1:lm,mm+1:j1,:,nnew) = fd_kv(1:lm,mm+1:j1,:)
    end if
  end subroutine fd_ring

  !----------------------------------------------------------------------
  subroutine imex_correct_fused(stage, tdt)
    ! imex_correct in the adjoint mode in one row-by-row pass (equal to
    ! rounding): D^T of wk_dp (halos current) from row buffers of zc, dbar
    ! (as imex_adj_apply_fused), at the u-faces of each row and its south
    ! v-faces: du = -tdt fm (g - gbar)/dm (the transpose's projection; the
    ! correction's own column-mean removal is then the identity to rounding
    ! and is skipped), added to u, v(nnew) (velocity in the predictor, Hz_f du
    ! in the corrector).
    ! (the vertical term with each cell's floored interface values czt, czb: imex_cz_split)
    !DIR$ ATTRIBUTES NOINLINE :: imex_correct_fused
    use param, only: lm, mm, nz
    use grid, only: dm_u, dn_v
    use grid, only: umask, vmask
    use ocean_vars, only: u, v, hz
    use scalars, only: nnew
    implicit none
    integer(kind=4), intent(in) :: stage
    real(kind=8), intent(in) :: tdt
    real(kind=8), allocatable, save :: zr(:,:,:), db(:,:,:), g(:,:), sg(:)
    integer(kind=4), save :: na0 = 0, na1 = -1
    integer(kind=4) :: i, j, k, ia, ib, iu0, jv0, is, s0, s1, st
    real(kind=8) :: du, hf, fm
    logical :: pred
    pred = (stage == imex_stage_pred)
    is = merge(1, 2, pred)
    ia = ib0 - 1 ; ib = ib1 + 1
    if (.not. allocated(zr) .or. na0 /= ia .or. na1 /= ib) then
      if (allocated(zr)) deallocate(zr, db, g, sg)
      allocate( zr(ia:ib,nz,2), db(ia:ib,nz,2), g(ia:ib,nz), sg(ia:ib) )
      na0 = ia ; na1 = ib
    end if
    iu0 = ib0 ; jv0 = jb0
    if (w_edge) iu0 = ib0+1
    if (s_edge) jv0 = jb0+1
    s0 = 1 ; s1 = 2
    call col_row(jb0-1, s0)
    do j=jb0,jb1
      call col_row(j, s1)
      ! u-faces of row j
      sg = 0._8
      do k=1,nz
        do i=iu0,ib1
          g(i,k) = ad_cu(i,j,k)*(zr(i-1,k,s1) - zr(i,k,s1)) + db(i-1,k,s1) - db(i,k,s1)
          sg(i) = sg(i) + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*g(i,k)
        enddo
      enddo
      do i=iu0,ib1
        sg(i) = sg(i)*rshu(i,j)
      enddo
      do k=1,nz
        do i=iu0,ib1
          fm = merge(1._8, 0._8, cxo(i,j) > 0._8)
          du = -tdt*fm*(g(i,k) - sg(i))/dm_u(i,j)
          du = du*umask(i,j)
          if (pred) then
            u(i,j,k,nnew) = u(i,j,k,nnew) + du
          else
            hf = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))
            u(i,j,k,nnew) = u(i,j,k,nnew) + hf*du
          end if
          if (abs(du) > st_du(is)) then
            st_du(is) = abs(du) ; st_duloc(:,is) = [i, j, k]
          end if
        enddo
      enddo
      ! v-faces of row j (between rows j-1 and j)
      if (j >= jv0) then
        sg = 0._8
        do k=1,nz
          do i=ib0,ib1
            g(i,k) = ad_cv(i,j,k)*(zr(i,k,s0) - zr(i,k,s1)) + db(i,k,s0) - db(i,k,s1)
            sg(i) = sg(i) + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*g(i,k)
          enddo
        enddo
        do i=ib0,ib1
          sg(i) = sg(i)*rshv(i,j)
        enddo
        do k=1,nz
          do i=ib0,ib1
            fm = merge(1._8, 0._8, cyo(i,j) > 0._8)
            du = -tdt*fm*(g(i,k) - sg(i))/dn_v(i,j)
            du = du*vmask(i,j)
            if (pred) then
              v(i,j,k,nnew) = v(i,j,k,nnew) + du
            else
              hf = 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
              v(i,j,k,nnew) = v(i,j,k,nnew) + hf*du
            end if
            if (abs(du) > st_du(is)) then
              st_du(is) = abs(du) ; st_duloc(:,is) = [i, j, k]
            end if
          enddo
        enddo
      end if
      st = s0 ; s0 = s1 ; s1 = st
    enddo
  contains
    subroutine col_row(jr, rs)
      integer(kind=4), intent(in) :: jr, rs
      integer(kind=4) :: ii, kk
      do kk=1,nz
        do ii=ia,ib
          zr(ii,kk,rs) = -ad_act(ii,jr)*wk_dp(ii,jr,kk)/ad_n2k(ii,jr,kk)
        enddo
      enddo
      do ii=ia,ib
        db(ii,nz,rs) = 0._8 ; sg(ii) = 0._8
      enddo
      do kk=nz-1,1,-1
        do ii=ia,ib
          sg(ii) = sg(ii) + ad_czt(ii,jr,kk)*zr(ii,kk,rs) - ad_czb(ii,jr,kk+1)*zr(ii,kk+1,rs)
          db(ii,kk,rs) = -sg(ii)
        enddo
      enddo
    end subroutine col_row
  end subroutine imex_correct_fused

  !----------------------------------------------------------------------
  subroutine imex_diag_line
    ! After the stock ninfo line (same frequency as diag): stage solve
    ! statistics since the last line, then reset. Collective.
    use scalars, only: iic, ninfo
    use param, only: mynode, ocean_grid_comm, isw_corn, jsw_corn
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max, mpi_min, mpi_sum,&
    &                  mpi_integer
    implicit none
    real(kind=8) :: loc(4), glob(4)
    integer(kind=4) :: i, j, ierr, is, cand, gcand, igl(3), iglob(3,2)

    if (.not. imex_solver_enabled) return
    j = min(iic, 2*ninfo) - 1
    i = 1
    do while (i < j)
      i = 2*i
    enddo
    if (mod(iic, min(i, ninfo)) /= 0) return
    tot_n = tot_n + st_n ; tot_it = tot_it + st_it ; tot_bad = tot_bad + st_bad   ! the run's totals
    if (imex_verbose == 0) then                ! no reductions, statistics reset
      ! the guard at level 0: unconverged solves (the same count on every rank) still get a line
      if (imex_diag_level == 0 .and. st_bad > 0 .and. mynode == 0) write(*,'(1x,A,I8,A,I4)') 'IMEX unconverged',&
      &  iic, ' solves since the last step line:', st_bad
      st_n = 0 ; st_it = 0 ; st_itmax = 0 ; st_bad = 0 ; st_dp = 0._8 ; st_du = 0._8 ; st_duloc = 0
      return
    end if
    loc = [st_dp(1), st_du(1), st_dp(2), st_du(2)]
    call mpi_allreduce(loc, glob, 4, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (imex_verbose >= 2) then                ! max |dp| is tracked at imex_verbose >= 2 only
      if (mynode == 0) write(*,'(1x,A,F6.1,A,I3,A,F6.1,A,I3,A,4ES10.2,A,I4)') 'IMEX it pred',&
      &dble(st_it(1))/max(st_n(1),1), '/', st_itmax(1), ' corr', dble(st_it(2))/max(st_n(2),1),&
      &'/', st_itmax(2), '  max|dp| |du| pred, corr', glob, '  unconverged', st_bad
    else
      if (mynode == 0) write(*,'(1x,A,F6.1,A,I3,A,F6.1,A,I3,A,2ES10.2,A,I4)') 'IMEX it pred',&
      &dble(st_it(1))/max(st_n(1),1), '/', st_itmax(1), ' corr', dble(st_it(2))/max(st_n(2),1),&
      &'/', st_itmax(2), '  max|du| pred, corr', glob(2), glob(4), '  unconverged', st_bad
    end if
    if (imex_verbose >= 1 .and. imex_dlev >= 2) then   ! global (i,j,k) of max |du| per stage (level 2)
      do is=1,2
        cand = huge(1)
        if (st_du(is) == glob(2*is)) cand = mynode
        call mpi_allreduce(cand, gcand, 1, mpi_integer, mpi_min, ocean_grid_comm, ierr)
        igl = 0
        if (mynode == gcand) igl = [isw_corn+st_duloc(1,is), jsw_corn+st_duloc(2,is), st_duloc(3,is)]
        call mpi_allreduce(igl, iglob(:,is), 3, mpi_integer, mpi_sum, ocean_grid_comm, ierr)
      enddo
      if (mynode == 0) write(*,'(1x,A,3I5,A,3I5)') 'IMEX max|du| at (i,j,k): pred', iglob(:,1),&
      &'  corr', iglob(:,2)
    end if
    call bre_line(1, 'line')                 ! IMEX_BREF_E: the largest exposure since the last IMEX line
    st_n = 0 ; st_it = 0 ; st_itmax = 0 ; st_bad = 0 ; st_dp = 0._8 ; st_du = 0._8 ; st_duloc = 0
  end subroutine imex_diag_line

  !----------------------------------------------------------------------
  subroutine imex_predictor_transport
    ! Called by pre_step3d between the momentum and the tracer predictor:
    ! build Flx_pred (the predictor transport) into FlxU, FlxV (no exchange of u*, v*: only
    ! the tile's own faces are read until set_HUV1 exchanges them) and recompute
    ! We, Wi from it. set_HUV1 overwrites FlxU, FlxV later as usual.
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use roms_mpi, only: exchange_xxx
    use ocean_vars, only: flxu, flxv
    use omega_mod, only: omega
    use river_frc, only: river_source
    implicit none
    integer(kind=4), save :: tile=0

#include "compute_tile_bounds.h"

    call tq_start
    call tq_mark(21)
    call imex_pred_flx_tile(istr,iend,jstr,jend)   ! Flx_pred with set_HUV1's depth mean inline
    call tq_mark(22)
    if (river_source) call imex_pred_riv_tile(istr,iend,jstr,jend)
    call tq_mark(23)
    call exchange_xxx(FlxU, FlxV)
    call tq_mark(24)
    ! omega's driver passes private_scratch A2d(1,1), A2d(1,2) to omega_tile.
    ! The caller, pre_step3d_tile, holds those slots as WC/UFx and FC/UFe
    ! (A2d(1,1..4) back both WC,FC,CF,DC and UFx,UFe,VFx,VFe; wrk1, wrk2 are
    ! A2d(1,5..6) and untouched here). None of them is live at this point:
    ! pass 1 is finished, and pass 2 writes each before reading it.
    call omega
    call tq_mark(25)
  end subroutine imex_predictor_transport

  !----------------------------------------------------------------------
  subroutine imex_pred_flx_tile(istr,iend,jstr,jend)
    ! Flx_pred with set_HUV1's depth mean, in one pass per row: FlxU = Hz_u dn_u (w1 (u* - mis) umask
    ! + w2 u^n + w3 u^n-1), mis the depth-mean mismatch of u* against set_HUV1's barotropic
    ! transport; FlxV likewise.
    !DIR$ ATTRIBUTES NOINLINE :: imex_pred_flx_tile
    use param, only: ieast, iwest, jnorth, jsouth, np_xi, np_eta, lm, mm, nz
    use dimensions, only: inode, jnode
    use grid, only: dn_u, dm_v
    use grid, only: umask, vmask
    use ocean_vars, only: u, v, hz, flxu, flxv
    use coupling, only: du_avg1, du_avg2, dv_avg1, dv_avg2
    use coupling, only: du_avg_bak, dv_avg_bak
    use scalars, only: nnew, nstp, iic, ntstart, forw_start
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8), dimension(-1:lm+2) :: sd, sf, mis
    real(kind=8) :: dc, pb, w(3)
    integer(kind=4) :: i, j, k
#include "compute_auxiliary_bounds.h"
    w = wflx_pred
    do j=jstrR,jendR
      sd = 0._8 ; sf = 0._8
      do k=1,nz
        do i=istr,iendR
          dc = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)
          sd(i) = sd(i) + dc ; sf(i) = sf(i) + dc*u(i,j,k,nnew)
        enddo
      enddo
      do i=istr,iendR
        if (FIRST_TIME_STEP) then
          mis(i) = (sf(i) - DU_avg1(i,j))/sd(i)
        else
          mis(i) = (sf(i) - 3.63_8*DU_avg1(i,j) + 4.47_8*DU_avg2(i,j) - 2.05_8*DU_avg_bak(i,j))/sd(i)
        end if
      enddo
      do k=1,nz
        do i=istr,iendR
          pb = u(i,j,k,nnew) - mis(i)
          pb = pb*umask(i,j)
          FlxU(i,j,k)=0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)&
          &*( w(1)*pb + w(2)*u(i,j,k,nstp) + w(3)*u_nm1(i,j,k) )
        enddo
      enddo
    enddo
    do j=jstr,jendR
      sd = 0._8 ; sf = 0._8
      do k=1,nz
        do i=istrR,iendR
          dc = 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*dm_v(i,j)
          sd(i) = sd(i) + dc ; sf(i) = sf(i) + dc*v(i,j,k,nnew)
        enddo
      enddo
      do i=istrR,iendR
        if (FIRST_TIME_STEP) then
          mis(i) = (sf(i) - DV_avg1(i,j))/sd(i)
        else
          mis(i) = (sf(i) - 3.63_8*DV_avg1(i,j) + 4.47_8*DV_avg2(i,j) - 2.05_8*DV_avg_bak(i,j))/sd(i)
        end if
      enddo
      do k=1,nz
        do i=istrR,iendR
          pb = v(i,j,k,nnew) - mis(i)
          pb = pb*vmask(i,j)
          FlxV(i,j,k)=0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*dm_v(i,j)&
          &*( w(1)*pb + w(2)*v(i,j,k,nstp) + w(3)*v_nm1(i,j,k) )
        enddo
      enddo
    enddo
  end subroutine imex_pred_flx_tile

  !----------------------------------------------------------------------
  subroutine imex_pred_riv_tile(istr,iend,jstr,jend)
    ! River faces: Flx_pred is the river transport at the current forcing time,
    ! distributed over the column as the predictor's river tracer flux is (Hz_u Q_r / D, the
    ! formula of compute_horiz_tracer_fluxes.h and of set_HUV's river faces). The btfix transport
    ! multiplies u* - mis by umask, which is 0 on a river face (land on one side), so without this
    ! the predictor transport carried only (w2 + w3) Q_r through the river face (FS_OPEN_J task 1);
    ! and the weighted levels w1 u* + w2 u^n + w3 u^n-1 would mix the previous steps' river volumes
    ! (u^n, u^n-1: set by earlier correctors, or 0 from an initial file) into the water the tracer
    ! predictor adds the river tracer with at the current Q_r. Same faces as pre_step3d's river
    ! loop (owned faces); halos by the exchange that follows.
    !DIR$ ATTRIBUTES NOINLINE :: imex_pred_riv_tile
    use param, only: ieast, iwest, jnorth, jsouth, np_xi, np_eta, lm, mm, nz
    use dimensions, only: inode, jnode
    use ocean_vars, only: hz, flxu, flxv, z_w
    use river_frc, only: nriv_u, riv_u_i, riv_u_j, nriv_v, riv_v_i, riv_v_j,&
    &                    riv_vol, riv_uflx, riv_vflx
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    integer(kind=4) :: i, j, k, iface, ir
    real(kind=8) :: rflx
#include "compute_auxiliary_bounds.h"
    do iface=1,nriv_u
      i = riv_u_i(iface) ; j = riv_u_j(iface)
      if (i < istrU .or. i > iend .or. j < jstr .or. j > jend) cycle
      ir = nint(riv_uflx(i,j)/10)
      rflx = riv_vol(ir)*(riv_uflx(i,j)-10*ir)/( 0.5_8*(&
      &z_w(i-1,j,nz)-z_w(i-1,j,0) +z_w(i,j,nz)-z_w(i,j,0) ) )
      do k=1,nz
        FlxU(i,j,k)=0.5_8*(Hz(i-1,j,k)+Hz(i,j,k))*rflx
      enddo
    enddo
    do iface=1,nriv_v
      i = riv_v_i(iface) ; j = riv_v_j(iface)
      if (i < istr .or. i > iend .or. j < jstrV .or. j > jend) cycle
      ir = nint(riv_vflx(i,j)/10)
      rflx = riv_vol(ir)*(riv_vflx(i,j)-10*ir)/( 0.5_8*(&
      &z_w(i,j-1,nz)-z_w(i,j-1,0) +z_w(i,j,nz)-z_w(i,j,0) ) )
      do k=1,nz
        FlxV(i,j,k)=0.5_8*(Hz(i,j-1,k)+Hz(i,j,k))*rflx
      enddo
    enddo
  end subroutine imex_pred_riv_tile

  !----------------------------------------------------------------------
  subroutine imex_shift_levels
    ! Called at the end of roms_step, before the time slots flip:
    ! level n becomes n-1 (velocity u(nstp) is still u^n here).
    use ocean_vars, only: u, v
    use scalars, only: nstp, iic, ntstart, ntimes
    use param, only: mynode
    use mpi_f08, only: mpi_wtime
    implicit none
    real(kind=8), allocatable, dimension(:,:,:) :: tmp
    real(kind=8) :: tstep

    call tq_start
    ! pg: swap storage instead of copying; the old n-1 storage becomes the
    ! next pg_n, which the next predictor's store overwrites before any read.
    call move_alloc(pg_nm1_u, tmp)
    call move_alloc(pg_n_u, pg_nm1_u)
    call move_alloc(tmp, pg_n_u)
    call move_alloc(pg_nm1_v, tmp)
    call move_alloc(pg_n_v, pg_nm1_v)
    call move_alloc(tmp, pg_n_v)
    ! u, v: copies (slot indx, which holds u^n-1, is overwritten in pre_step3d)
    u_nm1 = u(:,:,:,nstp)
    v_nm1 = v(:,:,:,nstp)
    call imex_diag_line
    call tq_mark(26)
    if (iic == ntstart+ntimes-1) call imex_tm_print
    if (iic == ntstart+ntimes-1) call bre_line(3, 'run')   ! (IMEX_BREF_E: the run's largest exposure)
    if (iic == ntstart+ntimes-1 .and. imex_diag_level >= 0 .and. mynode == 0)&   ! the run's totals
    &  write(*,'(1x,A,2(A,I7,A,F7.2),A,I6,A,I7,A,F7.2,A,I6)') 'IMEX_STAT run:', ' predictor solves', tot_n(1),&
    &  ' mean its', dble(tot_it(1))/max(tot_n(1),1), ', corrector solves', tot_n(2), ' mean its',&
    &  dble(tot_it(2))/max(tot_n(2),1), ', unconverged', tot_bad, '; pass 0 solves', fd_n, ' mean its',&
    &  dble(fd_it)/max(fd_n,1), ' unconverged', fd_bad
    if (iic == ntstart+ntimes-1 .and. allocated(ad_xc) .and. imex_verbose >= 1 .and. imex_dlev >= 2) call imex_clip_line

    if (imex_selftest == 1 .and. iic < ntstart+3 .and. mynode == 0) then
      tstep = mpi_wtime() - t_step_start
      write(*,'(1x,A,I6,A,F9.4,A,F8.4)') 'IMEX_SELFTEST step', iic, ': wall', tstep,&
      &' s; corrector-case solve / step =', t_selftest_solve/max(tstep,1.e-30_8)
    end if
  end subroutine imex_shift_levels

  !======================================================================
  ! Exact restart (EXACT_RESTART)
  !======================================================================
  ! The IMEX state a step reads from earlier steps, written at the end of the step (before
  ! imex_shift_levels, so pg_n is the next step's pg_nm1) and read by get_init. One copy per file:
  ! the 3-D variables have no time dimension and are written with the second record of the
  ! EXACT_RESTART pair (rec 2, the record a restart continues from; the first record of the pair is
  ! never read as the continue-from record of an exact restart), so they cost one 3-D field each per
  ! file instead of two. imex_rst_state = 0: no 3-D variables (small files, inexact restart).
  !   imex_pgu, imex_pgv  PG at level n (Hz-weighted, u/v faces): the next step's pg_nm1
  !   imex_dpw            the memory term dPw (eta form, interior)
  !   imex_xp, imex_xc    the last solution of the predictor / corrector solve (warm start; with
  !                       halos after the read's exchange); imex_pcg_start 0: imex_pcg_warm's
  !                       history pw_h1 (imex_xp2, imex_xc2 of files written with imex_warm = 2,
  !                       removed 2026-11-13, are not read)
  !   imex_mxp, imex_mxc  W M x of each stage's last solve (imex_pcg_start = 3, imex_warm = 1 with the
  !                       setup lag: reuse; interior)
  !   imex_bref           b_ref of the last rebuild (bref_sav), imex_n2raw its N2 before the floor
  !                       (imex_n2_taper > 0; files that lack it, written with the setup lag and
  !                       before imex-igw-stock, get it recomputed from imex_bref and imex_dza,
  !                       which is exact only when the restart step rebuilds b_ref)
  !   imex_hzop, imex_dza Hz and dza of the last b_ref rebuild step (imex_setup_lag = 1: the
  !                       operator is rebuilt from these by imex_rst_replay), imex_n2o (lag 0: the
  !                       last step's operator N2, for the rescale of the memory terms)
  !   imex_rst_scal       per record: 1 state complete in this file (1/0), 2 lag_on, 3 age of b_ref in
  !                       steps (iic - bref_last), 4 eta_old, 5-6 warm-start history count (ps_nh, or
  !                       pw_nh with imex_pcg_start 0), 7-8 stored W M x valid for the operator in use,
  !                       9-10 its c2, 11 imex_warm, 12 imex_pcg_start in effect, 13 the b_ref cadence in
  !                       steps, 14 imex_solver_prec in effect (pf_prec, 0 without the fused solve),
  !                       15 layout (2: one time-less copy; 0: files of 43949d66, a copy per record),
  !                       16 mode (1, 'modal' settings; removed options of older files: see
  !                       rst_mode), 17 'modal'
  !                       reference: predictor updates of m since it was set (ob_mn, the ramped weight;
  !                       files with 16 scalars are read as 16, and their m counts as past the ramp)
  !   imex_obcm           'modal' reference m at the ghost cell beyond each open face (imex_obc_tref > 0;
  !                       imex_obcm2 of older files, a second filter stage, is not read)
  ! u^n-1 needs no variable: the exact restart's earlier record is u^n-1 (slot 3-nstp).
  subroutine imex_rst_def(ncid)
    use nc_read_write, only: nccreate
    use roms_read_write, only: dn_tm, dn_xr, dn_xu, dn_yr, dn_yv, dn_zr
    use dimensions, only: ds_xr, ds_xu, ds_yr, ds_yv
    use param, only: nz
    use netcdf, only: nf90_double, nf90_put_att
    implicit none
    integer(kind=4), intent(in) :: ncid
    integer(kind=4) :: varid, ierr
    if (.not. imex_solver_enabled) return
    varid = nccreate(ncid,'imex_rst_scal',[character(len=10) :: 'imex_nscal', dn_tm],(/rst_nsc,0/),nf90_double)
    ierr = nf90_put_att(ncid, varid, 'long_name', 'IMEX_IGW restart scalars (imex_igw.F90 imex_rst_def)')
    if (imex_rst_state == 0) return
    call d3('imex_pgu', 'u', 'IMEX_IGW PG at level n, Hz-weighted (next pg_nm1), u')
    call d3('imex_pgv', 'v', 'IMEX_IGW PG at level n, Hz-weighted (next pg_nm1), v')
    call d3('imex_dpw', 'r', 'IMEX_IGW memory term dPw')
    if (rst_has_x()) then
      call d3('imex_xp', 'r', 'IMEX_IGW last predictor solution (warm start)')
      call d3('imex_xc', 'r', 'IMEX_IGW last corrector solution (warm start)')
    end if
    if (rst_has_mx()) then
      call d3('imex_mxp', 'r', 'IMEX_IGW W M x of the last predictor solve')
      call d3('imex_mxc', 'r', 'IMEX_IGW W M x of the last corrector solve')
    end if
    call d3('imex_bref', 'r', 'IMEX_IGW b_ref of the last rebuild')
    if (rst_has_n2raw()) call d3('imex_n2raw', 'r', 'IMEX_IGW N2 of b_ref before the floor')
    if (imex_eos >= 1) then                       ! (SL_EOSB) the column's N2 of the last rebuild (SL_KAPPA: 2 too)
      call d3('imex_nsraw', 'r', 'IMEX_IGW imex_eos: the column''s adiabatic N2 before the floor')
      call d3('imex_n1raw', 'r', 'IMEX_IGW imex_eos: the column''s rho1 N2 before the floor')
    end if
    if (lag_on) then
      call d3('imex_hzop', 'r', 'IMEX_IGW Hz of the last b_ref rebuild step')
      call d3('imex_dza', 'r', 'IMEX_IGW dza of the last b_ref rebuild step')
    else
      call d3('imex_n2o', 'r', 'IMEX_IGW operator N2 of the last setup')
    end if
    if (rst_has_obcm()) call d3('imex_obcm', 'r', "IMEX_IGW 'modal' OBC reference m (imex_obc_tref) at the"&
    &//" ghost cell beyond each open face")
  contains
    subroutine d3(name, g, lname)
      ! one copy per file: no time dimension
      character(len=*), intent(in) :: name, g, lname
      select case (g)
      case ('u')
        varid = nccreate(ncid,name,(/dn_xu,dn_yr,dn_zr/),(/ds_xu,ds_yr,nz/),nf90_double)
      case ('v')
        varid = nccreate(ncid,name,(/dn_xr,dn_yv,dn_zr/),(/ds_xr,ds_yv,nz/),nf90_double)
      case default
        varid = nccreate(ncid,name,(/dn_xr,dn_yr,dn_zr/),(/ds_xr,ds_yr,nz/),nf90_double)
      end select
      ierr = nf90_put_att(ncid, varid, 'long_name', lname)
    end subroutine d3
  end subroutine imex_rst_def

  !----------------------------------------------------------------------
  ! which of the optional 3-D restart variables the settings in effect use (imex_rst_def/wrt/get)
  logical function rst_has_x() result(y)
    implicit none
    y = imex_warm > 0       ! (imex_warm = 0: every solve starts from 0)
  end function rst_has_x
  logical function rst_has_mx() result(y)
    implicit none
    y = pcg_start == 3 .and. imex_warm == 1 .and. lag_on
  end function rst_has_mx
  logical function rst_has_obcm() result(y)
    ! 'modal' with the reference: m (obm_explicit)
    implicit none
    y = imex_obc_modal .and. imex_obc_tref > 0._8
  end function rst_has_obcm
  logical function rst_has_n2raw() result(y)
    ! written whenever the taper uses it; with the setup lag and 'coef' it was recomputed from
    ! imex_bref and imex_dza instead, which did not reproduce the rebuild's values to the bit
    ! (restarts off the b_ref cadence were inexact); files without it still use that recompute
    implicit none
    y = imex_n2_taper > 0._8
  end function rst_has_n2raw

  !----------------------------------------------------------------------
  logical function imex_rst_complete() result(ok)
    ! the state of the settings in effect is all there (written after an IMEX step)
    implicit none
    ok = .true.
    if (rst_has_x() .and. pcg_start > 0) ok = allocated(ps_h)
    if (rst_has_x() .and. pcg_start == 0) ok = allocated(pw_h1)
    if (rst_has_mx()) ok = ok .and. allocated(ps_mx)
    ok = ok .and. allocated(bref_sav)
    if (rst_has_n2raw()) ok = ok .and. allocated(ad_n2raw)
    if (imex_eos >= 1) ok = ok .and. allocated(eos_ns)          ! (SL_EOSB; SL_KAPPA: 2 too)
    if (lag_on) ok = ok .and. allocated(hz_op)
    if (.not. lag_on) ok = ok .and. (allocated(ad_n2o) .or. .not. eta_old)
  end function imex_rst_complete

  !----------------------------------------------------------------------
  subroutine imex_rst_wrt(ncid, rec)
    ! write the state (all ranks; PIO collective with PARALLEL_IO) with the second record of the
    ! file (rec = 2) only, as the time-less variables of imex_rst_def; arrays not allocated (state
    ! incomplete, flag 1 = 0 in imex_rst_scal) are written as zeros
    use nc_read_write, only: ncwrite
    use dimensions, only: i0, i1, j0, j1
    use pio_roms, only: pio_gtype
    use param, only: lm, mm, nz
    implicit none
    integer(kind=4), intent(in) :: ncid, rec
    integer(kind=4) :: sl
    real(kind=8), allocatable, dimension(:,:,:) :: wz
    character(len=len(pio_gtype)) :: gsv
    if (.not. imex_solver_enabled .or. imex_rst_state == 0 .or. rec /= 2) return
    gsv = pio_gtype
    allocate( wz(GLOBAL_2D_ARRAY,nz) ) ; wz = 0._8
    pio_gtype = '3Duw'
    call ncwrite(ncid,'imex_pgu', pg_n_u( 1:i1,j0:j1,:),PP=.true.)
    pio_gtype = '3Dvw'
    call ncwrite(ncid,'imex_pgv', pg_n_v(i0:i1, 1:j1,:),PP=.true.)
    pio_gtype = '3Drw'
    call ncwrite(ncid,'imex_dpw', dpw(i0:i1,j0:j1,:),PP=.true.)
    if (rst_has_x()) then
      do sl=1,2
        if (pcg_start > 0 .and. allocated(ps_h)) then
          call ncwrite(ncid,merge('imex_xp','imex_xc',sl == 1), ps_h(i0:i1,j0:j1,:,ps_cur(sl),sl),PP=.true.)
        else if (pcg_start == 0 .and. allocated(pw_h1)) then
          call ncwrite(ncid,merge('imex_xp','imex_xc',sl == 1), pw_h1(i0:i1,j0:j1,:,sl),PP=.true.)
        else
          call ncwrite(ncid,merge('imex_xp','imex_xc',sl == 1), wz(i0:i1,j0:j1,:),PP=.true.)
        end if
      enddo
    end if
    if (rst_has_mx()) then
      do sl=1,2
        if (allocated(ps_mx)) then
          call ncwrite(ncid,merge('imex_mxp','imex_mxc',sl == 1), ps_mx(i0:i1,j0:j1,:,sl),PP=.true.)
        else
          call ncwrite(ncid,merge('imex_mxp','imex_mxc',sl == 1), wz(i0:i1,j0:j1,:),PP=.true.)
        end if
      enddo
    end if
    if (allocated(bref_sav)) then
      call ncwrite(ncid,'imex_bref', bref_sav(i0:i1,j0:j1,:),PP=.true.)
    else
      call ncwrite(ncid,'imex_bref', wz(i0:i1,j0:j1,:),PP=.true.)
    end if
    if (rst_has_n2raw()) then
      if (allocated(ad_n2raw)) then
        call ncwrite(ncid,'imex_n2raw', ad_n2raw(i0:i1,j0:j1,:),PP=.true.)
      else
        call ncwrite(ncid,'imex_n2raw', wz(i0:i1,j0:j1,:),PP=.true.)
      end if
    end if
    if (imex_eos >= 1) then                       ! (SL_EOSB; SL_KAPPA: 2 too)
      if (allocated(eos_ns)) then
        call ncwrite(ncid,'imex_nsraw', eos_ns(i0:i1,j0:j1,:),PP=.true.)
        call ncwrite(ncid,'imex_n1raw', eos_n1(i0:i1,j0:j1,:),PP=.true.)
      else
        call ncwrite(ncid,'imex_nsraw', wz(i0:i1,j0:j1,:),PP=.true.)
        call ncwrite(ncid,'imex_n1raw', wz(i0:i1,j0:j1,:),PP=.true.)
      end if
    end if
    if (lag_on) then
      if (allocated(hz_op)) then
        call ncwrite(ncid,'imex_hzop', hz_op(i0:i1,j0:j1,:),PP=.true.)
      else
        call ncwrite(ncid,'imex_hzop', wz(i0:i1,j0:j1,:),PP=.true.)
      end if
      call ncwrite(ncid,'imex_dza', dza(i0:i1,j0:j1,:),PP=.true.)
    else
      if (allocated(ad_n2o)) then
        call ncwrite(ncid,'imex_n2o', ad_n2o(i0:i1,j0:j1,:),PP=.true.)
      else
        call ncwrite(ncid,'imex_n2o', wz(i0:i1,j0:j1,:),PP=.true.)
      end if
    end if
    if (rst_has_obcm()) then                      ! 'modal': m at the faces' ghost cells
      wz = 0._8
      if (allocated(ob_mr)) call obm_m_to3(wz)
      call ncwrite(ncid,'imex_obcm', wz(i0:i1,j0:j1,:),PP=.true.)
    end if
    deallocate(wz)
    pio_gtype = gsv
  end subroutine imex_rst_wrt

  !----------------------------------------------------------------------
  subroutine imex_rst_wrt_scal(ncid, rec)
    ! imex_rst_scal of record rec (plain netCDF: rank 0 with PARALLEL_IO, every rank's own file
    ! without; the values are the same on every rank)
    use scalars, only: iic
    use netcdf, only: nf90_inq_varid, nf90_put_var, nf90_noerr
    implicit none
    integer(kind=4), intent(in) :: ncid, rec
    real(kind=8) :: sc(rst_nsc)
    integer(kind=4) :: varid, ierr, s
    if (.not. imex_solver_enabled) return
    sc = 0._8
    if (imex_rst_complete() .and. imex_rst_state == 1 .and. rec == 2) sc(1) = 1._8
    sc(2) = merge(1._8, 0._8, lag_on)
    if (allocated(bref_sav)) sc(3) = dble(iic - bref_last)
    sc(4) = merge(1._8, 0._8, eta_old)
    if (pcg_start > 0) then
      sc(5:6) = dble(ps_nh)
    else
      sc(5:6) = dble(pw_nh)
    end if
    do s=1,2
      if (rst_has_mx() .and. allocated(ps_mx) .and. ps_mver(s) == coef_version) sc(6+s) = 1._8
    enddo
    sc(9:10) = ps_mc2
    sc(11) = dble(imex_warm) ; sc(12) = dble(pcg_start) ; sc(13) = dble(imex_nbref())
    sc(14) = dble(merge(pf_prec, 0, pf_on))
    sc(15) = 2._8 ; sc(16) = dble(rst_mode())
    sc(17) = dble(ob_mn)
    ierr = nf90_inq_varid(ncid, 'imex_rst_scal', varid)
    if (ierr == nf90_noerr) ierr = nf90_put_var(ncid, varid, sc, start=(/1,rec/), count=(/rst_nsc,1/))
  end subroutine imex_rst_wrt_scal

  !----------------------------------------------------------------------
  integer(kind=4) function rst_mode() result(md)
    ! imex_rst_scal(16): 1; 'modal' + 100 + 1000 imex_obc_nmodes + 1000000 imex_obc_tref in hours (at
    ! least 1 for tref > 0), so that a restart across a change of these is refused as inexact
    ! (imex_obc_q0 is not encoded: it changes Y, which the replay rebuilds with the new value). Files
    ! written before the key trim of 2026-11-13 may also carry the removed options: 2 in place of 1
    ! imex_force_mode 'gradient', + 10 imex_bt_mode 'step2d', + 200000 imex_obc_fref = 2 (obc_mode_change)
    implicit none
    md = 1
    if (imex_obc_modal) md = md + 100 + 1000*imex_obc_nmodes&
    &  + 1000000*merge(max(1, nint(imex_obc_tref/3600._8)), 0, imex_obc_tref > 0._8)
    if (imex_eos == 2) md = md + 30                ! (SL_KAPPA) a restart across imex_eos is inexact (1 was + 20)
  end function rst_mode

  !----------------------------------------------------------------------
  function obc_mode_change(mold, mnew) result(txt)
    ! a rst_mode change in words (the inexact-restart note): the removed options of an older file, or
    ! the open-boundary settings
    implicit none
    integer(kind=4), intent(in) :: mold, mnew
    character(len=256) :: txt
    character(len=128) :: rm
    logical :: mo, mn
    rm = ''
    if (mod(mold, 10) == 2) rm = "imex_force_mode 'gradient'"
    if (mod(mold/10, 10) == 1) rm = trim(rm)//"  imex_bt_mode 'step2d'"
    if (mod(mold/100, 10) == 1 .and. mod(mold/100000, 10) == 2) rm = trim(rm)//"  imex_obc_fref = 2"
    if (len_trim(rm) > 0) then
      txt = 'the file was written with options removed on 2026-11-13: '//trim(adjustl(rm))
      return
    end if
    if (mod(mold/10, 10) /= mod(mnew/10, 10) .and. (mod(mold/10, 10) == 3 .or. mod(mnew/10, 10) == 3)) then
      txt = 'imex_eos changes from '//merge('2', merge('1', '0', mod(mold/10, 10) == 2), mod(mold/10, 10) == 3)&
      &//' to '//merge('2', merge('1', '0', mod(mnew/10, 10) == 2), mod(mnew/10, 10) == 3)&
      &//" (SL_KAPPA: the operator's N2 and the eta units change meaning)"
      return
    end if
    if (mod(mold/10, 10) /= mod(mnew/10, 10) .and. (mod(mold/10, 10) == 2 .or. mod(mnew/10, 10) == 2)) then
      txt = 'imex_eos changes from '//merge('1', '0', mod(mold/10, 10) == 2)//' to '//merge('1', '0',&
      &mod(mnew/10, 10) == 2)//" (SL_EOSB: b_ref's N2, the operator's N2 and the eta units change meaning)"
      return
    end if
    mo = mod(mold/100, 10) == 1 ; mn = mod(mnew/100, 10) == 1
    if (mo .neqv. mn) then
      txt = "the open-boundary condition changes from imex_obc_mode '"//trim(merge('modal', 'fixed', mo))&
      &//"' to '"//trim(merge('modal', 'fixed', mn))//"'"
      if (mn) txt = trim(txt)//" (the default 'auto' selects 'modal')"
    else if (mn) then
      txt = "the 'modal' boundary settings differ (imex_obc_nmodes or imex_obc_tref): the reference m"&
      &//" restarts from the current mismatch"
    else
      txt = 'restart mode'
    end if
  end function obc_mode_change

  !----------------------------------------------------------------------
  subroutine imex_rst_get(ncid, record, tindx)
    ! get_init (tindx = 1, the record the run continues from): read the state when the restart is
    ! exact (forw_start = 1) and the record has a complete state for the settings in effect;
    ! otherwise the first step starts the IMEX stores as before (first-step weights; an inexact
    ! restart), with a note. Files of 43949d66 (a copy of the state per record, imex_rst_scal(15) =
    ! 0) are read from the record.
    use nc_read_write, only: ncread
    use dimensions, only: x_, x0, x1, y_, y0, y1
    use pio_roms, only: pio_gtype
    use param, only: lm, mm, nz, mynode
    use scalars, only: forw_start, ntstart
    use roms_mpi, only: exchange_xxx
    use netcdf, only: nf90_inq_varid, nf90_get_var, nf90_noerr, nf90_inquire_variable, nf90_inquire_dimension
    implicit none
    integer(kind=4), intent(in) :: ncid, record, tindx
    real(kind=8) :: sc(rst_nsc)
    integer(kind=4) :: varid, ierr, st(4), md, i, j, k, dids(2), nsc
    logical :: lay1
    character(len=512) :: why
    character(len=len(pio_gtype)) :: gsv
    if (tindx /= 1 .or. .not. imex_solver_enabled) return
    why = ''
    sc = 0._8
    if (forw_start /= 1) then
      why = 'not an exact restart'
    else
      ierr = nf90_inq_varid(ncid, 'imex_rst_scal', varid)
      if (ierr /= nf90_noerr) then
        why = 'no IMEX state in the initial file'
      else
        nsc = rst_nsc                             ! (files with 16 scalars: no ob_mn)
        ierr = nf90_inquire_variable(ncid, varid, dimids=dids)
        if (ierr == nf90_noerr) ierr = nf90_inquire_dimension(ncid, dids(1), len=nsc)
        nsc = max(1, min(nsc, rst_nsc))
        ierr = nf90_get_var(ncid, varid, sc(1:nsc), start=(/1,record/), count=(/nsc,1/))
        md = nint(sc(16))
        if (md == 0) md = 1                       ! (files of 43949d66: adjoint, no 'step2d')
        if (ierr /= nf90_noerr .or. nint(sc(1)) /= 1) then
          why = 'the record has no IMEX state (written with imex_rst_state = 0, incomplete, or not the'&
          &//' second record of an exact-restart pair)'
        else if (nint(sc(2)) /= merge(1, 0, lag_on) .or. nint(sc(11)) /= imex_warm .or.&
        &        nint(sc(12)) /= pcg_start .or. nint(sc(13)) /= imex_nbref() .or.&
        &        nint(sc(14)) /= merge(pf_prec, 0, pf_on) .or. md /= rst_mode()) then
          why = 'IMEX settings differ from the run that wrote it (setup lag, warm start, b_ref cadence,'&
          &//' solver, mode'
          if (nint(sc(11)) >= 2) why = trim(why)//'; the file was written with imex_warm = 2 or 3, removed on'&
          &//' 2026-11-13'
          if (md /= rst_mode()) why = trim(why)//'; '//trim(obc_mode_change(md, rst_mode()))
          why = trim(why)//')'
        end if
      end if
    end if
    if (why /= '') then
      if (mynode == 0) write(*,'(1x,A)') 'IMEX_IGW: '//trim(why)//': the IMEX stores start as on a first'&
      &//' step (inexact restart)'
      return
    end if
    lay1 = nint(sc(15)) /= 2                      ! a copy per record (43949d66)
    gsv = pio_gtype
    st = 1 ; st(4) = record
    pio_gtype = '3Dur'
    call rd3('imex_pgu', pg_nm1_u(x_:x1,y0:y1,:))
    pio_gtype = '3Dvr'
    call rd3('imex_pgv', pg_nm1_v(x0:x1,y_:y1,:))
    pio_gtype = '3Drr'
    call rd3('imex_dpw', dpw(x0:x1,y0:y1,:))
    if (rst_has_x() .and. pcg_start > 0) then
      if (.not. allocated(ps_h)) allocate( ps_h(GLOBAL_2D_ARRAY,nz,2,2) )
      ps_h = 0._8
      call rd3('imex_xp', ps_h(x0:x1,y0:y1,:,1,1))
      call rd3('imex_xc', ps_h(x0:x1,y0:y1,:,1,2))
      call exchange_xxx(ps_h(:,:,:,1,1), ps_h(:,:,:,1,2))
      ps_cur = 1 ; ps_nh = nint(sc(5:6))
    else if (rst_has_x()) then                    ! imex_pcg_start 0: imex_pcg_warm's history
      if (.not. allocated(pw_h1)) allocate( pw_h1(GLOBAL_2D_ARRAY,nz,2) )
      pw_h1 = 0._8
      call rd3('imex_xp', pw_h1(x0:x1,y0:y1,:,1))
      call rd3('imex_xc', pw_h1(x0:x1,y0:y1,:,2))
      call exchange_xxx(pw_h1(:,:,:,1), pw_h1(:,:,:,2))
      pw_nh = nint(sc(5:6))
    end if
    ps_mver = -1 ; rst_mvalid = 0
    if (rst_has_mx()) then
      if (.not. allocated(ps_mx)) allocate( ps_mx(GLOBAL_2D_ARRAY,nz,2) )
      ps_mx = 0._8
      call rd3('imex_mxp', ps_mx(x0:x1,y0:y1,:,1))
      call rd3('imex_mxc', ps_mx(x0:x1,y0:y1,:,2))
      rst_mvalid = nint(sc(7:8)) ; ps_mc2 = sc(9:10)
    end if
    if (.not. allocated(bref_sav)) allocate( bref_sav(GLOBAL_2D_ARRAY,nz) )
    bref_sav = 0._8
    call rd3('imex_bref', bref_sav(x0:x1,y0:y1,:))
    call exchange_xxx(bref_sav)
    bref_last = ntstart - 1 - nint(sc(3))     ! the same age at the next step
    if (lag_on) then
      if (.not. allocated(hz_op)) then
        allocate( hz_op(GLOBAL_2D_ARRAY,nz), rshu_op(GLOBAL_2D_ARRAY), rshv_op(GLOBAL_2D_ARRAY) )
      end if
      hz_op = 0._8 ; rshu_op = 0._8 ; rshv_op = 0._8
      call rd3('imex_hzop', hz_op(x0:x1,y0:y1,:))
      call rd3('imex_dza', dza(x0:x1,y0:y1,:))
      call exchange_xxx(hz_op, dza)
    else
      if (.not. allocated(ad_n2o)) allocate( ad_n2o(GLOBAL_2D_ARRAY,nz) )
      ad_n2o = 1._8
      call rd3('imex_n2o', ad_n2o(x0:x1,y0:y1,:))
      eta_old = nint(sc(4)) == 1
    end if
    if (imex_n2_taper > 0._8) then
      if (.not. allocated(ad_n2raw)) allocate( ad_n2raw(GLOBAL_2D_ARRAY,nz) )
      ad_n2raw = 0._8
      if (nf90_inq_varid(ncid, 'imex_n2raw', varid) == nf90_noerr) then
        call rd3('imex_n2raw', ad_n2raw(x0:x1,y0:y1,:))
        call exchange_xxx(ad_n2raw)
      else                                        ! older files (setup lag, 'coef'): recomputed
        if (mynode == 0) write(*,'(1x,A)') 'IMEX_IGW: no imex_n2raw in the initial file: N2 of b_ref'&
        &//' recomputed (exact only at a b_ref rebuild)'
        do j=jb0-1,jb1+1
          do i=ib0-1,ib1+1
            do k=1,nz
              ad_n2raw(i,j,k) = dza(i,j,k)*(bref_sav(i,j,min(k+1,nz))-bref_sav(i,j,max(k-1,1)))
            enddo
          enddo
        enddo
      end if
    end if
    if (imex_eos >= 1) then                       ! (SL_EOSB; SL_KAPPA: 2 too) the column's N2 of the last rebuild (rst_mode)
      if (.not. allocated(eos_ns)) allocate( eos_ns(GLOBAL_2D_ARRAY,nz), eos_n1(GLOBAL_2D_ARRAY,nz) )
      eos_ns = 0._8 ; eos_n1 = 0._8
      call rd3('imex_nsraw', eos_ns(x0:x1,y0:y1,:))
      call rd3('imex_n1raw', eos_n1(x0:x1,y0:y1,:))
      call exchange_xxx(eos_ns, eos_n1)
    end if
    if (rst_has_obcm()) then                      ! 'modal': the reference (obm_explicit takes it over)
      if (nf90_inq_varid(ncid, 'imex_obcm', varid) == nf90_noerr) then
        if (.not. allocated(ob_rstm)) allocate( ob_rstm(GLOBAL_2D_ARRAY,nz) )
        ob_rstm = 0._8
        call rd3('imex_obcm', ob_rstm(x0:x1,y0:y1,:))
        ob_mn = nint(sc(17))                      ! the ramp continues (0: a file without it, past the ramp)
        if (ob_mn <= 0) ob_mn = 1000000000 - 1
      else if (mynode == 0) then
        write(*,'(1x,A)') "IMEX_IGW: no imex_obcm in the initial file: the 'modal' reference starts from the"&
        &//' current mismatch'
      end if
    end if
    pio_gtype = gsv
    rst_read = .true. ; rst_pend = .true.
    if (mynode == 0) write(*,'(1x,A,I4,A,2I3)') 'IMEX_IGW: IMEX state read from the initial file (exact'&
    &//' restart); b_ref age', nint(sc(3)), ' steps, warm-start history', nint(sc(5:6))
  contains
    subroutine rd3(name, a)
      ! one copy per file (time-less), or (43949d66 files) the record's copy
      character(len=*), intent(in) :: name
      real(kind=8), dimension(:,:,:), intent(inout) :: a
      if (lay1) then
        call ncread(ncid, name, a, start=st)
      else
        call ncread(ncid, name, a)
      end if
    end subroutine rd3
  end subroutine imex_rst_get

  !----------------------------------------------------------------------
  subroutine imex_rst_replay
    ! imex_setup_lag = 1, first imex_step_setup after imex_rst_get (geometry set up): the
    ! operator of the last b_ref rebuild step rebuilt from that step's inputs, as that step built
    ! it: Hz := hz_op for the call, rshu_op, rshv_op from it (imex_step_setup's loop), dza as read,
    ! imex_adj_setup with b_ref from bref_sav and without the rescale of the memory terms (eta_old
    ! false: ad_n2o := its n2t, as after the rebuild); then a new coef_version, and the stored
    ! W M x of a stage valid for it when it was for the operator in use when written.
    use ocean_vars, only: hz
    use roms_mpi, only: exchange_xxx
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), allocatable, dimension(:,:,:) :: hsv
    integer(kind=4) :: i, j, k, s
    if (.not. act_exchanged) then            ! (as imex_adj_setup's first rebuild)
      ad_act = act
      call exchange_xxx(ad_act)
      act_exchanged = .true.
    end if
    allocate( hsv(GLOBAL_2D_ARRAY,nz) ) ; hsv = Hz
    Hz = hz_op
    rshu = 0._8 ; rshv = 0._8
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          rshu(i,j) = rshu(i,j) + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))
        enddo
      enddo
      do j=jb0,jb1+1
        do i=ib0,ib1
          rshv(i,j) = rshv(i,j) + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
        enddo
      enddo
    enddo
    do j=jb0,jb1
      do i=ib0,ib1+1
        rshu(i,j) = 1._8/rshu(i,j)
      enddo
    enddo
    do j=jb0,jb1+1
      do i=ib0,ib1
        rshv(i,j) = 1._8/rshv(i,j)
      enddo
    enddo
    rshu_op = rshu ; rshv_op = rshv
    eta_old = .false. ; rst_replay = .true.
    call imex_adj_setup
    rst_replay = .false.
    Hz = hsv
    deallocate(hsv)
    coef_version = coef_version + 1
    do s=1,2
      if (rst_mvalid(s) == 1) ps_mver(s) = coef_version
    enddo
  end subroutine imex_rst_replay


  !======================================================================
  ! Elliptic operator and solver
  !======================================================================
  subroutine imex_setup_geometry
    ! Static part of the operator: tile bounds, physical edges, face
    ! coefficients and the active-point mask. Grid and masks are set after
    ! init_arrays, hence called at the first operator setup.
    use param, only: ieast, iwest, jnorth, jsouth, nsub_e, nsub_x
    use roms_mpi, only: exchange_xxx
    implicit none
    integer(kind=4), save :: tile=0

#include "compute_tile_bounds.h"

    call imex_setup_geometry_tile(istr,iend,jstr,jend)
    ad_act = act                             ! active mask with halos (D^T)
    call exchange_xxx(ad_act)
  end subroutine imex_setup_geometry

  subroutine imex_setup_geometry_tile(istr,iend,jstr,jend)
    use param, only: np_xi, np_eta
    use dimensions, only: inode, jnode
    use grid, only: dn_u, dm_u, dm_v, dn_v, pm, pn
    use grid, only: rmask, umask, vmask
    implicit none
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    integer(kind=4) :: i, j

#include "compute_auxiliary_bounds.h"

    ib0 = istr ; ib1 = iend ; jb0 = jstr ; jb1 = jend
    w_edge = WESTERN_EDGE
    e_edge = EASTERN_EDGE
    s_edge = SOUTHERN_EDGE
    n_edge = NORTHERN_EDGE

    cx = 0._8 ; cy = 0._8 ; act = 0._8
    ! The metric ratio is formed only on open faces: with mpi_masking the faces
    ! towards a dropped all-land tile (iend+1, jend+1) have halo metrics that are never filled
    ! (dm_v = dn_v = Inf there), and Inf/Inf*0 gave NaN in cy (PCG breakdown at the first solve).
    ! Same values otherwise (x*1 and x*0 = +0 for x > 0).
    do j=jstr,jend
      do i=istr,iend+1
        if (umask(i,j) > 0._8) cx(i,j) = dn_u(i,j)/dm_u(i,j)*umask(i,j)
      enddo
    enddo
    do j=jstr,jend+1
      do i=istr,iend
        if (vmask(i,j) > 0._8) cy(i,j) = dm_v(i,j)/dn_v(i,j)*vmask(i,j)
      enddo
    enddo
    ! Closed edges: no flux through the boundary face. Open edges keep the
    ! face; the ghost rho row beyond it holds x = 0 (Dirichlet).
    if (.not.obc_west) then
      if (w_edge) cx(istr,jstr:jend) = 0._8
    endif
    if (.not.obc_east) then
      if (e_edge) cx(iend+1,jstr:jend) = 0._8
    endif
    if (.not.obc_south) then
      if (s_edge) cy(istr:iend,jstr) = 0._8
    endif
    if (.not.obc_north) then
      if (n_edge) cy(istr:iend,jend+1) = 0._8
    endif
    ! Active points: wet with at least one open face. A wet cell with all
    ! faces closed is decoupled and its pressure correction irrelevant
    ! (all its face velocities are masked); it is left out (x = 0).
    do j=jstr,jend
      do i=istr,iend
        if (cx(i,j)+cx(i+1,j)+cy(i,j)+cy(i,j+1) > 0._8) act(i,j) = 1._8
        act(i,j) = act(i,j)*rmask(i,j)
        darea(i,j) = act(i,j)/(pm(i,j)*pn(i,j))
      enddo
    enddo
    cxo = cx ; cyo = cy
    ! open-boundary faces out of D, D^T
    if (w_edge) cxo(istr,jstr:jend) = 0._8
    if (e_edge) cxo(iend+1,jstr:jend) = 0._8
    if (s_edge) cyo(istr:iend,jstr) = 0._8
    if (n_edge) cyo(istr:iend,jend+1) = 0._8
    geometry_ready = .true.
  end subroutine imex_setup_geometry_tile

  !----------------------------------------------------------------------
  subroutine imex_step_setup(force)
    ! Per-step coefficients (Hz and z_r change every step), computed
    ! once per step (unless force) and shared by its two solves:
    ! rshu, rshv = 1/sum_k (face thickness) per face, for the projection;
    ! dza (the inverse spacing of the column derivative), the operator
    ! (imex_adj_setup); self-tests only: rsh = act/sum_k Hz per column and
    ! the s-level slopes dzx, dzy (imex_project, imex_grad, imex_gradT).
    use ocean_vars, only: z_r, hz
    use param, only: lm, mm, nz
    use scalars, only: iic
    implicit none
    logical, intent(in), optional :: force
    integer(kind=4) :: i, j, k
    logical :: redo, grad_arrays, lag_skip

    redo = .false.
    if (present(force)) redo = force
    if (.not. redo .and. coef_iic == iic) return
    ! the self-tests' arrays (rsh, dzx, dzy) are not used outside the
    ! self-tests (allocated only then)
    grad_arrays = wa_grad
    if (redo) bref_last = -100000000             ! forced setup: rebuild b_ref too
    lag_skip = .false.                           ! imex_setup_lag: no rebuild this step
    if (lag_on) lag_skip = .not. imex_bref_due()
    if (.not. geometry_ready) call imex_setup_geometry
    if (rst_pend) then                           ! exact restart: the operator of the last rebuild
      if (lag_on) call imex_rst_replay
      rst_pend = .false.
    end if
    rshu = 0._8 ; rshv = 0._8
    if (grad_arrays) rsh = 0._8
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          rshu(i,j) = rshu(i,j) + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))
        enddo
      enddo
      do j=jb0,jb1+1
        do i=ib0,ib1
          rshv(i,j) = rshv(i,j) + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
        enddo
      enddo
      if (.not. grad_arrays) cycle             ! self-tests only
      do j=jb0,jb1
        do i=ib0,ib1
          rsh(i,j) = rsh(i,j) + Hz(i,j,k)
        enddo
      enddo
    enddo
    do j=jb0,jb1
      do i=ib0,ib1+1
        rshu(i,j) = 1._8/rshu(i,j)
      enddo
    enddo
    do j=jb0,jb1+1
      do i=ib0,ib1
        rshv(i,j) = 1._8/rshv(i,j)
      enddo
    enddo
    if (grad_arrays) then
    do j=jb0,jb1
      do i=ib0,ib1
        rsh(i,j) = act(i,j)/rsh(i,j)
      enddo
    enddo
    end if
    ! sigma-consistent G: s-level slopes at faces, Dz spacing (tile + halo)
    do k=1,nz
      if (grad_arrays) then
      do j=jb0,jb1
        do i=ib0,ib1+1
          dzx(i,j,k) = z_r(i,j,k) - z_r(i-1,j,k)
        enddo
      enddo
      do j=jb0,jb1+1
        do i=ib0,ib1
          dzy(i,j,k) = z_r(i,j,k) - z_r(i,j-1,k)
        enddo
      enddo
      end if
      if (lag_skip) cycle                        ! (dza: b_ref and the coefficients only)
      do j=jb0-1,jb1+1
        do i=ib0-1,ib1+1
          dza(i,j,k) = 1._8/(z_r(i,j,min(k+1,nz)) - z_r(i,j,max(k-1,1)))
        enddo
      enddo
    enddo
    call tq_mark(1)
    if (lag_skip) then                           ! imex_setup_lag: operator of the last rebuild
      coef_iic = iic
      return
    end if
    call imex_adj_setup
    coef_iic = iic
    coef_version = coef_version + 1
    if (lag_on) then                             ! the operator's Hz and face sums of this step
      if (.not. allocated(hz_op)) then
        allocate( hz_op(GLOBAL_2D_ARRAY,nz), rshu_op(GLOBAL_2D_ARRAY), rshv_op(GLOBAL_2D_ARRAY) )
      end if
      hz_op = Hz ; rshu_op = rshu ; rshv_op = rshv
    end if
  end subroutine imex_step_setup

  !----------------------------------------------------------------------
  subroutine imex_grad(x, gx, gy)
    ! True horizontal gradient G at the u-faces ib0:ib1+1 x
    ! jb0:jb1 and the v-faces ib0:ib1 x jb0:jb1+1, all k:
    !   Gx = pm_u [ (x(i)-x(i-1)) - dzx 1/2 (Dz(i) + Dz(i-1)) ] fmx
    !   Dz(k) = dza(k) (x(min(k+1,nz)) - x(max(k-1,1)))  (one-sided at 1, nz)
    ! fmx = 1 on open faces (cx > 0: wet, not a closed edge). x needs current
    ! halos (one ghost column/row). imex_gradT is its exact transpose.
    use param, only: lm, mm, nz
    use grid, only: pm, pn
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: x
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: gx, gy
    integer(kind=4) :: i, j, k, kp, km
    real(kind=8) :: fm

    do k=1,nz
      kp = min(k+1,nz) ; km = max(k-1,1)
      do j=jb0-1,jb1+1
        do i=ib0-1,ib1+1
          wk_dz(i,j,k) = dza(i,j,k)*(x(i,j,kp) - x(i,j,km))
        enddo
      enddo
    enddo
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          fm = merge(1._8, 0._8, cx(i,j) > 0._8)
          gx(i,j,k) = fm*0.5_8*(pm(i,j)+pm(i-1,j))*( (x(i,j,k) - x(i-1,j,k))&
          &         - dzx(i,j,k)*0.5_8*(wk_dz(i,j,k) + wk_dz(i-1,j,k)) )
        enddo
      enddo
      do j=jb0,jb1+1
        do i=ib0,ib1
          fm = merge(1._8, 0._8, cy(i,j) > 0._8)
          gy(i,j,k) = fm*0.5_8*(pn(i,j)+pn(i,j-1))*( (x(i,j,k) - x(i,j-1,k))&
          &         - dzy(i,j,k)*0.5_8*(wk_dz(i,j,k) + wk_dz(i,j-1,k)) )
        enddo
      enddo
    enddo
  end subroutine imex_grad

  !----------------------------------------------------------------------
  subroutine imex_gradT(fx, fy, d)
    ! d = G^T (fx, fy) on the tile's own cells: the transpose of imex_grad,
    ! line by line (each coefficient of G becomes a scatter of the face
    ! value into the cell it was read from; scatters into ghost/halo cells,
    ! which are not this tile's unknowns, are dropped). G^T = -div.
    use param, only: lm, mm, nz
    use grid, only: pm, pn
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: fx, fy
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: d
    integer(kind=4) :: i, j, k, kp, km
    real(kind=8) :: fm, a, c

    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          d(i,j,k) = 0._8
        enddo
      enddo
    enddo
    do k=1,nz
      kp = min(k+1,nz) ; km = max(k-1,1)
      do j=jb0,jb1                                   ! u-faces
        do i=ib0,ib1+1
          fm = merge(1._8, 0._8, cx(i,j) > 0._8)
          a = fm*0.5_8*(pm(i,j)+pm(i-1,j))*fx(i,j,k)
          c = -a*dzx(i,j,k)*0.5_8
          if (i <= ib1) then                         ! column i
            d(i,j,k)  = d(i,j,k)  + a
            d(i,j,kp) = d(i,j,kp) + c*dza(i,j,k)
            d(i,j,km) = d(i,j,km) - c*dza(i,j,k)
          end if
          if (i-1 >= ib0) then                       ! column i-1
            d(i-1,j,k)  = d(i-1,j,k)  - a
            d(i-1,j,kp) = d(i-1,j,kp) + c*dza(i-1,j,k)
            d(i-1,j,km) = d(i-1,j,km) - c*dza(i-1,j,k)
          end if
        enddo
      enddo
      do j=jb0,jb1+1                                 ! v-faces
        do i=ib0,ib1
          fm = merge(1._8, 0._8, cy(i,j) > 0._8)
          a = fm*0.5_8*(pn(i,j)+pn(i,j-1))*fy(i,j,k)
          c = -a*dzy(i,j,k)*0.5_8
          if (j <= jb1) then                         ! row j
            d(i,j,k)  = d(i,j,k)  + a
            d(i,j,kp) = d(i,j,kp) + c*dza(i,j,k)
            d(i,j,km) = d(i,j,km) - c*dza(i,j,k)
          end if
          if (j-1 >= jb0) then                       ! row j-1
            d(i,j-1,k)  = d(i,j-1,k)  - a
            d(i,j-1,kp) = d(i,j-1,kp) + c*dza(i,j-1,k)
            d(i,j-1,km) = d(i,j-1,km) - c*dza(i,j-1,k)
          end if
        enddo
      enddo
    enddo
  end subroutine imex_gradT

  !----------------------------------------------------------------------
  subroutine imex_project(x)
    ! Remove the Hz-weighted column mean of x on the active points (the
    ! orthogonal projection, in the volume-weighted inner product, onto
    ! the space the baroclinic operator acts on). Needs imex_step_setup.
    use param, only: lm, mm, nz
    use ocean_vars, only: hz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: x
    real(kind=8), dimension(GLOBAL_2D_ARRAY) :: sx
    integer(kind=4) :: i, j, k

    sx = 0._8
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          sx(i,j) = sx(i,j) + Hz(i,j,k)*x(i,j,k)
        enddo
      enddo
    enddo
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          x(i,j,k) = act(i,j)*x(i,j,k) - sx(i,j)*rsh(i,j)   ! rsh = act/sum(Hz)
        enddo
      enddo
    enddo
  end subroutine imex_project

  !----------------------------------------------------------------------
  subroutine rd_sum(m, glob)
    ! imex_redu = 1: glob(s) = the global sum of the per-column partials rd_c(:,:,s), s = 1..m,
    ! over the interior columns of all tiles, independent of the tiling, the rank count and the
    ! reduction order. Each partial is cut into rd_ni signed digits of rd_nbit bits at the fixed
    ! scales rd_pr (2^92 ... 2^-138; magnitudes below 2^-138 are dropped, the same way for every
    ! tiling); the digits are added as integer(8) (exact, associative), carried after every row
    ! (rows of < 2^17 columns cannot overflow), reduced by one MPI_Allreduce (integer sum), then
    ! normalized (carries, all digits of the sign of the total: a unique representation) and
    ! converted to real(8) in a fixed order. A partial that is not finite or >= 2^138 makes the sum
    ! NaN (the PCG's breakdown test then stops the solve).
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use param, only: ocean_grid_comm
    use mpi_f08, only: mpi_allreduce, mpi_integer8, mpi_sum
    implicit none
    integer(kind=4), intent(in) :: m
    real(kind=8), intent(out) :: glob(m)
    integer(kind=8) :: acc(rd_ni*rd_ms+1), gacc(rd_ni*rd_ms+1), iv, sg, prec, cy
    real(kind=8) :: pr(rd_ni), ipr(rd_ni), rs, v, vmax
    integer(kind=4) :: i, j, s, p, n, ierr, o
    logical :: pos
    prec = ishft(1_8, rd_nbit)
    do p=1,rd_ni
      pr(p) = 2._8**(rd_nbit*(3-p)) ; ipr(p) = 2._8**(-rd_nbit*(3-p))
    enddo
    vmax = 2._8**(3*rd_nbit)
    n = rd_ni*m + 1
    acc(1:n) = 0_8
    do s=1,m
      o = rd_ni*(s-1)
      do j=jb0,jb1
        do i=ib0,ib1
          v = rd_c(i,j,s)
          if (.not. (abs(v) < vmax)) then          ! NaN, Inf or out of range
            acc(n) = acc(n) + 1_8
            cycle
          end if
          sg = 1_8
          if (v < 0._8) sg = -1_8
          rs = abs(v)
          do p=1,rd_ni
            iv = int(rs*ipr(p), 8)
            rs = rs - real(iv,8)*pr(p)
            acc(o+p) = acc(o+p) + sg*iv
          enddo
        enddo
        do p=rd_ni,2,-1                            ! carry (|digit| < 2^46 again)
          cy = acc(o+p)/prec
          acc(o+p) = acc(o+p) - cy*prec ; acc(o+p-1) = acc(o+p-1) + cy
        enddo
      enddo
    enddo
    call mpi_allreduce(acc, gacc, n, mpi_integer8, mpi_sum, ocean_grid_comm, ierr)
    do s=1,m
      o = rd_ni*(s-1)
      if (gacc(n) > 0_8) then
        glob(s) = ieee_value(1._8, ieee_quiet_nan)
        cycle
      end if
      do p=rd_ni,2,-1                              ! carry
        cy = gacc(o+p)/prec
        gacc(o+p) = gacc(o+p) - cy*prec ; gacc(o+p-1) = gacc(o+p-1) + cy
      enddo
      pos = .true.                                 ! sign of the total: its leading non-zero digit
      do p=1,rd_ni
        if (gacc(o+p) /= 0_8) then
          pos = gacc(o+p) > 0_8
          exit
        end if
      enddo
      do p=rd_ni,2,-1                              ! all digits of that sign
        if (pos .and. gacc(o+p) < 0_8) then
          gacc(o+p) = gacc(o+p) + prec ; gacc(o+p-1) = gacc(o+p-1) - 1_8
        else if (.not. pos .and. gacc(o+p) > 0_8) then
          gacc(o+p) = gacc(o+p) - prec ; gacc(o+p-1) = gacc(o+p-1) + 1_8
        end if
      enddo
      glob(s) = 0._8
      do p=1,rd_ni
        glob(s) = glob(s) + real(gacc(o+p),8)*pr(p)
      enddo
    enddo
  end subroutine rd_sum

  !----------------------------------------------------------------------
  subroutine rd_col(s, hv, a, b)
    ! imex_redu = 1 (imex_pcg_sc): rd_c(:,:,s) = sum_k darea hv a b per interior column (k ascending)
    use param, only: lm, mm, nz
    implicit none
    integer(kind=4), intent(in) :: s
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: hv, a, b
    integer(kind=4) :: i, j, k
    do j=jb0,jb1
      do i=ib0,ib1
        rd_c(i,j,s) = 0._8
      enddo
    enddo
    do k=1,nz
      do j=jb0,jb1
        !DIR$ NOVECTOR
        do i=ib0,ib1
          rd_c(i,j,s) = rd_c(i,j,s) + darea(i,j)*hv(i,j,k)*a(i,j,k)*b(i,j,k)
        enddo
      enddo
    enddo
  end subroutine rd_col

  !----------------------------------------------------------------------
  function imex_vdot(u, v) result(s)
    ! Local part of the volume-weighted inner product over the active
    ! points of the tile interior (no halos, no land); callers reduce.
    use param, only: lm, mm, nz
    use ocean_vars, only: hz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: u, v
    real(kind=8) :: s
    integer(kind=4) :: i, j, k

    s = 0._8
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          s = s + darea(i,j)*Hz(i,j,k)*u(i,j,k)*v(i,j,k)
        enddo
      enddo
    enddo
  end function imex_vdot

  !----------------------------------------------------------------------
  subroutine imex_pcg(b, x, c2, tol, maxit, iters, resid, rres, guess)
    ! Solve A x = b by preconditioned conjugate gradients in the volume-
    ! weighted inner product, from x = 0: one halo exchange of the search
    ! direction and two MPI_Allreduce per iteration. Stops when the
    ! preconditioned residual sqrt(<r, M^-1 r>) has dropped by tol (it
    ! tracks the energy norm of the error and is computed anyway), or after
    ! maxit iterations (counted, no abort). A breakdown (<p,Ap> or <r,M^-1 r>
    ! not positive and finite: a search direction in a null space, or an
    ! N2 pathology) stops the iteration with x as it is, is counted the same
    ! way and warned about in the log. resid returns the preconditioned
    ! ratio, the optional rres the volume-weighted residual ratio ||r||/||r0||.
    ! x is returned with current halos (the optional guess: x holds the
    ! initial guess). Uses the per-step setup (computed here if not yet done
    ! this step).
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use param, only: lm, mm, nz, ocean_grid_comm, mynode
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum, mpi_wtime
    use ocean_vars, only: hz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: b
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: x
    real(kind=8), intent(in) :: c2, tol
    integer(kind=4), intent(in) :: maxit
    integer(kind=4), intent(out) :: iters
    real(kind=8), intent(out) :: resid
    real(kind=8), intent(out), optional :: rres
    logical, intent(in), optional :: guess
    real(kind=8) :: loc(3), glob(3), rho, rho0, rr0, rr, pq, alpha, beta, t0, t1, tole, bnorm, dum
    integer(kind=4) :: i, j, k, it, ierr
    logical :: broke, warm

    if (lag_on) then                             ! imex_setup_lag: inner products of the rebuild step
      call imex_pcg_l(b, x, c2, tol, maxit, iters, resid, rres, guess)
      return
    end if
    warm = .false.
    if (present(guess)) then
      if (guess) warm = .true.                   ! x holds the initial guess
    end if
    broke = .false.
    if (.not. warm) x = 0._8
    iters = 0 ; resid = 0._8 ; rr = 0._8 ; rr0 = 1._8 ; tole = tol ; bnorm = 0._8
    pcg_t_factor = 0._8 ; pcg_t_init = 0._8 ; pcg_t_loop = 0._8
    if (present(rres)) rres = 0._8
    call imex_step_setup
    call tq_mark(16)
    if (c2 <= 0._8) return            ! no implicit weight: nothing to solve
    t0 = mpi_wtime()

    if (warm) then
      ! r0 = b - M x0; the stop is the cold solve's absolute one: tol scaled by
      ! sqrt(<b, M^-1 b>/<r0, M^-1 r0>) (the preconditioned norm of b from the
      ! Jacobi diagonal, in the same reduction)
      ! x has current halos: the guess comes from earlier solutions, stored
      ! after imex_pcg's final exchange (imex_pcg_warm)
      call imex_adj_apply(x, wk_q, c2, dum)
      loc(3) = 0._8
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            wk_r(i,j,k) = act(i,j)*b(i,j,k) - wk_q(i,j,k)
          enddo
        enddo
      enddo
      if (imex_obc_modal) then                    ! 'modal': the Jacobi with the boundary term
        do k=1,nz
          do j=jb0,jb1
            do i=ib0,ib1
              loc(3) = loc(3) + darea(i,j)*Hz(i,j,k)*act(i,j)*b(i,j,k)**2/(1._8/ad_n2c(i,j,k)&
              &      + c2*ad_dd(i,j,k) + sqrt(c2)*ob_kd(i,j,k))
            enddo
          enddo
        enddo
      else
        do k=1,nz
          do j=jb0,jb1
            do i=ib0,ib1
              loc(3) = loc(3) + darea(i,j)*Hz(i,j,k)*act(i,j)*b(i,j,k)**2/(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k))
            enddo
          enddo
        enddo
      end if
      call imex_adj_precond(wk_r, wk_z, c2, loc(1), loc(2))
      call mpi_allreduce(loc, glob, 3, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      bnorm = glob(3)
      tole = min(0.5_8, tol*sqrt(bnorm/max(glob(1),1.e-300_8)))
    else
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            wk_r(i,j,k) = act(i,j)*b(i,j,k)
          enddo
        enddo
      enddo
      call imex_adj_precond(wk_r, wk_z, c2, loc(1), loc(2))
      call mpi_allreduce(loc(1:2), glob(1:2), 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    end if
    rho = glob(1) ; rho0 = glob(1) ; rr0 = glob(2)
    if (.not. ieee_is_finite(rho0)) then          ! non-finite rhs or coefficients
      resid = 1._8                                ! no progress; x = 0
      call pcg_breakdown('<r0,M^-1 r0>', rho0, 0)
      n_maxit_hits = n_maxit_hits + 1
      return
    end if
    if (rho0 <= 0._8) return                      ! zero rhs: x = 0
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          wk_p(i,j,k) = wk_z(i,j,k)
        enddo
      enddo
    enddo

    resid = 1._8
    t1 = mpi_wtime()
    pcg_t_init = (t1 - t0) - pcg_t_factor
    call tq_mark(17)
    do it=1,maxit
      call tq_mark(32)
      call exchange_xxx(wk_p, 1, .false.)   ! one cell, no corners: all the operator reads
      call tq_mark(28)
      call imex_adj_apply(wk_p, wk_q, c2, loc(1))
      call tq_mark(30)
      call mpi_allreduce(loc(1), pq, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      call tq_mark(29)
      if (.not. ieee_is_finite(pq) .or. pq <= 0._8) then
        call pcg_breakdown('<p,Ap>', pq, it)
        exit
      end if
      alpha = rho/pq
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            x(i,j,k) = x(i,j,k) + alpha*wk_p(i,j,k)
            wk_r(i,j,k) = wk_r(i,j,k) - alpha*wk_q(i,j,k)
          enddo
        enddo
      enddo
      call tq_mark(32)
      call imex_adj_precond(wk_r, wk_z, c2, loc(1), loc(2))
      call tq_mark(31)
      call mpi_allreduce(loc(1:2), glob(1:2), 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      call tq_mark(29)
      iters = it
      if (.not. ieee_is_finite(glob(1)) .or. glob(1) < 0._8) then
        call pcg_breakdown('<r,M^-1 r>', glob(1), it)
        exit
      end if
      resid = sqrt(glob(1)/rho0)
      rr = glob(2)
      if (resid <= tole) exit
      beta = glob(1)/rho
      rho = glob(1)
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            wk_p(i,j,k) = wk_z(i,j,k) + beta*wk_p(i,j,k)
          enddo
        enddo
      enddo
    enddo
    call tq_mark(32)
    if (broke .or. resid > tole) n_maxit_hits = n_maxit_hits + 1
    if (warm) resid = resid*sqrt(rho0/max(bnorm,1.e-300_8))   ! relative to the cold solve's norm
    call exchange_xxx(x)
    call tq_mark(28)
    pcg_t_loop = mpi_wtime() - t1
    if (present(rres)) rres = sqrt(max(rr,0._8)/rr0)

  contains

    subroutine pcg_breakdown(what, val, iter)
      ! The reduced values are the same on every rank: rank 0 warns.
      character(len=*), intent(in) :: what
      real(kind=8), intent(in) :: val
      integer(kind=4), intent(in) :: iter
      broke = .true.
      if (mynode == 0) write(*,'(1x,A,A,A,ES12.4,A,I4,A,ES12.4)') 'IMEX_IGW WARNING: PCG breakdown, ',&
      &what, ' =', val, ' at iteration', iter, '; stopped with relative residual', resid
    end subroutine pcg_breakdown
  end subroutine imex_pcg

  !----------------------------------------------------------------------
  subroutine imex_pcg_l(b, x, c2, tol, maxit, iters, resid, rres, guess)
    ! imex_setup_lag = 1 copy of imex_pcg: volume weights darea hz_op of the b_ref
    ! rebuild step in its own inner products; arithmetic unchanged
    ! Solve A x = b by preconditioned conjugate gradients in the volume-
    ! weighted inner product, from x = 0: one halo exchange of the search
    ! direction and two MPI_Allreduce per iteration. Stops when the
    ! preconditioned residual sqrt(<r, M^-1 r>) has dropped by tol (it
    ! tracks the energy norm of the error and is computed anyway), or after
    ! maxit iterations (counted, no abort). A breakdown (<p,Ap> or <r,M^-1 r>
    ! not positive and finite: a search direction in a null space, or an
    ! N2 pathology) stops the iteration with x as it is, is counted the same
    ! way and warned about in the log. resid returns the preconditioned
    ! ratio, the optional rres the volume-weighted residual ratio ||r||/||r0||.
    ! x is returned with current halos (the optional guess: x holds the
    ! initial guess). Uses the per-step setup (computed here if not yet done
    ! this step).
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use param, only: lm, mm, nz, ocean_grid_comm, mynode
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum, mpi_wtime
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: b
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: x
    real(kind=8), intent(in) :: c2, tol
    integer(kind=4), intent(in) :: maxit
    integer(kind=4), intent(out) :: iters
    real(kind=8), intent(out) :: resid
    real(kind=8), intent(out), optional :: rres
    logical, intent(in), optional :: guess
    real(kind=8) :: loc(3), glob(3), rho, rho0, rr0, rr, pq, alpha, beta, t0, t1, tole, bnorm, dum
    integer(kind=4) :: i, j, k, it, ierr
    logical :: broke, warm

    warm = .false.
    if (present(guess)) then
      if (guess) warm = .true.                   ! x holds the initial guess
    end if
    broke = .false.
    if (.not. warm) x = 0._8
    iters = 0 ; resid = 0._8 ; rr = 0._8 ; rr0 = 1._8 ; tole = tol ; bnorm = 0._8
    pcg_t_factor = 0._8 ; pcg_t_init = 0._8 ; pcg_t_loop = 0._8
    if (present(rres)) rres = 0._8
    call imex_step_setup
    call tq_mark(16)
    if (c2 <= 0._8) return            ! no implicit weight: nothing to solve
    t0 = mpi_wtime()

    if (warm) then
      ! r0 = b - M x0; the stop is the cold solve's absolute one: tol scaled by
      ! sqrt(<b, M^-1 b>/<r0, M^-1 r0>) (the preconditioned norm of b from the
      ! Jacobi diagonal, in the same reduction)
      ! x has current halos: the guess comes from earlier solutions, stored
      ! after imex_pcg's final exchange (imex_pcg_warm)
      call imex_adj_apply(x, wk_q, c2, dum)
      loc(3) = 0._8
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            wk_r(i,j,k) = act(i,j)*b(i,j,k) - wk_q(i,j,k)
          enddo
        enddo
      enddo
      if (imex_obc_modal) then                    ! 'modal': the Jacobi with the boundary term
        do k=1,nz
          do j=jb0,jb1
            do i=ib0,ib1
              loc(3) = loc(3) + darea(i,j)*hz_op(i,j,k)*act(i,j)*b(i,j,k)**2/(1._8/ad_n2c(i,j,k)&
              &      + c2*ad_dd(i,j,k) + sqrt(c2)*ob_kd(i,j,k))
            enddo
          enddo
        enddo
      else
        do k=1,nz
          do j=jb0,jb1
            do i=ib0,ib1
              loc(3) = loc(3) + darea(i,j)*hz_op(i,j,k)*act(i,j)*b(i,j,k)**2/(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k))
            enddo
          enddo
        enddo
      end if
      call imex_adj_precond(wk_r, wk_z, c2, loc(1), loc(2))
      call mpi_allreduce(loc, glob, 3, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      bnorm = glob(3)
      tole = min(0.5_8, tol*sqrt(bnorm/max(glob(1),1.e-300_8)))
    else
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            wk_r(i,j,k) = act(i,j)*b(i,j,k)
          enddo
        enddo
      enddo
      call imex_adj_precond(wk_r, wk_z, c2, loc(1), loc(2))
      call mpi_allreduce(loc(1:2), glob(1:2), 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    end if
    rho = glob(1) ; rho0 = glob(1) ; rr0 = glob(2)
    if (.not. ieee_is_finite(rho0)) then          ! non-finite rhs or coefficients
      resid = 1._8                                ! no progress; x = 0
      call pcg_breakdown('<r0,M^-1 r0>', rho0, 0)
      n_maxit_hits = n_maxit_hits + 1
      return
    end if
    if (rho0 <= 0._8) return                      ! zero rhs: x = 0
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          wk_p(i,j,k) = wk_z(i,j,k)
        enddo
      enddo
    enddo

    resid = 1._8
    t1 = mpi_wtime()
    pcg_t_init = (t1 - t0) - pcg_t_factor
    call tq_mark(17)
    do it=1,maxit
      call tq_mark(32)
      call exchange_xxx(wk_p, 1, .false.)   ! one cell, no corners: all the operator reads
      call tq_mark(28)
      call imex_adj_apply(wk_p, wk_q, c2, loc(1))
      call tq_mark(30)
      call mpi_allreduce(loc(1), pq, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      call tq_mark(29)
      if (.not. ieee_is_finite(pq) .or. pq <= 0._8) then
        call pcg_breakdown('<p,Ap>', pq, it)
        exit
      end if
      alpha = rho/pq
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            x(i,j,k) = x(i,j,k) + alpha*wk_p(i,j,k)
            wk_r(i,j,k) = wk_r(i,j,k) - alpha*wk_q(i,j,k)
          enddo
        enddo
      enddo
      call tq_mark(32)
      call imex_adj_precond(wk_r, wk_z, c2, loc(1), loc(2))
      call tq_mark(31)
      call mpi_allreduce(loc(1:2), glob(1:2), 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      call tq_mark(29)
      iters = it
      if (.not. ieee_is_finite(glob(1)) .or. glob(1) < 0._8) then
        call pcg_breakdown('<r,M^-1 r>', glob(1), it)
        exit
      end if
      resid = sqrt(glob(1)/rho0)
      rr = glob(2)
      if (resid <= tole) exit
      beta = glob(1)/rho
      rho = glob(1)
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            wk_p(i,j,k) = wk_z(i,j,k) + beta*wk_p(i,j,k)
          enddo
        enddo
      enddo
    enddo
    call tq_mark(32)
    if (broke .or. resid > tole) n_maxit_hits = n_maxit_hits + 1
    if (warm) resid = resid*sqrt(rho0/max(bnorm,1.e-300_8))   ! relative to the cold solve's norm
    call exchange_xxx(x)
    call tq_mark(28)
    pcg_t_loop = mpi_wtime() - t1
    if (present(rres)) rres = sqrt(max(rr,0._8)/rr0)

  contains

    subroutine pcg_breakdown(what, val, iter)
      ! The reduced values are the same on every rank: rank 0 warns.
      character(len=*), intent(in) :: what
      real(kind=8), intent(in) :: val
      integer(kind=4), intent(in) :: iter
      broke = .true.
      if (mynode == 0) write(*,'(1x,A,A,A,ES12.4,A,I4,A,ES12.4)') 'IMEX_IGW WARNING: PCG breakdown, ',&
      &what, ' =', val, ' at iteration', iter, '; stopped with relative residual', resid
    end subroutine pcg_breakdown
  end subroutine imex_pcg_l

  !----------------------------------------------------------------------
  ! Adjoint force mode. Unknown: the
  ! buoyancy increment db on rho cells. D maps face velocities to the
  ! model's linearized buoyancy response per unit time, divided by N2 (an
  ! "effective -w"): transport F = Hz_u dn_u u (open faces), Hz_u-weighted
  ! column mean removed; flux-form advection of the background buoyancy bb
  ! with centred 4th-order horizontal face values (compute_horiz_tracer_
  ! fluxes.h without UPSTREAM_TS) and the thickness-aware C4 interface
  ! values (t_vadv_c4) on omega's W of F (no Wi; the grid-motion term
  ! vanishes for a projected F); tendency / Hz; / N2 at the cell. D^T is its
  ! transpose in the volume-weighted products (cells V = Hz/(pm pn), faces
  ! V_u = Hz_u dn_u dm_u). Implicit system (I + c2 N2 D D^T) db = r, solved
  ! as M db = r/N2, M = 1/N2 + c2 D D^T (SPD); correction du = -theta dt D^T db.
  !----------------------------------------------------------------------
  subroutine imex_bref_build
    ! b_ref (imex_adj_setup, after ad_bb is filled from rho with
    ! halos and open-edge ghosts): replace ad_bb by the reference buoyancy
    ! b_ref from which every coefficient of D, D^T, n2c and the diagonal is
    ! built (the rhs increment too, as it is D of the stage transport).
    ! (1) per column, a volume-preserving stable sort: the (b, Hz) pairs are
    !     ordered by decreasing b and laid into the column's levels from the
    !     top down, each level getting the thickness-weighted mean of the
    !     sorted b over its own Hz (columns already monotone are kept as
    !     they are);
    ! (2) imex_bref_smooth passes of a masked 1-2-1 x 1-2-1 (9-point)
    !     filter along geopotentials: each wet neighbour column contributes
    !     its b linearly interpolated to the cell's z_r (a neighbour whose
    !     column does not span that z is left out); land is excluded; halos
    !     are exchanged after every pass and open-edge ghost cells take the
    !     value of their interior neighbour. Along geopotentials (not along
    !     s-levels), so that b = b(z) is left unchanged (to rounding);
    ! (3) no N2 floor here: imex_n2_ref acts on the operator's vertical
    !     coefficients (imex_cz_split) and its N2 (imex_eta_setup).
    ! Diagnostics (imex_verbose >= 1, one IMEX_BREF line per call):
    ! max|b - b_ref|/max|b| and where, max |grad_s b| and |grad_s b_ref| on
    ! levels (open faces), time of (1)-(3).
    !DIR$ ATTRIBUTES NOINLINE :: imex_bref_build
    use param, only: lm, mm, nz, isw_corn, jsw_corn, mynode, ocean_grid_comm
    use ocean_vars, only: hz, z_r
    use grid, only: pm, pn, h
    use grid, only: rmask
    use scalars, only: iic, dt
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_wtime, mpi_double_precision, mpi_max, mpi_min, mpi_sum
    implicit none
    real(kind=8), allocatable, save :: b0(:,:,:), bn(:,:,:), bsm(:,:,:)
    real(kind=8) :: gq(12), gqg(12), gr, gf, ga, pf
    logical :: cpl, flo
    real(kind=8), dimension(GLOBAL_2D_ARRAY) :: wet
    real(kind=8) :: bs(nz), hs(nz), bc(nz), rem, acc, need, take, t0, z0, ztol, wsum, ssum, w, bi
    real(kind=8) :: loc(6), glob(6), c(1), cg(1), inf(3), infg(3)
    integer(kind=4) :: i, j, k, m, n, ip, ii, jj, kk, ierr, i0, i1, j0, j1, ord(nz), ix(3), kn(-1:1,-1:1)
    logical :: mono
    logical, save :: first = .true.
    t0 = mpi_wtime()
    if (.not. allocated(b0)) then
      allocate( b0(GLOBAL_2D_ARRAY,nz), bn(GLOBAL_2D_ARRAY,nz) ) ; b0 = 0._8 ; bn = 0._8
    end if
    b0 = ad_bb
    wet = 1._8
    wet = rmask
    i0 = ib0 ; i1 = ib1 ; j0 = jb0 ; j1 = jb1
    if (w_edge) i0 = ib0-1
    if (e_edge) i1 = ib1+1
    if (s_edge) j0 = jb0-1
    if (n_edge) j1 = jb1+1
    ! (1) volume-preserving stable sort per column
    do j=j0,j1
      do i=i0,i1
        if (wet(i,j) <= 0._8) cycle
        mono = .true.
        do k=1,nz-1
          if (ad_bb(i,j,k+1) < ad_bb(i,j,k)) mono = .false.
        enddo
        if (mono) cycle
        do k=1,nz                           ! order by decreasing b (stable)
          ord(k) = k
        enddo
        do k=2,nz
          m = ord(k) ; n = k-1
          do while (n >= 1)
            if (ad_bb(i,j,ord(n)) >= ad_bb(i,j,m)) exit
            ord(n+1) = ord(n) ; n = n-1
          enddo
          ord(n+1) = m
        enddo
        do k=1,nz
          bs(k) = ad_bb(i,j,ord(k)) ; hs(k) = Hz(i,j,ord(k))
        enddo
        ip = 1 ; rem = hs(1)
        do kk=nz,1,-1                       ! lay the sorted water into levels, top down
          need = Hz(i,j,kk) ; acc = 0._8
          do while (need > 0._8 .and. ip <= nz)
            take = min(need, rem)
            acc = acc + bs(ip)*take ; need = need - take ; rem = rem - take
            if (rem <= 0._8) then
              ip = ip + 1
              if (ip <= nz) rem = hs(ip)
            end if
          enddo
          if (need > 0._8) acc = acc + bs(nz)*need   ! rounding remainder
          bc(kk) = acc/Hz(i,j,kk)
        enddo
        ad_bb(i,j,1:nz) = bc
      enddo
    enddo
    call exchange_xxx(ad_bb)
    call tq_mark(4)
    ! (2) masked 9-point smoothing along geopotentials
    do n=1,imex_bref_smooth
      bn = ad_bb
      do j=jb0,jb1
        do i=ib0,ib1
          if (wet(i,j) <= 0._8) cycle
          kn = 1                              ! search positions, reused level to level (z0 rises)
          do k=1,nz
            z0 = z_r(i,j,k)
            ztol = imex_bref_ztol*Hz(i,j,k)   ! neighbour test tolerance (header)
            wsum = 4._8 ; ssum = 4._8*ad_bb(i,j,k)
            do jj=j-1,j+1
              do ii=i-1,i+1
                if (ii == i .and. jj == j) cycle
                if (wet(ii,jj) <= 0._8) cycle
                if (z0 < z_r(ii,jj,1) - ztol .or. z0 > z_r(ii,jj,nz) + ztol) cycle
                kk = kn(ii-i,jj-j)
                do while (kk < nz-1 .and. z_r(ii,jj,kk+1) < z0)
                  kk = kk + 1
                enddo
                kn(ii-i,jj-j) = kk
                bi = ad_bb(ii,jj,kk) + (ad_bb(ii,jj,kk+1)-ad_bb(ii,jj,kk))&
                &  *(z0 - z_r(ii,jj,kk))/(z_r(ii,jj,kk+1) - z_r(ii,jj,kk))
                w = merge(1._8, 2._8, ii /= i .and. jj /= j)
                wsum = wsum + w ; ssum = ssum + w*bi
              enddo
            enddo
            bn(i,j,k) = ssum/wsum
          enddo
        enddo
      enddo
      ad_bb = bn
      call bref_ghosts
      call exchange_xxx(ad_bb)
    enddo
    call tq_mark(5)
    if (imex_n2_taper > 0._8) then          ! N2 of b_ref before the floor (imex_taper)
      if (.not. allocated(ad_n2raw)) then
        allocate( ad_n2raw(GLOBAL_2D_ARRAY,nz) ) ; ad_n2raw = 0._8
      end if
      do j=jb0-1,jb1+1
        do i=ib0-1,ib1+1
          do k=1,nz
            ad_n2raw(i,j,k) = dza(i,j,k)*(ad_bb(i,j,min(k+1,nz))-ad_bb(i,j,max(k-1,1)))
          enddo
        enddo
      enddo
    end if
    ! (3) no N2 floor here (b_ref stays the smoothed reference; the floor acts on
    ! the operator's vertical coefficients, imex_cz_split and imex_eta_setup)
    if (imex_verbose >= 1 .and. imex_dlev >= 2) then    ! IMEX_BGRAD's copy from level 2 on
      if (.not. allocated(bsm)) allocate( bsm(GLOBAL_2D_ARRAY,nz) )
      bsm = ad_bb
    end if
    call exchange_xxx(ad_bb)
    call tq_mark(6)
    tmr(3) = tmr(3) + (mpi_wtime() - t0)
    if ((imex_verbose == 0 .or. imex_dlev < 2) .and. .not. first) return     ! no diagnostics (reductions)
    ! diagnostics
    loc = 0._8 ; ix = 0
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          if (act(i,j) <= 0._8) cycle
          loc(2) = max(loc(2), abs(b0(i,j,k)))
          if (abs(b0(i,j,k)-ad_bb(i,j,k)) > loc(1)) then
            loc(1) = abs(b0(i,j,k)-ad_bb(i,j,k)) ; ix = [i, j, k]
          end if
          if (cx(i,j) > 0._8) then
            loc(3) = max(loc(3), abs(b0(i,j,k)-b0(i-1,j,k))*0.5_8*(pm(i,j)+pm(i-1,j)))
            loc(4) = max(loc(4), abs(ad_bb(i,j,k)-ad_bb(i-1,j,k))*0.5_8*(pm(i,j)+pm(i-1,j)))
          end if
          if (cy(i,j) > 0._8) then
            loc(3) = max(loc(3), abs(b0(i,j,k)-b0(i,j-1,k))*0.5_8*(pn(i,j)+pn(i,j-1)))
            loc(4) = max(loc(4), abs(ad_bb(i,j,k)-ad_bb(i,j-1,k))*0.5_8*(pn(i,j)+pn(i,j-1)))
          end if
        enddo
      enddo
    enddo
    loc(5) = mpi_wtime() - t0
    call mpi_allreduce(loc, glob, 6, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    c(1) = huge(1._8)
    if (loc(1) == glob(1) .and. ix(1) > 0) c(1) = dble(mynode)
    call mpi_allreduce(c, cg, 1, mpi_double_precision, mpi_min, ocean_grid_comm, ierr)
    inf = 0._8
    if (c(1) == cg(1) .and. ix(1) > 0) inf = [dble(isw_corn+ix(1)), dble(jsw_corn+ix(2)), dble(ix(3))]
    call mpi_allreduce(inf, infg, 3, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (imex_verbose >= 1 .and. imex_dlev >= 2 .and. mynode == 0) write(*,'(1x,A,I7,A,ES10.3,A,3I5,A,2ES10.3,A,F8.2)')&
    &'IMEX_BREF', iic,&
    &' max|b-b_ref|/max|b|', glob(1)/max(glob(2),1.e-300_8), ' at', nint(infg), ' max|grad_s b|, b_ref',&
    &glob(3), glob(4), ' t[ms]', 1.e3_8*glob(5)
    if (first) then
      first = .false.
      loc = 0._8
      do j=jb0,jb1
        do i=ib0,ib1
          if (act(i,j) <= 0._8) cycle
          loc(1) = max(loc(1), h(i,j)) ; loc(2) = max(loc(2), sqrt(pm(i,j)**2 + pn(i,j)**2))
        enddo
      enddo
      call mpi_allreduce(loc(1:2), glob(1:2), 2, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
      if (mynode == 0) write(*,'(1x,A,ES10.3,A,F7.1,A,F8.1,A,F7.3)') 'IMEX_BREF imex_n2_ref =', imex_n2_ref,&
      &': mode-1 Courant N_ref H dt sqrt(pm2+pn2)/pi at H max', glob(1), ' m, dt', dt, ' s:',&
      &sqrt(imex_n2_ref)*glob(1)*dt*glob(2)/3.14159265358979_8
    end if
    ! IMEX_BGRAD (imex_verbose >= 1, first build and every 10th): along-level
    ! gradients of b_ref at the faces whose two cells keep coupling (taper
    ! s >= 1/2: N2raw >= imex_n2_taper), raw (smoothed, before the floor) and
    ! after the floor, and the part the floor adds, |d_s(b_ref - b_raw)|: 'lift'
    ! and 'incr' add buoyancy by column-dependent amounts, 'coef' none
    nbgrad = nbgrad + 1
    if (imex_verbose >= 1 .and. imex_dlev >= 2 .and. allocated(ad_n2raw) .and. allocated(bsm) .and.&
    &   (nbgrad == 1 .or. mod(nbgrad, 10) == 0)) then
      gq = 0._8
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            if (cx(i,j) > 0._8) then
              pf = 0.5_8*(pm(i,j)+pm(i-1,j))
              cpl = min(ad_n2raw(i,j,k), ad_n2raw(i-1,j,k)) >= imex_n2_taper
              flo = min(ad_n2raw(i,j,k), ad_n2raw(i-1,j,k)) < imex_n2_ref
              gr = abs(bsm(i,j,k)-bsm(i-1,j,k))*pf ; gf = abs(ad_bb(i,j,k)-ad_bb(i-1,j,k))*pf
              ga = abs((ad_bb(i,j,k)-bsm(i,j,k)) - (ad_bb(i-1,j,k)-bsm(i-1,j,k)))*pf
              call bg_acc
            end if
            if (cy(i,j) > 0._8) then
              pf = 0.5_8*(pn(i,j)+pn(i,j-1))
              cpl = min(ad_n2raw(i,j,k), ad_n2raw(i,j-1,k)) >= imex_n2_taper
              flo = min(ad_n2raw(i,j,k), ad_n2raw(i,j-1,k)) < imex_n2_ref
              gr = abs(bsm(i,j,k)-bsm(i,j-1,k))*pf ; gf = abs(ad_bb(i,j,k)-ad_bb(i,j-1,k))*pf
              ga = abs((ad_bb(i,j,k)-bsm(i,j,k)) - (ad_bb(i,j-1,k)-bsm(i,j-1,k)))*pf
              call bg_acc
            end if
          enddo
        enddo
      enddo
      call mpi_allreduce(gq(1:4), gqg(1:4), 4, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
      call mpi_allreduce(gq(5:12), gqg(5:12), 8, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      if (mynode == 0) write(*,'(1x,A,I7,1x,A,A,F9.0,A,3ES10.2,A,2ES10.2,A,F7.4,A,F10.0,A,ES10.2,A,ES10.2,A,F7.4)')&
      &'IMEX_BGRAD', iic, 'coef', ' coupled floored faces', gqg(5),&
      &' max|d_s b| raw, floored, added', gqg(1:3), ' rms raw, added', sqrt(gqg(6)/max(gqg(5),1._8)),&
      &sqrt(gqg(7)/max(gqg(5),1._8)), ' frac(added > 0.1 raw)', gqg(8)/max(gqg(5),1._8),&
      &' | all coupled faces', gqg(9), ' max added', gqg(4), ' rms added', sqrt(gqg(10)/max(gqg(9),1._8)),&
      &' frac(added > 0.1 raw)', gqg(11)/max(gqg(9),1._8)
    end if
  contains
    subroutine bg_acc
      ! gq: 1-3 max raw, floored, added (coupled floored faces); 4 max added
      ! (all coupled faces); 5-8 count, sum raw^2, sum added^2, count added >
      ! 0.1 raw (coupled floored); 9-11 the same counts and sum for all coupled
      if (.not. cpl) return
      gq(4) = max(gq(4), ga) ; gq(9) = gq(9) + 1._8 ; gq(10) = gq(10) + ga*ga
      if (ga > 0.1_8*gr) gq(11) = gq(11) + 1._8
      if (.not. flo) return
      gq(1) = max(gq(1), gr) ; gq(2) = max(gq(2), gf) ; gq(3) = max(gq(3), ga)
      gq(5) = gq(5) + 1._8 ; gq(6) = gq(6) + gr*gr ; gq(7) = gq(7) + ga*ga
      if (ga > 0.1_8*gr) gq(8) = gq(8) + 1._8
    end subroutine bg_acc
    subroutine bref_ghosts
      ! open-edge ghost cells take their interior neighbour's value
      if (w_edge) ad_bb(ib0-1,jb0:jb1,:) = ad_bb(ib0,jb0:jb1,:)
      if (e_edge) ad_bb(ib1+1,jb0:jb1,:) = ad_bb(ib1,jb0:jb1,:)
      if (s_edge) ad_bb(ib0-1:ib1+1,jb0-1,:) = ad_bb(ib0-1:ib1+1,jb0,:)
      if (n_edge) ad_bb(ib0-1:ib1+1,jb1+1,:) = ad_bb(ib0-1:ib1+1,jb1,:)
    end subroutine bref_ghosts
  end subroutine imex_bref_build

  !----------------------------------------------------------------------
  subroutine imex_eos_build
    ! (SL_EOSB) imex_eos = 1, imex_adj_setup at a b_ref rebuild (after imex_bref_build; SL_ADIAB.md sec. 6c.1): each
    ! column's own N2 from the state. b1 = -g rho1/rho0, q = -g qp1/rho0 (eos_vars); the elementary adiabatic
    ! differences dk(k) = b1(k+1) - b1(k) + (q(k+1) - q(k)) dm (1 - qp2 dm), dm = -(z_r(k+1) + z_r(k))/2 (rho_eos's
    ! bvf numerator times -g/rho0). A column with some dk < 0 is ordered by decreasing beta (beta(nz) = b1(nz),
    ! beta(k) = beta(k+1) - dk(k); imex_bref_build's stable insertion sort) and b1 and q are laid back top down by
    ! volume (imex_bref_build's loop, for each of the two with the same takes): (b1s, qs); otherwise (b1s, qs) =
    ! (b1, q). Then, before any floor,
    !   eos_ns(k) = dza(k) [b1s(kp) - b1s(km) + gam(k) (qs(kp) - qs(km))],  gam = d (1 - qp2 d), d = -z_r(k),
    !   eos_n1(k) = dza(k) [b1s(kp) - b1s(km)],  kp = min(k+1, nz), km = max(k-1, 1),
    ! on the owned cells and the ghost row/column at open physical edges (rho_eos fills them), 0 on land; then the
    ! halos. Kept until the next rebuild (restart: imex_nsraw, imex_n1raw).
    !DIR$ ATTRIBUTES NOINLINE :: imex_eos_build
    use eos_vars, only: rho1, qp1, qp2   ! (SL_PORT1: imex_eos 2 needs eos = 'nonlinear'; was SPLIT_EOS)
    use ocean_vars, only: hz, z_r
    use grid, only: rmask
    use scalars, only: g, rho0
    use roms_mpi, only: exchange_xxx
    use param, only: lm, mm, nz
    implicit none
    real(kind=8) :: b1(nz), q(nz), be(nz), bs(nz), qv(nz), hs(nz), bc(nz), qc(nz), dk(nz), wt, ga, dm, gm, rem,&
    &               acc, acq, need, take
    integer(kind=4) :: i, j, k, m, n, ip, kk, kp, km, i0, i1, j0, j1, ord(nz)
    logical :: mono
    if (.not. allocated(eos_ns)) then
      allocate( eos_ns(GLOBAL_2D_ARRAY,nz), eos_n1(GLOBAL_2D_ARRAY,nz) ) ; eos_ns = 0._8 ; eos_n1 = 0._8
    end if
    ga = -g/rho0
    i0 = ib0 ; i1 = ib1 ; j0 = jb0 ; j1 = jb1
    if (w_edge) i0 = ib0-1
    if (e_edge) i1 = ib1+1
    if (s_edge) j0 = jb0-1
    if (n_edge) j1 = jb1+1
    do j=j0,j1
      do i=i0,i1
        wt = 1._8
        wt = rmask(i,j)
        if (wt <= 0._8) then
          eos_ns(i,j,1:nz) = 0._8 ; eos_n1(i,j,1:nz) = 0._8
          cycle
        end if
        do k=1,nz
          b1(k) = ga*rho1(i,j,k) ; q(k) = ga*qp1(i,j,k)
        enddo
        mono = .true.
        dk(nz) = 0._8
        do k=1,nz-1
          dm = -0.5_8*(z_r(i,j,k+1) + z_r(i,j,k))
          dk(k) = b1(k+1) - b1(k) + (q(k+1) - q(k))*dm*(1._8 - qp2*dm)
          if (dk(k) < 0._8) mono = .false.
        enddo
        if (.not. mono) then
          be(nz) = b1(nz)                   ! beta: the running sum of the adiabatic differences from the top
          do k=nz-1,1,-1
            be(k) = be(k+1) - dk(k)
          enddo
          do k=1,nz                         ! order by decreasing beta (stable)
            ord(k) = k
          enddo
          do k=2,nz
            m = ord(k) ; n = k-1
            do while (n >= 1)
              if (be(ord(n)) >= be(m)) exit
              ord(n+1) = ord(n) ; n = n-1
            enddo
            ord(n+1) = m
          enddo
          do k=1,nz
            bs(k) = b1(ord(k)) ; qv(k) = q(ord(k)) ; hs(k) = Hz(i,j,ord(k))
          enddo
          ip = 1 ; rem = hs(1)
          do kk=nz,1,-1                     ! lay the sorted water into levels, top down (b1 and q alike)
            need = Hz(i,j,kk) ; acc = 0._8 ; acq = 0._8
            do while (need > 0._8 .and. ip <= nz)
              take = min(need, rem)
              acc = acc + bs(ip)*take ; acq = acq + qv(ip)*take ; need = need - take ; rem = rem - take
              if (rem <= 0._8) then
                ip = ip + 1
                if (ip <= nz) rem = hs(ip)
              end if
            enddo
            if (need > 0._8) then           ! rounding remainder
              acc = acc + bs(nz)*need ; acq = acq + qv(nz)*need
            end if
            bc(kk) = acc/Hz(i,j,kk) ; qc(kk) = acq/Hz(i,j,kk)
          enddo
          b1 = bc ; q = qc
        end if
        do k=1,nz
          kp = min(k+1,nz) ; km = max(k-1,1)
          gm = -z_r(i,j,k)*(1._8 + qp2*z_r(i,j,k))      ! d (1 - qp2 d), d = -z_r
          eos_n1(i,j,k) = dza(i,j,k)*(b1(kp) - b1(km))
          eos_ns(i,j,k) = dza(i,j,k)*(b1(kp) - b1(km) + gm*(q(kp) - q(km)))
        enddo
      enddo
    enddo
    call exchange_xxx(eos_ns, eos_n1)
  end subroutine imex_eos_build

  !----------------------------------------------------------------------
  subroutine imex_eta_setup(stage)
    ! The 'eta' unknown (imex_adj_setup). With D = D_b/N2 (N = diag N2)
    ! the 'b' system is (N^-1 + c D D^T) db = N^-1 r0; db = N eta gives
    ! (N + c D_b D_b^T) eta = r0, D_b^T = D^T N (V-adjoints), force D_b^T eta.
    ! stage 1, before the face values and the diagonal: N2 := max(raw N2,
    ! imex_n2_reg) into ad_n2t; the kernels' factor ad_n2k = 1 (en2 =
    ! act pm pn/Hz: D = D_b, D^T = D_b^T, diag(D D^T) = diag(D_b D_b^T)).
    ! stage 2, after them: ad_n2c := 1/N2, the weight of the rhs (r0 is
    ! stored as r0/N2, the memory terms dps, dpw as eta) and of the diagonal
    ! term of M (x/ad_n2c = N2 x): the solve runs with N2 + c D_b D_b^T, its
    ! rhs act r0/ad_n2c = r0 and the Jacobi factor N2 + c dd; no 1/N2 enters
    ! the operator, its rhs or the preconditioner (the 1/N2 scaling of the
    ! stored rhs cancels before the solve, to rounding).
    !DIR$ ATTRIBUTES NOINLINE :: imex_eta_setup
    use ocean_vars, only: hz
    use grid, only: pm, pn
    use param, only: lm, mm, nz
    implicit none
    integer(kind=4), intent(in) :: stage
    integer(kind=4) :: i, j, k, kp, km
    if (stage == 1) then
      do j=jb0-1,jb1+1
        do i=ib0-1,ib1+1
          do k=1,nz
            kp = min(k+1,nz) ; km = max(k-1,1)
            ad_n2t(i,j,k) = max(dza(i,j,k)*(ad_bb(i,j,kp)-ad_bb(i,j,km)), imex_n2_reg)
            ad_n2k(i,j,k) = 1._8
            ad_en2(i,j,k) = ad_act(i,j)*pm(i,j)*pn(i,j)/Hz(i,j,k)
          enddo
        enddo
      enddo
      ! the operator N2 floored here
      do k=1,nz
        do j=jb0-1,jb1+1
          do i=ib0-1,ib1+1
            ad_n2t(i,j,k) = max(ad_n2t(i,j,k), imex_n2_ref)
          enddo
        enddo
      enddo
      ! the memory terms dps, dpw are kept as db/N2 of the step they were made
      ! in: rescale to this step's N2 (db/N2_new = (db/N2_old) N2_old/N2_new)
      if (.not. allocated(ad_n2o)) then
        allocate( ad_n2o(GLOBAL_2D_ARRAY,nz) ) ; ad_n2o = 1._8
      end if
      if (eta_old .and. allocated(dps)) then
        dps = dps*(ad_n2o/ad_n2t) ; dpw = dpw*(ad_n2o/ad_n2t)
      end if
      ad_n2o = ad_n2t ; eta_old = .true.
      if (imex_n2_taper > 0._8) call imex_taper
    else
      ad_n2c = 1._8/ad_n2t
    end if
  end subroutine imex_eta_setup

  !----------------------------------------------------------------------
  subroutine imex_eos_setup2
    ! (SL_KAPPA) imex_eos = 2: in imex_adj_setup in place of imex_eta_setup(1); tree fd10's imex_eos_setup with R
    ! replaced by the equation-of-state factor kappa = N_c/N_1s (SL_KAPPA_BRIEF.md; SL_EOSPC.md sec. 12 item 2,
    ! 'kapx'). On the cells with one halo: N1ref = max(dza (b_ref(kp) - b_ref(km)), imex_n2_reg, imex_n2_ref) (ad_n2t
    ! without the key), eos_c1r = 1/N1ref; N_c = max(eos_ns, imex_n2_ref), N_1s = max(eos_n1, imex_n2_ref), kappa =
    ! N_c/N_1s; the operator's N2 ad_n2t := kappa N1ref; eos_c1s := 1/N1ref (X, imex_advb_rhs_eos: an in-situ
    ! change kappa db1 is displaced by kappa db1/(kappa N1ref) = db1/N1ref; E, bre_weights_eos: ad_n2t eos_c1s =
    ! kappa); ad_n2k = 1, ad_en2 = act pm pn/Hz; the memory terms' rescale (as imex_eta_setup, with kappa N1ref);
    ! the taper, unchanged (s from b_ref's N2); then eos_sq = act sqrt(s), ad_en2 := ad_en2 kappa (D := S^1/2
    ! kappa D_b), ad_n2k := ad_n2k/kappa (D^T := D_b^T kappa S^1/2). imex_eta_setup(2) then sets ad_n2c =
    ! 1/(kappa N1ref). b_ref's smoothing offset is not corrected (on purpose). imex_verbose >= 1, at IMEX_TAPER's
    ! cadence: an IMEX_EOS line (rank 0): active cells; those the taper couples (s >= 1/2) and over them kappa's
    ! min, mean and max and the fractions with kappa < 0.9, > 1.5, > 2, > 5; active cells with Ns and with N1
    ! below imex_n2_ref; active cells where neither is below it, how many of them (and of those coupled) have
    ! kappa < 1, and their smallest kappa.
    !DIR$ ATTRIBUTES NOINLINE :: imex_eos_setup2
    use ocean_vars, only: hz
    use grid, only: pm, pn
    use param, only: lm, mm, nz, mynode, ocean_grid_comm
    use scalars, only: iic, ntstart
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum, mpi_max
    implicit none
    real(kind=8), allocatable, save :: rr(:,:,:)
    real(kind=8) :: n1, n2, kap, cnt(12), gcnt(12), mx(3), gmx(3), fc
    integer(kind=4) :: i, j, k, kp, km, ierr
    logical :: cpl, nf
    if (.not. allocated(eos_sq)) then
      allocate( eos_sq(GLOBAL_2D_ARRAY,nz), eos_c1s(GLOBAL_2D_ARRAY,nz), eos_c1r(GLOBAL_2D_ARRAY,nz) )
      eos_sq = 0._8 ; eos_c1s = 0._8 ; eos_c1r = 0._8
    end if
    if (.not. allocated(rr)) then
      allocate( rr(GLOBAL_2D_ARRAY,nz) ) ; rr = 1._8
    end if
    do j=jb0-1,jb1+1
      do i=ib0-1,ib1+1
        do k=1,nz
          kp = min(k+1,nz) ; km = max(k-1,1)
          n1 = max(max(dza(i,j,k)*(ad_bb(i,j,kp)-ad_bb(i,j,km)), imex_n2_reg), imex_n2_ref)
          kap = max(eos_ns(i,j,k), imex_n2_ref)/max(eos_n1(i,j,k), imex_n2_ref)
          eos_c1r(i,j,k) = 1._8/n1
          eos_c1s(i,j,k) = 1._8/n1
          ad_n2t(i,j,k) = kap*n1
          rr(i,j,k) = kap
          ad_n2k(i,j,k) = 1._8
          ad_en2(i,j,k) = ad_act(i,j)*pm(i,j)*pn(i,j)/Hz(i,j,k)
        enddo
      enddo
    enddo
    ! the memory terms dps, dpw are kept as db/N2 of the step they were made
    ! in: rescale to this step's N2 (db/N2_new = (db/N2_old) N2_old/N2_new)
    if (.not. allocated(ad_n2o)) then
      allocate( ad_n2o(GLOBAL_2D_ARRAY,nz) ) ; ad_n2o = 1._8
    end if
    if (eta_old .and. allocated(dps)) then
      dps = dps*(ad_n2o/ad_n2t) ; dpw = dpw*(ad_n2o/ad_n2t)
    end if
    ad_n2o = ad_n2t ; eta_old = .true.
    if (imex_n2_taper > 0._8) call imex_taper
    if (imex_verbose >= 1 .and. imex_dlev >= 2 .and. (iic == ntstart .or. mod(iic, 30) == 0)) then   ! IMEX_EOS
      cnt = 0._8 ; mx = -huge(1._8)
      do j=jb0,jb1
        do i=ib0,ib1
          if (act(i,j) <= 0._8) cycle
          do k=1,nz
            cpl = .true.                                   ! s >= 1/2 (imex_taper's rule)
            if (imex_n2_taper > 0._8) then
              if (allocated(ad_n2raw)) then
                n2 = ad_n2raw(i,j,k)
              else
                kp = min(k+1,nz) ; km = max(k-1,1)
                n2 = dza(i,j,k)*(ad_bb(i,j,kp)-ad_bb(i,j,km))
              end if
              cpl = n2 >= imex_n2_taper
            end if
            nf = eos_ns(i,j,k) >= imex_n2_ref .and. eos_n1(i,j,k) >= imex_n2_ref   ! neither N2 floored
            cnt(1) = cnt(1) + 1._8
            if (eos_ns(i,j,k) < imex_n2_ref) cnt(7) = cnt(7) + 1._8
            if (eos_n1(i,j,k) < imex_n2_ref) cnt(8) = cnt(8) + 1._8
            if (nf) then
              cnt(9) = cnt(9) + 1._8
              if (rr(i,j,k) < 1._8) cnt(10) = cnt(10) + 1._8
              if (rr(i,j,k) < 1._8 .and. cpl) cnt(12) = cnt(12) + 1._8
              mx(3) = max(mx(3), -rr(i,j,k))
            end if
            if (.not. cpl) cycle
            cnt(2) = cnt(2) + 1._8 ; cnt(3) = cnt(3) + rr(i,j,k)
            if (rr(i,j,k) < 0.9_8) cnt(4) = cnt(4) + 1._8
            if (rr(i,j,k) > 1.5_8) cnt(5) = cnt(5) + 1._8
            if (rr(i,j,k) > 2._8) cnt(6) = cnt(6) + 1._8
            if (rr(i,j,k) > 5._8) cnt(11) = cnt(11) + 1._8
            mx(1) = max(mx(1), rr(i,j,k)) ; mx(2) = max(mx(2), -rr(i,j,k))
          enddo
        enddo
      enddo
      call mpi_allreduce(cnt, gcnt, 12, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      call mpi_allreduce(mx, gmx, 3, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
      fc = 1._8/max(gcnt(2),1._8)
      if (mynode == 0) write(*,'(1x,A,I7,A,I10,A,I10,A,3ES11.3,A,4F8.4,A,2I10,A,I10,A,I10,A,I10,A,ES11.3)')&
      &'IMEX_EOS', iic, ' active cells', nint(gcnt(1)), ' coupled (s>=1/2)', nint(gcnt(2)),&
      &' kappa min mean max', -gmx(2), gcnt(3)*fc, gmx(1), ' frac kappa<0.9 >1.5 >2 >5', gcnt(4)*fc, gcnt(5)*fc,&
      &gcnt(6)*fc, gcnt(11)*fc, ' active cells Ns, N1 < imex_n2_ref', nint(gcnt(7)), nint(gcnt(8)),&
      &' neither floored', nint(gcnt(9)), ' of them kappa<1', nint(gcnt(10)), ' (coupled', nint(gcnt(12)),&
      &') smallest kappa there', -gmx(3)
    end if
    do j=jb0-1,jb1+1
      do i=ib0-1,ib1+1
        do k=1,nz
          eos_sq(i,j,k) = ad_act(i,j)/ad_n2k(i,j,k)
          ad_en2(i,j,k) = ad_en2(i,j,k)*rr(i,j,k)
          ad_n2k(i,j,k) = ad_n2k(i,j,k)/rr(i,j,k)
        enddo
      enddo
    enddo
  end subroutine imex_eos_setup2

  !----------------------------------------------------------------------
  subroutine imex_taper
    ! imex_n2_taper > 0 ('eta', imex_eta_setup stage 1): the coupling of a
    ! cell scaled by s = N2raw/(N2raw + imex_n2_taper), N2raw the centred N2
    ! of the operator's b before any floor (b_ref before imex_n2_ref, or the
    ! state), negative N2raw as 0, s >= 1e-8. Applied as sqrt(s) on each
    ! side: D := S^1/2 D_b (en2 x sqrt(s)), D^T := D_b^T S^1/2 (ad_n2k =
    ! 1/sqrt(s), through the kernels' 1/ad_n2k), so D D^T = S^1/2 D_b D_b^T
    ! S^1/2 stays symmetric and the exact diagonal (scaled by 1/ad_n2k**2)
    ! becomes s diag(D_b D_b^T). The rhs increment D(F) carries sqrt(s) too:
    ! a tapered cell is neither forced nor answered implicitly.
    !DIR$ ATTRIBUTES NOINLINE :: imex_taper
    use param, only: nz, mynode, ocean_grid_comm
    use scalars, only: iic, ntstart
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum
    implicit none
    integer(kind=4) :: i, j, k, kp, km, ierr
    real(kind=8) :: n2, sq, cnt(5), gcnt(5)
    cnt = 0._8
    do j=jb0-1,jb1+1
      do i=ib0-1,ib1+1
        do k=1,nz
          if (allocated(ad_n2raw)) then
            n2 = ad_n2raw(i,j,k)
          else
            kp = min(k+1,nz) ; km = max(k-1,1)
            n2 = dza(i,j,k)*(ad_bb(i,j,kp)-ad_bb(i,j,km))
          end if
          if (i >= ib0 .and. i <= ib1 .and. j >= jb0 .and. j <= jb1 .and. act(max(i,ib0),max(j,jb0)) > 0._8) then
            cnt(1) = cnt(1) + 1._8                                   ! active cells
            if (n2 < imex_n2_ref) cnt(2) = cnt(2) + 1._8             ! floored (N2raw < imex_n2_ref)
            if (n2 < imex_n2_taper) cnt(3) = cnt(3) + 1._8           ! s < 1/2
            if (n2 < imex_n2_taper/9._8) cnt(4) = cnt(4) + 1._8      ! s < 1/10
            if (n2 <= 0._8) cnt(5) = cnt(5) + 1._8                   ! N2raw <= 0
          end if
          n2 = max(n2, 0._8)
          sq = sqrt(max(n2/(n2 + imex_n2_taper), 1.e-8_8))
          ad_en2(i,j,k) = ad_en2(i,j,k)*sq
          ad_n2k(i,j,k) = 1._8/sq
        enddo
      enddo
    enddo
    if (imex_verbose >= 1 .and. imex_dlev >= 2 .and. (iic == ntstart .or. mod(iic, 30) == 0)) then
      call mpi_allreduce(cnt, gcnt, 5, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      if (mynode == 0) write(*,'(1x,A,I7,A,I10,A,5F8.4)') 'IMEX_TAPER', iic, ' active cells', nint(gcnt(1)),&
      &' fraction floored, s<1/2, s<1/10, N2raw<=0:', gcnt(2:5)/max(gcnt(1),1._8)
    end if
  end subroutine imex_taper

  !----------------------------------------------------------------------
  subroutine imex_obc_pre
    ! Predictor, before the rhs transport: the
    ! open-boundary values of u*, v* from the explicit interior (u3dbc_tile,
    ! v3dbc_tile as pre_step3d calls them after the solve; they depend only
    ! on interior values and level nstp, so the call after the solve
    ! recomputes them from the corrected interior).
    !DIR$ ATTRIBUTES NOINLINE :: imex_obc_pre
    use u3dbc_mod, only: u3dbc_tile
    use v3dbc_mod, only: v3dbc_tile
    implicit none
    real(kind=8), allocatable :: wrk(:,:)
    allocate( wrk(ib0-2:ib1+2, jb0-2:jb1+2) ) ; wrk = 0._8
    call u3dbc_tile(ib0, ib1, jb0, jb1, wrk)
    call v3dbc_tile(ib0, ib1, jb0, jb1, wrk)
    deallocate(wrk)
    if (imex_obc_modal) call imex_obc_faces   ! 'modal': the normal faces take obm_explicit's values
  end subroutine imex_obc_pre

  !======================================================================
  ! Recommended use of 'modal' (nest and Pacific tests; docs page, sec. 5):
  ! - defaults: imex_obc_mode 'auto' (selects 'modal'), imex_obc_nmodes 3, imex_obc_cmin 0.3 m/s,
  !   imex_obc_tref 3 d;
  ! - imex_obc_q0 is off by default; where the semidiurnal tide is close to inertial it has been set to
  !   sqrt(1 - f^2/omega_M2^2). It returns part of a Kelvin wave that leaves along a coast (13 % at 0.5);
  ! - sponge: a nest whose boundary data carry the internal tide runs best with a quarter of the v_sponge
  !   used with the stock boundary (the sponge damps the tide that comes in); an outermost domain, whose
  !   boundary data have no internal tide, keeps the stock value. With imex_mix_split = 2 (default) keep
  !   v_sponge dt/dx^2 below the explicit Laplacian's own limit, about 0.25 (a NOTE above 0.2); with 0 or 1
  !   keep it <= 0.05 (a NOTE above 0.1);
  ! - apply_sponge_tune has no effect on the normal velocity under 'modal': leave it off;
  ! - start: a run that does not begin from the state its boundary data come from (a nest not initialised
  !   from its parent) should take its first ~10 days with imex_obc_mode = 'fixed' and switch to 'modal'
  !   at a restart (inexact by design: m restarts from the mismatch of that day); see obm_startnote;
  ! - step: the limit is explicit horizontal advection, not the boundary. Keep the horizontal part of the
  !   Courant number (MAX_ADV_CFL - MAX_VERT_CFL in the step lines) below about 0.8 over the whole run
  !   (five nests: failures at 1.0-1.2, at 0.8-1.0 in the strongest fronts);
  ! - known limits: a wave that the boundary data do not contain and that leaves at more than about 60
  !   degrees from the normal returns at the rate of any one-direction condition (36 % at 75 degrees),
  !   and the sponge does not change that; the child's depths must match the parent's along the open
  !   edges (the boundary data are otherwise taken from the wrong depth).
  !
  ! imex_obc_mode = 'modal': characteristic (per-mode Flather) open-boundary condition for the
  ! internal modes (docs page, sec. 5). Per open face column:
  !   u_b = u_ext + s Y (p_int - p_ext),   Y = sum_m y_m phi_m phi_m^T W/H + y_rem (P_bc - sum_m ...),
  ! y_m = min(1/(q0 c_m), 1/cmin) (q0 = imex_obc_q0, 1 when off; cmin = imex_obc_cmin, the floor on the mode
  ! speed, default 0.3 m/s; 0: no cap), y_rem = y_M, s = +1 at E/N
  ! and -1 at W/S faces; phi_m, c_m the generalized eigenpairs of the column's L_z (b_ref of the cell
  ! next to the face, N2 floored at imex_n2_ref, W = the face thickness hf). In a stage:
  ! - explicit part (obm_explicit, before the rhs): u_b^e = u_ext - <u_ext> + s Y P(b_cur - b_ext),
  !   b_cur the stage's current buoyancy (tracers at nrhs: t^n in the predictor, t* in the corrector),
  !   b_ext that of the bry T/S, both through the model's EOS (rho_eos_point) on the cell's z_r, P the
  !   hydrostatic pressure on the cell column; it is the face's value in the stage rhs (predictor:
  !   u(nnew) through imex_obc_faces in imex_obc_pre; corrector: the momentum fix bfix);
  ! - reference m (imex_obc_tref > 0, default 3 d): P(b_cur - b_ext) is replaced by d - m, d its
  !   baroclinic part (hf-weighted mean removed, the subspace Y acts on) and m an exponential low-pass of
  !   d per face column (weight 1 - exp(-dt/tref) once per step in the predictor, m = d at a cold start
  !   and after a restart without m), so waves (periods << tref) are radiated and slow child-parent
  !   water-mass mismatch is not exported; m is in the restart file (imex_obcm);
  ! - implicit part: the face transport F_b = hf dn (Y g)/(theta dt), g = the face column of the
  !   adjoint's D^T x with the exterior cell at zero (g = -s P(N2 x) to the discretization), enters D
  !   in every operator kernel (obm_ufx, obm_vfx): M gets
  !   theta dt D_f hf dn Y D_f^T, symmetric and positive semi-definite in the solver's product; its
  !   diagonal (ob_kd per unit theta dt) is added to the Jacobi;
  ! - correction (obm_correct, after the stage solve): u_b = u_b^e - Y g(x), the increment the
  !   operator assumed (the same g, Y and face);
  ! - imex_obc_faces writes u_b into u, v(nnew) after u3dbc/v3dbc (imex_obc_pre, pre_step3d,
  !   step3d_uv2): the Orlanski normal value is replaced, the tangential components stay.
  ! Y and the Jacobi term are rebuilt with b_ref (obm_build, end of imex_adj_setup), so the setup lag
  ! freezes them with the operator and imex_rst_replay rebuilds them. Edge ranks only; no exchanges.
  !======================================================================
  subroutine obm_cell(e, l, i, j, fi, fj, gi, gj)
    ! edge e (1 W, 2 E, 3 S, 4 N), face column l: the interior cell (i, j), the face (fi, fj) (u-face
    ! at W, E; v-face at S, N) and the exterior ghost cell (gi, gj)
    implicit none
    integer(kind=4), intent(in) :: e, l
    integer(kind=4), intent(out) :: i, j, fi, fj, gi, gj
    select case (e)
    case (1)
      i = ib0 ; j = l ; fi = ib0 ; fj = l ; gi = ib0-1 ; gj = l
    case (2)
      i = ib1 ; j = l ; fi = ib1+1 ; fj = l ; gi = ib1+1 ; gj = l
    case (3)
      i = l ; j = jb0 ; fi = l ; fj = jb0 ; gi = l ; gj = jb0-1
    case default
      i = l ; j = jb1 ; fi = l ; fj = jb1+1 ; gi = l ; gj = jb1+1
    end select
  end subroutine obm_cell

  subroutine obm_lrange(e, la, lb)
    ! face columns of edge e on this tile
    implicit none
    integer(kind=4), intent(in) :: e
    integer(kind=4), intent(out) :: la, lb
    if (e <= 2) then
      la = jb0 ; lb = jb1
    else
      la = ib0 ; lb = ib1
    end if
  end subroutine obm_lrange

  !----------------------------------------------------------------------
  subroutine obm_y(e, l, gc, tc)
    ! tc = Y gc for face column (e, l): y_rem (gc - <gc>) + sum_m a_m phi_m <phi_m, gc>, <.> the
    ! hf-weighted mean (Y gc has zero hf-weighted mean)
    use param, only: nz
    implicit none
    integer(kind=4), intent(in) :: e, l
    real(kind=8), intent(in) :: gc(nz)
    real(kind=8), intent(out) :: tc(nz)
    real(kind=8) :: gm, dm
    integer(kind=4) :: k, m
    gm = 0._8
    do k=1,nz
      gm = gm + ob_w(k,l,e)*gc(k)
    enddo
    do k=1,nz
      tc(k) = ob_yr(l,e)*(gc(k) - gm)
    enddo
    do m=1,ob_m
      if (ob_a(m,l,e) == 0._8) cycle
      dm = 0._8
      do k=1,nz
        dm = dm + ob_w(k,l,e)*ob_phi(k,m,l,e)*gc(k)
      enddo
      dm = dm*ob_a(m,l,e)
      do k=1,nz
        tc(k) = tc(k) + dm*ob_phi(k,m,l,e)
      enddo
    enddo
  end subroutine obm_y

  !----------------------------------------------------------------------
  subroutine obm_ufx(j, lo, hi, gr, fu, c2)
    ! operator kernels, u-faces of row j (gr: the kernel's D^T face values g, before its projection):
    ! the transports of the open W/E faces, F_b = hf dn (Y g)/sqrt(c2) (theta dt = sqrt(c2))
    use param, only: nz
    implicit none
    integer(kind=4), intent(in) :: j, lo, hi
    real(kind=8), intent(in) :: gr(lo:hi,nz), c2
    real(kind=8), intent(inout) :: fu(lo:hi,nz)
    real(kind=8) :: tc(nz), rtc
    integer(kind=4) :: k
    if (c2 <= 0._8) return
    rtc = 1._8/sqrt(c2)
    if (ob_edge(1)) then
      if (ob_act(j,1) > 0._8) then
        call obm_y(1, j, gr(ib0,:), tc)
        do k=1,nz
          fu(ib0,k) = rtc*ob_hn(k,j,1)*tc(k)
        enddo
      end if
    end if
    if (ob_edge(2)) then
      if (ob_act(j,2) > 0._8) then
        call obm_y(2, j, gr(ib1+1,:), tc)
        do k=1,nz
          fu(ib1+1,k) = rtc*ob_hn(k,j,2)*tc(k)
        enddo
      end if
    end if
  end subroutine obm_ufx

  subroutine obm_vfx(jf, lo, hi, gr, f, c2)
    ! operator kernels, v-faces of face row jf: as obm_ufx for the open S (jf = jb0) and N
    ! (jf = jb1+1) faces
    use param, only: nz
    implicit none
    integer(kind=4), intent(in) :: jf, lo, hi
    real(kind=8), intent(in) :: gr(lo:hi,nz), c2
    real(kind=8), intent(inout) :: f(lo:hi,nz)
    real(kind=8) :: tc(nz), rtc
    integer(kind=4) :: i, k, e
    if (c2 <= 0._8) return
    e = 0
    if (ob_edge(3) .and. jf == jb0) e = 3
    if (ob_edge(4) .and. jf == jb1+1) e = 4
    if (e == 0) return
    rtc = 1._8/sqrt(c2)
    do i=ib0,ib1
      if (ob_act(i,e) <= 0._8) cycle
      call obm_y(e, i, gr(i,:), tc)
      do k=1,nz
        f(i,k) = rtc*ob_hn(k,i,e)*tc(k)
      enddo
    enddo
  end subroutine obm_vfx

  !----------------------------------------------------------------------
  subroutine obm_gcol(e, l, x, gc)
    ! the face column of D^T x at face (e, l) with the exterior cell at zero, from the interior cell's
    ! column x (FP64 coefficients; the kernels' g before the projection): zc = -act x/n2k, dbar the
    ! vertical adjoint, g = s (cf zc + dbar), cf the face values of b_ref
    use param, only: nz
    implicit none
    integer(kind=4), intent(in) :: e, l
    real(kind=8), intent(in) :: x(nz)
    real(kind=8), intent(out) :: gc(nz)
    real(kind=8) :: zc(nz), db(nz), acc, cf
    integer(kind=4) :: i, j, fi, fj, gi, gj, k
    call obm_cell(e, l, i, j, fi, fj, gi, gj)
    do k=1,nz
      zc(k) = -ad_act(i,j)*x(k)/ad_n2k(i,j,k)
    enddo
    db(nz) = 0._8 ; acc = 0._8
    do k=nz-1,1,-1
      acc = acc + ad_czt(i,j,k)*zc(k) - ad_czb(i,j,k+1)*zc(k+1)
      db(k) = -acc
    enddo
    do k=1,nz
      if (e <= 2) then
        cf = ad_cu(fi,fj,k)
      else
        cf = ad_cv(fi,fj,k)
      end if
      gc(k) = ob_sgn(e)*(cf*zc(k) + db(k))
    enddo
  end subroutine obm_gcol

  subroutine obm_col_apply(e, l, x, y)
    ! the boundary term of face (e, l) on the interior cell's column, per unit theta dt: y = D_f(hf dn
    ! Y g(x)) in the units of the operator's D D^T x (M x gets act sqrt(c2) y); the kernels' cell
    ! formula restricted to the one face
    use param, only: nz
    implicit none
    integer(kind=4), intent(in) :: e, l
    real(kind=8), intent(in) :: x(nz)
    real(kind=8), intent(out) :: y(nz)
    real(kind=8) :: gc(nz), tc(nz), fb, w, wm, s, cf, sg
    integer(kind=4) :: i, j, fi, fj, gi, gj, k
    call obm_cell(e, l, i, j, fi, fj, gi, gj)
    call obm_gcol(e, l, x, gc)
    call obm_y(e, l, gc, tc)
    sg = ob_sgn(e)
    wm = 0._8
    do k=1,nz
      fb = ob_hn(k,l,e)*tc(k)
      if (e <= 2) then
        cf = ad_cu(fi,fj,k)
      else
        cf = ad_cv(fi,fj,k)
      end if
      w = 0._8
      if (k < nz) w = wm - sg*fb
      s = sg*cf*fb + ad_czt(i,j,k)*w - ad_czb(i,j,k)*wm
      y(k) = -ad_en2(i,j,k)*s
      wm = w
    enddo
  end subroutine obm_col_apply

  !----------------------------------------------------------------------
  subroutine obm_build
    ! end of imex_adj_setup (b_ref, Hz of the setup, the coefficients of D): per open face column
    ! the modes of the cell's L_z (generalized symmetric tridiagonal problem B phi = (1/c^2) W phi, B
    ! the flux form with 1/(N2w dz), N2w = max(db_ref/dz, imex_n2_ref) at the interfaces, dz = (Hz(k)
    ! + Hz(k+1))/2, W = diag(hf); dz and hf from Hz only, so imex_rst_replay rebuilds them from
    ! hz_op), the admittances, and the Jacobi term ob_kd
    use ocean_vars, only: hz
    use grid, only: dn_u, dm_v, f, pm, pn
    use scalars, only: iic, dt
    use param, only: lm, mm, nz, mynode, ocean_grid_comm
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max, mpi_min, mpi_integer, mpi_sum
    use sponge_tune, only: apply_sponge_tune
    use mixing, only: visc2_r
    implicit none
    real(kind=8) :: hf(nz), gk(0:nz), y(nz), hh, dz, n2, q, ym, yrem,&
    &               cmin(20), cmax(20), gmin(20), gmax(20), fmin, gfmin, wt, hres, sdn, gsdn, gmn
    integer(kind=4) :: e, l, la, lb, i, j, fi, fj, gi, gj, k, m, ierr, nbad, gbad, nps, nrq, nfb
    logical :: ok
    if (.not. allocated(ob_act)) then
      ob_l0 = min(ib0, jb0) ; ob_l1 = max(ib1, jb1) ; ob_m = min(imex_obc_nmodes, nz-1)
      allocate( ob_act(ob_l0:ob_l1,4), ob_yr(ob_l0:ob_l1,4),&
      &         ob_w(nz,ob_l0:ob_l1,4), ob_hn(nz,ob_l0:ob_l1,4), ob_ub(nz,ob_l0:ob_l1,4),&
      &         ob_a(ob_m,ob_l0:ob_l1,4), ob_c(ob_m,ob_l0:ob_l1,4), ob_phi(nz,ob_m,ob_l0:ob_l1,4),&
      &         ob_kd(GLOBAL_2D_ARRAY,nz), ob_mr(nz,ob_l0:ob_l1,4) )
      ob_mr = 0._8
      ob_act = 0._8 ; ob_yr = 0._8 ; ob_w = 0._8 ; ob_hn = 0._8 ; ob_ub = 0._8
      ob_a = 0._8 ; ob_c = 0._8 ; ob_phi = 0._8 ; ob_kd = 0._8
      ob_edge = .false.
      if (obc_west) then
        ob_edge(1) = w_edge
      endif
      if (obc_east) then
        ob_edge(2) = e_edge
      endif
      if (obc_south) then
        ob_edge(3) = s_edge
      endif
      if (obc_north) then
        ob_edge(4) = n_edge
      endif
    end if
    ob_kd = 0._8
    q = 1._8                                     ! admittance factor 1/q0 (rotating tuning; 1 when off):
    if (imex_obc_q0 > 0._8) q = 1._8/imex_obc_q0  ! u = p/(c q0) for a rotating wave at omega0
    cmin = huge(1._8) ; cmax = -huge(1._8) ; nbad = 0 ; fmin = huge(1._8)
    do e=1,4
      if (.not. ob_edge(e)) cycle
      call obm_lrange(e, la, lb)
      do l=la,lb
        call obm_cell(e, l, i, j, fi, fj, gi, gj)
        ob_act(l,e) = 0._8
        if (act(i,j) <= 0._8) cycle
        if (e <= 2) then
          if (cx(fi,fj) <= 0._8) cycle
        else
          if (cy(fi,fj) <= 0._8) cycle
        end if
        ob_act(l,e) = 1._8
        fmin = min(fmin, abs(f(i,j)))
        hh = 0._8
        do k=1,nz
          hf(k) = 0.5_8*(Hz(i,j,k) + Hz(gi,gj,k)) ; hh = hh + hf(k)
        enddo
        gk(0) = 0._8 ; gk(nz) = 0._8
        do k=1,nz-1
          dz = 0.5_8*(Hz(i,j,k) + Hz(i,j,k+1))
          n2 = max((ad_bb(i,j,k+1) - ad_bb(i,j,k))/dz, imex_n2_ref, imex_n2_reg)
          gk(k) = 1._8/(n2*dz)
        enddo
        call obm_modes(nz, ob_m, obm_nsec, hf, gk, ob_c(:,l,e), ob_phi(:,:,l,e), nps, nrq, nfb, gmn, ok)
        if (.not. ok) nbad = nbad + 1
        do m=1,ob_m
          cmin(m) = min(cmin(m), ob_c(m,l,e)) ; cmax(m) = max(cmax(m), ob_c(m,l,e))
        enddo
        do k=1,nz
          ob_w(k,l,e) = hf(k)/hh
          if (e <= 2) then
            ob_hn(k,l,e) = hf(k)*dn_u(fi,fj)
          else
            ob_hn(k,l,e) = hf(k)*dm_v(fi,fj)
          end if
        enddo
        yrem = q/ob_c(ob_m,l,e)
        if (imex_obc_cmin > 0._8) then           ! cap on the admittance itself
          yrem = min(yrem, 1._8/imex_obc_cmin)
        end if
        ob_yr(l,e) = yrem
        do m=1,ob_m
          ym = q/ob_c(m,l,e)
          if (imex_obc_cmin > 0._8) then
            ym = min(ym, 1._8/imex_obc_cmin)
          end if
          ob_a(m,l,e) = ym - yrem
        enddo
        call obm_kd_col(e, l, y)                 ! Jacobi in closed form (corners: both faces)
        do k=1,nz
          ob_kd(i,j,k) = ob_kd(i,j,k) + y(k)
        enddo
      enddo
    enddo
    ob_nbuild = ob_nbuild + 1
    if (ob_nbuild == 1 .or. (imex_verbose >= 1 .and. imex_dlev >= 2)) then  ! (collective: imex_adj_setup is)
      m = ob_m
      call mpi_allreduce(cmin(1:m), gmin(1:m), m, mpi_double_precision, mpi_min, ocean_grid_comm, ierr)
      call mpi_allreduce(cmax(1:m), gmax(1:m), m, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
      call mpi_allreduce(nbad, gbad, 1, mpi_integer, mpi_sum, ocean_grid_comm, ierr)
      if (mynode == 0) then
        write(*,'(1x,A,I7,A,I3,A,20(F8.4,A,F8.4))') 'IMEX_OBCM', iic, ' modal build', ob_m, ' modes, c_m'&
        &//' min-max [m/s]:', (gmin(k), '-', gmax(k), k=1,m)
        if (gbad > 0) write(*,'(1x,A,I6,A)') 'IMEX_IGW WARNING: modal OBC eigen-solver not converged in',&
        &gbad, ' face columns'
      end if
    end if
    if (ob_nbuild == 1) then                     ! first build: the reference filter against the edges' f
      call mpi_allreduce(fmin, gfmin, 1, mpi_double_precision, mpi_min, ocean_grid_comm, ierr)
      ! the explicit (sponge) viscosity's diffusion number visc2 dt / min(dx, dy)^2: with a reference a
      ! value of 0.17 let an edge mode grow at a rate ~1/tref (Hawaii nest), 0.085 ran
      sdn = 0._8
      do j=jb0,jb1
        do i=ib0,ib1
          sdn = max(sdn, visc2_r(i,j)*dt*max(pm(i,j), pn(i,j))**2)
        enddo
      enddo
      call mpi_allreduce(sdn, gsdn, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
      if (mynode == 0 .and. imex_mix_split < 2 .and. imex_obc_tref > 0._8 .and. gsdn > 0.1_8)&
      &  write(*,'(1x,A,F6.3,A)')&
      &  'IMEX_IGW NOTE: the explicit viscosity (sponge) reaches visc2 dt/dx^2 =', gsdn, ' (> 0.1): with the'&
      &//' modal reference an edge mode can grow at a rate ~1/tref (N3 Hawaii nest: 0.17 blew up for tref 6 h'&
      &//' to 3 d, 0.085 ran 29 d); reduce v_sponge or dt, or set imex_mix_split = 2'
      if (mynode == 0 .and. imex_mix_split == 2 .and. gsdn > 0.2_8) write(*,'(1x,A,F6.3,A)')&
      &  'IMEX_IGW NOTE: the explicit viscosity (sponge) reaches visc2 dt/dx^2 =', gsdn, ' (> 0.2): the'&
      &//' explicit Laplacian itself is stable only to about 0.25 (where the coefficient is uniform in both'&
      &//' directions, as in the corners of the sponge); reduce v_sponge or dt'
      if (mynode == 0 .and. imex_obc_tref > 0._8) then
        ! |H| of the filter at the lowest inertial frequency of the open edges; the rule tref >= 3
        ! inertial periods (first order) is |H| <= 1/sqrt(1 + (6 pi)^2) = 0.053
        wt = gfmin*imex_obc_tref
        hres = 1._8/sqrt(1._8 + wt**2)
        if (gfmin > 0._8) then
          write(*,'(1x,A,F9.2,A,F9.3,A,I2,A,F7.4,A)') 'IMEX_OBCM reference: longest inertial period on the'&
          &//' open edges', 2._8*acos(-1._8)/gfmin/86400._8, ' d; tref', imex_obc_tref/86400._8, ' d, order',&
          &1, ': |H| at that frequency', hres, ' (rule: <= 0.053, tref >= 3 inertial periods)'
        else
          write(*,'(1x,A)') 'IMEX_OBCM reference: f = 0 on an open edge (no inertial period)'
        end if
        if (imex_obc_tref < obm_tramp) write(*,'(1x,A)') 'IMEX_IGW NOTE: imex_obc_tref is below 1 d: a reference'&
        &//' that follows the mismatch within hours stops radiating edge transients (N3 Hawaii nest: an edge'&
        &//' mode grew at ~1/tref, tref 6 h blew up in 0.8 d); see the key description'
        if (hres > 0.0531_8) write(*,'(1x,A)') 'IMEX_IGW NOTE: the reference filter holds more than 5 % of'&
        &//' the near-inertial band at the lowest |f| of the open edges: a longer imex_obc_tref'&
        &//' radiates it; see the key description'
      end if
      if (mynode == 0 .and. apply_sponge_tune) write(*,'(1x,A)') "IMEX_IGW NOTE: apply_sponge_tune is active with"&
      &//" imex_obc_mode 'modal': the modal condition sets the normal velocity at the open faces, so the"&
      &//" tuned nudging acts on the tangential velocity and the tracers only (ub may drift to its clamp);"&
      &//" apply_sponge_tune = .false. is recommended"
    end if
  end subroutine obm_build

  !----------------------------------------------------------------------
  subroutine obm_modes(n, m, nsec, hf, gk, c, phi, nps, nrq, nfb, gmin, ok)
    ! the m slowest baroclinic modes of a column, i.e. the eigenpairs 2..m+1 of the
    ! generalized symmetric tridiagonal problem B phi = lam W phi (B = Delta^T G Delta, G = gk(1:n-1) at
    ! the interfaces, W = diag(hf); lam_1 = 0 is the barotropic mode): c = 1/sqrt(lam), phi with
    ! sum_k hf phi^2 = sum_k hf and phi(n) >= 0. Column-local, no allocation, bounded
    ! loops (one device thread per column can run it):
    ! 1. multisection on Sturm counts of B - s W (obm_sturm, differential form: the counts are exact for
    !    relatively perturbed hf, gk, so every lam is found to high relative accuracy however large
    !    max(gk/hf) is): nsec shifts per unresolved bracket and pass, geometric while hi > 2 lo, every
    !    count tightening every bracket; from [lb/2, 2 ub], lb = 1/(H sum 1/gk) <= lam_2 (c_1^2 <= H
    !    Delta b) and ub Gershgorin's bound; until each lam_j is alone in its bracket and hi - lo <= 1e-2 hi;
    ! 2. Rayleigh-quotient iteration on twisted factorizations of B - s W (obm_twist; the vector with
    !    z_r = 1 at the twist index r of the smallest |gamma_r| solves (B - s W) z = gamma_r e_r, so the
    !    Rayleigh quotient is s + gamma_r/<z, W z>), all modes in one pass; each factorization's count
    !    keeps the bracket, a step leaving it is replaced by the bracket's midpoint; converged when the
    !    correction is <= 16 eps s, at most obm_mrq passes (12; about 4 are typical, 8 were needed on
    !    sargasso and N3 columns, which was the bound before; an unused pass costs nothing);
    ! 3. a mode not converged: bisection to the bracket's rounding level and the twisted vector at its
    !    midpoint (nfb counts these); a mode within 1e-6 (relative) of an earlier one is W-orthogonalized
    !    to it.
    ! nps: multisection passes, nrq: twisted passes, gmin: the smallest relative gap between lam_2..lam_m+1
    ! (1 for m = 1); ok false for a non-finite vector.
    implicit none
    integer(kind=4), intent(in) :: n, m, nsec
    real(kind=8), intent(in) :: hf(n), gk(0:n)
    real(kind=8), intent(out) :: c(m), phi(n,m), gmin
    integer(kind=4), intent(out) :: nps, nrq, nfb
    logical, intent(out) :: ok
    real(kind=8) :: lo(m), hi(m), sg(m*nsec), s(m), lam(m), gam(m), z(n,m), wp(n,m), wq(n,m), wu(n,m), hh,&
    &               rs, lb, ub, nw, dl, sn, pr, fr
    integer(kind=4) :: clo(m), chi(m), cnt(m*nsec), j, jj, k, it, ns, i
    logical :: act(m), conv(m)
    real(kind=8), parameter :: tolb = 1.e-2_8, tolg = 1.e-6_8
    integer(kind=4), parameter :: obm_mbis = 160, obm_mrq = 12
    ok = .true. ; nps = 0 ; nrq = 0 ; nfb = 0
    hh = 0._8 ; rs = 0._8 ; ub = 0._8
    do k=1,n
      hh = hh + hf(k)
      ub = max(ub, 2._8*(gk(k-1) + gk(k))/hf(k))
    enddo
    do k=1,n-1
      rs = rs + 1._8/gk(k)
    enddo
    lb = 0.5_8/(hh*rs)
    ub = 2._8*ub
    do j=1,m                                     ! bracket of lam_(j+1): count(lo) <= j < count(hi)
      lo(j) = lb ; hi(j) = ub ; clo(j) = 1 ; chi(j) = n
    enddo
    do it=1,obm_mbis
      ns = 0
      do j=1,m
        if (clo(j) == j .and. chi(j) == j+1 .and. hi(j) - lo(j) <= tolb*hi(j)) cycle
        do i=1,nsec
          fr = real(i, 8)/real(nsec + 1, 8)
          if (hi(j) > 2._8*lo(j)) then
            sn = lo(j)*(hi(j)/lo(j))**fr
          else
            sn = lo(j) + fr*(hi(j) - lo(j))
          end if
          if (sn > lo(j) .and. sn < hi(j)) then    ! else at the rounding level
            ns = ns + 1 ; sg(ns) = sn
          end if
        enddo
      enddo
      if (ns == 0) exit
      nps = nps + 1
      call obm_sturm(n, hf, gk, ns, sg, cnt)
      do i=1,ns
        do jj=1,m
          if (cnt(i) >= jj+1) then
            if (sg(i) < hi(jj)) then
              hi(jj) = sg(i) ; chi(jj) = cnt(i)
            end if
          else
            if (sg(i) > lo(jj)) then
              lo(jj) = sg(i) ; clo(jj) = cnt(i)
            end if
          end if
        enddo
      enddo
    enddo
    do j=1,m
      s(j) = 0.5_8*(lo(j) + hi(j)) ; conv(j) = .false. ; gam(j) = 0._8 ; lam(j) = s(j)
    enddo
    do it=1,obm_mrq
      do j=1,m
        act(j) = .not. conv(j)
      enddo
      if (.not. any(act)) exit
      nrq = nrq + 1
      call obm_twist(n, m, hf, gk, s, act, cnt, gam, z, wp, wq, wu)
      do j=1,m
        if (.not. act(j)) cycle
        if (cnt(j) >= j+1) then
          hi(j) = min(hi(j), s(j))
        else
          lo(j) = max(lo(j), s(j))
        end if
        nw = 0._8
        do k=1,n
          nw = nw + hf(k)*z(k,j)*z(k,j)
        enddo
        dl = gam(j)/nw
        if (abs(dl) <= 16._8*epsilon(1._8)*s(j)) then
          conv(j) = .true. ; lam(j) = s(j) + dl
        else
          sn = s(j) + dl
          if (sn <= lo(j) .or. sn >= hi(j)) sn = 0.5_8*(lo(j) + hi(j))
          s(j) = sn
        end if
      enddo
    enddo
    do j=1,m
      if (conv(j)) cycle                         ! bisection to the rounding level, vector at the midpoint
      nfb = nfb + 1
      do it=1,obm_mbis
        sn = 0.5_8*(lo(j) + hi(j))
        if (sn <= lo(j) .or. sn >= hi(j)) exit
        sg(1) = sn
        call obm_sturm(n, hf, gk, 1, sg(1:1), cnt(1:1))
        if (cnt(1) >= j+1) then
          hi(j) = sn
        else
          lo(j) = sn
        end if
      enddo
      act = .false. ; act(j) = .true. ; s(j) = 0.5_8*(lo(j) + hi(j))
      call obm_twist(n, m, hf, gk, s, act, cnt, gam, z, wp, wq, wu)
      nw = 0._8
      do k=1,n
        nw = nw + hf(k)*z(k,j)*z(k,j)
      enddo
      lam(j) = s(j) + gam(j)/nw
    enddo
    gmin = 1._8
    do j=1,m
      nw = 0._8
      do k=1,n
        nw = nw + hf(k)*z(k,j)*z(k,j)
      enddo
      if (.not. (nw > 0._8 .and. nw <= huge(1._8))) then
        ok = .false. ; nw = hh
        do k=1,n
          z(k,j) = 0._8
        enddo
      end if
      nw = sqrt(hh/nw)
      do k=1,n
        phi(k,j) = z(k,j)*nw
      enddo
      do jj=1,j-1                                ! nearly equal eigenvalues: W-orthogonal to the earlier
        gmin = min(gmin, abs(lam(j) - lam(jj))/lam(j))
        if (abs(lam(j) - lam(jj)) > tolg*lam(j)) cycle
        pr = 0._8
        do k=1,n
          pr = pr + hf(k)*phi(k,j)*phi(k,jj)
        enddo
        pr = pr/hh
        do k=1,n
          phi(k,j) = phi(k,j) - pr*phi(k,jj)
        enddo
        nw = 0._8
        do k=1,n
          nw = nw + hf(k)*phi(k,j)**2
        enddo
        if (.not. (nw > 0._8)) then
          ok = .false. ; nw = hh
        end if
        nw = sqrt(hh/nw)
        do k=1,n
          phi(k,j) = phi(k,j)*nw
        enddo
      enddo
      if (phi(n,j) < 0._8) then
        do k=1,n
          phi(k,j) = -phi(k,j)
        enddo
      end if
      c(j) = 1._8/sqrt(max(lam(j), 1.e-30_8))
    enddo
  end subroutine obm_modes

  subroutine obm_sturm(n, hf, gk, ns, sg, cnt)
    ! Sturm counts cnt(i) = the number of generalized eigenvalues below sg(i) (obm_modes), from the
    ! signs of the pivots of B - s W = L D L^T in differential form: p_k = gk(k) + t_k, t_1 = -s hf(1),
    ! t_k = -s hf(k) + gk(k-1) t_(k-1)/p_(k-1), p_n = t_n (no difference of large numbers); a zero pivot
    ! is replaced by -eps gk(k)
    implicit none
    integer(kind=4), intent(in) :: n, ns
    real(kind=8), intent(in) :: hf(n), gk(0:n), sg(ns)
    integer(kind=4), intent(out) :: cnt(ns)
    real(kind=8) :: t(ns), p
    integer(kind=4) :: i, k
    do i=1,ns
      t(i) = -sg(i)*hf(1) ; cnt(i) = 0
    enddo
    do k=1,n-1
      do i=1,ns
        p = gk(k) + t(i)
        if (p == 0._8) p = -epsilon(1._8)*gk(k)
        if (p < 0._8) cnt(i) = cnt(i) + 1
        t(i) = -sg(i)*hf(k+1) + gk(k)*t(i)/p
      enddo
    enddo
    do i=1,ns
      if (t(i) < 0._8) cnt(i) = cnt(i) + 1
    enddo
  end subroutine obm_sturm

  subroutine obm_twist(n, m, hf, gk, s, act, cnt, gam, z, p, q, u)
    ! obm_modes, for the shifts s(j) with act(j): the top-down (pivots p) and bottom-up (q) differential
    ! factorizations of B - s W, the twist index r of the smallest |gamma_k| (gamma_k = t_k + u_k + s hf(k),
    ! the pivot of the twisted factorization at k), gam = gamma_r and the vector z(:,j) with z(r,j) = 1
    ! and (B - s W) z = gamma_r e_r; cnt the Sturm count of the top-down factorization. Columns j
    ! without act(j) are not touched in z (the factorizations run for all j: one vector loop).
    implicit none
    integer(kind=4), intent(in) :: n, m
    real(kind=8), intent(in) :: hf(n), gk(0:n), s(m)
    logical, intent(in) :: act(m)
    integer(kind=4), intent(out) :: cnt(m)
    real(kind=8), intent(inout) :: gam(m), z(n,m)
    real(kind=8), intent(out) :: p(n,m), q(n,m), u(n,m)
    real(kind=8) :: ga, gb
    integer(kind=4) :: j, k, kb, r
    do j=1,m
      p(1,j) = -s(j)*hf(1) ; u(n,j) = -s(j)*hf(n)
    enddo
    do k=1,n-1                                   ! p holds t_k, u holds u_k: both sweeps in one loop
      kb = n - k
      do j=1,m
        ga = p(k,j) + gk(k)
        if (ga == 0._8) ga = -epsilon(1._8)*gk(k)
        p(k+1,j) = -s(j)*hf(k+1) + gk(k)*p(k,j)/ga
        gb = u(kb+1,j) + gk(kb)
        if (gb == 0._8) gb = -epsilon(1._8)*gk(kb)
        u(kb,j) = -s(j)*hf(kb) + gk(kb)*u(kb+1,j)/gb
      enddo
    enddo
    do j=1,m
      if (.not. act(j)) cycle
      cnt(j) = 0 ; r = 1 ; gam(j) = huge(1._8)
      do k=1,n
        ga = p(k,j) + u(k,j) + s(j)*hf(k)
        if (abs(ga) < abs(gam(j))) then
          gam(j) = ga ; r = k
        end if
        q(k,j) = u(k,j) + gk(k-1)                ! pivots from t_k, u_k
        if (q(k,j) == 0._8) q(k,j) = -epsilon(1._8)*gk(k-1)
        ga = p(k,j) + gk(k)
        if (ga == 0._8) ga = -epsilon(1._8)*gk(k)
        p(k,j) = ga
        if (ga < 0._8) cnt(j) = cnt(j) + 1
      enddo
      z(r,j) = 1._8
      do k=r-1,1,-1
        z(k,j) = gk(k)/p(k,j)*z(k+1,j)
      enddo
      do k=r+1,n
        z(k,j) = gk(k-1)/q(k,j)*z(k-1,j)
      enddo
    enddo
  end subroutine obm_twist

  subroutine obm_kd_col(e, l, kd)
    ! the Jacobi column of face (e, l), kd(q) = (obm_col_apply(e, l, e_q))(q), in
    ! closed form, O(nz ob_m) instead of nz applications: for x = e_q, obm_gcol gives g = g1 on k < q,
    ! g2 at q and 0 above (alpha = -act/n2k(q); ct, cb the coefficients of zc(q) in the vertical
    ! adjoint), so <g>, <phi_m, g> and the face transport summed below q follow from prefix sums of
    ! ob_w, ob_hn, ob_w phi_m, ob_hn phi_m (the same terms as obm_col_apply, summed in another order)
    use param, only: nz
    implicit none
    integer(kind=4), intent(in) :: e, l
    real(kind=8), intent(out) :: kd(nz)
    real(kind=8) :: sp(ob_m), shp(ob_m), sw, sh, al, ct, cb, cf, g1, g2, gm, tq, fs, dm, fb, wm, w, sg, sv
    integer(kind=4) :: i, j, fi, fj, gi, gj, q, m
    call obm_cell(e, l, i, j, fi, fj, gi, gj)
    sg = ob_sgn(e)
    sw = 0._8 ; sh = 0._8
    do m=1,ob_m
      sp(m) = 0._8 ; shp(m) = 0._8
    enddo
    do q=1,nz
      al = -ad_act(i,j)/ad_n2k(i,j,q)
      ct = 0._8 ; cb = 0._8
      if (q < nz) ct = ad_czt(i,j,q)
      if (q > 1) cb = ad_czb(i,j,q)
      if (e <= 2) then
        cf = ad_cu(fi,fj,q)
      else
        cf = ad_cv(fi,fj,q)
      end if
      g1 = sg*al*(cb - ct)                       ! g below q
      g2 = sg*al*(cf - ct)                       ! g at q
      gm = g1*sw + g2*ob_w(q,l,e)                ! <g>
      tq = ob_yr(l,e)*(g2 - gm)                  ! (Y g)(q)
      fs = ob_yr(l,e)*(g1 - gm)*sh               ! sum_(k<q) hn (Y g)
      do m=1,ob_m
        dm = ob_a(m,l,e)*(g1*sp(m) + g2*ob_w(q,l,e)*ob_phi(q,m,l,e))
        tq = tq + dm*ob_phi(q,m,l,e)
        fs = fs + dm*shp(m)
      enddo
      fb = ob_hn(q,l,e)*tq
      wm = -sg*fs
      w = 0._8
      if (q < nz) w = wm - sg*fb
      sv = sg*cf*fb + ad_czt(i,j,q)*w - ad_czb(i,j,q)*wm
      kd(q) = -ad_en2(i,j,q)*sv
      sw = sw + ob_w(q,l,e) ; sh = sh + ob_hn(q,l,e)
      do m=1,ob_m
        sp(m) = sp(m) + ob_w(q,l,e)*ob_phi(q,m,l,e)
        shp(m) = shp(m) + ob_hn(q,l,e)*ob_phi(q,m,l,e)
      enddo
    enddo
  end subroutine obm_kd_col

  !----------------------------------------------------------------------
  subroutine obm_explicit(stage)
    ! start of a stage: the explicit face values ob_ub = u_ext - <u_ext> + s Y (P(b_cur - b_ext) - m) (see
    ! the section header); tracers at nrhs (the state the stage's rho_eos used). Reference m (imex_obc_tref
    ! > 0): per face column, d = P(b_cur - b_ext) less its hf-weighted mean (the baroclinic pressure
    ! difference, the subspace Y acts on); m := m + w (d^n - m), w = 1 - exp(-dt/tref), once per step in
    ! the predictor (d^n from t^n), an exponential low-pass of d with e-folding time tref; m := d at the
    ! first step of a run, and after a restart without m in the file, so nothing is exported at the start;
    ! the condition radiates d - m in both stages. tref = 0: m = 0 (the code path of the stage-2 condition).
    ! Ramped start: w_n = max(w, min(1/n, w0)), w0 = 1 - exp(-dt/T0), T0 = min(tref, obm_tramp = 1 d), n the
    ! predictor updates since m was set (n = 1: m = d): m starts as an exponential filter with time T0, is the
    ! running mean of d from t ~ T0 until t ~ tref (a wave or tide in d at the start is not frozen into m for
    ! tref) and the exponential filter with tref afterwards. The floor T0 matters: a pure running mean
    ! (w_n = max(w, 1/n), c61c8862-201dbb6d) follows d on the time scale of the elapsed time, i.e. within
    ! minutes to hours at the start, so the condition stops radiating the edge's transients exactly when they
    ! are largest; on the N3 Hawaii nest (1 km, 600 s, sponge 300 m2/s, visc2 dt/dx^2 = 0.17) that let an edge
    ! mode at the west-edge corners grow to a blow-up in 10 h. With a constant tref the same mode grows at a
    ! rate ~1/tref (blow-up after 0.8 d at 6 h, 3.6 d at 1 d, 8-9 d at 3 d), with tref = 0 or the sponge
    ! halved it does not: its source is the explicit sponge, the reference only removes the radiation damping
    ! that holds it (first-build NOTE on visc2 dt/dx^2).
    use tracers, only: t
    use scalars, only: nrhs, g, rho0, dt, iic
    use rho_eos_mod, only: rho_eos_point, rho_eos_point_lin   ! eos = 'nonlinear', 'linear'
    use numerics_settings_mod, only: nonlin_eos
    use param, only: nz, itemp
    use param, only: isalt, salinity
    use ocean_vars, only: hz, z_r
    use boundary, only: u_west, t_west, u_east, t_east, v_south, t_south, v_north, t_north
    implicit none
    integer(kind=4), intent(in) :: stage
    real(kind=8) :: db(nz), p(nz), tc(nz), ue(nz), te, se, ti, si, acc, um, wr
    integer(kind=4) :: e, l, la, lb, i, j, fi, fj, gi, gj, k
    logical :: mref, minit
    if (.not. allocated(ob_ub)) return
    mref = imex_obc_tref > 0._8
    minit = .false.
    if (mref) then
      if (.not. ob_mr_ok .and. allocated(ob_rstm)) then   ! restart: m from the file (faces' ghost cells)
        do e=1,4
          if (.not. ob_edge(e)) cycle
          call obm_lrange(e, la, lb)
          do l=la,lb
            if (ob_act(l,e) <= 0._8) cycle
            call obm_cell(e, l, i, j, fi, fj, gi, gj)
            ob_mr(:,l,e) = ob_rstm(gi,gj,:)
          enddo
        enddo
        deallocate(ob_rstm)
        ob_mr_ok = .true.
      end if
      minit = .not. ob_mr_ok
      if (stage == imex_stage_pred) then        ! the update count (every rank: imex_rst_scal(17))
        if (minit) ob_mn = 0
        ob_mn = min(ob_mn, 1000000000 - 1) + 1
      end if
      wr = max(1._8 - exp(-dt/imex_obc_tref), min(1._8/dble(max(ob_mn, 1)),&
      &        1._8 - exp(-dt/min(imex_obc_tref, obm_tramp))))
    end if
    do e=1,4
      if (.not. ob_edge(e)) cycle
      call obm_lrange(e, la, lb)
      do l=la,lb
        if (ob_act(l,e) <= 0._8) then
          ob_ub(:,l,e) = 0._8 ; cycle
        end if
        call obm_cell(e, l, i, j, fi, fj, gi, gj)
        do k=1,nz
          ti = t(i,j,k,nrhs,itemp) ; si = 34.5_8 ; te = ti ; se = si ; ue(k) = 0._8
          if (salinity) then
            si = t(i,j,k,nrhs,isalt) ; se = si
          end if
          if (use_m3_boundary_data .and. use_t_boundary_data) then   ! (ob_edge: an open side)
            select case (e)
            case (1)
              te = t_west(l,k,itemp) ; ue(k) = u_west(l,k)
              if (salinity) se = t_west(l,k,isalt)
            case (2)
              te = t_east(l,k,itemp) ; ue(k) = u_east(l,k)
              if (salinity) se = t_east(l,k,isalt)
            case (3)
              te = t_south(l,k,itemp) ; ue(k) = v_south(l,k)
              if (salinity) se = t_south(l,k,isalt)
            case (4)
              te = t_north(l,k,itemp) ; ue(k) = v_north(l,k)
              if (salinity) se = t_north(l,k,isalt)
            end select
          end if
          if (nonlin_eos) then
            db(k) = -g/rho0*( rho_eos_point(ti, si, -z_r(i,j,k)) - rho_eos_point(te, se, -z_r(i,j,k)) )
          else
            db(k) = -g/rho0*( rho_eos_point_lin(ti, si) - rho_eos_point_lin(te, se) )
          end if
        enddo
        acc = 0._8                               ! p = -int_z^0 db, on the cell column
        do k=nz,1,-1
          p(k) = -(acc + 0.5_8*db(k)*Hz(i,j,k))
          acc = acc + db(k)*Hz(i,j,k)
        enddo
        if (mref) then                           ! reference: radiate d - m (baroclinic)
          um = 0._8
          do k=1,nz
            um = um + ob_w(k,l,e)*p(k)
          enddo
          do k=1,nz
            p(k) = p(k) - um
          enddo
          if (minit) then
            ob_mr(:,l,e) = p
          else if (stage == imex_stage_pred) then
            do k=1,nz
              ob_mr(k,l,e) = ob_mr(k,l,e) + wr*(p(k) - ob_mr(k,l,e))
            enddo
          end if
          do k=1,nz
            p(k) = p(k) - ob_mr(k,l,e)
          enddo
        end if
        call obm_y(e, l, p, tc)
        um = 0._8
        do k=1,nz
          um = um + ob_w(k,l,e)*ue(k)
        enddo
        do k=1,nz
          ob_ub(k,l,e) = (ue(k) - um) + ob_sgn(e)*tc(k)
        enddo
      enddo
    enddo
    if (mref) ob_mr_ok = .true.
    if (mref .and. minit) call obm_startnote      ! m was set to the present mismatch (results unchanged)
    if (imex_obc_mprint > 0 .and. stage == imex_stage_pred) then   ! diagnostic (OBCM lines; results unchanged)
      if (mod(iic, imex_obc_mprint) == 0) call obm_mdiag
    end if
  end subroutine obm_explicit

  !----------------------------------------------------------------------
  subroutine obm_startnote
    ! Once, when the reference m has just been set to the present mismatch d (the first step of a run that
    ! has no m in its initial file, and after a change of the boundary settings at a restart): per open
    ! edge the rms over the edge of the held mismatch [m2/s2] and of Y m, the face velocity it would drive
    ! if it were radiated [m/s]; a note on the start of a run that does not begin from the state its
    ! boundary data come from; a warning above obm_dwarn (a gross mismatch, as from child depths that
    ! differ from the parent's along the edge). Diagnostic only; results unchanged
    use param, only: nz, mynode, ocean_grid_comm
    use mpi_f08, only: mpi_allreduce, mpi_in_place, mpi_double_precision, mpi_sum
    implicit none
    real(kind=8), parameter :: obm_dwarn = 0.7_8   ! [m2/s2]; edges of the five test nests and of the Pacific
                                                  ! domain start at 0.02-0.44, an edge whose depths differ
                                                  ! from the parent's (CCS north edge, to 250 %) at 0.95
    character(len=1), parameter :: en(4) = ['W', 'E', 'S', 'N']
    real(kind=8) :: yv(nz), sm(3,4), rd, ry
    integer(kind=4) :: e, l, la, lb, ierr
    logical :: big
    sm = 0._8
    do e=1,4
      if (.not. ob_edge(e)) cycle
      call obm_lrange(e, la, lb)
      do l=la,lb
        if (ob_act(l,e) <= 0._8) cycle
        call obm_y(e, l, ob_mr(:,l,e), yv)
        sm(1,e) = sm(1,e) + 1._8
        sm(2,e) = sm(2,e) + sum(ob_w(:,l,e)*ob_mr(:,l,e)**2)
        sm(3,e) = sm(3,e) + sum(ob_w(:,l,e)*yv**2)
      enddo
    enddo
    call mpi_allreduce(mpi_in_place, sm, 12, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    if (mynode /= 0) return
    big = .false.
    write(*,'(1x,A)') "IMEX_OBC start: the 'modal' reference is set to the present difference between the"&
    &//' model and its boundary data (held, not radiated)'
    do e=1,4
      if (sm(1,e) <= 0._8) cycle
      rd = sqrt(sm(2,e)/sm(1,e)) ; ry = sqrt(sm(3,e)/sm(1,e))
      write(*,'(1x,A,A,A,F9.4,A,F8.4,A)') 'IMEX_OBC start: edge ', en(e), ': held pressure difference, rms',&
      &rd, ' m2/s2; as a face velocity', ry, ' m/s'
      big = big .or. rd > obm_dwarn
    enddo
    write(*,'(1x,A)') "IMEX_IGW NOTE: a run that does not start from the state its boundary data come from"&
    &//" (a nest not initialised from its parent) should take its first ~10 days with imex_obc_mode ="&
    &//" 'fixed' and switch to 'modal' at a restart; otherwise the adjustment of the edge zones is"&
    &//' carried into the interior as a low-frequency error'
    if (big) write(*,'(1x,A,F5.1,A)') 'IMEX_IGW WARNING: the held pressure difference exceeds', obm_dwarn,&
    &' m2/s2 on an open edge: check the boundary data and that the depths of this grid match those of'&
    &//' the grid the boundary data come from along the open edges'
  end subroutine obm_startnote

  !----------------------------------------------------------------------
  subroutine obm_mdiag
    ! imex_obc_mprint (diagnostic, after obm_explicit's predictor call, so m holds this step's value): an OBCM
    ! line per open edge on rank 0: edge rms (over the face columns of the hf-weighted column rms) of d =
    ! P(b_cur - b_ext) less its mean [m2/s2], m, d - m, of Y d, Y m, Y (d - m) [m/s], of the normal baroclinic
    ! face velocity u^n; edge maxima of the column rms of Y (d - m), u_bc and d; at the edge's middle column
    ! the mode-1 values <phi_1, x>_w / c_1 of d, m, d - m and <phi_1, u_bc>_w [m/s]. d is recomputed here
    ! (obm_dcol), so obm_explicit's arithmetic is untouched; results unchanged
    use scalars, only: iic, nstp, time
    use param, only: nz, mynode, ocean_grid_comm, iSW_corn, jSW_corn, LLm, MMm
    use ocean_vars, only: u, v
    use mpi_f08, only: mpi_allreduce, mpi_in_place, mpi_double_precision, mpi_max, mpi_sum
    implicit none
    real(kind=8) :: dd(nz), xm(nz), yv(nz), tc(nz), ds(9,4), dx(3,4), dc(4,4)
    integer(kind=4) :: e, l, la, lb, i, j, fi, fj, gi, gj, k, ierr, lmid
    ds = 0._8 ; dx = 0._8 ; dc = 0._8
    do e=1,4
      if (.not. ob_edge(e)) cycle
      call obm_lrange(e, la, lb)
      do l=la,lb
        if (ob_act(l,e) <= 0._8) cycle
        call obm_cell(e, l, i, j, fi, fj, gi, gj)
        call obm_dcol(e, l, dd)
        dd = dd - sum(ob_w(:,l,e)*dd)
        xm = 0._8
        if (imex_obc_tref > 0._8) xm = ob_mr(:,l,e)
        ds(1,e) = ds(1,e) + 1._8
        ds(2,e) = ds(2,e) + sum(ob_w(:,l,e)*dd**2)
        ds(3,e) = ds(3,e) + sum(ob_w(:,l,e)*xm**2)
        ds(4,e) = ds(4,e) + sum(ob_w(:,l,e)*(dd - xm)**2)
        call obm_y(e, l, dd, yv)
        ds(5,e) = ds(5,e) + sum(ob_w(:,l,e)*yv**2)
        call obm_y(e, l, xm, yv)
        ds(6,e) = ds(6,e) + sum(ob_w(:,l,e)*yv**2)
        call obm_y(e, l, dd - xm, tc)
        ds(7,e) = ds(7,e) + sum(ob_w(:,l,e)*tc**2)
        dx(1,e) = max(dx(1,e), sqrt(sum(ob_w(:,l,e)*tc**2)))
        if (e <= 2) then                         ! normal face velocity u^n, baroclinic part
          yv = u(fi,fj,:,nstp)
        else
          yv = v(fi,fj,:,nstp)
        end if
        yv = yv - sum(ob_w(:,l,e)*yv)
        ds(8,e) = ds(8,e) + sum(ob_w(:,l,e)*yv**2)
        dx(2,e) = max(dx(2,e), sqrt(sum(ob_w(:,l,e)*yv**2)))
        dx(3,e) = max(dx(3,e), sqrt(sum(ob_w(:,l,e)*dd**2)))
        if (e <= 2) then                         ! the edge's middle column (global index)
          lmid = (MMm + 1)/2 - jSW_corn
        else
          lmid = (LLm + 1)/2 - iSW_corn
        end if
        if (l == lmid .and. ob_m >= 1) then
          dc(1,e) = sum(ob_w(:,l,e)*ob_phi(:,1,l,e)*dd)/ob_c(1,l,e)
          dc(2,e) = sum(ob_w(:,l,e)*ob_phi(:,1,l,e)*xm)/ob_c(1,l,e)
          dc(3,e) = sum(ob_w(:,l,e)*ob_phi(:,1,l,e)*(dd - xm))/ob_c(1,l,e)
          dc(4,e) = sum(ob_w(:,l,e)*ob_phi(:,1,l,e)*yv)
          ds(9,e) = 1._8
        end if
      enddo
    enddo
    call mpi_allreduce(mpi_in_place, ds, 36, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    call mpi_allreduce(mpi_in_place, dc, 16, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    call mpi_allreduce(mpi_in_place, dx, 12, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (mynode == 0) then
      do e=1,4
        if (ds(1,e) <= 0._8) cycle
        write(*,'(A,I8,F11.5,I2,I6,14ES11.3)') 'OBCM', iic, time/86400._8, e, nint(ds(1,e)),&
        &  (sqrt(ds(k,e)/ds(1,e)), k=2,8), dx(1:3,e), dc(1:4,e)*merge(1._8, 0._8, ds(9,e) > 0._8)
      enddo
    end if
  end subroutine obm_mdiag

  subroutine obm_dcol(e, l, p)
    ! diagnostic copy of obm_explicit's column pressure: p = P(b_cur - b_ext) on the cell column of face (e, l)
    use tracers, only: t
    use scalars, only: nrhs, g, rho0
    use rho_eos_mod, only: rho_eos_point, rho_eos_point_lin   ! eos = 'nonlinear', 'linear'
    use numerics_settings_mod, only: nonlin_eos
    use param, only: nz, itemp
    use param, only: isalt, salinity
    use ocean_vars, only: hz, z_r
    use boundary, only: t_west, t_east, t_south, t_north
    implicit none
    integer(kind=4), intent(in) :: e, l
    real(kind=8), intent(out) :: p(nz)
    real(kind=8) :: db(nz), te, se, ti, si, acc
    integer(kind=4) :: i, j, fi, fj, gi, gj, k
    call obm_cell(e, l, i, j, fi, fj, gi, gj)
    do k=1,nz
      ti = t(i,j,k,nrhs,itemp) ; si = 34.5_8 ; te = ti ; se = si
      if (salinity) then
        si = t(i,j,k,nrhs,isalt) ; se = si
      end if
      if (use_m3_boundary_data .and. use_t_boundary_data) then   ! (ob_edge: an open side)
        select case (e)
        case (1)
          te = t_west(l,k,itemp)
          if (salinity) se = t_west(l,k,isalt)
        case (2)
          te = t_east(l,k,itemp)
          if (salinity) se = t_east(l,k,isalt)
        case (3)
          te = t_south(l,k,itemp)
          if (salinity) se = t_south(l,k,isalt)
        case (4)
          te = t_north(l,k,itemp)
          if (salinity) se = t_north(l,k,isalt)
        end select
      end if
      if (nonlin_eos) then
        db(k) = -g/rho0*( rho_eos_point(ti, si, -z_r(i,j,k)) - rho_eos_point(te, se, -z_r(i,j,k)) )
      else
        db(k) = -g/rho0*( rho_eos_point_lin(ti, si) - rho_eos_point_lin(te, se) )
      end if
    enddo
    acc = 0._8
    do k=nz,1,-1
      p(k) = -(acc + 0.5_8*db(k)*Hz(i,j,k))
      acc = acc + db(k)*Hz(i,j,k)
    enddo
  end subroutine obm_dcol

  !----------------------------------------------------------------------
  subroutine obm_correct(x)
    ! after a stage solve (x the solution, the cells next to the faces): ob_ub -= Y g(x), the face
    ! increment s Y P(N2 x) the operator assumed
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: x
    real(kind=8) :: gc(nz), tc(nz)
    integer(kind=4) :: e, l, la, lb, i, j, fi, fj, gi, gj, k
    do e=1,4
      if (.not. ob_edge(e)) cycle
      call obm_lrange(e, la, lb)
      do l=la,lb
        if (ob_act(l,e) <= 0._8) cycle
        call obm_cell(e, l, i, j, fi, fj, gi, gj)
        call obm_gcol(e, l, x(i,j,:), gc)
        call obm_y(e, l, gc, tc)
        do k=1,nz
          ob_ub(k,l,e) = ob_ub(k,l,e) - tc(k)
        enddo
      enddo
    enddo
  end subroutine obm_correct

  !----------------------------------------------------------------------
  subroutine imex_obc_faces(add_mean)
    ! 'modal': the open faces' normal velocity of the stage, u, v(nnew) := ob_ub [m/s] (after
    ! u3dbc/v3dbc: imex_obc_pre, pre_step3d, step3d_uv2; the tangential components stay theirs).
    ! ob_ub is baroclinic. add_mean (pre_step3d, the predictor's final u*): plus the barotropic velocity
    ! that set_HUV1 imposes on the predictor transport (imex_pred_flx_tile: DU_avg1, or with
    ! EXTRAP_BAR_FLUXES NOW DU_avg1 - MID DU_avg2 + BAK DU_avg_bak, over the face's current Hz dn), so
    ! that u* at the face, which the corrector's advection and t3dbc's inflow test read, carries the
    ! mean flow; step3d_uv2's call is followed by the depth-mean replacement and needs none
    use ocean_vars, only: u, v, hz
    use scalars, only: nnew, iic, ntstart, forw_start
    use param, only: nz
    use grid, only: dn_u, dm_v
    use coupling, only: du_avg1, du_avg2, dv_avg1, dv_avg2
    use coupling, only: du_avg_bak, dv_avg_bak
    use grid, only: umask, vmask
    implicit none
    logical, intent(in), optional :: add_mean
    integer(kind=4) :: e, l, la, lb, i, j, fi, fj, gi, gj, k
    real(kind=8) :: ubt, sd, tr
    logical :: am
    if (.not. imex_obc_modal .or. .not. allocated(ob_ub)) return
    am = .false.
    if (present(add_mean)) am = add_mean
    do e=1,4
      if (.not. ob_edge(e)) cycle
      call obm_lrange(e, la, lb)
      do l=la,lb
        if (ob_act(l,e) <= 0._8) cycle
        call obm_cell(e, l, i, j, fi, fj, gi, gj)
        ubt = 0._8
        if (am) then
          sd = 0._8
          do k=1,nz
            sd = sd + 0.5_8*(Hz(i,j,k) + Hz(gi,gj,k))
          enddo
          if (e <= 2) then
            sd = sd*dn_u(fi,fj)
            if (FIRST_TIME_STEP) then
              tr = DU_avg1(fi,fj)
            else
              tr = 3.63_8*DU_avg1(fi,fj) - 4.47_8*DU_avg2(fi,fj) + 2.05_8*DU_avg_bak(fi,fj)
            end if
          else
            sd = sd*dm_v(fi,fj)
            if (FIRST_TIME_STEP) then
              tr = DV_avg1(fi,fj)
            else
              tr = 3.63_8*DV_avg1(fi,fj) - 4.47_8*DV_avg2(fi,fj) + 2.05_8*DV_avg_bak(fi,fj)
            end if
          end if
          ubt = tr/sd
        end if
        do k=1,nz
          if (e <= 2) then
            u(fi,fj,k,nnew) = ob_ub(k,l,e) + ubt
            u(fi,fj,k,nnew) = u(fi,fj,k,nnew)*umask(fi,fj)
          else
            v(fi,fj,k,nnew) = ob_ub(k,l,e) + ubt
            v(fi,fj,k,nnew) = v(fi,fj,k,nnew)*vmask(fi,fj)
          end if
        enddo
      enddo
    enddo
    if (am .and. imex_obc_mprint > 0) then      ! diagnostic (OBCF lines; results unchanged)
      if (mod(iic, imex_obc_mprint) == 0) call obm_fdiag
    end if
  end subroutine imex_obc_faces

  subroutine obm_fdiag
    ! imex_obc_mprint (diagnostic, after imex_obc_faces in pre_step3d): an OBCF line per open edge on rank 0,
    ! from the predictor's final u* at the faces (u, v(nnew)), as t3dbc's inflow test reads it: the fractions of
    ! the (face, level) pairs where u* is inflow, where its barotropic part ubt = <u*>_w (= the depth mean that
    ! imex_obc_faces added, ob_ub having zero mean) is inflow, and where the two agree; edge rms of ubt and of
    ! the baroclinic part (column rms)
    use ocean_vars, only: u, v
    use scalars, only: nnew, iic, time
    use param, only: nz, mynode, ocean_grid_comm
    use mpi_f08, only: mpi_allreduce, mpi_in_place, mpi_double_precision, mpi_sum
    implicit none
    real(kind=8) :: fs(7,4), uc(nz), ubt
    integer(kind=4) :: e, l, la, lb, i, j, fi, fj, gi, gj, k, ierr
    fs = 0._8
    do e=1,4
      if (.not. ob_edge(e)) cycle
      call obm_lrange(e, la, lb)
      do l=la,lb
        if (ob_act(l,e) <= 0._8) cycle
        call obm_cell(e, l, i, j, fi, fj, gi, gj)
        if (e <= 2) then
          uc = u(fi,fj,:,nnew)
        else
          uc = v(fi,fj,:,nnew)
        end if
        ubt = sum(ob_w(:,l,e)*uc)
        do k=1,nz
          fs(1,e) = fs(1,e) + 1._8
          if (ob_sgn(e)*uc(k) < 0._8) fs(2,e) = fs(2,e) + 1._8
          if (ob_sgn(e)*ubt < 0._8) fs(3,e) = fs(3,e) + 1._8
          if ((ob_sgn(e)*uc(k) < 0._8) .eqv. (ob_sgn(e)*ubt < 0._8)) fs(4,e) = fs(4,e) + 1._8
        enddo
        fs(5,e) = fs(5,e) + 1._8 ; fs(6,e) = fs(6,e) + ubt**2 ; fs(7,e) = fs(7,e) + sum(ob_w(:,l,e)*(uc - ubt)**2)
      enddo
    enddo
    call mpi_allreduce(mpi_in_place, fs, 28, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    if (mynode == 0) then
      do e=1,4
        if (fs(1,e) <= 0._8) cycle
        write(*,'(A,I8,F11.5,I2,I9,5ES11.3)') 'OBCF', iic, time/86400._8, e, nint(fs(1,e)), fs(2:4,e)/fs(1,e),&
        &  sqrt(fs(6,e)/fs(5,e)), sqrt(fs(7,e)/fs(5,e))
      enddo
    end if
  end subroutine obm_fdiag

  real(kind=8) function obm_face_val(ii, jj, kk, dir, dflt) result(val)
    ! the stage's modal face value at u-face (dir 1) or v-face (dir 2) (ii, jj) if it is an active
    ! open face, else dflt
    implicit none
    integer(kind=4), intent(in) :: ii, jj, kk, dir
    real(kind=8), intent(in) :: dflt
    val = dflt
    if (.not. allocated(ob_ub)) return
    if (dir == 1) then
      if (ob_edge(1) .and. ii == ib0) then
        if (ob_act(jj,1) > 0._8) val = ob_ub(kk,jj,1)
      else if (ob_edge(2) .and. ii == ib1+1) then
        if (ob_act(jj,2) > 0._8) val = ob_ub(kk,jj,2)
      end if
    else
      if (ob_edge(3) .and. jj == jb0) then
        if (ob_act(ii,3) > 0._8) val = ob_ub(kk,ii,3)
      else if (ob_edge(4) .and. jj == jb1+1) then
        if (ob_act(ii,4) > 0._8) val = ob_ub(kk,ii,4)
      end if
    end if
  end function obm_face_val

  !----------------------------------------------------------------------
  subroutine obm_m_to3(w3)
    ! restart: the reference m of face (e, l) at the face's ghost cell (imex_obcm; each ghost cell beyond
    ! an open face belongs to exactly one face)
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: w3
    integer(kind=4) :: e, l, la, lb, i, j, fi, fj, gi, gj
    do e=1,4
      if (.not. ob_edge(e)) cycle
      call obm_lrange(e, la, lb)
      do l=la,lb
        if (ob_act(l,e) <= 0._8) cycle
        call obm_cell(e, l, i, j, fi, fj, gi, gj)
        w3(gi,gj,:) = ob_mr(:,l,e)
      enddo
    enddo
  end subroutine obm_m_to3

  !----------------------------------------------------------------------
  subroutine obm_selftest
    ! imex_selftest = 1 with 'modal' (after imex_selftest_adj): per open face column, the boundary
    ! term's symmetry <x2, K x1>_V - <x1, K x2>_V, its Rayleigh quotient min <x, K x>_V/<x, x>_V
    ! (>= 0: positive semi-definite), the Jacobi term ob_kd against probing (single-face cells; max
    ! difference over the column's largest probed element, and per element with that element's size), and
    ! the consistency of the implicit face increment with the explicit part: g(x) for x = db n2k/n2t
    ! against -s P(db) (hydrostatic, both less their hf-mean), relative L2 (discretization level);
    ! one column (east edge, global j = 1; else the first open edge's) written to imex_obc_col.txt
    use param, only: lm, mm, nz, mynode, ocean_grid_comm, isw_corn, jsw_corn
    use grid, only: pm, pn
    use ocean_vars, only: hz, z_r
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max, mpi_min, mpi_sum, mpi_integer
    implicit none
    real(kind=8) :: x1(nz), x2(nz), y1(nz), y2(nz), xb(nz), gc(nz), p(nz), tc(nz), db(nz), kq(nz), loc(6),&
    &               glob(6), s12, s21, vv, ray, acc, gm, pm_, e1, e2, rmin, gmin, km, de, esz, eszg
    real(kind=8), parameter :: pi = 3.14159265358979323846_8
    integer(kind=4) :: e, l, la, lb, i, j, fi, fj, gi, gj, k, k0, nf, ierr, u_, ed, ld
    logical :: single
    loc = 0._8 ; rmin = huge(1._8) ; nf = 0 ; esz = 0._8
    ed = 0 ; ld = 0
    do e=1,4
      if (.not. ob_edge(e)) cycle
      call obm_lrange(e, la, lb)
      do l=la,lb
        if (ob_act(l,e) <= 0._8) cycle
        call obm_cell(e, l, i, j, fi, fj, gi, gj)
        nf = nf + 1
        do k=1,nz
          x1(k) = imex_hash01(isw_corn+i, jsw_corn+j, k, 11) - 0.5_8
          x2(k) = imex_hash01(isw_corn+i, jsw_corn+j, k, 12) - 0.5_8
        enddo
        call obm_col_apply(e, l, x1, y1)
        call obm_col_apply(e, l, x2, y2)
        s12 = 0._8 ; s21 = 0._8 ; ray = 0._8 ; vv = 0._8
        do k=1,nz
          s12 = s12 + Hz(i,j,k)/(pm(i,j)*pn(i,j))*x2(k)*y1(k)
          s21 = s21 + Hz(i,j,k)/(pm(i,j)*pn(i,j))*x1(k)*y2(k)
          ray = ray + Hz(i,j,k)/(pm(i,j)*pn(i,j))*x1(k)*y1(k)
          vv = vv + Hz(i,j,k)/(pm(i,j)*pn(i,j))*x1(k)*x1(k)
        enddo
        loc(1) = max(loc(1), abs(s12 - s21)/max(abs(s12), 1.e-300_8))
        rmin = min(rmin, ray/max(vv, 1.e-300_8))
        loc(2) = max(loc(2), ray/max(vv, 1.e-300_8))
        single = .true.                          ! a corner cell has two faces in ob_kd
        if (e <= 2) single = .not. ((ob_edge(3) .and. j == jb0) .or. (ob_edge(4) .and. j == jb1))
        if (e >= 3) single = .not. ((ob_edge(1) .and. i == ib0) .or. (ob_edge(2) .and. i == ib1))
        if (single) then
          do k0=1,nz
            xb = 0._8 ; xb(k0) = 1._8
            call obm_col_apply(e, l, xb, y1)
            kq(k0) = y1(k0)
          enddo
          km = 0._8                              ! the column's largest probed element
          do k=1,nz
            km = max(km, abs(kq(k)))
          enddo
          do k=1,nz
            loc(3) = max(loc(3), abs(kq(k) - ob_kd(i,j,k))/max(km, 1.e-300_8))
            de = abs(kq(k) - ob_kd(i,j,k))/max(abs(ob_kd(i,j,k)), 1.e-300_8)
            if (de > loc(6)) then                ! per element, and that element's size
              loc(6) = de ; esz = abs(ob_kd(i,j,k))/max(km, 1.e-300_8)
            end if
          enddo
        end if
        do k=1,nz                                ! consistency of g with the hydrostatic pressure
          db(k) = 1.e-3_8*cos(pi*(k - 0.5_8)/nz)*(1._8 + 0.3_8*sin(2._8*pi*k/nz))
          xb(k) = db(k)*ad_n2k(i,j,k)/ad_n2t(i,j,k)
        enddo
        call obm_gcol(e, l, xb, gc)
        acc = 0._8
        do k=nz,1,-1
          p(k) = -(acc + 0.5_8*db(k)*Hz(i,j,k)) ; acc = acc + db(k)*Hz(i,j,k)
        enddo
        gm = 0._8 ; pm_ = 0._8
        do k=1,nz
          gm = gm + ob_w(k,l,e)*gc(k) ; pm_ = pm_ + ob_w(k,l,e)*p(k)
        enddo
        e1 = 0._8 ; e2 = 0._8
        do k=1,nz
          e1 = e1 + ob_w(k,l,e)*((gc(k) - gm) + ob_sgn(e)*(p(k) - pm_))**2
          e2 = e2 + ob_w(k,l,e)*(p(k) - pm_)**2
        enddo
        loc(4) = max(loc(4), sqrt(e1/max(e2, 1.e-300_8)))
        if (ed == 0 .or. (e == 2 .and. jsw_corn+l == 1 .and. ed /= 2)) then
          ed = e ; ld = l
        end if
      enddo
    enddo
    loc(5) = -rmin
    call mpi_allreduce(loc, glob, 6, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    call mpi_allreduce(nf, k, 1, mpi_integer, mpi_sum, ocean_grid_comm, ierr)
    if (loc(6) /= glob(6)) esz = -1._8         ! the size of the element with the largest per-element value
    call mpi_allreduce(esz, eszg, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (mynode == 0) then
      write(*,'(1x,A,I6,A)') 'IMEX_SELFTEST modal OBC:', k, ' open face columns'
      write(*,'(1x,A,ES12.4)') 'IMEX_SELFTEST modal   symmetry max |<x2,K x1>-<x1,K x2>|/|<x2,K x1>| =', glob(1)
      write(*,'(1x,A,2ES12.4)') 'IMEX_SELFTEST modal   Rayleigh <x,Kx>/<x,x> min, max (>= 0) =', -glob(5),&
      &glob(2)
      write(*,'(1x,A,ES12.4,A,ES9.2,A,ES9.2,A)') 'IMEX_SELFTEST modal   Jacobi term vs probing, max |diff|/column'&
      &//' max =', glob(3), ' (per element', glob(6), ' at an element of', eszg, ' x the column max)'
      write(*,'(1x,A,ES12.4)') 'IMEX_SELFTEST modal   g(x) vs -s P(N2 x), max rel L2 =', glob(4)
    end if
    ! the production kernels (imex_pf_op8, imex_pf_op4, mode 0) against imex_adj_apply on a random x:
    ! max |q_pf - W M x| / max |W M x| over all cells and over the cells next to open faces
    call obm_selftest_pf
    ! one column to imex_obc_col.txt: the rank with the east edge at global j = 1, else any rank's
    ! first face when there is no east edge at all (written by every such rank, one line header)
    if (ed == 2 .and. jsw_corn+ld == 1) then
      call obm_dump(ed, ld)
    else if (ed > 0 .and. .not. any(ob_edge(2:2)) .and. ld == jb0 .and. mynode == 0) then
      call obm_dump(ed, ld)
    end if
  end subroutine obm_selftest

  subroutine obm_selftest_pf
    ! obm_selftest: imex_pf_op8 / imex_pf_op4 (mode 0, the solver's W-scaled operator with the open
    ! faces' term, FP64 and FP32 coefficient sets) against imex_adj_apply (W M x) on a random x
    use param, only: lm, mm, nz, mynode, ocean_grid_comm, isw_corn, jsw_corn
    use scalars, only: dt
    use ocean_vars, only: hz
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max
    implicit none
    real(kind=8), allocatable, dimension(:,:,:) :: xa, ma, bnd
    real(kind=8) :: c2, pq, dum, loc(4), glob(4), wmx, dq
    integer(kind=4) :: i, j, k, e, l, la, lb, fi, fj, gi, gj, ip, ierr
    allocate( xa(GLOBAL_2D_ARRAY,nz), ma(GLOBAL_2D_ARRAY,nz), bnd(GLOBAL_2D_ARRAY,1) )
    xa = 0._8 ; ma = 0._8 ; bnd = 0._8
    c2 = (imex_theta_c*dt)**2
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          xa(i,j,k) = act(i,j)*(imex_hash01(isw_corn+i, jsw_corn+j, k, 13) - 0.5_8)
        enddo
      enddo
    enddo
    call exchange_xxx(xa)
    do e=1,4
      if (.not. ob_edge(e)) cycle
      call obm_lrange(e, la, lb)
      do l=la,lb
        if (ob_act(l,e) <= 0._8) cycle
        call obm_cell(e, l, i, j, fi, fj, gi, gj)
        bnd(i,j,1) = 1._8
      enddo
    enddo
    call imex_adj_apply(xa, ma, c2, dum)
    do ip=8,4,-4
      if (ip == 8) then
        call imex_pf_setup8(1, c2, Hz)
        call imex_pf_op8(0, 0._8, 0._8, c2, xa, pf_q0, wk_z, wk_p, wk_r, wk_q, pf_rczk8, ad_czt, ad_czb,&
        &                ad_cu, ad_cv, Hz, pf_wr8, rshu, rshv, pq)
      else
        call imex_pf_setup4(1, c2, Hz)
        call imex_pf_op4(0, 0._8, 0._8, c2, xa, pf_q0, pf_z4, pf_p4, wk_r, pf_q4, pf_rczk4, pf_czt4, pf_czb4,&
        &                pf_cu4, pf_cv4, pf_hz4, pf_wr4, pf_ru4, pf_rv4, pq)
      end if
      loc = 0._8
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            wmx = darea(i,j)*Hz(i,j,k)*ma(i,j,k)
            dq = abs(pf_q0(i,j,k) - wmx)
            loc(1) = max(loc(1), dq) ; loc(2) = max(loc(2), abs(wmx))
            if (bnd(i,j,1) > 0._8) then
              loc(3) = max(loc(3), dq) ; loc(4) = max(loc(4), abs(wmx))
            end if
          enddo
        enddo
      enddo
      call mpi_allreduce(loc, glob, 4, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
      if (mynode == 0) write(*,'(1x,A,I1,A,ES12.4,A,ES12.4)') 'IMEX_SELFTEST modal   imex_pf_op', ip,&
      &' vs imex_adj_apply: max rel all cells', glob(1)/max(glob(2),1.e-300_8), '  boundary cells',&
      &glob(3)/max(glob(4),1.e-300_8)
    enddo
    deallocate(xa, ma, bnd)
  end subroutine obm_selftest_pf

  subroutine obm_dump(e, l)
    ! imex_obc_col.txt: one face column's inputs, modes and admittance (unit test against
    ! analysis/modal_obc/common.py): nz, M, e, global i j; per k: hf, cell Hz, N2w (interface k),
    ! z_r, b_ref; c_m; y_rem; Y (row k: the face velocity at k per unit pressure at k'); ob_kd; the
    ! consistency pair g(x), -s P(db) of obm_selftest
    use param, only: nz, isw_corn, jsw_corn
    use ocean_vars, only: hz, z_r
    implicit none
    integer(kind=4), intent(in) :: e, l
    real(kind=8) :: ym(nz,nz), xb(nz), tc(nz), n2, dz
    integer(kind=4) :: i, j, fi, fj, gi, gj, k, kk, iu
    call obm_cell(e, l, i, j, fi, fj, gi, gj)
    do kk=1,nz
      xb = 0._8 ; xb(kk) = 1._8
      call obm_y(e, l, xb, tc)
      ym(:,kk) = tc
    enddo
    open(newunit=iu, file='imex_obc_col.txt', status='replace', action='write')
    write(iu,'(5I8)') nz, ob_m, e, isw_corn+fi, jsw_corn+fj
    do k=1,nz
      n2 = 0._8
      if (k < nz) then
        dz = 0.5_8*(Hz(i,j,k) + Hz(i,j,k+1))
        n2 = max((ad_bb(i,j,k+1) - ad_bb(i,j,k))/dz, imex_n2_ref, imex_n2_reg)
      end if
      write(iu,'(I4,5ES25.16)') k, 0.5_8*(Hz(i,j,k) + Hz(gi,gj,k)), Hz(i,j,k), n2, z_r(i,j,k),&
      &ad_bb(i,j,k)
    enddo
    write(iu,'(20ES25.16)') ob_c(1:ob_m,l,e)
    write(iu,'(ES25.16)') ob_yr(l,e)
    do k=1,nz
      write(iu,'(*(ES25.16))') ym(k,:)
    enddo
    write(iu,'(*(ES25.16))') ob_kd(i,j,:)
    write(iu,'(*(ES25.16))') ob_w(:,l,e)
    close(iu)
  end subroutine obm_dump

  !----------------------------------------------------------------------
  subroutine imex_tlap(i)
    ! cost breakdown: tmr(i) += time since the last lap (i = 0: start)
    !DIR$ ATTRIBUTES NOINLINE :: imex_tlap
    use mpi_f08, only: mpi_wtime
    implicit none
    integer(kind=4), intent(in) :: i
    real(kind=8) :: t
    t = mpi_wtime()
    if (i > 0) tmr(i) = tmr(i) + (t - tlast)
    tlast = t
  end subroutine imex_tlap

  !----------------------------------------------------------------------
  subroutine tq_start
    use mpi_f08, only: mpi_wtime
    implicit none
    tq_t0 = mpi_wtime()
  end subroutine tq_start
  subroutine tq_mark(id)
    ! tq(id) += time since the last mark (or tq_start)
    use mpi_f08, only: mpi_wtime
    implicit none
    integer(kind=4), intent(in) :: id
    real(kind=8) :: t
    t = mpi_wtime()
    tq(id) = tq(id) + (t - tq_t0)
    tq_t0 = t
  end subroutine tq_mark

  !----------------------------------------------------------------------
  subroutine imex_tm_print
    ! end of the run (imex_shift_levels): the cost breakdown, max over ranks [s]
    !DIR$ ATTRIBUTES NOINLINE :: imex_tm_print
    use param, only: mynode, ocean_grid_comm
    use scalars, only: ntimes
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max
    implicit none
    real(kind=8) :: g(10), gq(ntq)
    integer(kind=4) :: ierr, i
    call mpi_allreduce(tmr, g, 10, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (mynode == 0) write(*,'(1x,A,10F9.3)') 'IMEX_COST [s, max rank] rhs setup(incl bref) bref pcg correct'&
    &//' other_in_solve resolve step2d_pass>=2 step2d_pass1 -:', g
    call mpi_allreduce(tq, gq, ntq, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (mynode == 0) then
      write(*,'(1x,A,I6,A)') 'IMEX_COST2 [ms per step, max rank over', ntimes, ' steps]:'
      do i=1,ntq
        if (gq(i) > 0._8) write(*,'(1x,A,1x,A14,F9.3)') 'IMEX_COST2', tq_name(i), 1.e3_8*gq(i)/max(ntimes,1)
      enddo
      if (pcm_nbuild > 0) write(*,'(1x,A,I7,A,F8.2,A,F9.3)') 'IMEX_COST3 preconditioner builds', pcm_nbuild,&
      &  ', probe applications per build', pcm_napp/real(pcm_nbuild,8), ', probe ms per build (max rank)',&
      &  1.e3_8*gq(39)/real(pcm_nbuild,8)
    end if
    if (pcm_on) call pcm_tm_print
  end subroutine imex_tm_print

  !----------------------------------------------------------------------
  integer(kind=4) function imex_nbref() result(nb)
    ! The b_ref rebuild cadence in steps: nint(3600 imex_bref_hours/dt)
    use scalars, only: dt
    implicit none
    nb = max(1, nint(3600._8*imex_bref_hours/dt))
  end function imex_nbref

  !----------------------------------------------------------------------
  logical function imex_bref_due() result(due)
    ! .true. when this step's imex_adj_setup rebuilds b_ref (its reuse test, negated)
    use scalars, only: iic
    implicit none
    integer(kind=4) :: nb
    nb = imex_nbref()
    due = .not. (nb > 1 .and. allocated(bref_sav) .and. iic - bref_last < nb&
    &            .and. iic >= bref_last)
  end function imex_bref_due

  !----------------------------------------------------------------------
  real(kind=8) function bre_model_xinf() result(xinf)
    ! x_inf of imex_bref_trigger (check_settings): the residual x = r - 1 (the actual N2 = r times the operator's,
    ! uniform) at which the one-mode model of the IMEX step goes unstable in the stiff limit, for the weights in
    ! effect. The model is one vertical mode and one horizontal wave with the state (u, b, u^n-1, b^n-1, the memory
    ! term), the operator response W (= omega dt, here 1e4), the actual response r W and the pressure gradient -W:
    ! the predictor (theta_p, phi, LF-AM3 with gamma = imex_am3_crv/2) and the corrector (theta_c, mu, nu, rho), with
    ! imex_corr_adv's X (the residual (r - 1) W and the predictor's non-wave change). Its spectral radius from the
    ! norm of G^(2^40) (repeated squaring, normalised at each squaring); r by bisection on [1, 12] (x_inf = 11 when
    ! the model is stable up to 12). Set B: 0.3096; theta_c 0.7: 0.2695; imex_corr_adv = 0: 1/(2 theta_c).
    implicit none
    real(kind=8), parameter :: wst = 1.e4_8, xmax = 11._8
    real(kind=8) :: lo, hi, xm
    integer(kind=4) :: it
    if (lrho(1._8 + xmax) <= 1.e-10_8) then
      xinf = xmax
      return
    end if
    lo = 0._8 ; hi = xmax
    do it=1,50
      xm = 0.5_8*(lo + hi)
      if (lrho(1._8 + xm) > 1.e-10_8) then
        hi = xm
      else
        lo = xm
      end if
    enddo
    xinf = hi
  contains
    real(kind=8) function lrho(r)
      ! the log of the spectral radius of the one-step matrix at N2 ratio r
      real(kind=8), intent(in) :: r
      real(kind=8) :: g(5,5), a(5,5), s
      integer(kind=4) :: i
      call gmat(r, g)
      a = g ; lrho = 0._8
      do i=0,39
        s = maxval(abs(a))
        a = a/s ; lrho = lrho + log(s)/2._8**i
        a = matmul(a, a)
      enddo
      lrho = lrho + log(maxval(abs(a)))/2._8**40
    end function lrho
    subroutine gmat(r, g)
      ! the one-step matrix: row i the new state variable i as a combination of the old ones
      real(kind=8), intent(in) :: r
      real(kind=8), intent(out) :: g(5,5)
      real(kind=8), dimension(5) :: u, b, uo, bo, q, fpe, us, fp, dps, bs, x, d0, u1, fc, b1, q1
      real(kind=8) :: gam, dtau, cs, cb, tp, ph, tc, rr, ra, pg, key
      u = 0._8 ; b = 0._8 ; uo = 0._8 ; bo = 0._8 ; q = 0._8
      u(1) = 1._8 ; b(2) = 1._8 ; uo(3) = 1._8 ; bo(4) = 1._8 ; q(5) = 1._8
      gam = 0.5_8*imex_am3_crv
      dtau = 1._8 - 2._8*gam ; cs = 0.5_8 + 2._8*gam ; cb = 0.5_8 - 2._8*gam
      tp = imex_theta_p ; ph = imex_phi ; tc = imex_theta_c
      rr = wst ; ra = r*wst ; pg = -wst ; key = dble(imex_corr_adv)
      fpe = ph*u + (1._8 - tp - ph)*uo                                       ! predictor transport, explicit part
      us = (cs*u + cb*uo + dtau*pg*((tp + ph)*b + (1._8 - tp - ph)*bo) + tp*dtau*pg*(dtau*rr*fpe - cb*q))&
      &    /(1._8 - tp**2*dtau**2*pg*rr)                                     ! u*
      fp = tp*us + fpe
      dps = dtau*rr*fp - cb*q                                                ! the predictor's memory term
      bs = cs*b + cb*bo + dtau*ra*fp                                         ! b*
      x = key*((ra - rr)*us - (bs - b - dps))                                ! imex_corr_adv's X
      d0 = rr*(imex_mu*us + imex_nu*u + imex_rho*uo) - dps + x
      u1 = (u + pg*((tc + imex_mu)*bs + imex_nu*b + imex_rho*bo) + tc*pg*d0)/(1._8 - tc**2*pg*rr)
      fc = tc*u1 + imex_mu*us + imex_nu*u + imex_rho*uo
      b1 = b + ra*fc
      q1 = dps + tc*rr*u1 + d0
      g(1,:) = u1 ; g(2,:) = b1 ; g(3,:) = u ; g(4,:) = b ; g(5,:) = q1
    end subroutine gmat
  end function bre_model_xinf

  !----------------------------------------------------------------------
  subroutine bre_weights
    ! imex_adj_setup, after imex_eta_setup(1) (at every operator setup: the b_ref rebuilds and imex_rst_replay with
    ! the setup lag, every step without it): the weights of the exposure E (imex_bref_exposure). Per active column,
    ! from the operator's N2op = ad_n2t and Hz: the WKB coordinate zeta(k) = (sum_{k' < k} sqrt(N2op) Hz + sqrt(N2op)
    ! Hz(k)/2)/T, T = sum_k sqrt(N2op) Hz; for m = 1..3 w_m = sin(m pi zeta), c_m = T/(m pi), W_m^2 = (c_m dt)^2
    ! 4 (pm^2 + pn^2) (the (pi, pi) wave), S_m = sum_k N2op w_m^2 Hz and
    !   a(k, m) = w_m^2 Hz/S_m W_m^2/(W_m^2 + 2)/x_inf,   E_m = sum_k a(k, m) (N2act - N2raw)(k),
    ! N2 centred on the current z_r. The sigma levels stretch uniformly with zeta, so the current spacing is the
    ! operator's (dza) times hz0/Hz(nz) of the column, and E_m = (sum_k bre_c(k, m) (rho_b(k+1) - rho_b(k-1))
    ! - bre_er(m)) bre_h0/Hz(nz) with bre_c = -g/rho0 a dza, bre_er = sum_k a dza (b_ref(k+1) - b_ref(k-1)) and
    ! bre_h0 = Hz(nz) at the setup (one-sided differences at k = 1 and nz, as dza): per step only rho_b and the
    ! weights are read.
    ! Columns within bre_nedge = 2 cells of an open physical edge are left out (weights 0, not in the maximum): their
    ! b* is set within the step by the boundary values (the corrector's UP3 advection reaches two cells, the tracer
    ! OBC and the sponge act there), so their residual measures the boundary data's mismatch, not the staleness of
    ! b_ref, and the one-column model of the grid-scale wave does not hold at a boundary row (with the open edges
    ! counted, a Gulf of Mexico nest at 1350 s had its largest E in the first two rows on 19 % of the steps).
    use ocean_vars, only: hz
    use grid, only: pm, pn
    use scalars, only: dt, g, rho0
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), parameter :: pi = 3.14159265358979323846_8
    real(kind=8) :: zc(nz), sq, tot, so, wm2, fac, er
    integer(kind=4) :: i, j, k, m
    if (.not. allocated(bre_c)) then
      allocate( bre_c(GLOBAL_2D_ARRAY,nz,3), bre_w2(GLOBAL_2D_ARRAY,3), bre_er(GLOBAL_2D_ARRAY,3),&
      &         bre_h0(GLOBAL_2D_ARRAY) )
      bre_c = 0._8 ; bre_w2 = 0._8 ; bre_er = 0._8 ; bre_h0 = 1._8   ! (act is static: inactive columns stay 0)
    end if
    do j=jb0,jb1
      do i=ib0,ib1
        if (act(i,j) <= 0._8 .or. bre_edge(i, j)) cycle
        tot = 0._8
        do k=1,nz
          sq = sqrt(ad_n2t(i,j,k))*Hz(i,j,k)
          zc(k) = tot + 0.5_8*sq ; tot = tot + sq
        enddo
        do m=1,3
          so = 0._8
          do k=1,nz
            bre_c(i,j,k,m) = sin(dble(m)*pi*zc(k)/tot)**2*Hz(i,j,k)
            so = so + ad_n2t(i,j,k)*bre_c(i,j,k,m)
          enddo
          wm2 = (tot/(dble(m)*pi)*dt)**2*4._8*(pm(i,j)**2 + pn(i,j)**2)
          fac = wm2/((wm2 + 2._8)*so*bre_xinf)
          er = 0._8
          do k=1,nz
            bre_c(i,j,k,m) = bre_c(i,j,k,m)*fac*dza(i,j,k)
            er = er + bre_c(i,j,k,m)*(ad_bb(i,j,min(k+1,nz)) - ad_bb(i,j,max(k-1,1)))
            bre_c(i,j,k,m) = -g/rho0*bre_c(i,j,k,m)
          enddo
          bre_er(i,j,m) = er ; bre_w2(i,j,m) = wm2
        enddo
        bre_h0(i,j) = Hz(i,j,nz)
      enddo
    enddo
  contains
    logical function bre_edge(i, j)
      ! the column lies within bre_nedge cells of an open physical edge: left out of E (weights and W^2 stay 0)
      use param, only: llm, mmm, isw_corn, jsw_corn
      integer(kind=4), intent(in) :: i, j
      integer(kind=4), parameter :: bre_nedge = 2
      bre_edge = .false.
      if (obc_west) then
        if (isw_corn + i <= bre_nedge) bre_edge = .true.
      endif
      if (obc_east) then
        if (isw_corn + i > llm - bre_nedge) bre_edge = .true.
      endif
      if (obc_south) then
        if (jsw_corn + j <= bre_nedge) bre_edge = .true.
      endif
      if (obc_north) then
        if (jsw_corn + j > mmm - bre_nedge) bre_edge = .true.
      endif
    end function bre_edge
  end subroutine bre_weights

  !----------------------------------------------------------------------
  subroutine bre_weights_eos
    ! (SL_EOSB, SL_KAPPA) imex_eos = 2: a copy of bre_weights (see there), after imex_eos_setup2 (ad_n2t = kappa
    ! N1ref: the modes and S_m of kappa N1ref), in which the residual is the column's rho1 N2 against its value at the
    ! rebuild, weighted by kappa = N_c/N_1s (SL_ADIAB.md sec. 6c.1; ad_n2t eos_c1s = kappa, eos_c1s = 1/N1ref):
    !   E_m = sum_k a(k, m) kappa(k) (N1(b*)(k) - eos_n1(k)),
    ! so bre_c = -g/rho0 a kappa dza and bre_er = sum_k a kappa eos_n1. imex_bref_exposure is unchanged.
    use ocean_vars, only: hz
    use grid, only: pm, pn
    use scalars, only: dt, g, rho0
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), parameter :: pi = 3.14159265358979323846_8
    real(kind=8) :: zc(nz), sq, tot, so, wm2, fac, er, t
    integer(kind=4) :: i, j, k, m
    if (.not. allocated(bre_c)) then
      allocate( bre_c(GLOBAL_2D_ARRAY,nz,3), bre_w2(GLOBAL_2D_ARRAY,3), bre_er(GLOBAL_2D_ARRAY,3),&
      &         bre_h0(GLOBAL_2D_ARRAY) )
      bre_c = 0._8 ; bre_w2 = 0._8 ; bre_er = 0._8 ; bre_h0 = 1._8   ! (act is static: inactive columns stay 0)
    end if
    do j=jb0,jb1
      do i=ib0,ib1
        if (act(i,j) <= 0._8 .or. bre_edge(i, j)) cycle
        tot = 0._8
        do k=1,nz
          sq = sqrt(ad_n2t(i,j,k))*Hz(i,j,k)
          zc(k) = tot + 0.5_8*sq ; tot = tot + sq
        enddo
        do m=1,3
          so = 0._8
          do k=1,nz
            bre_c(i,j,k,m) = sin(dble(m)*pi*zc(k)/tot)**2*Hz(i,j,k)
            so = so + ad_n2t(i,j,k)*bre_c(i,j,k,m)
          enddo
          wm2 = (tot/(dble(m)*pi)*dt)**2*4._8*(pm(i,j)**2 + pn(i,j)**2)
          fac = wm2/((wm2 + 2._8)*so*bre_xinf)
          er = 0._8
          do k=1,nz
            t = bre_c(i,j,k,m)*fac*ad_n2t(i,j,k)*eos_c1s(i,j,k)   ! a kappa, kappa = N_c/N_1s
            er = er + t*eos_n1(i,j,k)
            bre_c(i,j,k,m) = -g/rho0*t*dza(i,j,k)
          enddo
          bre_er(i,j,m) = er ; bre_w2(i,j,m) = wm2
        enddo
        bre_h0(i,j) = Hz(i,j,nz)
      enddo
    enddo
  contains
    logical function bre_edge(i, j)
      ! the column lies within bre_nedge cells of an open physical edge: left out of E (weights and W^2 stay 0)
      use param, only: llm, mmm, isw_corn, jsw_corn
      integer(kind=4), intent(in) :: i, j
      integer(kind=4), parameter :: bre_nedge = 2
      bre_edge = .false.
      ! (SL_PORT1: obc_* of OPEN_BOUNDARY_SETTINGS were the cpp keys OBC_WEST, OBC_EAST, OBC_SOUTH, OBC_NORTH)
      if (obc_west .and. isw_corn + i <= bre_nedge) bre_edge = .true.
      if (obc_east .and. isw_corn + i > llm - bre_nedge) bre_edge = .true.
      if (obc_south .and. jsw_corn + j <= bre_nedge) bre_edge = .true.
      if (obc_north .and. jsw_corn + j > mmm - bre_nedge) bre_edge = .true.
    end function bre_edge
  end subroutine bre_weights_eos

  !----------------------------------------------------------------------
  subroutine imex_bref_exposure
    ! eos = 'nonlinear': rho_b is rho1; eos = 'linear': rho (imex_bref_exposure_b)
    use eos_vars, only: rho1, rho
    use numerics_settings_mod, only: nonlin_eos
    implicit none
    if (nonlin_eos) then
      call imex_bref_exposure_b(rho1)
    else
      call imex_bref_exposure_b(rho)
    endif
  end subroutine imex_bref_exposure

  subroutine imex_bref_exposure_b(rhob)
    ! Corrector (imex_solve_stage, after imex_step_setup), every step and every setting: the exposure of each
    ! active column (not within two cells of an open edge, bre_weights) to the stale b_ref (imex_bref_trigger),
    !   E = max_m sum_k a(k, m) [N2(b*) - N2(b_ref)](k)   (a and its folded form: bre_weights),
    ! N2 centred on the current z_r (one-sided in the bottom and top cells; bre_weights), b* = -g rho_b/rho0
    ! (rho_eos after set_HUV1, as imex_advb_rhs reads it), b_ref = ad_bb; its largest
    ! value over the domain by one MPI_Allreduce (max) of one number: the same on every rank, and independent of
    ! the tiling (each column's sum runs over k in the same order on any tiling). With imex_bref_trigger > 0, a
    ! value above it at a b_ref age of at least imex_bref_minhours (and not due at the next step anyway) ages b_ref
    ! so that the next step rebuilds it (imex_bref_due): the age is in the restart file, so an exact restart
    ! repeats the rebuild. Rank 0 prints an IMEX_BREF_DEMAND line. Cost: one pass over rho_b and the three
    ! weights per step.
    !DIR$ ATTRIBUTES NOINLINE :: imex_bref_exposure_b
    use ocean_vars, only: hz
    use scalars, only: iic, dt
    use param, only: lm, mm, nz, mynode, ocean_grid_comm, isw_corn, jsw_corn
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: rhob   ! rho1 or rho (imex_bref_exposure)
    real(kind=8) :: dr, f, e, el(1), eg(1), lc(4), es(ib0:ib1,3)
    integer(kind=4) :: i, j, k, kp, km, m, ierr, nb, age
    el(1) = -huge(1._8) ; lc = -huge(1._8)
    do j=jb0,jb1                                     ! row by row; each column's sum runs over k ascending
      do i=ib0,ib1
        es(i,1) = 0._8 ; es(i,2) = 0._8 ; es(i,3) = 0._8
      enddo
      do k=1,nz
        kp = min(k+1,nz) ; km = max(k-1,1)
        do i=ib0,ib1
          dr = rhob(i,j,kp) - rhob(i,j,km)
          es(i,1) = es(i,1) + bre_c(i,j,k,1)*dr
          es(i,2) = es(i,2) + bre_c(i,j,k,2)*dr
          es(i,3) = es(i,3) + bre_c(i,j,k,3)*dr
        enddo
      enddo
      do i=ib0,ib1
        if (bre_w2(i,j,1) <= 0._8) cycle             ! inactive or open-edge column (bre_weights)
        f = bre_h0(i,j)/Hz(i,j,nz)                   ! the operator's level spacing over the current one
        do m=1,3
          e = (es(i,m) - bre_er(i,j,m))*f
          if (e > el(1)) then
            el(1) = e ; lc = [dble(isw_corn+i), dble(jsw_corn+j), dble(m), bre_w2(i,j,m)]
          end if
        enddo
      enddo
    enddo
    call tq_mark(34)
    call mpi_allreduce(el, eg, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    call tq_mark(35)
    age = iic - bref_last
    do m=1,3                                         ! the trackers (IMEX line, rebuild, run)
      if (eg(1) > bre_tv(m)) then
        bre_tv(m) = eg(1) ; bre_ts(m) = iic ; bre_ta(m) = age ; bre_tl(:,m) = -huge(1._8)
        if (el(1) == eg(1)) bre_tl(:,m) = lc
      end if
    enddo
    if (imex_bref_trigger <= 0._8) return
    nb = imex_nbref()
    if (eg(1) > imex_bref_trigger .and. dble(age)*dt >= 3600._8*imex_bref_minhours .and. age + 1 < nb) then
      bref_last = iic + 1 - nb                       ! due at the next step
      bre_ndem = bre_ndem + 1 ; bre_dem = .true. ; bre_dage = age + 1
      if (mynode == 0 .and. imex_dlev >= 2) write(*,'(1x,A,I8,A,F8.4,A,F8.4,A,F7.2,A,I6)') 'IMEX_BREF_DEMAND', iic, ' E', eg(1),&
      &' > imex_bref_trigger', imex_bref_trigger, ' at b_ref age', dble(age)*dt/3600._8,&
      &' h: b_ref rebuilt at the next step; demands', bre_ndem
    end if
  end subroutine imex_bref_exposure_b

  !----------------------------------------------------------------------
  subroutine bre_rebuild_line
    ! imex_adj_setup, at a b_ref rebuild (not at imex_rst_replay): the IMEX_BREF_E line (rank 0, every
    ! imex_verbose) of the largest exposure since the last rebuild, with the reason of this one (cadence:
    ! imex_bref_hours; demand: imex_bref_trigger; after a restart a demand of the restart step shows as cadence)
    ! and the age of b_ref. Nothing at the run's first build or a forced one. Collective.
    use scalars, only: iic, dt
    implicit none
    character(len=96) :: what
    integer(kind=4) :: age
    if (allocated(bref_sav) .and. bref_last /= -100000000) then
      bre_nreb = bre_nreb + 1
      age = iic - bref_last
      if (bre_dem) age = bre_dage
      write(what,'(A,A,A,F7.2,A)') 'rebuild (', trim(merge('demand ', 'cadence', bre_dem)), ') at b_ref age',&
      &dble(age)*dt/3600._8, ' h; since the last rebuild'
      if (imex_dlev >= 2) call bre_line(2, trim(what))   ! the rebuild line from level 2 on
    end if
    bre_dem = .false. ; bre_tv(2) = -huge(1._8) ; bre_tl(:,2) = -huge(1._8)
  end subroutine bre_rebuild_line

  !----------------------------------------------------------------------
  subroutine bre_line(m, what)
    ! IMEX_BREF_E line (rank 0) of the largest exposure E (bre_tv) since the last IMEX line (m = 1), since the last
    ! b_ref rebuild (2) or in the run (3, with the rebuild and demand counts): E, e = E x_inf, the step and the
    ! b_ref age, the column (global i, j) and mode, the mode's residual x_m (e = x_m W^2/(W^2 + 2)) and W. Trackers
    ! 1 and 2 then restart. Collective: the location is taken from the lowest rank that holds it.
    use scalars, only: iic, dt
    use param, only: mynode, ocean_grid_comm
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_integer, mpi_min, mpi_sum
    implicit none
    integer(kind=4), intent(in) :: m
    character(len=*), intent(in) :: what
    real(kind=8) :: lc(4), lg(4)
    integer(kind=4) :: cand, gcand, ierr
    if (.not. imex_solver_enabled) return
    cand = huge(1)
    if (bre_tl(1,m) > -huge(1._8)) cand = mynode
    call mpi_allreduce(cand, gcand, 1, mpi_integer, mpi_min, ocean_grid_comm, ierr)
    lc = 0._8
    if (mynode == gcand) lc = bre_tl(:,m)
    call mpi_allreduce(lc, lg, 4, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    if (mynode == 0) then
      if (bre_tv(m) > -huge(1._8)) then
        write(*,'(1x,A,I8,1x,A,A,F8.4,A,F8.4,A,I8,A,F7.2,A,2I5,A,I2,A,F8.4,A,F7.2)') 'IMEX_BREF_E', iic, what,&
        &': max E', bre_tv(m), ' (e', bre_tv(m)*bre_xinf, ') at step', bre_ts(m), ', b_ref age',&
        &dble(bre_ta(m))*dt/3600._8, ' h, (i,j)', nint(lg(1:2)), ' mode', nint(lg(3)), ', x_m',&
        &bre_tv(m)*bre_xinf*(lg(4) + 2._8)/max(lg(4), 1.e-300_8), ' W', sqrt(lg(4))
      else
        write(*,'(1x,A,I8,1x,A,A)') 'IMEX_BREF_E', iic, what, ': no corrector step'
      end if
      if (m == 3) write(*,'(1x,A,I8,A,I6,A,I6,A,F8.4,A,F8.4,A)') 'IMEX_BREF_E', iic, ' run: b_ref rebuilds',&
      &bre_nreb, ' after the first,', bre_ndem, ' on demand (imex_bref_trigger', imex_bref_trigger, ', e',&
      &imex_bref_trigger*bre_xinf, '; 0 off)'
    end if
    if (m < 3) then
      bre_tv(m) = -huge(1._8) ; bre_tl(:,m) = -huge(1._8)
    end if
  end subroutine bre_line

  !----------------------------------------------------------------------
  subroutine imex_adj_setup
    ! eos = 'nonlinear': rho_b is rho1; eos = 'linear': rho (imex_adj_setup_b)
    use eos_vars, only: rho1, rho
    use numerics_settings_mod, only: nonlin_eos
    implicit none
    if (nonlin_eos) then
      call imex_adj_setup_b(rho1)
    else
      call imex_adj_setup_b(rho)
    endif
  end subroutine imex_adj_setup

  subroutine imex_adj_setup_b(rhob)
    ! Per-step coefficients of D (after the rest of imex_step_setup):
    ! bb = -g rho_b/rho0 (rho1 or rho, by eos) with halos; n2c = max(dza
    ! (bb(k+1)-bb(k-1)), imex_n2_min); en2 = act pm pn/(Hz n2c); cz, cu,
    ! cv the interface and face values of bb; dd = diag(D D^T), exact, from
    ! the column structure of D (each face column contributes an nz x nz
    ! block that is a rank-1 update of a triangular pattern).
    use scalars, only: g, rho0, iic
    use ocean_vars, only: hz
    use grid, only: pm, pn
    use grid, only: umask, vmask
    use roms_mpi, only: exchange_xxx
    use param, only: lm, mm, nz, ocean_grid_comm
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: rhob   ! rho1 or rho (imex_adj_setup)
    real(kind=8), dimension(GLOBAL_2D_ARRAY) :: fd, gr
    real(kind=8), dimension(0:nz) :: dlt
    real(kind=8) :: hk, hkp, hkm, hkp2, rh, tlin, tp, tm, loc(2), glob(2), bref
    integer(kind=4) :: i, j, k, kp, km, i0, i1, j0, j1, ierr, nbref
    logical :: clip

    ! with nbref > 1 (imex_bref_hours): b_ref is rebuilt from the
    ! state every nbref steps and reused (bref_sav, with halos and the N2raw
    ! of the taper) in between; everything derived from it below is refreshed
    ! every step (Hz, z_r change)
    nbref = imex_nbref()
    if (rst_replay .or. (nbref > 1 .and. allocated(bref_sav) .and. iic - bref_last < nbref&
    &   .and. iic >= bref_last)) then              ! (rst_replay: imex_rst_replay, b_ref from the file)
      ad_bb = bref_sav
      call tq_mark(4)
    else
    call bre_rebuild_line                    ! (IMEX_BREF_E: the exposure since the last rebuild)
    ! bb relative to its domain mean: D of a projected transport does not see
    ! a constant (div F + dW = 0), and the shift keeps the flux differences
    ! well conditioned
    if (redu_on) then                        ! imex_redu: per-column partials, rd_sum
      do j=jb0,jb1
        do i=ib0,ib1
          rd_c(i,j,1) = 0._8 ; rd_c(i,j,2) = 0._8
        enddo
      enddo
      do k=1,nz
        do j=jb0,jb1
          !DIR$ NOVECTOR
          do i=ib0,ib1
            rd_c(i,j,1) = rd_c(i,j,1) + act(i,j)*rhob(i,j,k)
            rd_c(i,j,2) = rd_c(i,j,2) + act(i,j)
          enddo
        enddo
      enddo
      call rd_sum(2, glob)
    else
    loc = 0._8
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          loc(1) = loc(1) + act(i,j)*rhob(i,j,k)
          loc(2) = loc(2) + act(i,j)
        enddo
      enddo
    enddo
    call mpi_allreduce(loc, glob, 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    end if
    bref = glob(1)/max(glob(2), 1._8)
    call tq_mark(2)
    ad_bb = 0._8
    ! the owned cells and, at open physical edges, the ghost row/column
    ! beyond (rho_eos fills it from the boundary tracers: the face values of
    ! b at the boundary faces are the model's, imex_bcoef)
    i0 = ib0 ; i1 = ib1 ; j0 = jb0 ; j1 = jb1
    if (w_edge) i0 = ib0-1
    if (e_edge) i1 = ib1+1
    if (s_edge) j0 = jb0-1
    if (n_edge) j1 = jb1+1
    do k=1,nz
      do j=j0,j1
        do i=i0,i1
          ad_bb(i,j,k) = -g/rho0*(rhob(i,j,k) - bref)
        enddo
      enddo
    enddo
    if (.not. act_exchanged) then            ! act is static: its halo copy once
      ad_act = act
      call exchange_xxx(ad_act)
      act_exchanged = .true.
    end if
    call exchange_xxx(ad_bb)
    call tq_mark(3)
    call imex_bref_build                   ! operator background b_ref
    if (imex_eos >= 1) call imex_eos_build   ! (SL_EOSB) the column's own N2 (SL_KAPPA: 2 too)
    if (.not. allocated(bref_sav)) then
      allocate( bref_sav(GLOBAL_2D_ARRAY,nz) ) ; bref_sav = 0._8
    end if
    bref_sav = ad_bb ; bref_last = iic
    end if
    ! (ad_n2c, ad_en2, ad_n2k, ad_n2t are set by imex_eta_setup: the adjoint
    ! mode's only unknown is eta)
    if (imex_eos == 2) then                  ! (SL_KAPPA) kappa N1ref and the scaling by kappa
      call imex_eos_setup2
    else
      call imex_eta_setup(1)                   ! kernels without N2
    end if
    if (imex_eos >= 1) then                  ! (SL_EOSB) E's residual weighted by kappa (SL_KAPPA: 2 too)
      call bre_weights_eos
    else
      call bre_weights                         ! the weights of the exposure E (from the operator's N2 and Hz)
    end if
    call tq_mark(8)
    call imex_bcoef(ad_bb, ad_cu, ad_cv, ad_cz)
    call imex_cz_split(.true.)
    call tq_mark(9)
    clip = (imex_corr_adv == 1 .and. imex_corr_adv_clip > 0._8)
    if (clip .and. .not. allocated(ad_xc)) allocate( ad_xc(GLOBAL_2D_ARRAY,nz) )
    call adj_diag                            ! (and the cap ad_xc of imex_corr_adv_clip)
    if (clip .and. imex_verbose >= 1 .and. imex_dlev >= 2) call imex_clip_line
    call tq_mark(10)
    call imex_eta_setup(2)                   ! rhs and diagonal weights
    if (imex_obc_modal) call obm_build       ! 'modal': modes, admittances and the Jacobi term
    call tq_mark(11)
  contains
    subroutine adj_diag
      ! dd(k) = V_c(k) sum_f sum_k' D(k,k')^2 / V_f(k'). For one face column
      ! (unit velocity at k', sign s): D(k,k') = -en2(k) s a(k') x
      !   [k'<k: A(k) | k'=k: B(k) | k'>k: gam(k)],  a = Hz_f dn_f,
      !   gam = -c rho + cz(k) P(k) - cz(k-1) P(k-1),  rho = Hz_f/sum Hz_f,
      !   P the prefix sum of rho, A = gam - cz(k) + cz(k-1), B = gam + c - cz(k);
      ! a^2/V_f = Hz_f dn_f/dm_f = q.
      ! (the vertical term with each cell's floored interface values czt, czb: imex_cz_split)
      ! clip (imex_corr_adv_clip > 0): the cap ad_xc of X (imex_advb_rhs), the |X| at which the cell's own
      ! response to X alone, eta = X N2/(N2 + c2 dd) (N2 = ad_n2t, c2 = (theta_c dt)^2), moves its faces
      ! through its along-level coupling by imex_corr_adv_clip dx/dt:
      !   sqrt(c2 dd_h) N2/(N2 + c2 dd) |X| = imex_corr_adv_clip/(dt max(pm, pn)),
      ! dd_h = dd without the cell's vertical term (czt = czb = b_cell: dl = c_face - b_cell along the level),
      ! so that sqrt(c2 dd_h) is the rms over the faces of theta_c dt |c_face - b_cell| pm (taper included).
      ! Large only where dd_h is large against N2 (a cell stiff along the level); huge where dd_h = 0 and
      ! in inactive cells. A function of the operator's arrays only, so imex_rst_replay rebuilds it.
      use ocean_vars, only: hz
      use scalars, only: dt
      real(kind=8), dimension(nz) :: cf, hf, q, sh
      real(kind=8) :: rs, qq(0:nz), pr(0:nz), gam, aa, bq, dl, c2c, kh, gx
      integer(kind=4) :: i, j, k, m, ii, jj
      ad_dd = 0._8
      if (clip) ad_xc = huge(1._8)
      c2c = (imex_theta_c*dt)**2
      do j=jb0,jb1
        do i=ib0,ib1
          if (act(i,j) <= 0._8) cycle
          if (clip) sh = 0._8
          do m=1,4
            select case (m)
            case (1, 2)                                  ! west, east u-face
              ii = i + (m-1) ; jj = j
              if (cxo(ii,jj) <= 0._8) cycle
              do k=1,nz
                hf(k) = 0.5_8*(Hz(ii,jj,k)+Hz(ii-1,jj,k)) ; cf(k) = ad_cu(ii,jj,k)
                q(k) = hf(k)*cxo(ii,jj)
              enddo
              rs = rshu(ii,jj)
            case default                                 ! south, north v-face
              ii = i ; jj = j + (m-3)
              if (cyo(ii,jj) <= 0._8) cycle
              do k=1,nz
                hf(k) = 0.5_8*(Hz(ii,jj,k)+Hz(ii,jj-1,k)) ; cf(k) = ad_cv(ii,jj,k)
                q(k) = hf(k)*cyo(ii,jj)
              enddo
              rs = rshv(ii,jj)
            end select
            qq(0) = 0._8 ; pr(0) = 0._8
            do k=1,nz
              qq(k) = qq(k-1) + q(k)
              pr(k) = pr(k-1) + hf(k)*rs
            enddo
            do k=1,nz
              gam = -cf(k)*hf(k)*rs + ad_czt(i,j,k)*pr(k) - ad_czb(i,j,k)*pr(k-1)
              aa = gam - ad_czt(i,j,k) + ad_czb(i,j,k)
              bq = gam + cf(k) - ad_czt(i,j,k)
              ad_dd(i,j,k) = ad_dd(i,j,k) + aa*aa*qq(k-1) + bq*bq*q(k) + gam*gam*(qq(nz)-qq(k))
            enddo
            if (clip) then                               ! dd_h: czt = czb = b_cell, so aa = gam
              do k=1,nz
                dl = cf(k) - ad_bb(i,j,k)
                gam = -dl*hf(k)*rs ; bq = gam + dl
                sh(k) = sh(k) + gam*gam*(qq(nz)-q(k)) + bq*bq*q(k)
              enddo
            end if
          enddo
          do k=1,nz
            ad_dd(i,j,k) = ad_dd(i,j,k)*pm(i,j)*pn(i,j)/(Hz(i,j,k)*ad_n2k(i,j,k)**2)
          enddo
          if (clip) then
            do k=1,nz
              kh = c2c*pm(i,j)*pn(i,j)/(Hz(i,j,k)*ad_n2k(i,j,k)**2*ad_n2t(i,j,k))*sh(k)   ! c2 dd_h/N2
              gx = sqrt(max(kh, 0._8)*ad_n2t(i,j,k))*ad_n2t(i,j,k)/(ad_n2t(i,j,k) + c2c*ad_dd(i,j,k))
              if (gx > 0._8) ad_xc(i,j,k) = imex_corr_adv_clip/(dt*max(pm(i,j), pn(i,j))*gx)
            enddo
          end if
        enddo
      enddo
    end subroutine adj_diag
  end subroutine imex_adj_setup_b

  !----------------------------------------------------------------------
  subroutine imex_clip_line
    ! imex_corr_adv_clip, imex_verbose >= 1 (rank 0; at each operator rebuild and at the end of the run):
    ! the cell-steps whose X was clipped since the last line, of all active cell-steps
    use scalars, only: iic
    use param, only: mynode, ocean_grid_comm
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum
    implicit none
    real(kind=8) :: glob(2)
    integer(kind=4) :: ierr
    call mpi_allreduce(xc_cnt, glob, 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    xc_cnt = 0._8
    if (mynode == 0) write(*,'(1x,A,I8,A,ES11.4,A,ES11.4)') 'IMEX_CLIP', iic,&
    &' cell-steps with X clipped since the last line', glob(1), ' of', glob(2)
  end subroutine imex_clip_line

  !----------------------------------------------------------------------
  subroutine imex_cz_split(flo)
    ! Each cell's top and bottom interface values of b_ref for the vertical
    ! term of D_b: czt(k) = cz(k), czb(k) = cz(k-1) (cz(0) = cz(nz) = 0). With
    ! flo: the N2 floor on these coefficients only.
    ! Both 'lift' and 'incr' add buoyancy to b_ref by column-dependent amounts
    ! after the smoothing, which creates artificial along-level gradients of
    ! b_ref over slopes (the face values cu, cv and the horizontal differences
    ! of D_b see them). 'coef' leaves b_ref, cu and cv as smoothed and floors
    ! the vertical restoring cell by cell: czt(k) - b(k) >= imex_n2_ref Hz/2
    ! (k < nz) and b(k) - czb(k) >= imex_n2_ref Hz/2 (k > 1), so czt - czb >=
    ! imex_n2_ref Hz; with the operator N2 n2t >= imex_n2_ref (imex_eta_setup).
    ! D_b keeps its flux form with these cell-sided values: d = -en2 [div_h(c
    ! F) + czt(k) W(k) - czb(k) W(k-1)], equal to the advective form with each
    ! cell's own b(k) (sum_f F + W(k) - W(k-1) = 0), so the shifted values add
    ! no horizontal term. D^T, the exact diagonal, the column blocks and the
    ! fused kernels use the same czt, czb. Unchanged values where no floor
    ! binds; the taper keeps the raw N2 (ad_n2raw).
    !DIR$ ATTRIBUTES NOINLINE :: imex_cz_split
    use ocean_vars, only: hz
    use param, only: nz
    implicit none
    logical, intent(in) :: flo
    integer(kind=4) :: i, j, k
    real(kind=8) :: fh
    do k=1,nz
      do j=jb0-1,jb1+1
        do i=ib0-1,ib1+1
          ad_czt(i,j,k) = ad_cz(i,j,k) ; ad_czb(i,j,k) = ad_cz(i,j,k-1)
        enddo
      enddo
    enddo
    if (.not. flo) return
    do k=1,nz
      do j=jb0-1,jb1+1
        do i=ib0-1,ib1+1
          if (ad_act(i,j) <= 0._8) cycle
          fh = 0.5_8*imex_n2_ref*Hz(i,j,k)
          if (k < nz) then
            if (ad_cz(i,j,k) - ad_bb(i,j,k) < fh) ad_czt(i,j,k) = ad_bb(i,j,k) + fh
          end if
          if (k > 1) then
            if (ad_bb(i,j,k) - ad_cz(i,j,k-1) < fh) ad_czb(i,j,k) = ad_bb(i,j,k) - fh
          end if
        enddo
      enddo
    enddo
  end subroutine imex_cz_split

  !----------------------------------------------------------------------
  subroutine imex_bcoef(bb, cu, cv, cz)
    ! Interface and face values of a cell field bb (current halos, two
    ! rows) as the model's tracer advection reconstructs them: cz(k), k =
    ! 1..nz-1, the thickness-aware C4 interface values of t_vadv_c4 (cz(0) =
    ! cz(nz) = 0) on the tile's columns and one halo column/row; cu, cv the
    ! centred 4th-order face values of compute_horiz_tracer_fluxes.h without
    ! UPSTREAM_TS (edge extrapolation and masks as there) at the faces
    ! ib0:ib1+1 x jb0:jb1 and ib0:ib1 x jb0:jb1+1. Linear in bb.
    use ocean_vars, only: hz
    use grid, only: umask, vmask
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: bb
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: cu, cv
    real(kind=8), dimension(GLOBAL_2D_ARRAY,0:nz), intent(inout) :: cz
    real(kind=8), dimension(GLOBAL_2D_ARRAY) :: fd, gr
    real(kind=8), dimension(0:nz) :: dlt
    real(kind=8) :: hk, hkp, hkm, hkp2, rh, tlin, tp, tm
    integer(kind=4) :: i, j, k, i0, i1, j0, j1

    do j=jb0-1,jb1+1
      do i=ib0-1,ib1+1
        ! thickness-aware C4 interface values (advection: t_vadv_c4)
        dlt(0) = 0._8 ; dlt(nz) = 0._8
        do k=1,nz-1
          dlt(k) = (bb(i,j,k+1)-bb(i,j,k))/max(Hz(i,j,k)+Hz(i,j,k+1), 1.d-30)
        enddo
        cz(i,j,0) = 0._8 ; cz(i,j,nz) = 0._8
        do k=1,nz-1
          hk = Hz(i,j,k) ; hkp = Hz(i,j,k+1)
          hkm = hk
          if (k >= 2) hkm = Hz(i,j,k-1)
          hkp2 = hkp
          if (k <= nz-2) hkp2 = Hz(i,j,k+2)
          rh = 1._8/max(hk+hkp, 1.d-30)
          tlin = (hkp*bb(i,j,k) + hk*bb(i,j,k+1))*rh
          tp = tlin - hk*hkp/max(hkm+hk+hkp, 1.d-30)*(dlt(k)-dlt(k-1))
          tm = tlin - hk*hkp/max(hk+hkp+hkp2, 1.d-30)*(dlt(k+1)-dlt(k))
          cz(i,j,k) = 0.5_8*(tp+tm)
        enddo
      enddo
    enddo
    ! centred 4th-order face values (compute_horiz_tracer_fluxes.h, no UPSTREAM_TS)
    i0 = ib0-1 ; i1 = ib1+2
    if (w_edge) i0 = ib0
    if (e_edge) i1 = ib1+1
    j0 = jb0-1 ; j1 = jb1+2
    if (s_edge) j0 = jb0
    if (n_edge) j1 = jb1+1
    do k=1,nz
      do j=jb0,jb1
        do i=i0,i1
          fd(i,j) = bb(i,j,k)-bb(i-1,j,k)
          fd(i,j) = fd(i,j)*umask(i,j)
        enddo
        if (w_edge) fd(ib0-1,j) = fd(ib0,j)
        if (e_edge) fd(ib1+2,j) = fd(ib1+1,j)
        do i=ib0-1,ib1+1
          gr(i,j) = 0.5_8*(fd(i+1,j)+fd(i,j))
        enddo
        do i=ib0,ib1+1
          cu(i,j,k) = 0.5_8*( bb(i,j,k)+bb(i-1,j,k) - 0.3333333333333333_8*(gr(i,j)-gr(i-1,j)) )
        enddo
      enddo
      do j=j0,j1
        do i=ib0,ib1
          fd(i,j) = bb(i,j,k)-bb(i,j-1,k)
          fd(i,j) = fd(i,j)*vmask(i,j)
        enddo
      enddo
      if (s_edge) fd(ib0:ib1,jb0-1) = fd(ib0:ib1,jb0)
      if (n_edge) fd(ib0:ib1,jb1+2) = fd(ib0:ib1,jb1+1)
      do j=jb0-1,jb1+1
        do i=ib0,ib1
          gr(i,j) = 0.5_8*(fd(i,j+1)+fd(i,j))
        enddo
      enddo
      do j=jb0,jb1+1
        do i=ib0,ib1
          cv(i,j,k) = 0.5_8*( bb(i,j,k)+bb(i,j-1,k) - 0.3333333333333333_8*(gr(i,j)-gr(i,j-1)) )
        enddo
      enddo
    enddo
  end subroutine imex_bcoef

  !----------------------------------------------------------------------
  subroutine imex_adj_core(fu, fv, d)
    ! d = D on the tile's cells from projected transports fu (u-faces
    ! ib0:ib1+1 x jb0:jb1) and fv (v-faces ib0:ib1 x jb0:jb1+1):
    ! d = -en2 [ div_h(c F) + cz(k) W(k) - cz(k-1) W(k-1) ],
    ! W(k) = W(k-1) - div_h F(k), W(0) = W(nz) = 0 (omega of F, no Wi).
    ! imex_adj_core_redis: the unprojected variant (rhs_full).
    ! (the vertical term with each cell's floored interface values czt, czb: imex_cz_split)
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: fu, fv
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: d
    real(kind=8) :: w, wm
    integer(kind=4) :: i, j, k
    do j=jb0,jb1
      do i=ib0,ib1
        wm = 0._8
        do k=1,nz
          w = 0._8
          if (k < nz) w = wm - ( fu(i+1,j,k)-fu(i,j,k) + fv(i,j+1,k)-fv(i,j,k) )
          d(i,j,k) = -ad_en2(i,j,k)*( ad_cu(i+1,j,k)*fu(i+1,j,k) - ad_cu(i,j,k)*fu(i,j,k)&
          &        + ad_cv(i,j+1,k)*fv(i,j+1,k) - ad_cv(i,j,k)*fv(i,j,k)&
          &        + ad_czt(i,j,k)*w - ad_czb(i,j,k)*wm )
          wm = w
        enddo
      enddo
    enddo
  end subroutine imex_adj_core

  !----------------------------------------------------------------------
  subroutine imex_adj_d(uf, vf, d)
    ! d = D(uf, vf): face velocities (open faces ib0:ib1+1 x jb0:jb1 and
    ! ib0:ib1 x jb0:jb1+1) -> transport Hz_u dn_u u, Hz_u-weighted column
    ! mean removed -> imex_adj_core.
    use param, only: lm, mm, nz
    use grid, only: dn_u, dm_v
    use ocean_vars, only: hz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: uf, vf
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: d
    real(kind=8), dimension(GLOBAL_2D_ARRAY) :: sf
    real(kind=8) :: fm
    integer(kind=4) :: i, j, k
    sf = 0._8
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          fm = merge(1._8, 0._8, cxo(i,j) > 0._8)
          ad_fu(i,j,k) = fm*0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)*uf(i,j,k)
          sf(i,j) = sf(i,j) + ad_fu(i,j,k)
        enddo
      enddo
    enddo
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          ad_fu(i,j,k) = ad_fu(i,j,k) - 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*sf(i,j)*rshu(i,j)
        enddo
      enddo
    enddo
    sf = 0._8
    do k=1,nz
      do j=jb0,jb1+1
        do i=ib0,ib1
          fm = merge(1._8, 0._8, cyo(i,j) > 0._8)
          ad_fv(i,j,k) = fm*0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*dm_v(i,j)*vf(i,j,k)
          sf(i,j) = sf(i,j) + ad_fv(i,j,k)
        enddo
      enddo
    enddo
    do k=1,nz
      do j=jb0,jb1+1
        do i=ib0,ib1
          ad_fv(i,j,k) = ad_fv(i,j,k) - 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*sf(i,j)*rshv(i,j)
        enddo
      enddo
    enddo
    call imex_adj_core(ad_fu, ad_fv, d)
  end subroutine imex_adj_d

  !----------------------------------------------------------------------
  subroutine imex_adj_dt(y, uf, vf)
    ! (uf, vf) = D^T y, the transpose of imex_adj_d in the volume-weighted
    ! products: y (cells, with current halos) -> V y -> transpose of the
    ! cell formula (z = -en2 V y; W-adjoint wb(k) = cz(k) (z(k)-z(k+1));
    ! div-adjoint db(k) = -sum_{k'>=k} wb(k')) on the tile's columns and one
    ! halo column/row, gathered at the faces ib0:ib1+1 / jb0:jb1+1 from both
    ! adjacent columns; transpose of the projection (Hz_u-weighted mean of
    ! the face values removed); transpose of the transport build / V_u.
    ! (the vertical term with each cell's floored interface values czt, czb: imex_cz_split)
    use param, only: lm, mm, nz
    use grid, only: dm_u, dn_v
    use ocean_vars, only: hz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: y
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: uf, vf
    real(kind=8), dimension(GLOBAL_2D_ARRAY) :: sf
    real(kind=8) :: acc, fm
    integer(kind=4) :: i, j, k

    do j=jb0-1,jb1+1
      do i=ib0-1,ib1+1
        do k=1,nz
          ad_zc(i,j,k) = -ad_act(i,j)*y(i,j,k)/ad_n2k(i,j,k)     ! -en2 V y
        enddo
        acc = 0._8
        ad_dbar(i,j,nz) = 0._8
        do k=nz-1,1,-1
          acc = acc + ad_czt(i,j,k)*ad_zc(i,j,k) - ad_czb(i,j,k+1)*ad_zc(i,j,k+1)
          ad_dbar(i,j,k) = -acc
        enddo
      enddo
    enddo
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          uf(i,j,k) = ad_cu(i,j,k)*(ad_zc(i-1,j,k) - ad_zc(i,j,k)) + ad_dbar(i-1,j,k) - ad_dbar(i,j,k)
        enddo
      enddo
      do j=jb0,jb1+1
        do i=ib0,ib1
          vf(i,j,k) = ad_cv(i,j,k)*(ad_zc(i,j-1,k) - ad_zc(i,j,k)) + ad_dbar(i,j-1,k) - ad_dbar(i,j,k)
        enddo
      enddo
    enddo
    sf = 0._8
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          sf(i,j) = sf(i,j) + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*uf(i,j,k)
        enddo
      enddo
    enddo
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          fm = merge(1._8, 0._8, cxo(i,j) > 0._8)
          uf(i,j,k) = fm*(uf(i,j,k) - sf(i,j)*rshu(i,j))/dm_u(i,j)
        enddo
      enddo
    enddo
    sf = 0._8
    do k=1,nz
      do j=jb0,jb1+1
        do i=ib0,ib1
          sf(i,j) = sf(i,j) + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*vf(i,j,k)
        enddo
      enddo
    enddo
    do k=1,nz
      do j=jb0,jb1+1
        do i=ib0,ib1
          fm = merge(1._8, 0._8, cyo(i,j) > 0._8)
          vf(i,j,k) = fm*(vf(i,j,k) - sf(i,j)*rshv(i,j))/dn_v(i,j)
        enddo
      enddo
    enddo
  end subroutine imex_adj_dt

  !----------------------------------------------------------------------
  subroutine imex_adj_apply(x, mx, c2, xmx)
    ! mx = M x = x/n2c + c2 D D^T x on the active cells; x needs current
    ! halos. xmx returns the local part of <x, M x> (volume-weighted).
    use param, only: lm, mm, nz
    use mpi_f08, only: mpi_wtime
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: x
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: mx
    real(kind=8), intent(in) :: c2
    real(kind=8), intent(out) :: xmx
    real(kind=8) :: t0
    t0 = mpi_wtime()
    call imex_adj_apply_fused(x, mx, c2, xmx)
    op_tapply = op_tapply + (mpi_wtime() - t0) ; op_napply = op_napply + 1._8
  end subroutine imex_adj_apply

  !----------------------------------------------------------------------
  subroutine imex_adj_apply_fused(x, mx, c2, xmx)
    ! M x = x/n2c + c2 D D^T x in one pass over the tile, row by row (the
    ! operator of imex_adj_apply, equal to rounding): imex_adj_apply_fused_coef,
    ! with imex_setup_lag imex_adj_apply_fused_coef_l.
    !DIR$ ATTRIBUTES NOINLINE :: imex_adj_apply_fused
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: x
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: mx
    real(kind=8), intent(in) :: c2
    real(kind=8), intent(out) :: xmx
    if (lag_on) then                     ! imex_setup_lag: Hz, rshu, rshv of the rebuild step
      call imex_adj_apply_fused_coef_l(x, mx, c2, xmx)
    else
      call imex_adj_apply_fused_coef(x, mx, c2, xmx)
    end if
  end subroutine imex_adj_apply_fused

  subroutine imex_adj_apply_fused_coef(x, mx, c2, xmx)
    ! The vertical term of D with each cell's floored interface values czt, czb (imex_cz_split).
    ! M x = x/n2c + c2 D D^T x in one pass over the tile, row by row (the
    ! operator of imex_adj_apply, equal to rounding). For each row j the
    ! transpose's column quantities zc = -act x/n2k and dbar(k) = -sum_{k'>=k}
    ! cz(k')(zc(k') - zc(k'+1)) are formed in row buffers (rows j-1, j, j+1,
    ! columns ib0-1:ib1+1; x needs current halos), the face values g of D^T x
    ! at the row's u-faces and its north v-faces, and directly the face
    ! transports of D, F = Hz_f cxo (g - gbar), gbar the Hz_f-weighted column
    ! mean of g (the transpose's projection; D's own projection of F is then
    ! the identity, to rounding, and is skipped); then D on the row's cells
    ! (vertical recursion of W) and mx. No 3-D intermediate is written.
    ! Arrays read per cell: x, n2k, cz, cu, cv, Hz, en2, n2c; written: mx.
    !DIR$ ATTRIBUTES NOINLINE :: imex_adj_apply_fused_coef
    use param, only: lm, mm, nz
    use ocean_vars, only: hz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: x
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: mx
    real(kind=8), intent(in) :: c2
    real(kind=8), intent(out) :: xmx
    real(kind=8), allocatable, save :: zr(:,:,:), db(:,:,:), fu(:,:), fvs(:,:), fvn(:,:), g(:,:), sg(:), wm(:)
    integer(kind=4), save :: na0 = 0, na1 = -1
    integer(kind=4) :: i, j, k, ia, ib, r0, r1, r2, rt
    real(kind=8) :: w, dv, hf
    ia = ib0 - 1 ; ib = ib1 + 1
    if (.not. allocated(zr) .or. na0 /= ia .or. na1 /= ib) then
      if (allocated(zr)) deallocate(zr, db, fu, fvs, fvn, g, sg, wm)
      allocate( zr(ia:ib,nz,3), db(ia:ib,nz,3), fu(ia:ib,nz), fvs(ia:ib,nz), fvn(ia:ib,nz),&
      &         g(ia:ib,nz), sg(ia:ib), wm(ia:ib) )
      na0 = ia ; na1 = ib
    end if
    xmx = 0._8
    r0 = 1 ; r1 = 2 ; r2 = 3                 ! buffer slots of rows j-1, j, j+1
    call col_row(jb0-1, r0)
    call col_row(jb0, r1)
    call vfaces(jb0, r0, r1, fvs)            ! south faces of row jb0
    do j=jb0,jb1
      call col_row(j+1, r2)
      call vfaces(j+1, r1, r2, fvn)          ! north faces of row j
      ! u-faces of row j: g, gbar, F
      sg = 0._8
      do k=1,nz
        do i=ib0,ib1+1
          g(i,k) = ad_cu(i,j,k)*(zr(i-1,k,r1) - zr(i,k,r1)) + db(i-1,k,r1) - db(i,k,r1)
          sg(i) = sg(i) + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*g(i,k)
        enddo
      enddo
      do i=ib0,ib1+1
        sg(i) = sg(i)*rshu(i,j)
      enddo
      do k=1,nz
        do i=ib0,ib1+1
          fu(i,k) = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*cxo(i,j)*(g(i,k) - sg(i))
        enddo
      enddo
      if (imex_obc_modal) call obm_ufx(j, ia, ib, g, fu, c2)   ! 'modal': open u-faces
      ! D on the row's cells, and mx
      wm = 0._8
      do k=1,nz
        do i=ib0,ib1
          dv = fu(i+1,k) - fu(i,k) + fvn(i,k) - fvs(i,k)
          w = 0._8
          if (k < nz) w = wm(i) - dv
          hf = -ad_en2(i,j,k)*( ad_cu(i+1,j,k)*fu(i+1,k) - ad_cu(i,j,k)*fu(i,k)&
          &  + ad_cv(i,j+1,k)*fvn(i,k) - ad_cv(i,j,k)*fvs(i,k)&
          &  + ad_czt(i,j,k)*w - ad_czb(i,j,k)*wm(i) )
          wm(i) = w
          mx(i,j,k) = act(i,j)*( x(i,j,k)/ad_n2c(i,j,k) + c2*hf )
          xmx = xmx + darea(i,j)*Hz(i,j,k)*x(i,j,k)*mx(i,j,k)
        enddo
      enddo
      fvs = fvn
      rt = r0 ; r0 = r1 ; r1 = r2 ; r2 = rt  ! rotate row slots
    enddo
  contains
    subroutine col_row(jr, rs)
      ! zc and dbar of row jr, columns ib0-1:ib1+1, into slot rs
      integer(kind=4), intent(in) :: jr, rs
      integer(kind=4) :: ii, kk
      do kk=1,nz
        do ii=ia,ib
          zr(ii,kk,rs) = -ad_act(ii,jr)*x(ii,jr,kk)/ad_n2k(ii,jr,kk)
        enddo
      enddo
      do ii=ia,ib
        db(ii,nz,rs) = 0._8 ; sg(ii) = 0._8
      enddo
      do kk=nz-1,1,-1
        do ii=ia,ib
          sg(ii) = sg(ii) + ad_czt(ii,jr,kk)*zr(ii,kk,rs) - ad_czb(ii,jr,kk+1)*zr(ii,kk+1,rs)
          db(ii,kk,rs) = -sg(ii)
        enddo
      enddo
    end subroutine col_row
    subroutine vfaces(jf, rsl, rsh, f)
      ! F at the v-faces of row jf (between rows jf-1 in slot rsl and jf in rsh)
      integer(kind=4), intent(in) :: jf, rsl, rsh
      real(kind=8), intent(out) :: f(ia:ib,nz)
      integer(kind=4) :: ii, kk
      sg = 0._8
      do kk=1,nz
        do ii=ib0,ib1
          g(ii,kk) = ad_cv(ii,jf,kk)*(zr(ii,kk,rsl) - zr(ii,kk,rsh)) + db(ii,kk,rsl) - db(ii,kk,rsh)
          sg(ii) = sg(ii) + 0.5_8*(Hz(ii,jf,kk)+Hz(ii,jf-1,kk))*g(ii,kk)
        enddo
      enddo
      do ii=ib0,ib1
        sg(ii) = sg(ii)*rshv(ii,jf)
      enddo
      do kk=1,nz
        do ii=ib0,ib1
          f(ii,kk) = 0.5_8*(Hz(ii,jf,kk)+Hz(ii,jf-1,kk))*cyo(ii,jf)*(g(ii,kk) - sg(ii))
        enddo
      enddo
      if (imex_obc_modal) call obm_vfx(jf, ia, ib, g, f, c2)   ! 'modal': open v-faces
    end subroutine vfaces
  end subroutine imex_adj_apply_fused_coef

  !----------------------------------------------------------------------
  subroutine imex_adj_apply_fused_coef_l(x, mx, c2, xmx)
    ! imex_setup_lag = 1 copy of imex_adj_apply_fused_coef: Hz, rshu, rshv of the b_ref
    ! rebuild step (hz_op, rshu_op, rshv_op); arithmetic unchanged
    ! The vertical term of D with each cell's floored interface values czt, czb (imex_cz_split).
    ! M x = x/n2c + c2 D D^T x in one pass over the tile, row by row (the
    ! operator of imex_adj_apply, equal to rounding). For each row j the
    ! transpose's column quantities zc = -act x/n2k and dbar(k) = -sum_{k'>=k}
    ! cz(k')(zc(k') - zc(k'+1)) are formed in row buffers (rows j-1, j, j+1,
    ! columns ib0-1:ib1+1; x needs current halos), the face values g of D^T x
    ! at the row's u-faces and its north v-faces, and directly the face
    ! transports of D, F = Hz_f cxo (g - gbar), gbar the Hz_f-weighted column
    ! mean of g (the transpose's projection; D's own projection of F is then
    ! the identity, to rounding, and is skipped); then D on the row's cells
    ! (vertical recursion of W) and mx. No 3-D intermediate is written.
    ! Arrays read per cell: x, n2k, cz, cu, cv, Hz, en2, n2c; written: mx.
    !DIR$ ATTRIBUTES NOINLINE :: imex_adj_apply_fused_coef_l
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: x
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: mx
    real(kind=8), intent(in) :: c2
    real(kind=8), intent(out) :: xmx
    real(kind=8), allocatable, save :: zr(:,:,:), db(:,:,:), fu(:,:), fvs(:,:), fvn(:,:), g(:,:), sg(:), wm(:)
    integer(kind=4), save :: na0 = 0, na1 = -1
    integer(kind=4) :: i, j, k, ia, ib, r0, r1, r2, rt
    real(kind=8) :: w, dv, hf
    ia = ib0 - 1 ; ib = ib1 + 1
    if (.not. allocated(zr) .or. na0 /= ia .or. na1 /= ib) then
      if (allocated(zr)) deallocate(zr, db, fu, fvs, fvn, g, sg, wm)
      allocate( zr(ia:ib,nz,3), db(ia:ib,nz,3), fu(ia:ib,nz), fvs(ia:ib,nz), fvn(ia:ib,nz),&
      &         g(ia:ib,nz), sg(ia:ib), wm(ia:ib) )
      na0 = ia ; na1 = ib
    end if
    xmx = 0._8
    r0 = 1 ; r1 = 2 ; r2 = 3                 ! buffer slots of rows j-1, j, j+1
    call col_row(jb0-1, r0)
    call col_row(jb0, r1)
    call vfaces(jb0, r0, r1, fvs)            ! south faces of row jb0
    do j=jb0,jb1
      call col_row(j+1, r2)
      call vfaces(j+1, r1, r2, fvn)          ! north faces of row j
      ! u-faces of row j: g, gbar, F
      sg = 0._8
      do k=1,nz
        do i=ib0,ib1+1
          g(i,k) = ad_cu(i,j,k)*(zr(i-1,k,r1) - zr(i,k,r1)) + db(i-1,k,r1) - db(i,k,r1)
          sg(i) = sg(i) + 0.5_8*(hz_op(i,j,k)+hz_op(i-1,j,k))*g(i,k)
        enddo
      enddo
      do i=ib0,ib1+1
        sg(i) = sg(i)*rshu_op(i,j)
      enddo
      do k=1,nz
        do i=ib0,ib1+1
          fu(i,k) = 0.5_8*(hz_op(i,j,k)+hz_op(i-1,j,k))*cxo(i,j)*(g(i,k) - sg(i))
        enddo
      enddo
      if (imex_obc_modal) call obm_ufx(j, ia, ib, g, fu, c2)   ! 'modal': open u-faces
      ! D on the row's cells, and mx
      wm = 0._8
      do k=1,nz
        do i=ib0,ib1
          dv = fu(i+1,k) - fu(i,k) + fvn(i,k) - fvs(i,k)
          w = 0._8
          if (k < nz) w = wm(i) - dv
          hf = -ad_en2(i,j,k)*( ad_cu(i+1,j,k)*fu(i+1,k) - ad_cu(i,j,k)*fu(i,k)&
          &  + ad_cv(i,j+1,k)*fvn(i,k) - ad_cv(i,j,k)*fvs(i,k)&
          &  + ad_czt(i,j,k)*w - ad_czb(i,j,k)*wm(i) )
          wm(i) = w
          mx(i,j,k) = act(i,j)*( x(i,j,k)/ad_n2c(i,j,k) + c2*hf )
          xmx = xmx + darea(i,j)*hz_op(i,j,k)*x(i,j,k)*mx(i,j,k)
        enddo
      enddo
      fvs = fvn
      rt = r0 ; r0 = r1 ; r1 = r2 ; r2 = rt  ! rotate row slots
    enddo
  contains
    subroutine col_row(jr, rs)
      ! zc and dbar of row jr, columns ib0-1:ib1+1, into slot rs
      integer(kind=4), intent(in) :: jr, rs
      integer(kind=4) :: ii, kk
      do kk=1,nz
        do ii=ia,ib
          zr(ii,kk,rs) = -ad_act(ii,jr)*x(ii,jr,kk)/ad_n2k(ii,jr,kk)
        enddo
      enddo
      do ii=ia,ib
        db(ii,nz,rs) = 0._8 ; sg(ii) = 0._8
      enddo
      do kk=nz-1,1,-1
        do ii=ia,ib
          sg(ii) = sg(ii) + ad_czt(ii,jr,kk)*zr(ii,kk,rs) - ad_czb(ii,jr,kk+1)*zr(ii,kk+1,rs)
          db(ii,kk,rs) = -sg(ii)
        enddo
      enddo
    end subroutine col_row
    subroutine vfaces(jf, rsl, rsh, f)
      ! F at the v-faces of row jf (between rows jf-1 in slot rsl and jf in rsh)
      integer(kind=4), intent(in) :: jf, rsl, rsh
      real(kind=8), intent(out) :: f(ia:ib,nz)
      integer(kind=4) :: ii, kk
      sg = 0._8
      do kk=1,nz
        do ii=ib0,ib1
          g(ii,kk) = ad_cv(ii,jf,kk)*(zr(ii,kk,rsl) - zr(ii,kk,rsh)) + db(ii,kk,rsl) - db(ii,kk,rsh)
          sg(ii) = sg(ii) + 0.5_8*(hz_op(ii,jf,kk)+hz_op(ii,jf-1,kk))*g(ii,kk)
        enddo
      enddo
      do ii=ib0,ib1
        sg(ii) = sg(ii)*rshv_op(ii,jf)
      enddo
      do kk=1,nz
        do ii=ib0,ib1
          f(ii,kk) = 0.5_8*(hz_op(ii,jf,kk)+hz_op(ii,jf-1,kk))*cyo(ii,jf)*(g(ii,kk) - sg(ii))
        enddo
      enddo
      if (imex_obc_modal) call obm_vfx(jf, ia, ib, g, f, c2)   ! 'modal': open v-faces
    end subroutine vfaces
  end subroutine imex_adj_apply_fused_coef_l

  !----------------------------------------------------------------------
  subroutine imex_adj_precond(r, z, c2, rz, rr)
    ! Jacobi: z = r/diag(M), diag(M) = 1/n2c + c2 dd (exact). Local parts
    ! of <r,z> and <r,r>.
    use param, only: lm, mm, nz
    use ocean_vars, only: hz
    use mpi_f08, only: mpi_wtime
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: r
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: z
    real(kind=8), intent(in) :: c2
    real(kind=8), intent(out) :: rz, rr
    integer(kind=4) :: i, j, k
    real(kind=8) :: t0
    t0 = mpi_wtime()
    if (lag_on) then                        ! imex_setup_lag: volume weights of the rebuild step
      call imex_adj_precond_l(r, z, c2, rz, rr)
      return
    end if
    rz = 0._8 ; rr = 0._8
    if (imex_obc_modal .and. c2 > 0._8) then        ! 'modal': + theta dt ob_kd (the boundary term)
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            z(i,j,k) = act(i,j)*r(i,j,k)/(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k) + sqrt(c2)*ob_kd(i,j,k))
            rz = rz + darea(i,j)*Hz(i,j,k)*r(i,j,k)*z(i,j,k)
            rr = rr + darea(i,j)*Hz(i,j,k)*r(i,j,k)*r(i,j,k)
          enddo
        enddo
      enddo
      pc_tapply = pc_tapply + (mpi_wtime() - t0) ; pc_napply = pc_napply + 1._8
      return
    end if
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          z(i,j,k) = act(i,j)*r(i,j,k)/(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k))
          rz = rz + darea(i,j)*Hz(i,j,k)*r(i,j,k)*z(i,j,k)
          rr = rr + darea(i,j)*Hz(i,j,k)*r(i,j,k)*r(i,j,k)
        enddo
      enddo
    enddo
    pc_tapply = pc_tapply + (mpi_wtime() - t0) ; pc_napply = pc_napply + 1._8
  end subroutine imex_adj_precond

  !----------------------------------------------------------------------
  subroutine imex_adj_precond_l(r, z, c2, rz, rr)
    ! imex_setup_lag = 1 copy of imex_adj_precond (Jacobi only): volume weights
    ! darea hz_op of the b_ref rebuild step; arithmetic unchanged
    ! Jacobi: z = r/diag(M), diag(M) = 1/n2c + c2 dd (exact). Local parts
    ! of <r,z> and <r,r>.
    use param, only: lm, mm, nz
    use mpi_f08, only: mpi_wtime
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: r
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: z
    real(kind=8), intent(in) :: c2
    real(kind=8), intent(out) :: rz, rr
    integer(kind=4) :: i, j, k
    real(kind=8) :: t0
    t0 = mpi_wtime()
    rz = 0._8 ; rr = 0._8
    if (imex_obc_modal .and. c2 > 0._8) then        ! 'modal': + theta dt ob_kd (the boundary term)
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            z(i,j,k) = act(i,j)*r(i,j,k)/(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k) + sqrt(c2)*ob_kd(i,j,k))
            rz = rz + darea(i,j)*hz_op(i,j,k)*r(i,j,k)*z(i,j,k)
            rr = rr + darea(i,j)*hz_op(i,j,k)*r(i,j,k)*r(i,j,k)
          enddo
        enddo
      enddo
      pc_tapply = pc_tapply + (mpi_wtime() - t0) ; pc_napply = pc_napply + 1._8
      return
    end if
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          z(i,j,k) = act(i,j)*r(i,j,k)/(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k))
          rz = rz + darea(i,j)*hz_op(i,j,k)*r(i,j,k)*z(i,j,k)
          rr = rr + darea(i,j)*hz_op(i,j,k)*r(i,j,k)*r(i,j,k)
        enddo
      enddo
    enddo
    pc_tapply = pc_tapply + (mpi_wtime() - t0) ; pc_napply = pc_napply + 1._8
  end subroutine imex_adj_precond_l

  !----------------------------------------------------------------------
  subroutine imex_dinv_setup(c2)
    ! Jacobi: dinv = act/diag(M) = act/(1/n2c + c2 dd), once per set of
    ! coefficients and c2 (every call while a self-test may change them)
    !DIR$ ATTRIBUTES NOINLINE :: imex_dinv_setup
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), intent(in) :: c2
    integer(kind=4) :: i, j, k
    if (dinv_version == coef_version .and. dinv_c2 == c2 .and. imex_selftest == 0) return
    if (.not. allocated(dinv)) then
      allocate( dinv(GLOBAL_2D_ARRAY,nz) ) ; dinv = 0._8
    end if
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          dinv(i,j,k) = act(i,j)/(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k))
        enddo
      enddo
    enddo
    if (imex_obc_modal .and. c2 > 0._8) then        ! 'modal': + theta dt ob_kd on the boundary cells
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            if (ob_kd(i,j,k) > 0._8) dinv(i,j,k) = act(i,j)/(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k)&
            &                                         + sqrt(c2)*ob_kd(i,j,k))
          enddo
        enddo
      enddo
    end if
    dinv_version = coef_version ; dinv_c2 = c2
  end subroutine imex_dinv_setup

  !----------------------------------------------------------------------
  subroutine imex_pcg_warm(stage, b, x, c2, tol, maxit, iters, resid)
    ! imex_warm = 1: the stage solve from a guess x0 = x_{n-1}, the stage's previous
    ! solution, as imex_pcg's initial guess (residual b - M x0, the stop
    ! rescaled to the same absolute one as a cold solve). Cold on the first
    ! step.
    !DIR$ ATTRIBUTES NOINLINE :: imex_pcg_warm
    use param, only: lm, mm, nz
    implicit none
    integer(kind=4), intent(in) :: stage, maxit
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: b
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: x
    real(kind=8), intent(in) :: c2, tol
    integer(kind=4), intent(out) :: iters
    real(kind=8), intent(out) :: resid
    ! (the history pw_h1, pw_nh is module state: the exact restart writes and reads it)
    if (.not. allocated(pw_h1)) then
      allocate( pw_h1(GLOBAL_2D_ARRAY,nz,2) ) ; pw_h1 = 0._8
    end if
    if (pw_nh(stage) == 0) then
      call imex_pcg(b, x, c2, tol, maxit, iters, resid)
    else
      x = pw_h1(:,:,:,stage)                   ! x_{n-1}
      call imex_pcg(b, x, c2, tol, maxit, iters, resid, guess=.true.)
    end if
    pw_h1(:,:,:,stage) = x
    pw_nh(stage) = min(pw_nh(stage)+1, 2)
  end subroutine imex_pcg_warm

  !----------------------------------------------------------------------
  subroutine imex_pcg_s(stage, r0, c2, tol, maxit, iters, resid)
    ! imex_pcg_start > 0: the stage solve M x = b, b = act r0/n2c, into wk_dp, with the
    ! start of imex_pcg_warm/imex_pcg in fewer passes:
    ! - the stage's solutions are kept in place in ps_h(:,:,:,slot,stage) (with halos):
    !   imex_warm = 1 iterates on the previous solution where it is stored (no guess copy,
    !   no history store; wk_dp is the one copy out); cold (imex_warm = 0, first solve): 0;
    ! - b is formed where it is used (no wk_b pass, same expression), and the residual of
    !   the guess r = act b - M x0, the norm <b, D^-1 b> of the warm stop, the Jacobi
    !   z = D^-1 r, p = z and the local <r,z>, <r,r> are one pass (D = diag(M));
    ! - imex_pcg_start >= 2: D^-1 by a stored reciprocal act/diag(M) per stage (rebuilt when
    !   the coefficients or c2 change), in the start-up and the iterations;
    ! - imex_pcg_start = 3, imex_warm = 1: when the operator is the one of the stage's
    !   previous solve (same coef_version and c2: imex_setup_lag between b_ref rebuilds), M x0
    !   of the guess x0 = x_{n-1} is that solve's b - r (stored at its end, ps_mx), not an
    !   operator application (equal to the recursion's rounding).
    ! The iteration is imex_pcg's (adjoint, fused operator); the volume weights are those of
    ! the operator (Hz, or hz_op with imex_setup_lag). wk_dp gets the solution with halos.
    !DIR$ ATTRIBUTES NOINLINE :: imex_pcg_s
    use param, only: lm, mm, nz
    use ocean_vars, only: hz
    implicit none
    integer(kind=4), intent(in) :: stage, maxit
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: r0
    real(kind=8), intent(in) :: c2, tol
    integer(kind=4), intent(out) :: iters
    real(kind=8), intent(out) :: resid
    integer(kind=4) :: sl
    logical :: warm, reuse
    if (.not. allocated(ps_h)) then
      allocate( ps_h(GLOBAL_2D_ARRAY,nz,2,2) ) ; ps_h = 0._8
    end if
    if (pcg_start >= 2 .and. .not. pf_on) call ps_dinv_setup(stage, c2)
    sl = ps_cur(stage)
    warm = (imex_warm > 0 .and. ps_nh(stage) > 0)
    call tq_mark(16)
    reuse = pcg_start == 3 .and. warm .and. imex_warm == 1 .and. ps_mver(stage) == coef_version&
    &       .and. ps_mc2(stage) == c2
    if (pcm_on) then                                 ! imex_pc = 'modes': build / stage set-up (K may be 0: Jacobi)
      if (lag_on) then
        call pcm_setup(stage, c2, hz_op, rshu_op, rshv_op)
      else
        call pcm_setup(stage, c2, Hz, rshu, rshv)
      end if
    end if
    if (pf_on) then                                  ! imex_pcg_fused
      if (lag_on) then
        call imex_pcg_f(r0, ps_h(:,:,:,sl,stage), c2, tol, maxit, iters, resid, warm, stage, hz_op, rshu_op,&
        &               rshv_op, reuse)
      else
        call imex_pcg_f(r0, ps_h(:,:,:,sl,stage), c2, tol, maxit, iters, resid, warm, stage, Hz, rshu, rshv,&
        &               reuse)
      end if
    else if (pcm_on .and. pcm_k > 0) then            ! imex_pc = 'modes', unfused reference
      if (lag_on) then
        call imex_pcg_pcm(r0, ps_h(:,:,:,sl,stage), c2, tol, maxit, iters, resid, warm, stage, hz_op, reuse)
      else
        call imex_pcg_pcm(r0, ps_h(:,:,:,sl,stage), c2, tol, maxit, iters, resid, warm, stage, Hz, reuse)
      end if
    else if (lag_on) then
      call imex_pcg_sc(r0, ps_h(:,:,:,sl,stage), c2, tol, maxit, iters, resid, warm, stage, hz_op, reuse)
    else
      call imex_pcg_sc(r0, ps_h(:,:,:,sl,stage), c2, tol, maxit, iters, resid, warm, stage, Hz, reuse)
    end if
    ps_cur(stage) = sl ; ps_nh(stage) = min(ps_nh(stage)+1, 2)
    wk_dp = ps_h(:,:,:,sl,stage)
  end subroutine imex_pcg_s

  !----------------------------------------------------------------------
  subroutine imex_stage_sf(stage, dts, cm, c2, tdt, tol, iters, resid)
    ! imex_stage_fused = 1 (sf_on): a stage in three row sweeps around the fused PCG loop.
    ! Slots and warm start as imex_pcg_s (the solution in place in ps_h); the coefficient set
    ! (imex_pf_setup8/4); W M x0 by an operator application when the guess is warm and the
    ! stored one does not apply (b_ref rebuilds, first solves); imex_sf_rhs8/4: rhs and start-up
    ! from the velocities (no wk_fu, wk_fv, wk_r0, wk_b); imex_pcgf8/4 in pre mode: the iteration
    ! only, with x's halo ring updated in sweep 1; imex_sf_fin8/4: the last x update, W M x,
    ! dps/dpw and the correction (no wk_dp, no x exchange). pf_chk (imex_verbose >= 2): IMEX_PCHK as in
    ! imex_pcg_f, after the correction; it writes pf_q0 (set again before its next use) and the work
    ! vectors of imex_pf_op8 (wk_p, wk_q, wk_b), so the step is that of imex_verbose 0 and 1.
    !DIR$ ATTRIBUTES NOINLINE :: imex_stage_sf
    use param, only: lm, mm, nz
    use ocean_vars, only: u, v, hz
    use scalars, only: nnew, nstp
    use mpi_f08, only: mpi_wtime
    implicit none
    integer(kind=4), intent(in) :: stage
    real(kind=8), intent(in) :: dts, cm, c2, tdt, tol
    integer(kind=4), intent(out) :: iters
    real(kind=8), intent(out) :: resid
    integer(kind=4) :: sl
    logical :: warm, reuse
    if (.not. allocated(ps_h)) then
      allocate( ps_h(GLOBAL_2D_ARRAY,nz,2,2) ) ; ps_h = 0._8
    end if
    if (.not. allocated(ps_mx)) then
      allocate( ps_mx(GLOBAL_2D_ARRAY,nz,2) ) ; ps_mx = 0._8
    end if
    sl = ps_cur(stage)
    warm = (imex_warm > 0 .and. ps_nh(stage) > 0)
    reuse = pcg_start == 3 .and. warm .and. imex_warm == 1 .and. ps_mver(stage) == coef_version&
    &       .and. ps_mc2(stage) == c2
    if (lag_on) then
      call sf_solve(hz_op, rshu_op, rshv_op)
    else
      call sf_solve(Hz, rshu, rshv)
    end if
    ps_cur(stage) = sl ; ps_nh(stage) = min(ps_nh(stage)+1, 2)
  contains
    subroutine sf_solve(hv, ru, rv)
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: hv
      real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in) :: ru, rv
      integer(kind=4) :: qmode
      logical :: mom, bfx
      real(kind=8) :: pq, t0
      call tq_mark(16)                                    !up to here pcg_warm_ovh, as before
      if (pcm_on) call pcm_setup(stage, c2, hv, ru, rv)   ! imex_pc = 'modes' (before the d_K reciprocal)
      if (pf_prec == 8 .or. pf_chk) call imex_pf_setup8(stage, c2, hv)
      call tq_mark(42)
      if (pf_prec == 4) call imex_pf_setup4(stage, c2, hv)
      call tq_mark(43)
      qmode = 0
      if (warm .and. reuse) qmode = 2
      if (warm .and. .not. reuse) then             ! W M x0 into pf_q0 (FP64 operand and result)
        qmode = 1
        t0 = mpi_wtime()
        if (pf_prec == 4) then
          call imex_pf_op4(0, 0._8, 0._8, c2, ps_h(:,:,:,sl,stage), pf_q0, pf_z4, pf_p4, wk_r, pf_q4, pf_rczk4,&
          &                pf_czt4, pf_czb4, pf_cu4, pf_cv4, pf_hz4, pf_wr4, pf_ru4, pf_rv4, pq)
        else
          call imex_pf_op8(0, 0._8, 0._8, c2, ps_h(:,:,:,sl,stage), pf_q0, wk_z, wk_p, wk_r, wk_q, pf_rczk8,&
          &                ad_czt, ad_czb, ad_cu, ad_cv, hv, pf_wr8, ru, rv, pq)
        end if
        op_tapply = op_tapply + (mpi_wtime() - t0) ; op_napply = op_napply + 1._8
      end if
      call tq_mark(44)                                    !the warm start's application
      if (.not. warm) ps_h(:,:,:,sl,stage) = 0._8
      call tq_mark(16)
      mom = (stage == 2)
      bfx = mom
      if (pf_prec == 4) then
        if (stage == 1) then
          call imex_sf_rhs4(stage, dts, cm, wflx_pred, u(:,:,:,nnew), u(:,:,:,nstp), u_nm1, v(:,:,:,nnew),&
          &    v(:,:,:,nstp), v_nm1, mom, bfx, 0._8, u(:,:,:,nnew), v(:,:,:,nnew), dpw, pf_q0, qmode,&
          &    ps_mx(:,:,:,stage), pf_rczk4, pf_wr4, pf_czt4, pf_czb4, pf_cu4, pf_cv4, pf_dinv4(:,:,:,stage),&
          &    pf_z4, sf_loc)
        else if (imex_corr_adv == 1) then        ! memory term dps - X (imex_advb_rhs)
          call imex_sf_rhs4(stage, dts, cm, wrhs_corr(2:4), u(:,:,:,3), u(:,:,:,nstp), u_nm1, v(:,:,:,3),&
          &    v(:,:,:,nstp), v_nm1, mom, bfx, wrhs_corr(1), u(:,:,:,nnew), v(:,:,:,nnew), advb_mem, pf_q0, qmode,&
          &    ps_mx(:,:,:,stage), pf_rczk4, pf_wr4, pf_czt4, pf_czb4, pf_cu4, pf_cv4, pf_dinv4(:,:,:,stage),&
          &    pf_z4, sf_loc)
        else
          call imex_sf_rhs4(stage, dts, cm, wrhs_corr(2:4), u(:,:,:,3), u(:,:,:,nstp), u_nm1, v(:,:,:,3),&
          &    v(:,:,:,nstp), v_nm1, mom, bfx, wrhs_corr(1), u(:,:,:,nnew), v(:,:,:,nnew), dps, pf_q0, qmode,&
          &    ps_mx(:,:,:,stage), pf_rczk4, pf_wr4, pf_czt4, pf_czb4, pf_cu4, pf_cv4, pf_dinv4(:,:,:,stage),&
          &    pf_z4, sf_loc)
        end if
      else
        if (stage == 1) then
          call imex_sf_rhs8(stage, dts, cm, wflx_pred, u(:,:,:,nnew), u(:,:,:,nstp), u_nm1, v(:,:,:,nnew),&
          &    v(:,:,:,nstp), v_nm1, mom, bfx, 0._8, u(:,:,:,nnew), v(:,:,:,nnew), dpw, pf_q0, qmode,&
          &    ps_mx(:,:,:,stage), pf_rczk8, pf_wr8, ad_czt, ad_czb, ad_cu, ad_cv, pf_dinv8(:,:,:,stage),&
          &    wk_z, sf_loc)
        else if (imex_corr_adv == 1) then        ! memory term dps - X (imex_advb_rhs)
          call imex_sf_rhs8(stage, dts, cm, wrhs_corr(2:4), u(:,:,:,3), u(:,:,:,nstp), u_nm1, v(:,:,:,3),&
          &    v(:,:,:,nstp), v_nm1, mom, bfx, wrhs_corr(1), u(:,:,:,nnew), v(:,:,:,nnew), advb_mem, pf_q0, qmode,&
          &    ps_mx(:,:,:,stage), pf_rczk8, pf_wr8, ad_czt, ad_czb, ad_cu, ad_cv, pf_dinv8(:,:,:,stage),&
          &    wk_z, sf_loc)
        else
          call imex_sf_rhs8(stage, dts, cm, wrhs_corr(2:4), u(:,:,:,3), u(:,:,:,nstp), u_nm1, v(:,:,:,3),&
          &    v(:,:,:,nstp), v_nm1, mom, bfx, wrhs_corr(1), u(:,:,:,nnew), v(:,:,:,nnew), dps, pf_q0, qmode,&
          &    ps_mx(:,:,:,stage), pf_rczk8, pf_wr8, ad_czt, ad_czb, ad_cu, ad_cv, pf_dinv8(:,:,:,stage),&
          &    wk_z, sf_loc)
        end if
      end if
      call tq_mark(merge(13, 14, stage == 1))
      if (pf_prec == 4) then
        call imex_pcgf4(wk_r0, ps_h(:,:,:,sl,stage), c2, tol, imex_maxit, iters, resid, warm, stage, hv, ru, rv,&
        &               reuse, .true.)
      else
        call imex_pcgf8(wk_r0, ps_h(:,:,:,sl,stage), c2, tol, imex_maxit, iters, resid, warm, stage, hv, ru, rv,&
        &               reuse, .true.)
      end if
      if (pf_prec == 4) then
        call imex_sf_fin4(stage, tdt, sf_alpha, sf_pend, ps_h(:,:,:,sl,stage), pf_p4, pf_rczk4, pf_czt4, pf_czb4,&
        &                 pf_cu4, pf_cv4, ps_mx(:,:,:,stage))
      else
        call imex_sf_fin8(stage, tdt, sf_alpha, sf_pend, ps_h(:,:,:,sl,stage), wk_p, pf_rczk8, ad_czt, ad_czb,&
        &                 ad_cu, ad_cv, ps_mx(:,:,:,stage))
      end if
      call tq_mark(18)
      if (pf_chk) call imex_pf_check(stage, wk_r0, ps_h(:,:,:,sl,stage), c2, iters, resid, hv, ru, rv,&
      &                              ps_mx(:,:,:,stage))
    end subroutine sf_solve
  end subroutine imex_stage_sf

  !----------------------------------------------------------------------
  subroutine ps_dinv_setup(stage, c2)
    ! imex_pcg_start = 2: ps_dinv(stage) = act/diag(M) = act/(1/n2c + c2 dd), once per set of
    ! coefficients and c2
    !DIR$ ATTRIBUTES NOINLINE :: ps_dinv_setup
    use param, only: lm, mm, nz
    implicit none
    integer(kind=4), intent(in) :: stage
    real(kind=8), intent(in) :: c2
    integer(kind=4) :: i, j, k
    if (ps_dver(stage) == coef_version .and. ps_dc2(stage) == c2) return
    if (.not. allocated(ps_dinv)) then
      allocate( ps_dinv(GLOBAL_2D_ARRAY,nz,2) ) ; ps_dinv = 0._8
    end if
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          ps_dinv(i,j,k,stage) = act(i,j)/(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k))
        enddo
      enddo
    enddo
    if (imex_obc_modal .and. c2 > 0._8) then        ! 'modal': + theta dt ob_kd on the boundary cells
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            if (ob_kd(i,j,k) > 0._8) ps_dinv(i,j,k,stage) = act(i,j)/(1._8/ad_n2c(i,j,k)&
            &                                         + c2*ad_dd(i,j,k) + sqrt(c2)*ob_kd(i,j,k))
          enddo
        enddo
      enddo
    end if
    ps_dver(stage) = coef_version ; ps_dc2(stage) = c2
  end subroutine ps_dinv_setup

  !----------------------------------------------------------------------
  subroutine imex_pcg_sc(r0, x, c2, tol, maxit, iters, resid, warm, stage, hv, reuse)
    ! imex_pcg_s: the PCG of imex_pcg (adjoint mode) with the one-pass start-up; x holds
    ! the guess (warm, with halos) and returns the solution with halos; hv the volume
    ! weights' thickness (Hz or hz_op); reuse: M x of the guess from ps_mx (imex_pcg_start = 3).
    !DIR$ ATTRIBUTES NOINLINE :: imex_pcg_sc
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use param, only: lm, mm, nz, ocean_grid_comm, mynode
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: r0, hv
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: x
    real(kind=8), intent(in) :: c2, tol
    integer(kind=4), intent(in) :: maxit, stage
    integer(kind=4), intent(out) :: iters
    real(kind=8), intent(out) :: resid
    logical, intent(in) :: warm, reuse
    real(kind=8) :: loc(3), glob(3), rho, rho0, pq, alpha, beta, tole, bnorm, dum, bb, rr, zz, dg
    integer(kind=4) :: i, j, k, it, ierr
    logical :: broke
    broke = .false.
    iters = 0 ; resid = 0._8 ; tole = tol ; bnorm = 0._8
    if (c2 <= 0._8) return
    loc = 0._8
    if (warm) then
      ! r = act b - M x0 and the stop scaled to the cold solve's absolute one by
      ! sqrt(<b, D^-1 b>/<r, D^-1 r>) (imex_pcg)
      if (reuse) then
        call start_rcp(ps_mx(:,:,:,stage))       ! M x0 stored by the previous solve
      else
        call imex_adj_apply(x, wk_q, c2, dum)
      end if
      if (pcg_start >= 2) then
        if (.not. reuse) call start_rcp(wk_q)
      else
        do k=1,nz
          do j=jb0,jb1
            do i=ib0,ib1
              bb = act(i,j)*r0(i,j,k)/ad_n2c(i,j,k)
              rr = act(i,j)*bb - wk_q(i,j,k)
              dg = 1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k)
              zz = act(i,j)*rr/dg
              wk_r(i,j,k) = rr ; wk_z(i,j,k) = zz ; wk_p(i,j,k) = zz
              loc(1) = loc(1) + darea(i,j)*hv(i,j,k)*rr*zz
              loc(2) = loc(2) + darea(i,j)*hv(i,j,k)*rr*rr
              loc(3) = loc(3) + darea(i,j)*hv(i,j,k)*act(i,j)*bb**2/dg
            enddo
          enddo
        enddo
      end if
      if (redu_on) then                           ! imex_redu: column partials of the three sums
        call rd_col(1, hv, wk_r, wk_z) ; call rd_col(2, hv, wk_r, wk_r)
        do j=jb0,jb1
          do i=ib0,ib1
            rd_c(i,j,3) = 0._8
          enddo
        enddo
        do k=1,nz
          do j=jb0,jb1
            !DIR$ NOVECTOR
            do i=ib0,ib1
              bb = act(i,j)*r0(i,j,k)/ad_n2c(i,j,k)
              if (pcg_start >= 2) then
                dg = bb*bb*ps_dinv(i,j,k,stage)
              else
                dg = act(i,j)*bb**2/(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k))
              end if
              rd_c(i,j,3) = rd_c(i,j,3) + darea(i,j)*hv(i,j,k)*dg
            enddo
          enddo
        enddo
        call rd_sum(3, glob)
      else
      call mpi_allreduce(loc, glob, 3, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      end if
      bnorm = glob(3)
      tole = min(0.5_8, tol*sqrt(bnorm/max(glob(1),1.e-300_8)))
    else
      x = 0._8
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            rr = act(i,j)*(act(i,j)*r0(i,j,k)/ad_n2c(i,j,k))
            if (pcg_start >= 2) then
              zz = rr*ps_dinv(i,j,k,stage)
            else
              zz = act(i,j)*rr/(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k))
            end if
            wk_r(i,j,k) = rr ; wk_z(i,j,k) = zz ; wk_p(i,j,k) = zz
            loc(1) = loc(1) + darea(i,j)*hv(i,j,k)*rr*zz
            loc(2) = loc(2) + darea(i,j)*hv(i,j,k)*rr*rr
          enddo
        enddo
      enddo
      if (redu_on) then
        call rd_col(1, hv, wk_r, wk_z) ; call rd_col(2, hv, wk_r, wk_r)
        call rd_sum(2, glob(1:2))
      else
      call mpi_allreduce(loc(1:2), glob(1:2), 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      end if
    end if
    rho = glob(1) ; rho0 = glob(1)
    if (.not. ieee_is_finite(rho0)) then          ! non-finite rhs or coefficients
      resid = 1._8
      call breakdown('<r0,M^-1 r0>', rho0, 0)
      n_maxit_hits = n_maxit_hits + 1
      if (warm) call exchange_xxx(x)
      ps_mver(stage) = -1
      return
    end if
    if (rho0 <= 0._8) then                        ! zero residual: x as it is
      if (warm) call exchange_xxx(x)
      ps_mver(stage) = -1
      return
    end if
    resid = 1._8
    call tq_mark(17)
    do it=1,maxit
      call tq_mark(32)
      call exchange_xxx(wk_p, 1, .false.)   ! one cell, no corners: all the operator reads
      call tq_mark(28)
      call imex_adj_apply(wk_p, wk_q, c2, loc(1))
      call tq_mark(30)
      if (redu_on) then                           ! imex_redu: <p, M p> from p and q
        call rd_col(1, hv, wk_p, wk_q) ; call rd_sum(1, glob(1:1)) ; pq = glob(1)
      else
      call mpi_allreduce(loc(1), pq, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      end if
      call tq_mark(29)
      if (.not. ieee_is_finite(pq) .or. pq <= 0._8) then
        call breakdown('<p,Ap>', pq, it)
        exit
      end if
      alpha = rho/pq
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            x(i,j,k) = x(i,j,k) + alpha*wk_p(i,j,k)
            wk_r(i,j,k) = wk_r(i,j,k) - alpha*wk_q(i,j,k)
          enddo
        enddo
      enddo
      call tq_mark(32)
      if (pcg_start >= 2) then
        call jacobi_rcp(loc(1), loc(2))
      else
        call imex_adj_precond(wk_r, wk_z, c2, loc(1), loc(2))
      end if
      call tq_mark(31)
      if (redu_on) then
        call rd_col(1, hv, wk_r, wk_z) ; call rd_col(2, hv, wk_r, wk_r)
        call rd_sum(2, glob(1:2))
      else
      call mpi_allreduce(loc(1:2), glob(1:2), 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      end if
      call tq_mark(29)
      iters = it
      if (rh_on) rh_res(min(it, rh_n)) = glob(1)   ! imex_verbose >= 2: residual history (IMEX_RH)
      if (.not. ieee_is_finite(glob(1)) .or. glob(1) < 0._8) then
        call breakdown('<r,M^-1 r>', glob(1), it)
        exit
      end if
      resid = sqrt(glob(1)/rho0)
      if (resid <= tole) exit
      beta = glob(1)/rho
      rho = glob(1)
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            wk_p(i,j,k) = wk_z(i,j,k) + beta*wk_p(i,j,k)
          enddo
        enddo
      enddo
    enddo
    call tq_mark(32)
    if (broke .or. resid > tole) n_maxit_hits = n_maxit_hits + 1
    if (rh_on) call imex_rh_line(stage, iters, warm, rho0, bnorm)
    if (warm) resid = resid*sqrt(rho0/max(bnorm,1.e-300_8))   ! relative to the cold solve's norm
    if (pcg_start == 3 .and. imex_warm == 1) then  ! M x = b - r for the next solve of this stage
      if (.not. allocated(ps_mx)) then
        allocate( ps_mx(GLOBAL_2D_ARRAY,nz,2) ) ; ps_mx = 0._8
      end if
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            ps_mx(i,j,k,stage) = act(i,j)*(act(i,j)*r0(i,j,k)/ad_n2c(i,j,k)) - wk_r(i,j,k)
          enddo
        enddo
      enddo
      ps_mver(stage) = coef_version ; ps_mc2(stage) = c2
    end if
    call exchange_xxx(x)
    call tq_mark(28)

  contains

    subroutine start_rcp(q0)
      ! warm start-up pass with the stored reciprocal: q0 = M x0
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: q0
      integer(kind=4) :: ii, jj, kk
      real(kind=8) :: b1, r1, z1
      do kk=1,nz
        do jj=jb0,jb1
          do ii=ib0,ib1
            b1 = act(ii,jj)*r0(ii,jj,kk)/ad_n2c(ii,jj,kk)
            r1 = act(ii,jj)*b1 - q0(ii,jj,kk)
            z1 = r1*ps_dinv(ii,jj,kk,stage)
            wk_r(ii,jj,kk) = r1 ; wk_z(ii,jj,kk) = z1 ; wk_p(ii,jj,kk) = z1
            loc(1) = loc(1) + darea(ii,jj)*hv(ii,jj,kk)*r1*z1
            loc(2) = loc(2) + darea(ii,jj)*hv(ii,jj,kk)*r1*r1
            loc(3) = loc(3) + darea(ii,jj)*hv(ii,jj,kk)*b1*b1*ps_dinv(ii,jj,kk,stage)
          enddo
        enddo
      enddo
    end subroutine start_rcp

    subroutine jacobi_rcp(rz, rrs)
      ! z = r act/diag(M) (stored reciprocal), local <r,z>, <r,r>
      use mpi_f08, only: mpi_wtime
      real(kind=8), intent(out) :: rz, rrs
      real(kind=8) :: t0
      integer(kind=4) :: ii, jj, kk
      t0 = mpi_wtime()
      rz = 0._8 ; rrs = 0._8
      do kk=1,nz
        do jj=jb0,jb1
          do ii=ib0,ib1
            wk_z(ii,jj,kk) = wk_r(ii,jj,kk)*ps_dinv(ii,jj,kk,stage)
            rz = rz + darea(ii,jj)*hv(ii,jj,kk)*wk_r(ii,jj,kk)*wk_z(ii,jj,kk)
            rrs = rrs + darea(ii,jj)*hv(ii,jj,kk)*wk_r(ii,jj,kk)*wk_r(ii,jj,kk)
          enddo
        enddo
      enddo
      pc_tapply = pc_tapply + (mpi_wtime() - t0) ; pc_napply = pc_napply + 1._8
    end subroutine jacobi_rcp

    subroutine breakdown(what, val, iter)
      ! The reduced values are the same on every rank: rank 0 warns.
      character(len=*), intent(in) :: what
      real(kind=8), intent(in) :: val
      integer(kind=4), intent(in) :: iter
      broke = .true.
      if (mynode == 0) write(*,'(1x,A,A,A,ES12.4,A,I4,A,ES12.4)') 'IMEX_IGW WARNING: PCG breakdown, ',&
      &what, ' =', val, ' at iteration', iter, '; stopped with relative residual', resid
    end subroutine breakdown
  end subroutine imex_pcg_sc

  !======================================================================
  ! Mode-split preconditioner (imex_pc = 'modes').
  ! The stage operator A = W M (W = darea hv) is, in a column, nearly a 2-D Helmholtz operator per vertical mode
  ! (PRECOND_SCOPE sec. 2), and the Jacobi diagonal averages over the modes, so the fast modes are under-relaxed
  ! at the grid scale. Per column the K fastest modes Phi (in the unknown x, wr-orthonormal, wr = W/n2c) are taken
  ! out of the Jacobi step ("one projection" form):
  !   rc = Phi^T W r                       (K 2-D fields)
  !   z  = r/d_K + Phi (V(rc) - G^-1 rc)   d_K = diag(M) less the K modes' stiff part, G = Phi^T W d_K Phi
  ! V = one V-cycle per mode (2 or 3 levels) on the 5-point operator a_m = Phi_m^T A Phi_m (implicit_fs_mod's
  ! mg_smooth, mg_resid, mg_restrict, mg_prolong, mg_coarsen on the pcm_* level pools; the halo exchanges of the K
  ! modes in one message per side, pcm_exchk: 2 x 2 aggregates inside the tile, sweeps with tile-local colours and
  ! one exchange per sweep, no gathered level), so the iterations depend on the tiling at the tolerance level
  ! (also with imex_redu = 1, which then makes them independent of the rank order on one tiling).
  ! Build (pcm_build, once per coef_version, i.e. per b_ref rebuild and at the restart replay): K (imex_pc_modes,
  ! or automatic: a WKB switch on the median mode-1 Courant number, then the median Courant numbers of the 4
  ! fastest modes; K = 0 is the plain Jacobi path), the modes of each column's L_z by obm_modes (the column's own
  ! hv as weights, N2 floored at imex_n2_ref), mapped to x by the column part of D, x_m(k) = rczk(k) [(czt - b) w(k)
  ! + (b - czb) w(k-1)] / wr(k), w = -cumsum(hv phi), Gram-Schmidt in wr, rounded to FP32; a_m's interior part from
  ! 5 K applications of the fused FP64 operator imex_pf_op8 on a 5-colouring of the columns (colour (i + 2 j) mod 5
  ! on global indices; the 'modal' faces switched off) and the 'modal' part (column-local, centre only) from 5 K
  ! more with the faces on. Per stage and c2 (pcm_stage): d_K (floored at 1/n2c), G^-1 per column, the levels per
  ! mode (level 1 from the clamped row sums and couplings, faces scaled by implicit_fs_mod's 'width' rule).
  ! Fused solve (default; imex_pcgf8/4): act/(W d_K) replaces the Jacobi reciprocal (imex_pf_setup8/4), the update
  ! sweep (or imex_sf_rhs8/4 at the start) forms rc, pcm_post the V-cycles and a, pcm_zadd8/4 z = z_J + Phi a; the
  ! operator sweeps are unchanged. The PCG stops on the norm of d_K, sqrt(<r, d_K^-1 r>) <= tol sqrt(<b, d_K^-1 b>),
  ! so the tolerances keep their meaning. imex_pcg_pcm below is the unfused reference (imex_pcg_fused = 0).
  !======================================================================
  subroutine imex_pcg_pcm(r0, x, c2, tol, maxit, iters, resid, warm, stage, hv, reuse)
    ! imex_pc = 'modes': imex_pcg_sc with the mode-split preconditioner (pcm_apply) and the d_K stopping norm;
    ! x holds the guess (warm, with halos) and returns the solution with halos; hv the volume weights' thickness;
    ! reuse: M x of the guess from ps_mx (imex_pcg_start = 3)
    !DIR$ ATTRIBUTES NOINLINE :: imex_pcg_pcm
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use param, only: lm, mm, nz, ocean_grid_comm, mynode
    use scalars, only: iic
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: r0, hv
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: x
    real(kind=8), intent(in) :: c2, tol
    integer(kind=4), intent(in) :: maxit, stage
    integer(kind=4), intent(out) :: iters
    real(kind=8), intent(out) :: resid
    logical, intent(in) :: warm, reuse
    real(kind=8) :: loc(4), glob(4), rho, s0, pq, alpha, beta, tole, bnorm, dum, b1
    integer(kind=4) :: i, j, k, it, ierr
    logical :: broke, dump
    broke = .false.
    iters = 0 ; resid = 0._8 ; tole = tol ; bnorm = 0._8
    if (c2 <= 0._8) return
    if (stage == imex_stage_corr) pcm_ncorr = pcm_ncorr + 1
    dump = imex_pc_dump > 0 .and. pcm_ncorr == imex_pc_dump .and. stage == imex_stage_corr
    loc = 0._8
    if (warm .and. .not. reuse) call imex_adj_apply(x, wk_q, c2, dum)
    if (.not. warm) x = 0._8
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          b1 = act(i,j)*r0(i,j,k)/ad_n2c(i,j,k)
          if (warm) then
            if (reuse) then
              wk_r(i,j,k) = act(i,j)*b1 - ps_mx(i,j,k,stage)
            else
              wk_r(i,j,k) = act(i,j)*b1 - wk_q(i,j,k)
            end if
          else
            wk_r(i,j,k) = act(i,j)*b1
          end if
          loc(4) = loc(4) + darea(i,j)*hv(i,j,k)*b1*b1*pcm_dki(i,j,k,stage)
        enddo
      enddo
    enddo
    call pcm_apply(stage, wk_r, wk_z, hv, loc(1), loc(2), loc(3))
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          wk_p(i,j,k) = wk_z(i,j,k)
        enddo
      enddo
    enddo
    if (dump) call pcm_dump(1, stage, c2, hv, r0, x)
    call mpi_allreduce(loc, glob, 4, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    rho = glob(1) ; s0 = glob(3) ; bnorm = glob(4)
    if (.not. ieee_is_finite(rho) .or. .not. ieee_is_finite(s0)) then   ! non-finite rhs or coefficients
      resid = 1._8
      call breakdown('<r0,P r0>', rho, 0)
      n_maxit_hits = n_maxit_hits + 1
      if (warm) call exchange_xxx(x)
      ps_mver(stage) = -1
      return
    end if
    if (s0 <= 0._8) then                          ! zero residual: x as it is
      if (warm) call exchange_xxx(x)
      ps_mver(stage) = -1
      return
    end if
    if (warm) tole = min(0.5_8, tol*sqrt(bnorm/s0))
    resid = 1._8
    call tq_mark(17)
    do it=1,maxit
      call tq_mark(32)
      call exchange_xxx(wk_p, 1, .false.)   ! one cell, no corners: all the operator reads
      call tq_mark(28)
      call imex_adj_apply(wk_p, wk_q, c2, loc(1))
      call tq_mark(30)
      call mpi_allreduce(loc(1), pq, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      call tq_mark(29)
      if (.not. ieee_is_finite(pq) .or. pq <= 0._8) then
        call breakdown('<p,Ap>', pq, it)
        exit
      end if
      alpha = rho/pq
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            x(i,j,k) = x(i,j,k) + alpha*wk_p(i,j,k)
            wk_r(i,j,k) = wk_r(i,j,k) - alpha*wk_q(i,j,k)
          enddo
        enddo
      enddo
      call tq_mark(32)
      call pcm_apply(stage, wk_r, wk_z, hv, loc(1), loc(2), loc(3))
      call tq_mark(31)
      call mpi_allreduce(loc(1:3), glob(1:3), 3, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      call tq_mark(29)
      iters = it
      if (rh_on) rh_res(min(it, rh_n)) = glob(3)   ! imex_verbose >= 2: residual history (d_K norm)
      if (.not. ieee_is_finite(glob(1)) .or. .not. ieee_is_finite(glob(3)) .or. glob(3) < 0._8) then
        call breakdown('<r,P r>', glob(1), it)
        exit
      end if
      resid = sqrt(glob(3)/s0)
      if (resid <= tole) exit
      beta = glob(1)/rho
      rho = glob(1)
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            wk_p(i,j,k) = wk_z(i,j,k) + beta*wk_p(i,j,k)
          enddo
        enddo
      enddo
    enddo
    call tq_mark(32)
    if (broke .or. resid > tole) n_maxit_hits = n_maxit_hits + 1
    if (rh_on) call imex_rh_line(stage, iters, warm, s0, bnorm)
    if (warm) resid = resid*sqrt(s0/max(bnorm,1.e-300_8))   ! relative to the cold solve's norm
    if (pcg_start == 3 .and. imex_warm == 1) then  ! M x = b - r for the next solve of this stage
      if (.not. allocated(ps_mx)) then
        allocate( ps_mx(GLOBAL_2D_ARRAY,nz,2) ) ; ps_mx = 0._8
      end if
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            ps_mx(i,j,k,stage) = act(i,j)*(act(i,j)*r0(i,j,k)/ad_n2c(i,j,k)) - wk_r(i,j,k)
          enddo
        enddo
      enddo
      ps_mver(stage) = coef_version ; ps_mc2(stage) = c2
    end if
    call exchange_xxx(x)
    call tq_mark(28)
    if (dump) call pcm_dump(2, stage, c2, hv, r0, x)

  contains

    subroutine breakdown(what, val, iter)
      ! The reduced values are the same on every rank: rank 0 warns.
      character(len=*), intent(in) :: what
      real(kind=8), intent(in) :: val
      integer(kind=4), intent(in) :: iter
      broke = .true.
      if (mynode == 0) write(*,'(1x,A,A,A,ES12.4,A,I4,A,ES12.4)') 'IMEX_IGW WARNING: PCG breakdown, ',&
      &what, ' =', val, ' at iteration', iter, '; stopped with relative residual', resid
    end subroutine breakdown
  end subroutine imex_pcg_pcm

  !----------------------------------------------------------------------
  subroutine pcm_setup(stage, c2, hv, ru, rv)
    ! the mode-split preconditioner for this stage solve: the build at a new operator (coef_version: modes, the
    ! automatic K, the 2-D operators), the stage's d_K, G^-1 and V-cycle levels at a new operator or c2
    use param, only: lm, mm, nz
    use scalars, only: dt
    implicit none
    integer(kind=4), intent(in) :: stage
    real(kind=8), intent(in) :: c2
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: hv
    real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in) :: ru, rv
    if (pcm_ver /= coef_version) then
      ! probe with a c2 that does not depend on which solve triggers the build (the first solve after an exact
      ! restart can be another stage than at the rebuild step): the parts per unit c2 are then bit-reproducible
      call pcm_build((imex_theta_c*dt)**2, hv, ru, rv)
      pcm_ver = coef_version ; pcm_sver = -1
    end if
    if (pcm_k > 0 .and. (pcm_sver(stage) /= pcm_ver .or. pcm_sc2(stage) /= c2)) then
      call pcm_stage(stage, c2, hv)
      pcm_sver(stage) = pcm_ver ; pcm_sc2(stage) = c2
    end if
    call tq_mark(41)                               !the stage parts
  end subroutine pcm_setup

  !----------------------------------------------------------------------
  subroutine pcm_alloc
    ! first use: K max, the level sizes and pool offsets, the coarse face factors, the arrays
    use param, only: lm, mm, nz
    use dimensions, only: inode, jnode, npx, npy, gnx, gny
    use implicit_fs_mod, only: mg_exch_reserve, mg_tmp_reserve
    implicit none
    integer(kind=4) :: l, tot
    pcm_kmax = 4
    if (imex_pc_modes > 0) pcm_kmax = imex_pc_modes
    pcm_kmax = min(pcm_kmax, nz-1)
    pcm_nx(0) = ib1 - ib0 + 1 ; pcm_ny(0) = jb1 - jb0 + 1
    tot = 0
    do l=0,pcm_nl-1
      if (l > 0) then
        pcm_nx(l) = (pcm_nx(l-1)+1)/2 ; pcm_ny(l) = (pcm_ny(l-1)+1)/2
      end if
      pcm_off(l) = tot + 1
      tot = tot + (pcm_nx(l)+2)*(pcm_ny(l)+2)
    enddo
    pcm_ntot = tot
    allocate( pcm_phi(GLOBAL_2D_ARRAY,nz,pcm_kmax), pcm_ci(GLOBAL_2D_ARRAY,3,pcm_kmax),&
    &         pcm_dki(GLOBAL_2D_ARRAY,nz,2), pcm_act(GLOBAL_2D_ARRAY,pcm_kmax), pcm_cm(GLOBAL_2D_ARRAY,pcm_kmax),&
    &         pcm_cb(GLOBAL_2D_ARRAY,pcm_kmax), pcm_v(GLOBAL_2D_ARRAY,nz), pcm_y(GLOBAL_2D_ARRAY,nz,2),&
    &         pcm_gi(GLOBAL_2D_ARRAY,pcm_kmax,pcm_kmax,2),&
    &         pcm_rc(0:pcm_nx(0)+1,0:pcm_ny(0)+1,pcm_kmax), pcm_a(0:pcm_nx(0)+1,0:pcm_ny(0)+1,pcm_kmax),&
    &         pcm_e(tot,pcm_kmax,2), pcm_cw(tot,pcm_kmax,2), pcm_cs(tot,pcm_kmax,2), pcm_di(tot,pcm_kmax,2),&
    &         pcm_x(tot,pcm_kmax), pcm_b(tot,pcm_kmax), pcm_r(tot,pcm_kmax), pcm_cmax(pcm_kmax) )
    pcm_phi = 0._8 ; pcm_ci = 0._8 ; pcm_dki = 0._8 ; pcm_act = 0._8 ; pcm_cm = 0._8 ; pcm_cb = 0._8
    pcm_v = 0._8 ; pcm_y = 0._8 ; pcm_gi = 0._8 ; pcm_rc = 0._8 ; pcm_a = 0._8
    pcm_e = 0._8 ; pcm_cw = 0._8 ; pcm_cs = 0._8 ; pcm_di = 0._8 ; pcm_x = 0._8 ; pcm_b = 0._8 ; pcm_r = 0._8
    if (pf_on .and. pf_prec == 4) then
      allocate( pcm_phi4(GLOBAL_2D_ARRAY,nz,pcm_kmax) ) ; pcm_phi4 = 0._4
    end if
    allocate( pcm_ffx1(pcm_nx(1)+1), pcm_ffx2(pcm_nx(2)+1), pcm_ffy1(pcm_ny(1)+1), pcm_ffy2(pcm_ny(2)+1) )
    call pcm_faces_dir(gnx, npx, inode, pcm_nx, ew_periodic, pcm_ffx1, pcm_ffx2)
    call pcm_faces_dir(gny, npy, jnode, pcm_ny, ns_periodic, pcm_ffy1, pcm_ffy2)
    call mg_exch_reserve(max(pcm_nx(0), pcm_ny(0)) + 2)
    call mg_tmp_reserve(pcm_nx(0), pcm_ny(0))
  end subroutine pcm_alloc

  !----------------------------------------------------------------------
  subroutine pcm_faces_dir(gn, npn, me, nl, per, ff1, ff2)
    ! factors of the coarse face coefficients of levels 1 and 2 along one direction: implicit_fs_mod's
    ! mg_build_faces rule 'width' for aggregation inside each tile: for the coarse face between cells I-1 and I
    ! (fine face fi = min(2I-1, nf+1)), (w_f(fi-1) + w_f(fi)) / (w_c(I-1) + w_c(I)), widths in fine-grid cells on
    ! the global index of the level (tile sizes from the roms_mpi rule for all tiles; beyond a physical edge the
    ! edge cell's width, periodic wrap with per)
    implicit none
    integer(kind=4), intent(in) :: gn, npn, me, nl(0:pcm_nl-1)
    logical, intent(in) :: per
    real(kind=8), intent(out) :: ff1(nl(1)+1), ff2(nl(2)+1)
    integer(kind=4) :: c(0:npn-1), cp(0:npn-1), t, ic, k0f, k0c, g0f, g0c, nf, nc, fi, l, n, off
    real(kind=8), allocatable :: wf(:), wc(:)
    real(kind=8) :: fv
    n = (gn + npn - 1)/npn ; off = npn*n - gn              ! the tile-size rule (mg_tile_sizes)
    c = n
    c(0) = c(0) - off/2
    c(npn-1) = c(npn-1) - (off+1)/2
    allocate(wf(gn)) ; wf = 1._8
    do l=1,2
      cp = c ; c = (c+1)/2
      allocate(wc(sum(c)))
      k0f = 0 ; k0c = 0
      do t=0,npn-1
        do ic=1,c(t)
          wc(k0c+ic) = wf(k0f+2*ic-1)
          if (2*ic <= cp(t)) wc(k0c+ic) = wc(k0c+ic) + wf(k0f+2*ic)
        enddo
        k0f = k0f + cp(t) ; k0c = k0c + c(t)
      enddo
      g0f = sum(cp(0:me-1)) ; g0c = sum(c(0:me-1)) ; nf = cp(me) ; nc = c(me)
      if (nc /= nl(l)) stop 'pcm_faces_dir: level size'
      do ic=1,nc+1
        fi = min(2*ic-1, nf+1)
        fv = (wget(wf, g0f+fi-1) + wget(wf, g0f+fi))/(wget(wc, g0c+ic-1) + wget(wc, g0c+ic))
        if (l == 1) then
          ff1(ic) = fv
        else
          ff2(ic) = fv
        end if
      enddo
      call move_alloc(wc, wf)
    enddo
    deallocate(wf)
  contains
    real(kind=8) function wget(w, k)
      real(kind=8), intent(in) :: w(:)
      integer(kind=4), intent(in) :: k
      integer(kind=4) :: nn
      nn = size(w)
      if (k < 1) then
        wget = w(1)
        if (per) wget = w(nn)
      else if (k > nn) then
        wget = w(nn)
        if (per) wget = w(1)
      else
        wget = w(k)
      end if
    end function wget
  end subroutine pcm_faces_dir

  !----------------------------------------------------------------------
  subroutine pcm_build(c2p, hv, ru, rv)
    ! per operator: the modes of every active column (obm_modes, the column's own hv as weights), mapped to x,
    ! Gram-Schmidt in wr (fastest first), rounded to FP32; K (imex_pc_modes, or automatic from the median mode
    ! Courant numbers, 0 = Jacobi); the parts of a_m = Phi_m^T A Phi_m by probing with the 5-colouring through the
    ! fused FP64 operator imex_pf_op8 (mode 0: W M of an FP64 operand): the interior part with the 'modal' faces
    ! off, the 'modal' part as the difference with them on (c2p any positive value: the parts are formed per unit
    ! c2 and sqrt(c2))
    use param, only: lm, mm, nz, mynode, ocean_grid_comm, iSW_corn, jSW_corn
    use grid, only: pm, pn
    use scalars, only: iic, dt
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max, mpi_sum, mpi_integer, mpi_wtime
    implicit none
    real(kind=8), intent(in) :: c2p
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: hv
    real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in) :: ru, rv
    integer(kind=4), parameter :: nhb = 100                  ! Courant histogram: log10 bins of 0.05 from 1e-3
    real(kind=8) :: hf(nz), gk(0:nz), cm(4), ph(nz,4), xp(nz,4), xs(nz), w(0:nz), dz, n2, wr, nrm0, nrm, pr,&
    &               gmn, sc, s1, s2, t0, cmg(4), cou, med(4)
    real(kind=8), allocatable :: rcz(:,:,:), wrz(:,:,:)
    integer(kind=4) :: i, j, k, m, n, c, o, nps, nrq, nfb, nbad, ndrop, ierr, cnt(2), gcnt(2), kb, ib,&
    &                  hist(nhb,4), ghist(nhb,4), ntot, acc, kold
    logical :: ok, smod
    t0 = mpi_wtime()
    call tq_mark(16)                               !up to here pcg_warm_ovh, as before
    if (.not. allocated(pcm_phi)) call pcm_alloc
    kold = pcm_k
    pcm_phi = 0._8 ; pcm_act = 0._8 ; pcm_cm = 0._8 ; pcm_ci = 0._8 ; pcm_cb = 0._8
    pcm_cmax = 0._8 ; nbad = 0 ; ndrop = 0 ; hist = 0
    kb = pcm_kmax
    if (imex_pc_modes == 0) then
      ! automatic: first the switch from the WKB mode-1 speed c_1 ~ sum_k N dz / pi (N2 floored as below; no
      ! eigen-solve), median over the active columns; below imex_pc_cou_on no modes are built (Jacobi)
      do j=jb0,jb1
        do i=ib0,ib1
          if (act(i,j) <= 0._8) cycle
          cou = 0._8
          do k=1,nz-1
            dz = 0.5_8*(hv(i,j,k) + hv(i,j,k+1))
            n2 = max((ad_bb(i,j,k+1) - ad_bb(i,j,k))/dz, imex_n2_ref, imex_n2_reg)
            cou = cou + sqrt(n2)*dz
          enddo
          cou = (imex_theta_c*dt*cou/acos(-1._8)*max(pm(i,j), pn(i,j)))**2
          ib = min(nhb, max(1, 1 + int((log10(max(cou, 1.e-30_8)) + 3._8)/0.05_8)))
          hist(ib,1) = hist(ib,1) + 1
        enddo
      enddo
      call mpi_allreduce(hist(:,1), ghist(:,1), nhb, mpi_integer, mpi_sum, ocean_grid_comm, ierr)
      hist = 0
      ntot = sum(ghist(:,1)) ; acc = 0 ; cou = 0._8
      do ib=1,nhb
        acc = acc + ghist(ib,1)
        if (2*acc >= ntot) then
          cou = 10._8**(-3._8 + 0.05_8*(real(ib,8) - 0.5_8))
          exit
        end if
      enddo
      if (cou < imex_pc_cou_on) then
        pcm_k = 0
        pcm_nbuild = pcm_nbuild + 1
        if (mynode == 0) write(*,'(1x,A,I7,A,F8.3,A,F6.2,A)') 'IMEX_PCM', iic, ' K 0: median WKB mode-1'&
        &//' (theta_c dt c_1/dx)^2', cou, ' <', imex_pc_cou_on, ' -> Jacobi'
        call tq_mark(36)
        return
      end if
    end if
    call tq_mark(36)                               !the switch histogram
    do j=jb0,jb1
      do i=ib0,ib1
        if (act(i,j) <= 0._8) cycle
        do k=1,nz
          hf(k) = hv(i,j,k)
        enddo
        gk(0) = 0._8 ; gk(nz) = 0._8
        do k=1,nz-1
          dz = 0.5_8*(hv(i,j,k) + hv(i,j,k+1))
          n2 = max((ad_bb(i,j,k+1) - ad_bb(i,j,k))/dz, imex_n2_ref, imex_n2_reg)
          gk(k) = 1._8/(n2*dz)
        enddo
        call obm_modes(nz, kb, obm_nsec, hf, gk, cm(1:kb), ph(:,1:kb), nps, nrq, nfb, gmn, ok)
        if (.not. ok) nbad = nbad + 1
        do m=1,kb
          w(0) = 0._8
          do k=1,nz
            w(k) = w(k-1) - hf(k)*ph(k,m)
          enddo
          w(nz) = 0._8
          nrm0 = 0._8
          do k=1,nz
            wr = darea(i,j)*hv(i,j,k)/ad_n2c(i,j,k)
            xs(k) = -act(i,j)/ad_n2k(i,j,k)*((ad_czt(i,j,k) - ad_bb(i,j,k))*w(k)&
            &       + (ad_bb(i,j,k) - ad_czb(i,j,k))*w(k-1))/wr
            nrm0 = nrm0 + wr*xs(k)**2
          enddo
          nrm0 = sqrt(nrm0)
          do n=1,m-1                               ! wr-orthogonal to the faster modes (FP64)
            pr = 0._8
            do k=1,nz
              pr = pr + darea(i,j)*hv(i,j,k)/ad_n2c(i,j,k)*xp(k,n)*xs(k)
            enddo
            do k=1,nz
              xs(k) = xs(k) - pr*xp(k,n)
            enddo
          enddo
          nrm = 0._8
          do k=1,nz
            nrm = nrm + darea(i,j)*hv(i,j,k)/ad_n2c(i,j,k)*xs(k)**2
          enddo
          nrm = sqrt(nrm)
          if (nrm0 > 0._8 .and. nrm > 1.e-6_8*nrm0) then
            do k=1,nz
              xs(k) = xs(k)/nrm
            enddo
          else
            xs = 0._8 ; ndrop = ndrop + 1
          end if
          do k=1,nz
            xp(k,m) = xs(k)
            pcm_phi(i,j,k,m) = real(real(xs(k), 4), 8)   ! modes stored in FP32
          enddo
          pcm_cmax(m) = max(pcm_cmax(m), cm(m)*max(pm(i,j), pn(i,j)))
          cou = (imex_theta_c*dt*cm(m)*max(pm(i,j), pn(i,j)))**2
          ib = min(nhb, max(1, 1 + int((log10(max(cou, 1.e-30_8)) + 3._8)/0.05_8)))
          hist(ib,m) = hist(ib,m) + 1
        enddo
      enddo
    enddo
    call tq_mark(37)                               !the column modes
    ! K: medians of the mode Courant numbers (global histograms)
    call mpi_allreduce(hist, ghist, nhb*4, mpi_integer, mpi_sum, ocean_grid_comm, ierr)
    med = 0._8
    do m=1,kb
      ntot = sum(ghist(:,m)) ; acc = 0
      do ib=1,nhb
        acc = acc + ghist(ib,m)
        if (2*acc >= ntot) then
          med(m) = 10._8**(-3._8 + 0.05_8*(real(ib,8) - 0.5_8))
          exit
        end if
      enddo
    enddo
    if (imex_pc_modes > 0) then
      pcm_k = kb
    else if (med(1) < imex_pc_cou_on) then
      pcm_k = 0
    else
      pcm_k = 1
      do m=2,kb
        if (med(m) >= imex_pc_cou_k) pcm_k = m
      enddo
    end if
    pcm_lev = 3
    if (med(1) <= pcm_cou_l3) pcm_lev = 2
    if (imex_pc_levels > 0) pcm_lev = imex_pc_levels
    do m=pcm_k+1,kb                                ! modes not used
      pcm_phi(:,:,:,m) = 0._8
    enddo
    do m=1,pcm_k
      call exchange_xxx(pcm_phi(:,:,:,m))
      do j=lbound(pcm_act,2),ubound(pcm_act,2)
        do i=lbound(pcm_act,1),ubound(pcm_act,1)
          pcm_act(i,j,m) = 0._8
          do k=1,nz
            if (pcm_phi(i,j,k,m) /= 0._8) pcm_act(i,j,m) = 1._8
          enddo
          pcm_act(i,j,m) = pcm_act(i,j,m)*ad_act(i,j)
        enddo
      enddo
      do j=jb0,jb1                                 ! mass part: Phi^T diag(wr) Phi (centre)
        do i=ib0,ib1
          s1 = 0._8
          do k=1,nz
            s1 = s1 + darea(i,j)*hv(i,j,k)/ad_n2c(i,j,k)*pcm_phi(i,j,k,m)**2
          enddo
          pcm_cm(i,j,m) = s1
        enddo
      enddo
      if (allocated(pcm_phi4)) pcm_phi4(:,:,:,m) = real(pcm_phi(:,:,:,m), 4)
    enddo
    call tq_mark(38)                               !K, the modes' exchange, activity and mass part
    ! probing (imex_pf_op8 mode 0 with its FP64 coefficient set: rczk = -act/n2k with halos, wr = W/n2c): colour
    ! c's columns of mode m; at a column of colour col the stencil member of colour c is offset o = (c - col) mod 5:
    ! 0 centre, 1 east (i+1), 2 north (j+1), 3 south, 4 west. (SL_BR1, R1) imex_pc_direct 1: no probe, the parts
    ! assembled directly (pcm_direct_all, below)
    if (pcm_k > 0 .and. imex_pc_direct == 0) then
      allocate( rcz(GLOBAL_2D_ARRAY,nz), wrz(GLOBAL_2D_ARRAY,nz) ) ; rcz = 0._8 ; wrz = 0._8
      do k=1,nz
        do j=jb0-1,jb1+1
          do i=ib0-1,ib1+1
            rcz(i,j,k) = -ad_act(i,j)/ad_n2k(i,j,k)
          enddo
        enddo
        do j=jb0,jb1
          do i=ib0,ib1
            wrz(i,j,k) = darea(i,j)*hv(i,j,k)/ad_n2c(i,j,k)
          enddo
        enddo
      enddo
      sc = sqrt(c2p)
      smod = imex_obc_modal
      do m=1,pcm_k
        do c=0,4
          do k=1,nz
            do j=jb0-1,jb1+1
              do i=ib0-1,ib1+1
                pcm_v(i,j,k) = 0._8
                if (modulo(iSW_corn + i + 2*(jSW_corn + j), 5) == c) pcm_v(i,j,k) = pcm_phi(i,j,k,m)
              enddo
            enddo
          enddo
          imex_obc_modal = .false.                 ! interior part
          call imex_pf_op8(0, 0._8, 0._8, c2p, pcm_v, pcm_y(:,:,:,1), wk_z, wk_p, wk_r, wk_q, rcz, ad_czt, ad_czb,&
          &                ad_cu, ad_cv, hv, wrz, ru, rv, s1)
          imex_obc_modal = smod
          if (smod) call imex_pf_op8(0, 0._8, 0._8, c2p, pcm_v, pcm_y(:,:,:,2), wk_z, wk_p, wk_r, wk_q, rcz,&
          &                ad_czt, ad_czb, ad_cu, ad_cv, hv, wrz, ru, rv, s1)   ! + the 'modal' faces
          do j=jb0,jb1
            do i=ib0,ib1
              o = modulo(c - modulo(iSW_corn + i + 2*(jSW_corn + j), 5), 5)
              if (o > 2) cycle
              s1 = 0._8 ; s2 = 0._8
              do k=1,nz
                s1 = s1 + pcm_phi(i,j,k,m)*(pcm_y(i,j,k,1) - wrz(i,j,k)*pcm_v(i,j,k))
                if (smod) s2 = s2 + pcm_phi(i,j,k,m)*(pcm_y(i,j,k,2) - pcm_y(i,j,k,1))
              enddo
              pcm_ci(i,j,o+1,m) = s1/c2p
              if (o == 0 .and. smod) pcm_cb(i,j,m) = s2/sc
            enddo
          enddo
        enddo
        call exchange_xxx(pcm_ci(:,:,2,m), pcm_ci(:,:,3,m))   ! east, north couplings of the halo columns
      enddo
      deallocate(rcz, wrz)
      pcm_napp = pcm_napp + real(pcm_k*5*merge(2, 1, smod), 8)   !the probe's applications
    end if
    if (pcm_k > 0 .and. imex_pc_direct == 1) call pcm_direct_all(c2p, hv, ru, rv)   ! (SL_BR1, R1)
    call tq_mark(39)                               ! the probe (SL_BR1: or the direct assembly)
    pcm_nbuild = pcm_nbuild + 1
    pcm_tbuild = mpi_wtime() - t0
    ! (collective) the build line: K, the median and maximum mode Courant numbers (theta_c dt c_m max(pm, pn))^2
    if (imex_dlev < 2) then                   ! the lines and their reductions from level 2 on
      call tq_mark(40)
      return
    end if
    call mpi_allreduce(pcm_cmax, cmg(1:kb), kb, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    cnt = [nbad, ndrop]
    call mpi_allreduce(cnt, gcnt, 2, mpi_integer, mpi_sum, ocean_grid_comm, ierr)
    call mpi_allreduce(pcm_tbuild, s1, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (mynode == 0) write(*,'(1x,A,I7,A,I2,A,I2,A,4F8.3)') 'IMEX_PCM', iic, ' K', pcm_k, ' levels', pcm_lev,&
    &  '  median (theta_c dt c_m/dx)^2 of modes 1..', (med(m), m=1,kb)
    if (mynode == 0) write(*,'(1x,A,I7,A,4F8.3)') 'IMEX_PCM', iic, ' max (theta_c dt c_m/dx)^2:',&
    &  ((imex_theta_c*dt*cmg(m))**2, m=1,kb)
    if (mynode == 0) write(*,'(1x,A,I7,A,I6,A,I8,A,F9.2,A,A)') 'IMEX_PCM', iic, ' modes not converged',&
    &  gcnt(1), ', dropped (column, mode)', gcnt(2), ', build', 1.e3_8*s1, ' ms (max rank)',&
    &  merge(' -> Jacobi (no mode fast enough)', '                                ', pcm_k == 0)
    call tq_mark(40)                               !the lines
  end subroutine pcm_build

  !----------------------------------------------------------------------
  subroutine pcm_direct_all(c2p, hv, ru, rv)
    ! (SL_BR1, R1: imex_pc_direct >= 1) the K 2-D mode operators assembled directly, per mode m: what pcm_build's
    ! probe extracts from imex_pf_op8 (mode 0; rczk = rcz = -ad_act/ad_n2k, ad_czt, ad_czb, ad_cu, ad_cv, hz = hv,
    ! ru, rv, cxo, cyo and, with imex_obc_modal, the open faces of obm_ufx / obm_vfx), formed from each column's own
    ! operand phi_m alone. imex_pf_op8 couples a column with its four face neighbours only: a face's g (D^T) from its
    ! two columns (cu (zc_L - zc_R) + dbar_L - dbar_R, zc = rczk x, dbar the column's sum of czt zc - czb zc), the
    ! face's depth-mean removal (sg, ru / rv) and the open face's Y (obm_y) on that face's g alone, a cell's D from
    ! its four faces and its own column (dv, w, czt, czb). That is why the probe's 5-colouring separates the parts,
    ! and why each part is a sum over faces of one side's contribution:
    ! - per column (halo ring included) zc = rcz phi_m and dbar (imex_pf_op8's col_row);
    ! - per u-face (i, j) the flux from the west column alone (fua: g = cu zc_W + dbar_W) and from the east column
    !   alone (fub: g = cu (-zc_E) - dbar_E), each fu = hf cxo (g - ru sum hf g), hf = (hz_W + hz_E)/2 (the
    !   u-face block of imex_pf_op8); per v-face the same with the south (fva) and north (fvb) column, cv, rv, cyo
    !   (vfaces);
    ! - per cell, D of a set of face fluxes (fe, fw, fn, fs): dv = fe - fw + fn - fs, w(k) = w(k-1) - dv(k) (w(nz) = 0),
    !   s = cu_e fe - cu_w fw + cv_n fn - cv_s fs + czt w(k) - czb w(k-1), and the part phi_m^T rcz s:
    !   centre: the cell's own fluxes (fe = fua(i+1), fw = fub(i), fn = fva(j+1), fs = fvb(j)); east: the east
    !   column's flux through the shared face (fe = fub(i+1), the others 0); north (fn = fvb(j+1));
    !   'modal' (imex_obc_modal; open faces, ob_act > 0): the cell's own open-face flux rtc ob_hn Y(g) less its
    !   interior flux (fua / fub / fva / fvb of that side; 0 there, as cxo, cyo are 0 on the edge faces), times
    !   sqrt(c2p) (rtc = 1/sqrt(c2p)).
    ! These are the probe's (y1 - W v)/c2 and (y2 - y1)/sqrt(c2) in exact arithmetic; only the order of the operations
    ! differs (round-off). Interior columns, then the east and north couplings' halos exchanged as after the probe.
    !DIR$ ATTRIBUTES NOINLINE :: pcm_direct_all
    use param, only: lm, mm, nz
    use roms_mpi, only: exchange_xxx
    implicit none
    real(kind=8), intent(in) :: c2p
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: hv
    real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in) :: ru, rv
    real(kind=8), allocatable :: zc(:,:,:), db(:,:,:), fua(:,:,:), fub(:,:,:), fva(:,:,:), fvb(:,:,:), dc(:,:,:)
    real(kind=8) :: g(nz), z0(nz), fe(nz), fw(nz), fn(nz), fs(nz), tc(nz), sg, sc, rtc
    integer(kind=4) :: i, j, k, m
    logical :: smod
    smod = imex_obc_modal
    sc = sqrt(c2p) ; rtc = 1._8/sqrt(c2p)
    z0 = 0._8
    allocate( zc(nz,ib0-1:ib1+1,jb0-1:jb1+1), db(nz,ib0-1:ib1+1,jb0-1:jb1+1), fua(nz,ib0:ib1+1,jb0:jb1),&
    &         fub(nz,ib0:ib1+1,jb0:jb1), fva(nz,ib0:ib1,jb0:jb1+1), fvb(nz,ib0:ib1,jb0:jb1+1),&
    &         dc(ib0:ib1,jb0:jb1,4) )
    do m=1,pcm_k
      do j=jb0-1,jb1+1                             ! the operand's zc and dbar per column (col_row)
        do i=ib0-1,ib1+1
          do k=1,nz
            zc(k,i,j) = (-ad_act(i,j)/ad_n2k(i,j,k))*pcm_phi(i,j,k,m)
          enddo
          db(nz,i,j) = 0._8 ; sg = 0._8
          do k=nz-1,1,-1
            sg = sg + ad_czt(i,j,k)*zc(k,i,j) - ad_czb(i,j,k+1)*zc(k+1,i,j)
            db(k,i,j) = -sg
          enddo
        enddo
      enddo
      do j=jb0,jb1                                 ! u-faces: the flux from each side alone
        do i=ib0,ib1+1
          do k=1,nz
            g(k) = ad_cu(i,j,k)*zc(k,i-1,j) + db(k,i-1,j)
          enddo
          call uface(i, j, g, fua(:,i,j))
          do k=1,nz
            g(k) = ad_cu(i,j,k)*(-zc(k,i,j)) - db(k,i,j)
          enddo
          call uface(i, j, g, fub(:,i,j))
        enddo
      enddo
      do j=jb0,jb1+1                               ! v-faces
        do i=ib0,ib1
          do k=1,nz
            g(k) = ad_cv(i,j,k)*zc(k,i,j-1) + db(k,i,j-1)
          enddo
          call vface(i, j, g, fva(:,i,j))
          do k=1,nz
            g(k) = ad_cv(i,j,k)*(-zc(k,i,j)) - db(k,i,j)
          enddo
          call vface(i, j, g, fvb(:,i,j))
        enddo
      enddo
      do j=jb0,jb1                                 ! the cells
        do i=ib0,ib1
          dc(i,j,1) = cell(i, j, fua(:,i+1,j), fub(:,i,j), fva(:,i,j+1), fvb(:,i,j))   ! centre
          dc(i,j,2) = cell(i, j, fub(:,i+1,j), z0, z0, z0)                              ! east
          dc(i,j,3) = cell(i, j, z0, z0, fvb(:,i,j+1), z0)                              ! north
          dc(i,j,4) = 0._8
          if (smod) then                           ! 'modal': the cell's own open faces, modal less interior flux
            fe = 0._8 ; fw = 0._8 ; fn = 0._8 ; fs = 0._8
            if (i == ib0 .and. ob_edge(1)) then
              if (ob_act(j,1) > 0._8) then
                do k=1,nz
                  g(k) = ad_cu(i,j,k)*(-zc(k,i,j)) - db(k,i,j)
                enddo
                call obm_y(1, j, g, tc)
                do k=1,nz
                  fw(k) = rtc*ob_hn(k,j,1)*tc(k) - fub(k,i,j)
                enddo
              end if
            end if
            if (i == ib1 .and. ob_edge(2)) then
              if (ob_act(j,2) > 0._8) then
                do k=1,nz
                  g(k) = ad_cu(i+1,j,k)*zc(k,i,j) + db(k,i,j)
                enddo
                call obm_y(2, j, g, tc)
                do k=1,nz
                  fe(k) = rtc*ob_hn(k,j,2)*tc(k) - fua(k,i+1,j)
                enddo
              end if
            end if
            if (j == jb0 .and. ob_edge(3)) then
              if (ob_act(i,3) > 0._8) then
                do k=1,nz
                  g(k) = ad_cv(i,j,k)*(-zc(k,i,j)) - db(k,i,j)
                enddo
                call obm_y(3, i, g, tc)
                do k=1,nz
                  fs(k) = rtc*ob_hn(k,i,3)*tc(k) - fvb(k,i,j)
                enddo
              end if
            end if
            if (j == jb1 .and. ob_edge(4)) then
              if (ob_act(i,4) > 0._8) then
                do k=1,nz
                  g(k) = ad_cv(i,j+1,k)*zc(k,i,j) + db(k,i,j)
                enddo
                call obm_y(4, i, g, tc)
                do k=1,nz
                  fn(k) = rtc*ob_hn(k,i,4)*tc(k) - fva(k,i,j+1)
                enddo
              end if
            end if
            dc(i,j,4) = sc*cell(i, j, fe, fw, fn, fs)
          end if
        enddo
      enddo
      do j=jb0,jb1                                 ! the direct parts are used
        do i=ib0,ib1
          pcm_ci(i,j,1,m) = dc(i,j,1) ; pcm_ci(i,j,2,m) = dc(i,j,2) ; pcm_ci(i,j,3,m) = dc(i,j,3)
          if (smod) pcm_cb(i,j,m) = dc(i,j,4)
        enddo
      enddo
      call exchange_xxx(pcm_ci(:,:,2,m), pcm_ci(:,:,3,m))   ! east, north couplings of the halo columns
    enddo
    deallocate(zc, db, fua, fub, fva, fvb, dc)
  contains
    subroutine uface(ii, jj, gg, ff)
      ! the u-face block of imex_pf_op8: ff = hf cxo (gg - ru sum hf gg)
      integer(kind=4), intent(in) :: ii, jj
      real(kind=8), intent(in) :: gg(nz)
      real(kind=8), intent(out) :: ff(nz)
      real(kind=8) :: s0
      integer(kind=4) :: kk
      s0 = 0._8
      do kk=1,nz
        s0 = s0 + 0.5_8*(hv(ii,jj,kk)+hv(ii-1,jj,kk))*gg(kk)
      enddo
      s0 = s0*ru(ii,jj)
      do kk=1,nz
        ff(kk) = 0.5_8*(hv(ii,jj,kk)+hv(ii-1,jj,kk))*cxo(ii,jj)*(gg(kk) - s0)
      enddo
    end subroutine uface
    subroutine vface(ii, jf, gg, ff)
      ! imex_pf_op8's vfaces at the v-face (ii, jf)
      integer(kind=4), intent(in) :: ii, jf
      real(kind=8), intent(in) :: gg(nz)
      real(kind=8), intent(out) :: ff(nz)
      real(kind=8) :: s0
      integer(kind=4) :: kk
      s0 = 0._8
      do kk=1,nz
        s0 = s0 + 0.5_8*(hv(ii,jf,kk)+hv(ii,jf-1,kk))*gg(kk)
      enddo
      s0 = s0*rv(ii,jf)
      do kk=1,nz
        ff(kk) = 0.5_8*(hv(ii,jf,kk)+hv(ii,jf-1,kk))*cyo(ii,jf)*(gg(kk) - s0)
      enddo
    end subroutine vface
    real(kind=8) function cell(ii, jj, ffe, ffw, ffn, ffs)
      ! imex_pf_op8's D at cell (ii, jj) of the face fluxes (east, west, north, south), then phi_m^T rcz s
      integer(kind=4), intent(in) :: ii, jj
      real(kind=8), intent(in) :: ffe(nz), ffw(nz), ffn(nz), ffs(nz)
      real(kind=8) :: ww, wwm, ss, dd
      integer(kind=4) :: kk
      cell = 0._8 ; wwm = 0._8
      do kk=1,nz
        dd = ffe(kk) - ffw(kk) + ffn(kk) - ffs(kk)
        ww = 0._8
        if (kk < nz) ww = wwm - dd
        ss = ad_cu(ii+1,jj,kk)*ffe(kk) - ad_cu(ii,jj,kk)*ffw(kk) + ad_cv(ii,jj+1,kk)*ffn(kk) - ad_cv(ii,jj,kk)*ffs(kk)&
        &  + ad_czt(ii,jj,kk)*ww - ad_czb(ii,jj,kk)*wwm
        wwm = ww
        cell = cell + pcm_phi(ii,jj,kk,m)*(-ad_act(ii,jj)/ad_n2k(ii,jj,kk))*ss
      enddo
    end function cell
  end subroutine pcm_direct_all


  !----------------------------------------------------------------------
  subroutine pcm_stage(stage, c2, hv)
    ! per stage and c2: d_K = diag(M) - sum_m lam_m W (Phi_m/n2c)^2, lam_m = c2 a_int(centre) + sqrt(c2)
    ! a_modal(centre), floored at 1/n2c, its reciprocal pcm_dki; G = Phi^T W d_K Phi and G^-1 per column; the
    ! three V-cycle levels of each mode
    use param, only: lm, mm, nz
    use implicit_fs_mod, only: mg_coarsen
    implicit none
    integer(kind=4), intent(in) :: stage
    real(kind=8), intent(in) :: c2
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: hv
    real(kind=8) :: sc, dm, dk, g(4,4), gi(4,4), lam(4), ww
    real(kind=8), allocatable, dimension(:,:) :: ec, cwc, csc
    integer(kind=4) :: i, j, k, m, n, o0, o1, o2, kk
    logical :: am(4)
    sc = sqrt(c2)
    kk = pcm_k
    do j=jb0,jb1
      do i=ib0,ib1
        do m=1,kk
          lam(m) = c2*pcm_ci(i,j,1,m) + sc*pcm_cb(i,j,m)
          am(m) = pcm_act(i,j,m) > 0._8
        enddo
        g = 0._8
        do k=1,nz
          dm = 1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k)
          if (imex_obc_modal) then
            if (ob_kd(i,j,k) > 0._8) dm = dm + sc*ob_kd(i,j,k)
          end if
          ww = darea(i,j)*hv(i,j,k)
          dk = dm
          do m=1,kk
            dk = dk - lam(m)*ww*(pcm_phi(i,j,k,m)/ad_n2c(i,j,k))**2
          enddo
          dk = max(dk, 1._8/ad_n2c(i,j,k))
          pcm_dki(i,j,k,stage) = act(i,j)/dk
          do m=1,kk
            do n=1,kk
              g(n,m) = g(n,m) + pcm_phi(i,j,k,n)*pcm_phi(i,j,k,m)*ww*dk
            enddo
          enddo
        enddo
        do m=1,kk                                   ! inactive modes: unit row and column, zero in G^-1
          if (am(m)) cycle
          g(m,1:kk) = 0._8 ; g(1:kk,m) = 0._8 ; g(m,m) = 1._8
        enddo
        call pcm_inv(kk, g, gi)
        do m=1,kk
          do n=1,kk
            if (.not. (am(m) .and. am(n))) gi(n,m) = 0._8
            pcm_gi(i,j,n,m,stage) = gi(n,m)
          enddo
        enddo
      enddo
    enddo
    o0 = pcm_off(0) ; o1 = pcm_off(1) ; o2 = pcm_off(2)
    allocate( ec(0:pcm_nx(0)+1,0:pcm_ny(0)+1), cwc(0:pcm_nx(0)+1,0:pcm_ny(0)+1), csc(0:pcm_nx(0)+1,0:pcm_ny(0)+1) )
    do m=1,kk
      call pcm_fine(pcm_nx(0), pcm_ny(0), m, c2, pcm_e(o0,m,stage), pcm_cw(o0,m,stage), pcm_cs(o0,m,stage),&
      &             pcm_di(o0,m,stage), ec, cwc, csc)
      call mg_coarsen(pcm_nx(0), pcm_ny(0), ec, cwc, csc, pcm_nx(1), pcm_ny(1), pcm_ffx1, pcm_ffy1,&
      &               pcm_e(o1,m,stage), pcm_cw(o1,m,stage), pcm_cs(o1,m,stage), pcm_di(o1,m,stage))
      call mg_coarsen(pcm_nx(1), pcm_ny(1), pcm_e(o1,m,stage), pcm_cw(o1,m,stage), pcm_cs(o1,m,stage),&
      &               pcm_nx(2), pcm_ny(2), pcm_ffx2, pcm_ffy2,&
      &               pcm_e(o2,m,stage), pcm_cw(o2,m,stage), pcm_cs(o2,m,stage), pcm_di(o2,m,stage))
    enddo
    deallocate(ec, cwc, csc)
  end subroutine pcm_stage

  !----------------------------------------------------------------------
  subroutine pcm_fine(nx, ny, m, c2, e, cw, cs, di, ec, cwc, csc)
    ! level 0 of mode m in the format of implicit_fs_mod's kernels: A x = e x + sum_faces c (x - x_nb), c the
    ! face conductance = minus the coupling (cw west faces 1..nx+1, cs south faces 1..ny+1), e the row sum
    ! (floored at 1e-12 diag on active cells: positive couplings), di = 1/diag (0 on inactive cells); ec, cwc,
    ! csc the copies with the row sums and conductances clamped at 0 that level 1 is coarsened from (as the
    ! Python reference)
    use param, only: lm, mm, nz
    implicit none
    integer(kind=4), intent(in) :: nx, ny, m
    real(kind=8), intent(in) :: c2
    real(kind=8), dimension(0:nx+1,0:ny+1), intent(inout) :: e, cw, cs, di, ec, cwc, csc
    real(kind=8) :: d, rs
    integer(kind=4) :: i, j, ii, jj
    e = 0._8 ; cw = 0._8 ; cs = 0._8 ; di = 0._8 ; ec = 0._8 ; cwc = 0._8 ; csc = 0._8
    do jj=1,ny
      j = jb0 - 1 + jj
      do ii=1,nx+1
        i = ib0 - 1 + ii                            ! face between cells i-1 and i
        cw(ii,jj) = -c2*pcm_ci(i-1,j,2,m)*pcm_act(i-1,j,m)*pcm_act(i,j,m)
      enddo
    enddo
    do jj=1,ny+1
      j = jb0 - 1 + jj
      do ii=1,nx
        i = ib0 - 1 + ii
        cs(ii,jj) = -c2*pcm_ci(i,j-1,3,m)*pcm_act(i,j-1,m)*pcm_act(i,j,m)
      enddo
    enddo
    do jj=1,ny
      j = jb0 - 1 + jj
      do ii=1,nx
        i = ib0 - 1 + ii
        if (pcm_act(i,j,m) <= 0._8) cycle
        d = pcm_cm(i,j,m) + c2*pcm_ci(i,j,1,m) + sqrt(c2)*pcm_cb(i,j,m)
        if (d <= 0._8) cycle
        rs = d - (cw(ii,jj) + cw(ii+1,jj) + cs(ii,jj) + cs(ii,jj+1))
        ec(ii,jj) = max(rs, 0._8)
        e(ii,jj) = max(rs, 1.e-12_8*d)
        di(ii,jj) = 1._8/d
      enddo
    enddo
    do jj=1,ny+1
      do ii=1,nx+1
        cwc(ii,jj) = max(cw(ii,jj), 0._8) ; csc(ii,jj) = max(cs(ii,jj), 0._8)
      enddo
    enddo
  end subroutine pcm_fine

  !----------------------------------------------------------------------
  subroutine pcm_inv(n, a, ai)
    ! ai = a^-1 for a small symmetric positive definite matrix (Gauss-Jordan, no pivoting)
    implicit none
    integer(kind=4), intent(in) :: n
    real(kind=8), intent(in) :: a(4,4)
    real(kind=8), intent(out) :: ai(4,4)
    real(kind=8) :: w(4,8), p
    integer(kind=4) :: i, j
    w = 0._8
    do i=1,n
      w(i,1:n) = a(i,1:n) ; w(i,n+i) = 1._8
    enddo
    do i=1,n
      p = 1._8/w(i,i)
      w(i,1:2*n) = w(i,1:2*n)*p
      do j=1,n
        if (j == i) cycle
        w(j,1:2*n) = w(j,1:2*n) - w(j,i)*w(i,1:2*n)
      enddo
    enddo
    ai = 0._8
    ai(1:n,1:n) = w(1:n,n+1:2*n)
  end subroutine pcm_inv

  !----------------------------------------------------------------------
  subroutine pcm_apply(stage, r, z, hv, rz, rr, rk)
    ! z = P r (the mode-split preconditioner, one projection) and the local <r,z>, <r,r>, <r, d_K^-1 r>
    ! (volume-weighted)
    use param, only: lm, mm, nz
    use mpi_f08, only: mpi_wtime
    implicit none
    integer(kind=4), intent(in) :: stage
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: r, hv
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: z
    real(kind=8), intent(out) :: rz, rr, rk
    real(kind=8) :: t0, ww, zz, rc(4), av(4)
    integer(kind=4) :: i, j, k, m, n, ii, jj
    t0 = mpi_wtime()
    pcm_rc = 0._8
    do m=1,pcm_k                                  ! rc = Phi^T W r
      do k=1,nz
        do jj=1,pcm_ny(0)
          j = jb0 - 1 + jj
          do ii=1,pcm_nx(0)
            i = ib0 - 1 + ii
            pcm_rc(ii,jj,m) = pcm_rc(ii,jj,m) + pcm_phi(i,j,k,m)*darea(i,j)*hv(i,j,k)*r(i,j,k)
          enddo
        enddo
      enddo
    enddo
    call pcm_vcycle(stage)                        ! one V-cycle per mode: pcm_a = V(rc)
    do jj=1,pcm_ny(0)                             ! pcm_a = V(rc) - G^-1 rc
      j = jb0 - 1 + jj
      do ii=1,pcm_nx(0)
        i = ib0 - 1 + ii
        do m=1,pcm_k
          rc(m) = pcm_rc(ii,jj,m)
        enddo
        do n=1,pcm_k
          av(n) = pcm_a(ii,jj,n)*pcm_act(i,j,n)
          do m=1,pcm_k
            av(n) = av(n) - pcm_gi(i,j,n,m,stage)*rc(m)
          enddo
        enddo
        do n=1,pcm_k
          pcm_a(ii,jj,n) = av(n)
        enddo
      enddo
    enddo
    rz = 0._8 ; rr = 0._8 ; rk = 0._8
    do k=1,nz
      do jj=1,pcm_ny(0)
        j = jb0 - 1 + jj
        do ii=1,pcm_nx(0)
          i = ib0 - 1 + ii
          zz = r(i,j,k)*pcm_dki(i,j,k,stage)
          do m=1,pcm_k
            zz = zz + pcm_phi(i,j,k,m)*pcm_a(ii,jj,m)
          enddo
          z(i,j,k) = zz
          ww = darea(i,j)*hv(i,j,k)
          rz = rz + ww*r(i,j,k)*zz
          rr = rr + ww*r(i,j,k)*r(i,j,k)
          rk = rk + ww*r(i,j,k)*r(i,j,k)*pcm_dki(i,j,k,stage)
        enddo
      enddo
    enddo
    pc_tapply = pc_tapply + (mpi_wtime() - t0) ; pc_napply = pc_napply + 1._8
  end subroutine pcm_apply

  !----------------------------------------------------------------------
  subroutine pcm_vcycle(stage)
    ! pcm_a(:,:,m) = one V-cycle on mode m's 2-D operator applied to pcm_rc(:,:,m), from zero, for the K modes
    ! together (the level kernels per mode, the halo exchanges of the K modes in one message each, pcm_exchk): per
    ! level a pre-sweep from zero (no exchange), exchange, residual, sum restriction; 2 + 2 sweeps on the coarsest
    ! level (an exchange before each but the first); injection, exchange, a post-sweep (mg_level_down/up of
    ! implicit_fs_mod with one sweep; smoother imex_pc_smoother)
    use implicit_fs_mod, only: mg_smooth, mg_resid, mg_restrict, mg_prolong
    use mpi_f08, only: mpi_wtime
    implicit none
    integer(kind=4), intent(in) :: stage
    integer(kind=4) :: o0, o1, o2, n0x, n0y, n1x, n1y, n2x, n2y, m, s1, s2, k
    character(len=8) :: sm
    real(kind=8) :: tv
    tv = mpi_wtime() ; pcm_vfirst = .true. ; pcm_tm(9) = pcm_tm(9) + 1._8
    o0 = pcm_off(0) ; o1 = pcm_off(1) ; o2 = pcm_off(2)
    n0x = pcm_nx(0) ; n0y = pcm_ny(0) ; n1x = pcm_nx(1) ; n1y = pcm_ny(1) ; n2x = pcm_nx(2) ; n2y = pcm_ny(2)
    s1 = (n1x+2)*(n1y+2) ; s2 = (n2x+2)*(n2y+2)
    sm = imex_pc_smoother
    ! level 0: x = pcm_a(:,:,m), b = pcm_rc(:,:,m)
    do m=1,pcm_k
      pcm_a(:,:,m) = 0._8
      call mg_smooth(n0x, n0y, pcm_a(:,:,m), pcm_rc(:,:,m), pcm_cw(o0,m,stage), pcm_cs(o0,m,stage),&
      &              pcm_di(o0,m,stage), 1, trim(sm))
    enddo
    call pcm_exchk(n0x, n0y, (n0x+2)*(n0y+2), 1, pcm_a)
    do m=1,pcm_k
      call mg_resid(n0x, n0y, pcm_a(:,:,m), pcm_rc(:,:,m), pcm_e(o0,m,stage), pcm_cw(o0,m,stage),&
      &             pcm_cs(o0,m,stage), pcm_r(o0,m))
      call mg_restrict(n0x, n0y, pcm_r(o0,m), n1x, n1y, pcm_b(o1,m))
      ! level 1
      pcm_x(o1:o1+s1-1,m) = 0._8
      call mg_smooth(n1x, n1y, pcm_x(o1,m), pcm_b(o1,m), pcm_cw(o1,m,stage), pcm_cs(o1,m,stage),&
      &              pcm_di(o1,m,stage), 1, trim(sm))
    enddo
    if (pcm_lev == 2) then                        ! level 1 is the coarsest: imex_pc_ncoarse pre- and post-sweeps
      do k=2,2*imex_pc_ncoarse
        call pcm_exchk(n1x, n1y, pcm_ntot, o1, pcm_x)
        do m=1,pcm_k
          call mg_smooth(n1x, n1y, pcm_x(o1,m), pcm_b(o1,m), pcm_cw(o1,m,stage), pcm_cs(o1,m,stage),&
          &              pcm_di(o1,m,stage), merge(1, 2, k <= imex_pc_ncoarse), trim(sm))
        enddo
      enddo
      do m=1,pcm_k
        call mg_prolong(n1x, n1y, pcm_x(o1,m), n0x, n0y, pcm_a(:,:,m), pcm_e(o0,m,stage))
      enddo
      call pcm_exchk(n0x, n0y, (n0x+2)*(n0y+2), 1, pcm_a)
      do m=1,pcm_k
        call mg_smooth(n0x, n0y, pcm_a(:,:,m), pcm_rc(:,:,m), pcm_cw(o0,m,stage), pcm_cs(o0,m,stage),&
        &              pcm_di(o0,m,stage), 2, trim(sm))
      enddo
      pcm_tm(5) = pcm_tm(5) + (mpi_wtime() - tv)
      return
    end if
    call pcm_exchk(n1x, n1y, pcm_ntot, o1, pcm_x)
    do m=1,pcm_k
      call mg_resid(n1x, n1y, pcm_x(o1,m), pcm_b(o1,m), pcm_e(o1,m,stage), pcm_cw(o1,m,stage),&
      &             pcm_cs(o1,m,stage), pcm_r(o1,m))
      call mg_restrict(n1x, n1y, pcm_r(o1,m), n2x, n2y, pcm_b(o2,m))
      ! level 2 (coarsest): 2 pre- and 2 post-sweeps
      pcm_x(o2:o2+s2-1,m) = 0._8
      call mg_smooth(n2x, n2y, pcm_x(o2,m), pcm_b(o2,m), pcm_cw(o2,m,stage), pcm_cs(o2,m,stage),&
      &              pcm_di(o2,m,stage), 1, trim(sm))
    enddo
    do k=2,2*imex_pc_ncoarse
      call pcm_exchk(n2x, n2y, pcm_ntot, o2, pcm_x)
      do m=1,pcm_k
        call mg_smooth(n2x, n2y, pcm_x(o2,m), pcm_b(o2,m), pcm_cw(o2,m,stage), pcm_cs(o2,m,stage),&
        &              pcm_di(o2,m,stage), merge(1, 2, k <= imex_pc_ncoarse), trim(sm))
      enddo
    enddo
    ! up
    do m=1,pcm_k
      call mg_prolong(n2x, n2y, pcm_x(o2,m), n1x, n1y, pcm_x(o1,m), pcm_e(o1,m,stage))
    enddo
    call pcm_exchk(n1x, n1y, pcm_ntot, o1, pcm_x)
    do m=1,pcm_k
      call mg_smooth(n1x, n1y, pcm_x(o1,m), pcm_b(o1,m), pcm_cw(o1,m,stage), pcm_cs(o1,m,stage),&
      &              pcm_di(o1,m,stage), 2, trim(sm))
      call mg_prolong(n1x, n1y, pcm_x(o1,m), n0x, n0y, pcm_a(:,:,m), pcm_e(o0,m,stage))
    enddo
    call pcm_exchk(n0x, n0y, (n0x+2)*(n0y+2), 1, pcm_a)
    do m=1,pcm_k
      call mg_smooth(n0x, n0y, pcm_a(:,:,m), pcm_rc(:,:,m), pcm_cw(o0,m,stage), pcm_cs(o0,m,stage),&
      &              pcm_di(o0,m,stage), 2, trim(sm))
    enddo
    pcm_tm(5) = pcm_tm(5) + (mpi_wtime() - tv)
  end subroutine pcm_vcycle

  !----------------------------------------------------------------------
  subroutine pcm_exchk(nx, ny, ld, o, x)
    ! 1-wide halo exchange of a level vector of the pcm_k modes with the four neighbours, one message per side
    ! for all modes (implicit_fs_mod's mg_exch for K fields): x(ld, *), mode m's (0:nx+1, 0:ny+1) array starting at
    ! x(o, m); no neighbour (physical edge, mpi_masking): halo 0
    use param, only: ocean_grid_comm
    use roms_mpi, only: p_w, p_e, p_s, p_n
    use mpi_f08, only: mpi_isend, mpi_irecv, mpi_waitall, mpi_request, mpi_double_precision, mpi_statuses_ignore,&
    &                  mpi_wtime
    implicit none
    integer(kind=4), intent(in) :: nx, ny, ld, o
    real(kind=8), intent(inout) :: x(ld, *)
    real(kind=8), allocatable, save :: sb(:,:), rb(:,:)
    type(mpi_request) :: req(8)
    integer(kind=4) :: nr, ierr, n, i, j, m, kk, nk
    real(kind=8) :: te
    te = mpi_wtime()
    kk = pcm_k
    n = max(nx, ny)*kk
    if (.not. allocated(sb)) then
      allocate(sb((max(pcm_nx(0), pcm_ny(0)))*pcm_kmax, 4), rb((max(pcm_nx(0), pcm_ny(0)))*pcm_kmax, 4))
    end if
    nr = 0
    if (p_e >= 0) then
      nr = nr + 1 ; call mpi_irecv(rb(1,1), ny*kk, mpi_double_precision, p_e, 21, ocean_grid_comm, req(nr), ierr)
    end if
    if (p_w >= 0) then
      nr = nr + 1 ; call mpi_irecv(rb(1,2), ny*kk, mpi_double_precision, p_w, 22, ocean_grid_comm, req(nr), ierr)
    end if
    if (p_n >= 0) then
      nr = nr + 1 ; call mpi_irecv(rb(1,3), nx*kk, mpi_double_precision, p_n, 23, ocean_grid_comm, req(nr), ierr)
    end if
    if (p_s >= 0) then
      nr = nr + 1 ; call mpi_irecv(rb(1,4), nx*kk, mpi_double_precision, p_s, 24, ocean_grid_comm, req(nr), ierr)
    end if
    ! element (i, j) of mode m: x(o + i + j*(nx+2), m)
    if (p_w >= 0) then
      do m=1,kk
        do j=1,ny
          sb(j+(m-1)*ny,1) = x(o + 1 + j*(nx+2), m)
        enddo
      enddo
      nr = nr + 1 ; call mpi_isend(sb(1,1), ny*kk, mpi_double_precision, p_w, 21, ocean_grid_comm, req(nr), ierr)
    end if
    if (p_e >= 0) then
      do m=1,kk
        do j=1,ny
          sb(j+(m-1)*ny,2) = x(o + nx + j*(nx+2), m)
        enddo
      enddo
      nr = nr + 1 ; call mpi_isend(sb(1,2), ny*kk, mpi_double_precision, p_e, 22, ocean_grid_comm, req(nr), ierr)
    end if
    if (p_s >= 0) then
      do m=1,kk
        do i=1,nx
          sb(i+(m-1)*nx,3) = x(o + i + 1*(nx+2), m)
        enddo
      enddo
      nr = nr + 1 ; call mpi_isend(sb(1,3), nx*kk, mpi_double_precision, p_s, 23, ocean_grid_comm, req(nr), ierr)
    end if
    if (p_n >= 0) then
      do m=1,kk
        do i=1,nx
          sb(i+(m-1)*nx,4) = x(o + i + ny*(nx+2), m)
        enddo
      enddo
      nr = nr + 1 ; call mpi_isend(sb(1,4), nx*kk, mpi_double_precision, p_n, 24, ocean_grid_comm, req(nr), ierr)
    end if
    call mpi_waitall(nr, req, mpi_statuses_ignore, ierr)
    do m=1,kk
      do j=1,ny
        x(o + nx + 1 + j*(nx+2), m) = 0._8 ; x(o + j*(nx+2), m) = 0._8
        if (p_e >= 0) x(o + nx + 1 + j*(nx+2), m) = rb(j+(m-1)*ny,1)
        if (p_w >= 0) x(o + j*(nx+2), m) = rb(j+(m-1)*ny,2)
      enddo
      do i=1,nx
        x(o + i + (ny+1)*(nx+2), m) = 0._8 ; x(o + i, m) = 0._8
        if (p_n >= 0) x(o + i + (ny+1)*(nx+2), m) = rb(i+(m-1)*nx,3)
        if (p_s >= 0) x(o + i, m) = rb(i+(m-1)*nx,4)
      enddo
    enddo
    if (pcm_vfirst) then                          ! (the first absorbs the ranks' imbalance of the sweep before)
      pcm_tm(3) = pcm_tm(3) + (mpi_wtime() - te)
    else
      pcm_tm(4) = pcm_tm(4) + (mpi_wtime() - te)
    end if
    pcm_vfirst = .false.
  end subroutine pcm_exchk

  !----------------------------------------------------------------------
  subroutine pcm_rcsum(rt)
    ! fused 'modes' start-up: pcm_rc = Phi^T rt (rt = W r, the W-scaled residual of imex_pcgf8/4)
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: rt
    integer(kind=4) :: i, j, k, m, ii, jj
    pcm_rc = 0._8
    do m=1,pcm_k
      do k=1,nz
        do j=jb0,jb1
          jj = j - jb0 + 1
          do i=ib0,ib1
            ii = i - ib0 + 1
            pcm_rc(ii,jj,m) = pcm_rc(ii,jj,m) + pcm_phi(i,j,k,m)*rt(i,j,k)
          enddo
        enddo
      enddo
    enddo
  end subroutine pcm_rcsum

  !----------------------------------------------------------------------
  subroutine pcm_post(stage, rca, slot)
    ! fused 'modes', after pcm_rc = Phi^T rt is formed (start-up: pcm_rcsum; iteration: imex_pf_up8/4): one
    ! V-cycle per mode, pcm_a = act V(rc) - G^-1 rc and the local sum rca = <rc, a>, so <rt, z> = <rt, z_J> + rca
    ! (z = z_J + Phi a by pcm_zadd8/4 on the tile; the PCG's z exchange carries it to the halo ring). imex_redu: the
    ! column partials of <rt, z_J> in rd_c(:,:,1) are copied to rd_c(:,:,slot) (the d_K stopping norm) and the
    ! column's rc.a is added to rd_c(:,:,1)
    use param, only: lm, mm, nz
    use mpi_f08, only: mpi_wtime
    implicit none
    integer(kind=4), intent(in) :: stage, slot
    real(kind=8), intent(out) :: rca
    real(kind=8) :: t0, t1, rc(4), av(4), cs
    integer(kind=4) :: i, j, m, n, ii, jj
    t0 = mpi_wtime()
    call pcm_vcycle(stage)
    t1 = mpi_wtime()
    rca = 0._8
    do jj=1,pcm_ny(0)
      j = jb0 - 1 + jj
      do ii=1,pcm_nx(0)
        i = ib0 - 1 + ii
        cs = 0._8
        do m=1,pcm_k
          rc(m) = pcm_rc(ii,jj,m)
        enddo
        do n=1,pcm_k
          av(n) = pcm_a(ii,jj,n)*pcm_act(i,j,n)
          do m=1,pcm_k
            av(n) = av(n) - pcm_gi(i,j,n,m,stage)*rc(m)
          enddo
          cs = cs + rc(n)*av(n)
        enddo
        do n=1,pcm_k
          pcm_a(ii,jj,n) = av(n)
        enddo
        rca = rca + cs
        if (redu_on) then
          rd_c(i,j,slot) = rd_c(i,j,1)
          rd_c(i,j,1) = rd_c(i,j,1) + cs
        end if
      enddo
    enddo
    pc_tapply = pc_tapply + (mpi_wtime() - t0)
    pcm_tm(2) = pcm_tm(2) + (mpi_wtime() - t0) ; pcm_tm(6) = pcm_tm(6) + (mpi_wtime() - t1)
  end subroutine pcm_post

  !----------------------------------------------------------------------
  subroutine pcm_zadd8(z)
    ! fused 'modes': z = z_J + Phi a on the tile (z_J from the update sweep or the start-up; storage real(8)). Per
    ! row the modes in turn, each an i-loop of zz = zz + phi a: per element the same chain over m, in the same
    ! order, as an inner loop over m (the same bits), but vectorized over i
    use param, only: lm, mm, nz
    use mpi_f08, only: mpi_wtime
    implicit none
    real(8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: z
    real(kind=8) :: t0
    integer(kind=4) :: i, j, k, m, jj
    t0 = mpi_wtime()
    do k=1,nz
      do j=jb0,jb1
        jj = j - jb0 + 1
        do m=1,pcm_k
          do i=ib0,ib1
            z(i,j,k) = z(i,j,k) + pcm_phi(i,j,k,m)*pcm_a(i-ib0+1,jj,m)
          enddo
        enddo
      enddo
    enddo
    pcm_tm(7) = pcm_tm(7) + (mpi_wtime() - t0)
  end subroutine pcm_zadd8

  subroutine pcm_zadd4(z)
    ! fused 'modes': z = z_J + Phi a on the tile (storage real(4), sum in FP64: the row zr). As pcm_zadd8: the
    ! modes in turn, each an i-loop (the per-element chain of an inner m loop, vectorized over i)
    use param, only: lm, mm, nz
    use mpi_f08, only: mpi_wtime
    implicit none
    real(4), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: z
    real(kind=8) :: t0, zr(ib0:ib1)
    integer(kind=4) :: i, j, k, m, jj
    t0 = mpi_wtime()
    do k=1,nz
      do j=jb0,jb1
        jj = j - jb0 + 1
        do i=ib0,ib1
          zr(i) = real(z(i,j,k),8)
        enddo
        do m=1,pcm_k
          do i=ib0,ib1
            zr(i) = zr(i) + real(pcm_phi4(i,j,k,m),8)*pcm_a(i-ib0+1,jj,m)
          enddo
        enddo
        do i=ib0,ib1
          z(i,j,k) = real(zr(i), 4)
        enddo
      enddo
    enddo
    pcm_tm(7) = pcm_tm(7) + (mpi_wtime() - t0)
  end subroutine pcm_zadd4

  !----------------------------------------------------------------------
  subroutine pcm_tm_print
    ! end of the run: pcm_tm per step, max and mean over the ranks [ms] (V-cycles: count per step)
    use param, only: mynode, ocean_grid_comm
    use scalars, only: ntimes
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_max, mpi_sum, mpi_comm_size
    implicit none
    real(kind=8) :: gx(pcm_ntm), gs(pcm_ntm), f
    integer(kind=4) :: ierr, np
    character(len=8), parameter :: nm(pcm_ntm) = [character(len=8) :: 'up', 'post', 'exch1', 'exchn', 'vcycle',&
    &  'postloop', 'zadd', 'early', 'n_vc', 'op1', 'op2']
    call mpi_allreduce(pcm_tm, gx, pcm_ntm, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    call mpi_allreduce(pcm_tm, gs, pcm_ntm, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    call mpi_comm_size(ocean_grid_comm, np, ierr)
    if (mynode == 0) then
      f = 1.e3_8/max(ntimes,1)
      write(*,'(1x,A,11(1x,A8))') 'IMEX_PCMT [ms per step]     ', nm
      write(*,'(1x,A,11F9.3)') 'IMEX_PCMT max rank           ', gx(1:8)*f, gx(9)/max(ntimes,1), gx(10:11)*f
      write(*,'(1x,A,11F9.3)') 'IMEX_PCMT mean rank          ', gs(1:8)*f/np, gs(9)/np/max(ntimes,1),&
      &                         gs(10:11)*f/np
    end if
  end subroutine pcm_tm_print

  !----------------------------------------------------------------------
  subroutine pcm_dump(part, stage, c2, hv, r0, x)
    ! imex_pc_dump (measurement): file pcm_dump.<rank>, stream, real(8) interior arrays. part 1 (after the
    ! start-up): header (rank, iSW_corn, jSW_corn, nx, ny, nz, K, stage, iic; c2), W = darea hv, n2c, diag(M),
    ! act/d_K, per mode Phi, activity, the parts of a_m (mass, interior centre/east/north per unit c2, 'modal'
    ! centre per unit sqrt(c2)), G^-1, then b, the guess x0, r0 = b - M x0 and z0 = P r0; part 2: the solution x
    use param, only: lm, mm, nz, mynode, iSW_corn, jSW_corn
    use scalars, only: iic
    implicit none
    integer(kind=4), intent(in) :: part, stage
    real(kind=8), intent(in) :: c2
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: hv, r0, x
    character(len=32) :: fn
    integer(kind=4) :: u, i, j, k, m, n
    real(kind=8) :: dm
    write(fn,'(A,I4.4)') 'pcm_dump.', mynode
    if (part == 1) then
      open(newunit=u, file=trim(fn), access='stream', form='unformatted', status='replace')
      write(u) mynode, iSW_corn, jSW_corn, ib1-ib0+1, jb1-jb0+1, nz, pcm_k, stage, iic
      write(u) c2
      write(u) (((darea(i,j)*hv(i,j,k), i=ib0,ib1), j=jb0,jb1), k=1,nz)
      write(u) (((ad_n2c(i,j,k), i=ib0,ib1), j=jb0,jb1), k=1,nz)
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            dm = 1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k)
            if (imex_obc_modal) then
              if (ob_kd(i,j,k) > 0._8) dm = dm + sqrt(c2)*ob_kd(i,j,k)
            end if
            write(u) dm
          enddo
        enddo
      enddo
      write(u) (((pcm_dki(i,j,k,stage), i=ib0,ib1), j=jb0,jb1), k=1,nz)
      do m=1,pcm_k
        write(u) (((pcm_phi(i,j,k,m), i=ib0,ib1), j=jb0,jb1), k=1,nz)
        write(u) ((pcm_act(i,j,m), i=ib0,ib1), j=jb0,jb1)
        write(u) ((pcm_cm(i,j,m), i=ib0,ib1), j=jb0,jb1)
        write(u) ((pcm_ci(i,j,1,m), i=ib0,ib1), j=jb0,jb1)
        write(u) ((pcm_ci(i,j,2,m), i=ib0,ib1), j=jb0,jb1)
        write(u) ((pcm_ci(i,j,3,m), i=ib0,ib1), j=jb0,jb1)
        write(u) ((pcm_cb(i,j,m), i=ib0,ib1), j=jb0,jb1)
      enddo
      do m=1,pcm_k
        do n=1,pcm_k
          write(u) ((pcm_gi(i,j,n,m,stage), i=ib0,ib1), j=jb0,jb1)
        enddo
      enddo
      write(u) (((act(i,j)*r0(i,j,k)/ad_n2c(i,j,k), i=ib0,ib1), j=jb0,jb1), k=1,nz)
      write(u) (((x(i,j,k), i=ib0,ib1), j=jb0,jb1), k=1,nz)
      write(u) (((wk_r(i,j,k), i=ib0,ib1), j=jb0,jb1), k=1,nz)
      write(u) (((wk_z(i,j,k), i=ib0,ib1), j=jb0,jb1), k=1,nz)
      close(u)
    else
      open(newunit=u, file=trim(fn), access='stream', form='unformatted', status='old', position='append')
      write(u) (((x(i,j,k), i=ib0,ib1), j=jb0,jb1), k=1,nz)
      close(u)
      if (mynode == 0) write(*,'(1x,A,I7,A)') 'IMEX_PCM', iic, ' dump written (pcm_dump.<rank>)'
    end if
  end subroutine pcm_dump


  !----------------------------------------------------------------------
  subroutine imex_pcg_f(r0, x, c2, tol, maxit, iters, resid, warm, stage, hv, ru, rv, reuse)
    ! imex_pcg_fused = 1: the coefficient set of the storage kind (imex_pf_setup), then
    ! imex_pcgf8 or imex_pcgf4. hv, ru, rv: the operator's Hz and face-thickness sums (Hz,
    ! rshu, rshv, or the imex_setup_lag copies).
    !DIR$ ATTRIBUTES NOINLINE :: imex_pcg_f
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: r0, hv
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: x
    real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in) :: ru, rv
    real(kind=8), intent(in) :: c2, tol
    integer(kind=4), intent(in) :: maxit, stage
    integer(kind=4), intent(out) :: iters
    real(kind=8), intent(out) :: resid
    logical, intent(in) :: warm, reuse
    if (pf_prec == 8 .or. pf_chk) call imex_pf_setup8(stage, c2, hv)
    if (pf_prec == 4) call imex_pf_setup4(stage, c2, hv)
    if (pf_prec == 4) then
      call imex_pcgf4(r0, x, c2, tol, maxit, iters, resid, warm, stage, hv, ru, rv, reuse)
    else
      call imex_pcgf8(r0, x, c2, tol, maxit, iters, resid, warm, stage, hv, ru, rv, reuse)
    end if
  end subroutine imex_pcg_f

  !----------------------------------------------------------------------
  subroutine imex_pf_setup8(stage, c2, hv)
    ! FP64 set of imex_pcgf8 (and of the imex_pf_check reference): once per coef_version,
    ! the Jacobi reciprocal once per coef_version and c2 of the stage
    !DIR$ ATTRIBUTES NOINLINE :: imex_pf_setup8
    use param, only: lm, mm, nz
    implicit none
    integer(kind=4), intent(in) :: stage
    real(kind=8), intent(in) :: c2
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: hv
    integer(kind=4) :: i, j, k
    if (.not. allocated(pf_rczk8)) then
      allocate( pf_rczk8(GLOBAL_2D_ARRAY,nz), pf_wr8(GLOBAL_2D_ARRAY,nz), pf_dinv8(GLOBAL_2D_ARRAY,nz,2) )
      pf_rczk8 = 0._8 ; pf_wr8 = 0._8 ; pf_dinv8 = 0._8
    end if
    if (.not. allocated(pf_q0)) then
      allocate( pf_q0(GLOBAL_2D_ARRAY,nz) ) ; pf_q0 = 0._8
    end if
    if (pf_cver8 /= coef_version) then
      do k=1,nz
        do j=jb0-1,jb1+1
          do i=ib0-1,ib1+1
            pf_rczk8(i,j,k) = -ad_act(i,j)/ad_n2k(i,j,k)
          enddo
        enddo
        do j=jb0,jb1
          do i=ib0,ib1
            pf_wr8(i,j,k) = darea(i,j)*hv(i,j,k)/ad_n2c(i,j,k)
          enddo
        enddo
      enddo
      pf_cver8 = coef_version
    end if
    if (pf_dver8(stage) /= coef_version .or. pf_dc28(stage) /= c2) then
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            if (act(i,j) > 0._8) then
              pf_dinv8(i,j,k,stage) = 1._8/(darea(i,j)*hv(i,j,k)*(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k)))
            else
              pf_dinv8(i,j,k,stage) = 0._8
            end if
          enddo
        enddo
      enddo
      if (imex_obc_modal .and. c2 > 0._8) then      ! 'modal': + theta dt ob_kd on the boundary cells
        do k=1,nz
          do j=jb0,jb1
            do i=ib0,ib1
              if (act(i,j) > 0._8 .and. ob_kd(i,j,k) > 0._8) pf_dinv8(i,j,k,stage) =&
              &  1._8/(darea(i,j)*hv(i,j,k)*(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k) + sqrt(c2)*ob_kd(i,j,k)))
            enddo
          enddo
        enddo
      end if
      if (pcm_on .and. pcm_k > 0) then              ! 'modes': the deflated diagonal act/(W d_K) (pcm_stage)
        do k=1,nz
          do j=jb0,jb1
            do i=ib0,ib1
              if (act(i,j) > 0._8) pf_dinv8(i,j,k,stage) = pcm_dki(i,j,k,stage)/(darea(i,j)*hv(i,j,k))
            enddo
          enddo
        enddo
      end if
      pf_dver8(stage) = coef_version ; pf_dc28(stage) = c2
    end if
  end subroutine imex_pf_setup8

  !----------------------------------------------------------------------
  subroutine imex_pf_setup4(stage, c2, hv)
    ! FP32 set of imex_pcgf4 (imex_solver_prec = 4): each value computed in FP64 and rounded
    ! once; pf_ru4, pf_rv4 = 1/sum_k of the real(4) face thicknesses (FP64), so that the
    ! operator's depth-mean removal stays exact to FP64 rounding
    !DIR$ ATTRIBUTES NOINLINE :: imex_pf_setup4
    use param, only: lm, mm, nz
    implicit none
    integer(kind=4), intent(in) :: stage
    real(kind=8), intent(in) :: c2
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: hv
    integer(kind=4) :: i, j, k
    if (.not. allocated(pf_rczk4)) then
      allocate( pf_rczk4(GLOBAL_2D_ARRAY,nz), pf_wr4(GLOBAL_2D_ARRAY,nz), pf_czt4(GLOBAL_2D_ARRAY,nz),&
      &         pf_czb4(GLOBAL_2D_ARRAY,nz), pf_cu4(GLOBAL_2D_ARRAY,nz), pf_cv4(GLOBAL_2D_ARRAY,nz),&
      &         pf_hz4(GLOBAL_2D_ARRAY,nz), pf_z4(GLOBAL_2D_ARRAY,nz), pf_p4(GLOBAL_2D_ARRAY,nz),&
      &         pf_q4(GLOBAL_2D_ARRAY,nz), pf_dinv4(GLOBAL_2D_ARRAY,nz,2), pf_ru4(GLOBAL_2D_ARRAY),&
      &         pf_rv4(GLOBAL_2D_ARRAY) )
      pf_rczk4 = 0._4 ; pf_wr4 = 0._4 ; pf_czt4 = 0._4 ; pf_czb4 = 0._4 ; pf_cu4 = 0._4 ; pf_cv4 = 0._4
      pf_hz4 = 0._4 ; pf_z4 = 0._4 ; pf_p4 = 0._4 ; pf_q4 = 0._4 ; pf_dinv4 = 0._4
      pf_ru4 = 0._8 ; pf_rv4 = 0._8
    end if
    if (.not. allocated(pf_q0)) then
      allocate( pf_q0(GLOBAL_2D_ARRAY,nz) ) ; pf_q0 = 0._8
    end if
    if (pf_cver4 /= coef_version) then
      pf_czt4 = real(ad_czt, 4) ; pf_czb4 = real(ad_czb, 4)
      pf_cu4 = real(ad_cu, 4) ; pf_cv4 = real(ad_cv, 4) ; pf_hz4 = real(hv, 4)
      do k=1,nz
        do j=jb0-1,jb1+1
          do i=ib0-1,ib1+1
            pf_rczk4(i,j,k) = real(-ad_act(i,j)/ad_n2k(i,j,k), 4)
          enddo
        enddo
        do j=jb0,jb1
          do i=ib0,ib1
            pf_wr4(i,j,k) = real(darea(i,j)*hv(i,j,k)/ad_n2c(i,j,k), 4)
          enddo
        enddo
      enddo
      pf_ru4 = 0._8 ; pf_rv4 = 0._8
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1+1
            pf_ru4(i,j) = pf_ru4(i,j) + 0.5_8*(real(pf_hz4(i,j,k),8)+real(pf_hz4(i-1,j,k),8))
          enddo
        enddo
        do j=jb0,jb1+1
          do i=ib0,ib1
            pf_rv4(i,j) = pf_rv4(i,j) + 0.5_8*(real(pf_hz4(i,j,k),8)+real(pf_hz4(i,j-1,k),8))
          enddo
        enddo
      enddo
      do j=jb0,jb1
        do i=ib0,ib1+1
          pf_ru4(i,j) = 1._8/pf_ru4(i,j)
        enddo
      enddo
      do j=jb0,jb1+1
        do i=ib0,ib1
          pf_rv4(i,j) = 1._8/pf_rv4(i,j)
        enddo
      enddo
      pf_cver4 = coef_version
    end if
    if (pf_dver4(stage) /= coef_version .or. pf_dc24(stage) /= c2) then
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            if (act(i,j) > 0._8) then
              pf_dinv4(i,j,k,stage) = real(1._8/(darea(i,j)*hv(i,j,k)*(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k))), 4)
            else
              pf_dinv4(i,j,k,stage) = 0._4
            end if
          enddo
        enddo
      enddo
      if (imex_obc_modal .and. c2 > 0._8) then      ! 'modal': + theta dt ob_kd on the boundary cells
        do k=1,nz
          do j=jb0,jb1
            do i=ib0,ib1
              if (act(i,j) > 0._8 .and. ob_kd(i,j,k) > 0._8) pf_dinv4(i,j,k,stage) =&
              &  real(1._8/(darea(i,j)*hv(i,j,k)*(1._8/ad_n2c(i,j,k) + c2*ad_dd(i,j,k) + sqrt(c2)*ob_kd(i,j,k))), 4)
            enddo
          enddo
        enddo
      end if
      if (pcm_on .and. pcm_k > 0) then              ! 'modes': the deflated diagonal act/(W d_K) (pcm_stage)
        do k=1,nz
          do j=jb0,jb1
            do i=ib0,ib1
              if (act(i,j) > 0._8) pf_dinv4(i,j,k,stage) = real(pcm_dki(i,j,k,stage)/(darea(i,j)*hv(i,j,k)), 4)
            enddo
          enddo
        enddo
      end if
      pf_dver4(stage) = coef_version ; pf_dc24(stage) = c2
    end if
  end subroutine imex_pf_setup4

  !----------------------------------------------------------------------
  subroutine pf_zexch4
    ! imex_pcgf4: the one-cell halo (no corners) of the real(4) z through the FP64 wk_z: the
    ! tile's edge ring in, exchange_xxx, the halo ring out (exact: real(4) values in real(8))
    !DIR$ ATTRIBUTES NOINLINE :: pf_zexch4
    use param, only: lm, mm, nz
    use roms_mpi, only: exchange_xxx
    implicit none
    integer(kind=4) :: i, j, k
    do k=1,nz
      do j=jb0,jb1
        wk_z(ib0,j,k) = real(pf_z4(ib0,j,k), 8) ; wk_z(ib1,j,k) = real(pf_z4(ib1,j,k), 8)
      enddo
      do i=ib0,ib1
        wk_z(i,jb0,k) = real(pf_z4(i,jb0,k), 8) ; wk_z(i,jb1,k) = real(pf_z4(i,jb1,k), 8)
      enddo
    enddo
    call exchange_xxx(wk_z, 1, .false.)
    do k=1,nz
      do j=jb0,jb1
        pf_z4(ib0-1,j,k) = real(wk_z(ib0-1,j,k), 4) ; pf_z4(ib1+1,j,k) = real(wk_z(ib1+1,j,k), 4)
      enddo
      do i=ib0,ib1
        pf_z4(i,jb0-1,k) = real(wk_z(i,jb0-1,k), 4) ; pf_z4(i,jb1+1,k) = real(wk_z(i,jb1+1,k), 4)
      enddo
    enddo
  end subroutine pf_zexch4

  !----------------------------------------------------------------------
  subroutine imex_pf_check(stage, r0, x, c2, iters, resid, hv, ru, rv, mxa)
    ! imex_pcg_fused, imex_verbose >= 2 (diagnostic, not timed, results unchanged): the true residual of the
    ! solution x (halos current) with the FP64 operator (imex_pf_op8 in mode 0 on the FP64
    ! coefficients), rt_true = W act b - W M x, against the recursive rt of the solve; one
    ! IMEX_PCHK line (rank 0): stage, iterations, the solve's residual, the true residual and
    ! the gap |rt_true - rt|, both in the stop's norm sqrt(<., D^-1 .>_W / <b, D^-1 b>_W).
    ! mxa (imex_stage_fused): W act b - rt as left by imex_sf_fin8/4, so W act b = mxa + rt
    use param, only: lm, mm, nz, ocean_grid_comm, mynode
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum
    implicit none
    integer(kind=4), intent(in) :: stage, iters
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: r0, hv
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: x
    real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in) :: ru, rv
    real(kind=8), intent(in) :: c2, resid
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in), optional :: mxa
    real(kind=8) :: loc(3), glob(3), pq, bt, rt
    integer(kind=4) :: i, j, k, ierr
    call imex_pf_setup8(stage, c2, hv)
    call imex_pf_op8(0, 0._8, 0._8, c2, x, pf_q0, wk_z, wk_p, wk_b, wk_q, pf_rczk8, ad_czt, ad_czb,&
    &                ad_cu, ad_cv, hv, pf_wr8, ru, rv, pq)
    loc = 0._8
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          if (present(mxa)) then
            bt = mxa(i,j,k) + wk_r(i,j,k)
          else
            bt = act(i,j)*darea(i,j)*hv(i,j,k)*(act(i,j)*r0(i,j,k)/ad_n2c(i,j,k))
          end if
          rt = bt - pf_q0(i,j,k)
          loc(1) = loc(1) + pf_dinv8(i,j,k,stage)*rt*rt
          loc(2) = loc(2) + pf_dinv8(i,j,k,stage)*(rt - wk_r(i,j,k))**2
          loc(3) = loc(3) + pf_dinv8(i,j,k,stage)*bt*bt
        enddo
      enddo
    enddo
    call mpi_allreduce(loc, glob, 3, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    if (mynode == 0) write(*,'(1x,A,I2,I5,A,I2,3ES12.4)') 'IMEX_PCHK', stage, iters, ' prec', pf_prec,&
    &resid, sqrt(glob(1)/max(glob(3),1.e-300_8)), sqrt(glob(2)/max(glob(3),1.e-300_8))
  end subroutine imex_pf_check

  !----------------------------------------------------------------------
  subroutine imex_pcgf8(r0, x, c2, tol, maxit, iters, resid, warm, stage, hv, ru, rv, reuse, pre)
    ! imex_pcg_fused = 1, solver storage real(8) (imex_solver_prec; generated from one
    ! template with imex_pcgf8/imex_pcgf4): the PCG of imex_pcg_sc in the W-scaled form and two
    ! fused sweeps per iteration. W = darea hv (the volume weights); the iteration works on
    ! rt = W r (FP64), qt = W M p (W M is symmetric in the Euclidean product, so <r,z>_W =
    ! sum rt z and <p,Mp>_W = sum p qt carry no weight array), z = dt rt with dt = act/(W
    ! diag(M)) (stored reciprocal per stage). W M p = wr p + c2 rczk S(p): wr = W/n2c,
    ! rczk = -act/n2k, S the flux divergence of the operator; W en2 = act/n2k cancels en2.
    !   sweep 1 (imex_pf_op8): x += alpha p_old (deferred), p = z + beta p_old (in place,
    !            halos too: z's halo is exchanged instead of p's), qt = W M p, local <p,qt>;
    !   sweep 2 (imex_pf_up8): rt -= alpha qt, z = dt rt, local <rt,z>.
    ! Storage of p, qt, z, dt and the operator coefficients real(8), arithmetic FP64; x, rt
    ! and the reductions FP64; the stop is on the recursive FP64 residual. Start-up as
    ! imex_pcg_sc (rt = W act b - W M x0, reuse of W M x0 = W act b - rt of the stage's
    ! previous solve with imex_pcg_start = 3).
    ! pre (imex_stage_fused, imex_stage_sf): the start-up was done by imex_sf_rhs8 (rt, z, the
    ! sums in sf_loc); x's halo ring is updated in sweep 1 as the neighbour's interior; the last
    ! x update (alpha, pending in sf_alpha, sf_pend), W M x and the x exchange are left to
    ! imex_sf_fin8.
    !DIR$ ATTRIBUTES NOINLINE :: imex_pcgf8
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use param, only: lm, mm, nz, ocean_grid_comm, mynode
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum, mpi_wtime
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: r0, hv
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: x
    real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in) :: ru, rv
    real(kind=8), intent(in) :: c2, tol
    integer(kind=4), intent(in) :: maxit, stage
    integer(kind=4), intent(out) :: iters
    real(kind=8), intent(out) :: resid
    logical, intent(in) :: warm, reuse
    logical, intent(in), optional :: pre
    real(kind=8) :: loc(2), glob(2), rho, rho0, pq, pqg, alpha, beta, tole, bnorm, t0, rdg(1)
    real(kind=8) :: s0, rk, rca, loc3(3), glob3(3), rp1, rp2
    logical :: pcm                                ! imex_pc = 'modes' with K > 0
    logical :: pr, etest
    integer(kind=4) :: i, j, k, it, ierr, mode
    logical :: broke, pend
    broke = .false. ; pend = .false.
    rp1 = 1._8 ; rp2 = 1._8                       ! 'modes': the last two relative residuals (early test)
    pr = .false.
    if (present(pre)) pr = pre
    sf_pend = .false. ; sf_alpha = 0._8
    iters = 0 ; resid = 0._8 ; tole = tol ; bnorm = 0._8 ; alpha = 0._8 ; beta = 0._8
    if (c2 <= 0._8) return
    pcm = pcm_on .and. pcm_k > 0
    if (warm .and. .not. reuse .and. .not. pr) then   ! W M x0 into pf_q0 (FP64 operand and result)
      t0 = mpi_wtime()
      call imex_pf_op8(0, 0._8, 0._8, c2, x, pf_q0, wk_z, wk_p, wk_r, wk_q, pf_rczk8, ad_czt, ad_czb,&
      &                 ad_cu, ad_cv, hv, pf_wr8, ru, rv, pq)
      op_tapply = op_tapply + (mpi_wtime() - t0) ; op_napply = op_napply + 1._8
    end if
    if (.not. warm .and. .not. pr) x = 0._8
    if (pr) then
      loc = sf_loc
    else if (warm .and. reuse) then
      call start(ps_mx(:,:,:,stage), 1._8)
    else if (warm) then
      call start(pf_q0, 1._8)
    else
      call start(pf_q0, 0._8)
    end if
    if (pcm) then                                 ! 'modes': z = z_J + Phi a (z_J = d_K^-1 rt in z), <rt,z> =
      if (.not. pr) call pcm_rcsum(wk_r)          ! <rt,z_J> + <rc,a>; the stop on <rt,z_J> (the d_K norm);
                                                  ! (pre: rc formed by imex_sf_rhs)
      call pcm_post(stage, rca, 3)
      call pcm_zadd8(wk_z)
      loc3(1) = loc(1) + rca ; loc3(2) = loc(2) ; loc3(3) = loc(1)
      if (redu_on) then
        call rd_sum(3, glob3)
      else
        call mpi_allreduce(loc3, glob3, 3, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      end if
      glob(1) = glob3(1) ; glob(2) = glob3(2)
    else if (redu_on) then                        ! imex_redu: partials from imex_sf_rhs or start
      call rd_sum(2, glob)
    else
      call mpi_allreduce(loc, glob, 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    end if
    rho = glob(1) ; rho0 = glob(1)
    s0 = rho0                                     ! norm of the stopping test at the start
    if (pcm) s0 = glob3(3)
    if (warm) then
      bnorm = glob(2)
      tole = min(0.5_8, tol*sqrt(bnorm/max(s0,1.e-300_8)))
    end if
    if (.not. ieee_is_finite(rho0)) then          ! non-finite rhs or coefficients
      resid = 1._8
      call breakdown('<r0,M^-1 r0>', rho0, 0)
      n_maxit_hits = n_maxit_hits + 1
      if (warm) call exchange_xxx(x)
      ps_mver(stage) = -1
      return
    end if
    if (rho0 <= 0._8) then                        ! zero residual: x as it is
      if (warm) call exchange_xxx(x)
      ps_mver(stage) = -1
      return
    end if
    resid = 1._8
    call tq_mark(17)
    do it=1,maxit
      call tq_mark(32)
    call exchange_xxx(wk_z, 1, .false.)           ! one cell, no corners: all the operator reads
      call tq_mark(28)
      mode = 2
      if (it == 1) mode = 1                       ! p = z
      t0 = mpi_wtime()
      call imex_pf_op8(mode, alpha, beta, c2, wk_r, pf_q0, wk_z, wk_p, x, wk_q, pf_rczk8, ad_czt, ad_czb,&
      &                 ad_cu, ad_cv, hv, pf_wr8, ru, rv, pq, pr)
      op_tapply = op_tapply + (mpi_wtime() - t0) ; op_napply = op_napply + 1._8
      if (pcm) pcm_tm(9+mode) = pcm_tm(9+mode) + (mpi_wtime() - t0)
      pend = .false.                              ! (x += alpha p_old done in the sweep)
      call tq_mark(30)
      if (redu_on) then
        call rd_sum(1, rdg) ; pqg = rdg(1)
      else
        call mpi_allreduce(pq, pqg, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      end if
      call tq_mark(29)
      if (.not. ieee_is_finite(pqg) .or. pqg <= 0._8) then
        call breakdown('<p,Ap>', pqg, it)
        exit
      end if
      alpha = rho/pqg
      t0 = mpi_wtime()
      call imex_pf_up8(alpha, wk_r, wk_q, pf_dinv8(:,:,:,stage), wk_z, loc(1))
      pc_tapply = pc_tapply + (mpi_wtime() - t0) ; pc_napply = pc_napply + 1._8
      if (pcm) pcm_tm(1) = pcm_tm(1) + (mpi_wtime() - t0)
      etest = .false.                             ! 'modes': the stopping norm <rt,z_J> is known before the
      if (pcm) then                               ! V-cycle; where convergence is expected (the stage's last
        etest = it >= pcm_nprev(stage)            ! count reached, or the last two residuals predict <= 4 tol)
        if (it >= 2) etest = etest .or. rp1*rp1 <= 4._8*tole*rp2
      end if
      if (etest) then                             ! test it first: the converging iteration has no V-cycle
        call tq_mark(31)                          ! (the sum the test below uses: the same iterates)
        t0 = mpi_wtime()
        if (redu_on) then
          call rd_sum(1, rdg) ; rk = rdg(1)
        else
          call mpi_allreduce(loc(1), rk, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
        end if
        pcm_tm(8) = pcm_tm(8) + (mpi_wtime() - t0)
        call tq_mark(29)
        if (ieee_is_finite(rk) .and. rk >= 0._8) then
          if (sqrt(rk/s0) <= tole) then
            pend = .true. ; iters = it
            if (rh_on) rh_res(min(it, rh_n)) = rk
            resid = sqrt(rk/s0)
            exit
          end if
        end if
      end if
      if (pcm) then                               ! 'modes': V-cycles on rc (formed in the sweep), <rt,z>
        call pcm_post(stage, rca, 2)
        call pcm_zadd8(wk_z)
        loc(2) = loc(1) ; loc(1) = loc(1) + rca
      end if
      pend = .true.                               ! x += alpha p pending
      call tq_mark(31)
      if (pcm) then
        if (redu_on) then
          call rd_sum(2, glob)
        else
          call mpi_allreduce(loc, glob, 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
        end if
        rk = glob(2)
      else if (redu_on) then
        call rd_sum(1, rdg) ; glob(1) = rdg(1)
        rk = glob(1)
      else
        call mpi_allreduce(loc(1), glob(1), 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
        rk = glob(1)
      end if
      call tq_mark(29)
      iters = it
      if (rh_on) rh_res(min(it, rh_n)) = rk       ! imex_verbose >= 2: residual history (IMEX_RH)
      if (.not. ieee_is_finite(glob(1)) .or. glob(1) < 0._8 .or. .not. ieee_is_finite(rk)) then
        call breakdown('<r,M^-1 r>', glob(1), it)
        exit
      end if
      resid = sqrt(rk/s0)
      if (resid <= tole) exit
      rp2 = rp1 ; rp1 = resid
      beta = glob(1)/rho
      rho = glob(1)
    enddo
    sf_alpha = alpha ; sf_pend = pend
    if (pcm) pcm_nprev(stage) = max(iters, 1)
    if (pend .and. .not. pr) then                 ! the last x += alpha p
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            x(i,j,k) = x(i,j,k) + alpha*real(wk_p(i,j,k),8)
          enddo
        enddo
      enddo
    end if
    call tq_mark(32)
    if (broke .or. resid > tole) n_maxit_hits = n_maxit_hits + 1
    if (rh_on) call imex_rh_line(stage, iters, warm, s0, bnorm)
    if (warm) resid = resid*sqrt(s0/max(bnorm,1.e-300_8))   ! relative to the cold solve's norm
    if (pr) then                                  ! W M x completed by imex_sf_fin
      if (pcg_start == 3 .and. imex_warm == 1) then
        ps_mver(stage) = coef_version ; ps_mc2(stage) = c2
      end if
    else if (pcg_start == 3 .and. imex_warm == 1) then  ! W M x = W act b - rt for the next solve
      if (.not. allocated(ps_mx)) then
        allocate( ps_mx(GLOBAL_2D_ARRAY,nz,2) ) ; ps_mx = 0._8
      end if
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            ps_mx(i,j,k,stage) = act(i,j)*(darea(i,j)*hv(i,j,k)*(act(i,j)*r0(i,j,k)/ad_n2c(i,j,k)))&
            &                  - wk_r(i,j,k)
          enddo
        enddo
      enddo
      ps_mver(stage) = coef_version ; ps_mc2(stage) = c2
    end if
    if (.not. pr) then
      call exchange_xxx(x)
      call tq_mark(28)
      if (pf_chk) call imex_pf_check(stage, r0, x, c2, iters, resid, hv, ru, rv)
    end if

  contains

    subroutine start(q0, wq)
      ! rt = W act b - wq q0 (q0 = W M x0), z = dt rt, local <rt,z> and <W b, dt W b>
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: q0
      real(kind=8), intent(in) :: wq
      integer(kind=4) :: ii, jj, kk
      real(kind=8) :: b1, bt, rt
      real(8) :: zs
      loc = 0._8
      if (redu_on) then                           ! imex_redu: column partials in rd_c(:,:,1:2)
        do jj=jb0,jb1
          do ii=ib0,ib1
            rd_c(ii,jj,1) = 0._8 ; rd_c(ii,jj,2) = 0._8
          enddo
        enddo
        do kk=1,nz
          do jj=jb0,jb1
            do ii=ib0,ib1
              b1 = act(ii,jj)*r0(ii,jj,kk)/ad_n2c(ii,jj,kk)
              bt = darea(ii,jj)*hv(ii,jj,kk)*b1
              rt = act(ii,jj)*bt - wq*q0(ii,jj,kk)
              zs = real(rt*real(pf_dinv8(ii,jj,kk,stage),8), 8)
              wk_r(ii,jj,kk) = rt ; wk_z(ii,jj,kk) = zs
            enddo
            !DIR$ NOVECTOR
            do ii=ib0,ib1                     ! (scalar: the same instructions for every column)
              bt = darea(ii,jj)*hv(ii,jj,kk)*(act(ii,jj)*r0(ii,jj,kk)/ad_n2c(ii,jj,kk))
              rd_c(ii,jj,1) = rd_c(ii,jj,1) + wk_r(ii,jj,kk)*real(wk_z(ii,jj,kk),8)
              rd_c(ii,jj,2) = rd_c(ii,jj,2) + bt*bt*real(pf_dinv8(ii,jj,kk,stage),8)
            enddo
          enddo
        enddo
        return
      end if
      do kk=1,nz
        do jj=jb0,jb1
          do ii=ib0,ib1
            b1 = act(ii,jj)*r0(ii,jj,kk)/ad_n2c(ii,jj,kk)
            bt = darea(ii,jj)*hv(ii,jj,kk)*b1
            rt = act(ii,jj)*bt - wq*q0(ii,jj,kk)
            zs = real(rt*real(pf_dinv8(ii,jj,kk,stage),8), 8)
            wk_r(ii,jj,kk) = rt ; wk_z(ii,jj,kk) = zs
            loc(1) = loc(1) + rt*real(zs,8)
            loc(2) = loc(2) + bt*bt*real(pf_dinv8(ii,jj,kk,stage),8)
          enddo
        enddo
      enddo
    end subroutine start

    subroutine breakdown(what, val, iter)
      ! The reduced values are the same on every rank: rank 0 warns.
      character(len=*), intent(in) :: what
      real(kind=8), intent(in) :: val
      integer(kind=4), intent(in) :: iter
      broke = .true.
      if (mynode == 0) write(*,'(1x,A,A,A,ES12.4,A,I4,A,ES12.4)') 'IMEX_IGW WARNING: PCG breakdown, ',&
      &what, ' =', val, ' at iteration', iter, '; stopped with relative residual', resid
    end subroutine breakdown
  end subroutine imex_pcgf8

  !----------------------------------------------------------------------
  subroutine imex_pf_op8(mode, alpha, beta, c2, xo, qo, z, p, x, q, rczk, czt, czb, cu, cv, hz, wr,&
  &                       ru, rv, pq, ring)
    ! Sweep 1 of imex_pcgf8, row by row as imex_adj_apply_fused_coef (row buffers of the
    ! operand, zc = rczk p and dbar for rows j-1, j, j+1; u-faces of row j, north v-faces;
    ! D on the row's cells), each coefficient array read once per cell:
    !   mode 0: operand xo (FP64), qo = W M xo (FP64);
    !   mode 1: p = z (halos included), q = W M p;
    !   mode 2: x += alpha p_old (interior), p = z + beta p_old (halos included), q = W M p.
    ! ring (imex_stage_fused): mode 2 also updates x on the halo ring without corners, except at a
    ! non-periodic domain edge (x's halo then stays the neighbour's x without an exchange).
    ! pq: local <p, q> of the stored values. Storage real(8), arithmetic FP64.
    !DIR$ ATTRIBUTES NOINLINE :: imex_pf_op8
    use param, only: lm, mm, nz
    implicit none
    integer(kind=4), intent(in) :: mode
    real(kind=8), intent(in) :: alpha, beta, c2
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: xo
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: qo, x
    real(8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: z, rczk, czt, czb, cu, cv, hz, wr
    real(8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: p, q
    real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in) :: ru, rv
    real(kind=8), intent(out) :: pq
    logical, intent(in), optional :: ring
    logical :: lr
    real(kind=8), allocatable, save :: pr(:,:,:), zr(:,:,:), db(:,:,:), fu(:,:), fvs(:,:), fvn(:,:),&
    &                                  g(:,:), sg(:), wm(:)
    integer(kind=4), save :: na0 = 0, na1 = -1
    integer(kind=4) :: i, j, k, ia, ib, r0, r1, r2, rt
    real(kind=8) :: w, dv, s, qq
    real(8) :: qs
    ia = ib0 - 1 ; ib = ib1 + 1
    if (.not. allocated(zr) .or. na0 /= ia .or. na1 /= ib) then
      if (allocated(zr)) deallocate(pr, zr, db, fu, fvs, fvn, g, sg, wm)
      allocate( pr(ia:ib,nz,3), zr(ia:ib,nz,3), db(ia:ib,nz,3), fu(ia:ib,nz), fvs(ia:ib,nz),&
      &         fvn(ia:ib,nz), g(ia:ib,nz), sg(ia:ib), wm(ia:ib) )
      na0 = ia ; na1 = ib
    end if
    pq = 0._8
    lr = .false.
    if (present(ring)) lr = ring
    r0 = 1 ; r1 = 2 ; r2 = 3                 ! buffer slots of rows j-1, j, j+1
    call col_row(jb0-1, r0)
    call col_row(jb0, r1)
    call vfaces(jb0, r0, r1, fvs)            ! south faces of row jb0
    do j=jb0,jb1
      call col_row(j+1, r2)
      call vfaces(j+1, r1, r2, fvn)          ! north faces of row j
      sg = 0._8
      do k=1,nz
        do i=ib0,ib1+1
          g(i,k) = real(cu(i,j,k),8)*(zr(i-1,k,r1) - zr(i,k,r1)) + db(i-1,k,r1) - db(i,k,r1)
          sg(i) = sg(i) + 0.5_8*(real(hz(i,j,k),8)+real(hz(i-1,j,k),8))*g(i,k)
        enddo
      enddo
      do i=ib0,ib1+1
        sg(i) = sg(i)*ru(i,j)
      enddo
      do k=1,nz
        do i=ib0,ib1+1
          fu(i,k) = 0.5_8*(real(hz(i,j,k),8)+real(hz(i-1,j,k),8))*cxo(i,j)*(g(i,k) - sg(i))
        enddo
      enddo
      if (imex_obc_modal) call obm_ufx(j, ia, ib, g, fu, c2)   ! 'modal': open u-faces
      wm = 0._8
      if (mode == 0) then
        do k=1,nz
          do i=ib0,ib1
            dv = fu(i+1,k) - fu(i,k) + fvn(i,k) - fvs(i,k)
            w = 0._8
            if (k < nz) w = wm(i) - dv
            s = real(cu(i+1,j,k),8)*fu(i+1,k) - real(cu(i,j,k),8)*fu(i,k)&
            & + real(cv(i,j+1,k),8)*fvn(i,k) - real(cv(i,j,k),8)*fvs(i,k)&
            & + real(czt(i,j,k),8)*w - real(czb(i,j,k),8)*wm(i)
            wm(i) = w
            qq = real(wr(i,j,k),8)*pr(i,k,r1) + c2*real(rczk(i,j,k),8)*s
            qo(i,j,k) = qq
            pq = pq + pr(i,k,r1)*qq
          enddo
        enddo
      else
        do k=1,nz
          do i=ib0,ib1
            dv = fu(i+1,k) - fu(i,k) + fvn(i,k) - fvs(i,k)
            w = 0._8
            if (k < nz) w = wm(i) - dv
            s = real(cu(i+1,j,k),8)*fu(i+1,k) - real(cu(i,j,k),8)*fu(i,k)&
            & + real(cv(i,j+1,k),8)*fvn(i,k) - real(cv(i,j,k),8)*fvs(i,k)&
            & + real(czt(i,j,k),8)*w - real(czb(i,j,k),8)*wm(i)
            wm(i) = w
            qs = real(real(wr(i,j,k),8)*pr(i,k,r1) + c2*real(rczk(i,j,k),8)*s, 8)
            q(i,j,k) = qs
            pq = pq + pr(i,k,r1)*real(qs,8)
          enddo
        enddo
        if (redu_on) then                         ! imex_redu: the row's column partials of <p,q>
          do i=ib0,ib1
            rd_c(i,j,1) = 0._8
          enddo
          do k=1,nz
            !DIR$ NOVECTOR
            do i=ib0,ib1
              rd_c(i,j,1) = rd_c(i,j,1) + real(p(i,j,k),8)*real(q(i,j,k),8)
            enddo
          enddo
        end if
      end if
      fvs = fvn
      rt = r0 ; r0 = r1 ; r1 = r2 ; r2 = rt  ! rotate row slots
    enddo
  contains
    subroutine col_row(jr, rs)
      ! operand of row jr (and, modes 1 and 2, p formed and stored), zc and dbar, columns
      ! ib0-1:ib1+1, into slot rs
      integer(kind=4), intent(in) :: jr, rs
      integer(kind=4) :: ii, kk
      real(8) :: ps
      do kk=1,nz
        if (mode == 0) then
          !DIR$ IVDEP
          do ii=ia,ib
            pr(ii,kk,rs) = xo(ii,jr,kk)
          enddo
        else if (mode == 1) then
          !DIR$ IVDEP
          do ii=ia,ib
            p(ii,jr,kk) = z(ii,jr,kk)
            pr(ii,kk,rs) = real(z(ii,jr,kk),8)
          enddo
        else
          if (jr >= jb0 .and. jr <= jb1) then
            !DIR$ IVDEP
            do ii=ib0,ib1
              x(ii,jr,kk) = x(ii,jr,kk) + alpha*real(p(ii,jr,kk),8)
            enddo
          end if
          if (lr) then                       ! x's halo ring (no corners) as the neighbour's interior
            if (jr >= jb0 .and. jr <= jb1) then
              if (.not. w_edge) x(ia,jr,kk) = x(ia,jr,kk) + alpha*real(p(ia,jr,kk),8)
              if (.not. e_edge) x(ib,jr,kk) = x(ib,jr,kk) + alpha*real(p(ib,jr,kk),8)
            else if ((jr < jb0 .and. .not. s_edge) .or. (jr > jb1 .and. .not. n_edge)) then
              !DIR$ IVDEP
              do ii=ib0,ib1
                x(ii,jr,kk) = x(ii,jr,kk) + alpha*real(p(ii,jr,kk),8)
              enddo
            end if
          end if
          !DIR$ IVDEP
          do ii=ia,ib
            ps = real(real(z(ii,jr,kk),8) + beta*real(p(ii,jr,kk),8), 8)
            p(ii,jr,kk) = ps
            pr(ii,kk,rs) = real(ps,8)
          enddo
        end if
        !DIR$ IVDEP
        do ii=ia,ib
          zr(ii,kk,rs) = real(rczk(ii,jr,kk),8)*pr(ii,kk,rs)
        enddo
      enddo
      !DIR$ IVDEP
      do ii=ia,ib
        db(ii,nz,rs) = 0._8 ; sg(ii) = 0._8
      enddo
      do kk=nz-1,1,-1
        !DIR$ IVDEP
        do ii=ia,ib
          sg(ii) = sg(ii) + real(czt(ii,jr,kk),8)*zr(ii,kk,rs) - real(czb(ii,jr,kk+1),8)*zr(ii,kk+1,rs)
          db(ii,kk,rs) = -sg(ii)
        enddo
      enddo
    end subroutine col_row
    subroutine vfaces(jf, rsl, rsh, f)
      ! F at the v-faces of row jf (between rows jf-1 in slot rsl and jf in rsh)
      integer(kind=4), intent(in) :: jf, rsl, rsh
      real(kind=8), intent(out) :: f(ia:ib,nz)
      integer(kind=4) :: ii, kk
      sg = 0._8
      do kk=1,nz
        do ii=ib0,ib1
          g(ii,kk) = real(cv(ii,jf,kk),8)*(zr(ii,kk,rsl) - zr(ii,kk,rsh)) + db(ii,kk,rsl) - db(ii,kk,rsh)
          sg(ii) = sg(ii) + 0.5_8*(real(hz(ii,jf,kk),8)+real(hz(ii,jf-1,kk),8))*g(ii,kk)
        enddo
      enddo
      do ii=ib0,ib1
        sg(ii) = sg(ii)*rv(ii,jf)
      enddo
      do kk=1,nz
        do ii=ib0,ib1
          f(ii,kk) = 0.5_8*(real(hz(ii,jf,kk),8)+real(hz(ii,jf-1,kk),8))*cyo(ii,jf)*(g(ii,kk) - sg(ii))
        enddo
      enddo
      if (imex_obc_modal) call obm_vfx(jf, ia, ib, g, f, c2)   ! 'modal': open v-faces
    end subroutine vfaces
  end subroutine imex_pf_op8

  !----------------------------------------------------------------------
  subroutine imex_pf_up8(alpha, r, q, dinv, z, rz)
    ! Sweep 2 of imex_pcgf8: rt -= alpha qt (FP64), z = dt rt (stored real(8)), local <rt,z>
    !DIR$ ATTRIBUTES NOINLINE :: imex_pf_up8
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), intent(in) :: alpha
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: r
    real(8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: q, dinv
    real(8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: z
    real(kind=8), intent(out) :: rz
    integer(kind=4) :: i, j, k, m, jj
    real(kind=8) :: rr
    real(8) :: zs
    rz = 0._8
    if (pcm_on .and. pcm_k > 0) then         ! 'modes': z holds z_J = d_K^-1 rt; also pcm_rc = Phi^T rt
      pcm_rc = 0._8
      if (redu_on) then
        do j=jb0,jb1
          do i=ib0,ib1
            rd_c(i,j,1) = 0._8
          enddo
        enddo
      end if
      do k=1,nz
        do j=jb0,jb1
          jj = j - jb0 + 1
          do i=ib0,ib1
            rr = r(i,j,k) - alpha*real(q(i,j,k),8)
            r(i,j,k) = rr
            zs = real(rr*real(dinv(i,j,k),8), 8)
            z(i,j,k) = zs
            rz = rz + rr*real(zs,8)
          enddo
          if (redu_on) then
            !DIR$ NOVECTOR
            do i=ib0,ib1
              rd_c(i,j,1) = rd_c(i,j,1) + r(i,j,k)*real(z(i,j,k),8)
            enddo
          end if
          do m=1,pcm_k
            do i=ib0,ib1
              pcm_rc(i-ib0+1,jj,m) = pcm_rc(i-ib0+1,jj,m) + pcm_phi(i,j,k,m)*r(i,j,k)
            enddo
          enddo
        enddo
      enddo
      return
    end if
    if (redu_on) then                        ! imex_redu: column partials of <rt,z> in rd_c(:,:,1)
      do j=jb0,jb1
        do i=ib0,ib1
          rd_c(i,j,1) = 0._8
        enddo
      enddo
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            rr = r(i,j,k) - alpha*real(q(i,j,k),8)
            r(i,j,k) = rr
            zs = real(rr*real(dinv(i,j,k),8), 8)
            z(i,j,k) = zs
          enddo
          !DIR$ NOVECTOR
          do i=ib0,ib1                       ! (scalar: the same instructions for every column)
            rd_c(i,j,1) = rd_c(i,j,1) + r(i,j,k)*real(z(i,j,k),8)
          enddo
        enddo
      enddo
      return
    end if
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          rr = r(i,j,k) - alpha*real(q(i,j,k),8)
          r(i,j,k) = rr
          zs = real(rr*real(dinv(i,j,k),8), 8)
          z(i,j,k) = zs
          rz = rz + rr*real(zs,8)
        enddo
      enddo
    enddo
  end subroutine imex_pf_up8

  !----------------------------------------------------------------------
  subroutine imex_pcgf4(r0, x, c2, tol, maxit, iters, resid, warm, stage, hv, ru, rv, reuse, pre)
    ! imex_pcg_fused = 1, solver storage real(4) (imex_solver_prec; generated from one
    ! template with imex_pcgf8/imex_pcgf4): the PCG of imex_pcg_sc in the W-scaled form and two
    ! fused sweeps per iteration. W = darea hv (the volume weights); the iteration works on
    ! rt = W r (FP64), qt = W M p (W M is symmetric in the Euclidean product, so <r,z>_W =
    ! sum rt z and <p,Mp>_W = sum p qt carry no weight array), z = dt rt with dt = act/(W
    ! diag(M)) (stored reciprocal per stage). W M p = wr p + c2 rczk S(p): wr = W/n2c,
    ! rczk = -act/n2k, S the flux divergence of the operator; W en2 = act/n2k cancels en2.
    !   sweep 1 (imex_pf_op4): x += alpha p_old (deferred), p = z + beta p_old (in place,
    !            halos too: z's halo is exchanged instead of p's), qt = W M p, local <p,qt>;
    !   sweep 2 (imex_pf_up4): rt -= alpha qt, z = dt rt, local <rt,z>.
    ! Storage of p, qt, z, dt and the operator coefficients real(4), arithmetic FP64; x, rt
    ! and the reductions FP64; the stop is on the recursive FP64 residual. Start-up as
    ! imex_pcg_sc (rt = W act b - W M x0, reuse of W M x0 = W act b - rt of the stage's
    ! previous solve with imex_pcg_start = 3).
    ! pre (imex_stage_fused, imex_stage_sf): the start-up was done by imex_sf_rhs4 (rt, z, the
    ! sums in sf_loc); x's halo ring is updated in sweep 1 as the neighbour's interior; the last
    ! x update (alpha, pending in sf_alpha, sf_pend), W M x and the x exchange are left to
    ! imex_sf_fin4.
    !DIR$ ATTRIBUTES NOINLINE :: imex_pcgf4
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use param, only: lm, mm, nz, ocean_grid_comm, mynode
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_double_precision, mpi_sum, mpi_wtime
    implicit none
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: r0, hv
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: x
    real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in) :: ru, rv
    real(kind=8), intent(in) :: c2, tol
    integer(kind=4), intent(in) :: maxit, stage
    integer(kind=4), intent(out) :: iters
    real(kind=8), intent(out) :: resid
    logical, intent(in) :: warm, reuse
    logical, intent(in), optional :: pre
    real(kind=8) :: loc(2), glob(2), rho, rho0, pq, pqg, alpha, beta, tole, bnorm, t0, rdg(1)
    real(kind=8) :: s0, rk, rca, loc3(3), glob3(3), rp1, rp2
    logical :: pcm                                ! imex_pc = 'modes' with K > 0
    logical :: pr, etest
    integer(kind=4) :: i, j, k, it, ierr, mode
    logical :: broke, pend
    broke = .false. ; pend = .false.
    cn_m = 0
    rp1 = 1._8 ; rp2 = 1._8                       ! 'modes': the last two relative residuals (early test)
    pr = .false.
    if (present(pre)) pr = pre
    sf_pend = .false. ; sf_alpha = 0._8
    iters = 0 ; resid = 0._8 ; tole = tol ; bnorm = 0._8 ; alpha = 0._8 ; beta = 0._8
    if (c2 <= 0._8) return
    pcm = pcm_on .and. pcm_k > 0
    if (warm .and. .not. reuse .and. .not. pr) then   ! W M x0 into pf_q0 (FP64 operand and result)
      t0 = mpi_wtime()
      call imex_pf_op4(0, 0._8, 0._8, c2, x, pf_q0, pf_z4, pf_p4, wk_r, pf_q4, pf_rczk4, pf_czt4, pf_czb4,&
      &                 pf_cu4, pf_cv4, pf_hz4, pf_wr4, pf_ru4, pf_rv4, pq)
      op_tapply = op_tapply + (mpi_wtime() - t0) ; op_napply = op_napply + 1._8
    end if
    if (.not. warm .and. .not. pr) x = 0._8
    if (pr) then
      loc = sf_loc
    else if (warm .and. reuse) then
      call start(ps_mx(:,:,:,stage), 1._8)
    else if (warm) then
      call start(pf_q0, 1._8)
    else
      call start(pf_q0, 0._8)
    end if
    if (pcm) then                                 ! 'modes': z = z_J + Phi a (z_J = d_K^-1 rt in z), <rt,z> =
      if (.not. pr) call pcm_rcsum(wk_r)          ! <rt,z_J> + <rc,a>; the stop on <rt,z_J> (the d_K norm);
                                                  ! (pre: rc formed by imex_sf_rhs)
      call pcm_post(stage, rca, 3)
      call pcm_zadd4(pf_z4)
      loc3(1) = loc(1) + rca ; loc3(2) = loc(2) ; loc3(3) = loc(1)
      if (redu_on) then
        call rd_sum(3, glob3)
      else
        call mpi_allreduce(loc3, glob3, 3, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      end if
      glob(1) = glob3(1) ; glob(2) = glob3(2)
    else if (redu_on) then                        ! imex_redu: partials from imex_sf_rhs or start
      call rd_sum(2, glob)
    else
      call mpi_allreduce(loc, glob, 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    end if
    rho = glob(1) ; rho0 = glob(1)
    s0 = rho0                                     ! norm of the stopping test at the start
    if (pcm) s0 = glob3(3)
    if (warm) then
      bnorm = glob(2)
      tole = min(0.5_8, tol*sqrt(bnorm/max(s0,1.e-300_8)))
    end if
    if (.not. ieee_is_finite(rho0)) then          ! non-finite rhs or coefficients
      resid = 1._8
      call breakdown('<r0,M^-1 r0>', rho0, 0)
      n_maxit_hits = n_maxit_hits + 1
      if (warm) call exchange_xxx(x)
      ps_mver(stage) = -1
      return
    end if
    if (rho0 <= 0._8) then                        ! zero residual: x as it is
      if (warm) call exchange_xxx(x)
      ps_mver(stage) = -1
      return
    end if
    resid = 1._8
    call tq_mark(17)
    do it=1,maxit
      call tq_mark(32)
    call pf_zexch4                               ! z's halo through wk_z (FP64 ring, exact)
      call tq_mark(28)
      mode = 2
      if (it == 1) mode = 1                       ! p = z
      t0 = mpi_wtime()
      call imex_pf_op4(mode, alpha, beta, c2, wk_r, pf_q0, pf_z4, pf_p4, x, pf_q4, pf_rczk4, pf_czt4, pf_czb4,&
      &                 pf_cu4, pf_cv4, pf_hz4, pf_wr4, pf_ru4, pf_rv4, pq, pr)
      op_tapply = op_tapply + (mpi_wtime() - t0) ; op_napply = op_napply + 1._8
      if (pcm) pcm_tm(9+mode) = pcm_tm(9+mode) + (mpi_wtime() - t0)
      pend = .false.                              ! (x += alpha p_old done in the sweep)
      call tq_mark(30)
      if (redu_on) then
        call rd_sum(1, rdg) ; pqg = rdg(1)
      else
        call mpi_allreduce(pq, pqg, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      end if
      call tq_mark(29)
      if (.not. ieee_is_finite(pqg) .or. pqg <= 0._8) then
        call breakdown('<p,Ap>', pqg, it)
        exit
      end if
      alpha = rho/pqg
      cn_m = min(it, cn_nmax) ; cn_al(cn_m) = alpha   ! the Lanczos coefficients (no communication)
      t0 = mpi_wtime()
      call imex_pf_up4(alpha, wk_r, pf_q4, pf_dinv4(:,:,:,stage), pf_z4, loc(1))
      pc_tapply = pc_tapply + (mpi_wtime() - t0) ; pc_napply = pc_napply + 1._8
      if (pcm) pcm_tm(1) = pcm_tm(1) + (mpi_wtime() - t0)
      etest = .false.                             ! 'modes': the stopping norm <rt,z_J> is known before the
      if (pcm) then                               ! V-cycle; where convergence is expected (the stage's last
        etest = it >= pcm_nprev(stage)            ! count reached, or the last two residuals predict <= 4 tol)
        if (it >= 2) etest = etest .or. rp1*rp1 <= 4._8*tole*rp2
      end if
      if (etest) then                             ! test it first: the converging iteration has no V-cycle
        call tq_mark(31)                          ! (the sum the test below uses: the same iterates)
        t0 = mpi_wtime()
        if (redu_on) then
          call rd_sum(1, rdg) ; rk = rdg(1)
        else
          call mpi_allreduce(loc(1), rk, 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
        end if
        pcm_tm(8) = pcm_tm(8) + (mpi_wtime() - t0)
        call tq_mark(29)
        if (ieee_is_finite(rk) .and. rk >= 0._8) then
          if (sqrt(rk/s0) <= tole) then
            pend = .true. ; iters = it
            if (rh_on) rh_res(min(it, rh_n)) = rk
            resid = sqrt(rk/s0)
            exit
          end if
        end if
      end if
      if (pcm) then                               ! 'modes': V-cycles on rc (formed in the sweep), <rt,z>
        call pcm_post(stage, rca, 2)
        call pcm_zadd4(pf_z4)
        loc(2) = loc(1) ; loc(1) = loc(1) + rca
      end if
      pend = .true.                               ! x += alpha p pending
      call tq_mark(31)
      if (pcm) then
        if (redu_on) then
          call rd_sum(2, glob)
        else
          call mpi_allreduce(loc, glob, 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
        end if
        rk = glob(2)
      else if (redu_on) then
        call rd_sum(1, rdg) ; glob(1) = rdg(1)
        rk = glob(1)
      else
        call mpi_allreduce(loc(1), glob(1), 1, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
        rk = glob(1)
      end if
      call tq_mark(29)
      iters = it
      if (rh_on) rh_res(min(it, rh_n)) = rk       ! imex_verbose >= 2: residual history (IMEX_RH)
      if (.not. ieee_is_finite(glob(1)) .or. glob(1) < 0._8 .or. .not. ieee_is_finite(rk)) then
        call breakdown('<r,M^-1 r>', glob(1), it)
        exit
      end if
      resid = sqrt(rk/s0)
      if (resid <= tole) exit
      rp2 = rp1 ; rp1 = resid
      beta = glob(1)/rho
      cn_be(cn_m) = beta
      rho = glob(1)
    enddo
    sf_alpha = alpha ; sf_pend = pend
    if (pcm) pcm_nprev(stage) = max(iters, 1)
    if (pend .and. .not. pr) then                 ! the last x += alpha p
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            x(i,j,k) = x(i,j,k) + alpha*real(pf_p4(i,j,k),8)
          enddo
        enddo
      enddo
    end if
    call tq_mark(32)
    if (broke .or. resid > tole) n_maxit_hits = n_maxit_hits + 1
    if (rh_on) call imex_rh_line(stage, iters, warm, s0, bnorm)
    if (warm) resid = resid*sqrt(s0/max(bnorm,1.e-300_8))   ! relative to the cold solve's norm
    if (pr) then                                  ! W M x completed by imex_sf_fin
      if (pcg_start == 3 .and. imex_warm == 1) then
        ps_mver(stage) = coef_version ; ps_mc2(stage) = c2
      end if
    else if (pcg_start == 3 .and. imex_warm == 1) then  ! W M x = W act b - rt for the next solve
      if (.not. allocated(ps_mx)) then
        allocate( ps_mx(GLOBAL_2D_ARRAY,nz,2) ) ; ps_mx = 0._8
      end if
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            ps_mx(i,j,k,stage) = act(i,j)*(darea(i,j)*hv(i,j,k)*(act(i,j)*r0(i,j,k)/ad_n2c(i,j,k)))&
            &                  - wk_r(i,j,k)
          enddo
        enddo
      enddo
      ps_mver(stage) = coef_version ; ps_mc2(stage) = c2
    end if
    if (.not. pr) then
      call exchange_xxx(x)
      call tq_mark(28)
      if (pf_chk) call imex_pf_check(stage, r0, x, c2, iters, resid, hv, ru, rv)
    end if

  contains

    subroutine start(q0, wq)
      ! rt = W act b - wq q0 (q0 = W M x0), z = dt rt, local <rt,z> and <W b, dt W b>
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: q0
      real(kind=8), intent(in) :: wq
      integer(kind=4) :: ii, jj, kk
      real(kind=8) :: b1, bt, rt
      real(4) :: zs
      loc = 0._8
      if (redu_on) then                           ! imex_redu: column partials in rd_c(:,:,1:2)
        do jj=jb0,jb1
          do ii=ib0,ib1
            rd_c(ii,jj,1) = 0._8 ; rd_c(ii,jj,2) = 0._8
          enddo
        enddo
        do kk=1,nz
          do jj=jb0,jb1
            do ii=ib0,ib1
              b1 = act(ii,jj)*r0(ii,jj,kk)/ad_n2c(ii,jj,kk)
              bt = darea(ii,jj)*hv(ii,jj,kk)*b1
              rt = act(ii,jj)*bt - wq*q0(ii,jj,kk)
              zs = real(rt*real(pf_dinv4(ii,jj,kk,stage),8), 4)
              wk_r(ii,jj,kk) = rt ; pf_z4(ii,jj,kk) = zs
            enddo
            !DIR$ NOVECTOR
            do ii=ib0,ib1                     ! (scalar: the same instructions for every column)
              bt = darea(ii,jj)*hv(ii,jj,kk)*(act(ii,jj)*r0(ii,jj,kk)/ad_n2c(ii,jj,kk))
              rd_c(ii,jj,1) = rd_c(ii,jj,1) + wk_r(ii,jj,kk)*real(pf_z4(ii,jj,kk),8)
              rd_c(ii,jj,2) = rd_c(ii,jj,2) + bt*bt*real(pf_dinv4(ii,jj,kk,stage),8)
            enddo
          enddo
        enddo
        return
      end if
      do kk=1,nz
        do jj=jb0,jb1
          do ii=ib0,ib1
            b1 = act(ii,jj)*r0(ii,jj,kk)/ad_n2c(ii,jj,kk)
            bt = darea(ii,jj)*hv(ii,jj,kk)*b1
            rt = act(ii,jj)*bt - wq*q0(ii,jj,kk)
            zs = real(rt*real(pf_dinv4(ii,jj,kk,stage),8), 4)
            wk_r(ii,jj,kk) = rt ; pf_z4(ii,jj,kk) = zs
            loc(1) = loc(1) + rt*real(zs,8)
            loc(2) = loc(2) + bt*bt*real(pf_dinv4(ii,jj,kk,stage),8)
          enddo
        enddo
      enddo
    end subroutine start

    subroutine breakdown(what, val, iter)
      ! The reduced values are the same on every rank: rank 0 warns.
      character(len=*), intent(in) :: what
      real(kind=8), intent(in) :: val
      integer(kind=4), intent(in) :: iter
      broke = .true.
      if (mynode == 0) write(*,'(1x,A,A,A,ES12.4,A,I4,A,ES12.4)') 'IMEX_IGW WARNING: PCG breakdown, ',&
      &what, ' =', val, ' at iteration', iter, '; stopped with relative residual', resid
    end subroutine breakdown
  end subroutine imex_pcgf4

  !----------------------------------------------------------------------
  subroutine imex_pf_op4(mode, alpha, beta, c2, xo, qo, z, p, x, q, rczk, czt, czb, cu, cv, hz, wr,&
  &                       ru, rv, pq, ring)
    ! Sweep 1 of imex_pcgf4, row by row as imex_adj_apply_fused_coef (row buffers of the
    ! operand, zc = rczk p and dbar for rows j-1, j, j+1; u-faces of row j, north v-faces;
    ! D on the row's cells), each coefficient array read once per cell:
    !   mode 0: operand xo (FP64), qo = W M xo (FP64);
    !   mode 1: p = z (halos included), q = W M p;
    !   mode 2: x += alpha p_old (interior), p = z + beta p_old (halos included), q = W M p.
    ! ring (imex_stage_fused): mode 2 also updates x on the halo ring without corners, except at a
    ! non-periodic domain edge (x's halo then stays the neighbour's x without an exchange).
    ! pq: local <p, q> of the stored values. Storage real(4), arithmetic FP64.
    !DIR$ ATTRIBUTES NOINLINE :: imex_pf_op4
    use param, only: lm, mm, nz
    implicit none
    integer(kind=4), intent(in) :: mode
    real(kind=8), intent(in) :: alpha, beta, c2
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: xo
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: qo, x
    real(4), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: z, rczk, czt, czb, cu, cv, hz, wr
    real(4), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: p, q
    real(kind=8), dimension(GLOBAL_2D_ARRAY), intent(in) :: ru, rv
    real(kind=8), intent(out) :: pq
    logical, intent(in), optional :: ring
    logical :: lr
    real(kind=8), allocatable, save :: pr(:,:,:), zr(:,:,:), db(:,:,:), fu(:,:), fvs(:,:), fvn(:,:),&
    &                                  g(:,:), sg(:), wm(:)
    integer(kind=4), save :: na0 = 0, na1 = -1
    integer(kind=4) :: i, j, k, ia, ib, r0, r1, r2, rt
    real(kind=8) :: w, dv, s, qq
    real(4) :: qs
    ia = ib0 - 1 ; ib = ib1 + 1
    if (.not. allocated(zr) .or. na0 /= ia .or. na1 /= ib) then
      if (allocated(zr)) deallocate(pr, zr, db, fu, fvs, fvn, g, sg, wm)
      allocate( pr(ia:ib,nz,3), zr(ia:ib,nz,3), db(ia:ib,nz,3), fu(ia:ib,nz), fvs(ia:ib,nz),&
      &         fvn(ia:ib,nz), g(ia:ib,nz), sg(ia:ib), wm(ia:ib) )
      na0 = ia ; na1 = ib
    end if
    pq = 0._8
    lr = .false.
    if (present(ring)) lr = ring
    r0 = 1 ; r1 = 2 ; r2 = 3                 ! buffer slots of rows j-1, j, j+1
    call col_row(jb0-1, r0)
    call col_row(jb0, r1)
    call vfaces(jb0, r0, r1, fvs)            ! south faces of row jb0
    do j=jb0,jb1
      call col_row(j+1, r2)
      call vfaces(j+1, r1, r2, fvn)          ! north faces of row j
      sg = 0._8
      do k=1,nz
        do i=ib0,ib1+1
          g(i,k) = real(cu(i,j,k),8)*(zr(i-1,k,r1) - zr(i,k,r1)) + db(i-1,k,r1) - db(i,k,r1)
          sg(i) = sg(i) + 0.5_8*(real(hz(i,j,k),8)+real(hz(i-1,j,k),8))*g(i,k)
        enddo
      enddo
      do i=ib0,ib1+1
        sg(i) = sg(i)*ru(i,j)
      enddo
      do k=1,nz
        do i=ib0,ib1+1
          fu(i,k) = 0.5_8*(real(hz(i,j,k),8)+real(hz(i-1,j,k),8))*cxo(i,j)*(g(i,k) - sg(i))
        enddo
      enddo
      if (imex_obc_modal) call obm_ufx(j, ia, ib, g, fu, c2)   ! 'modal': open u-faces
      wm = 0._8
      if (mode == 0) then
        do k=1,nz
          do i=ib0,ib1
            dv = fu(i+1,k) - fu(i,k) + fvn(i,k) - fvs(i,k)
            w = 0._8
            if (k < nz) w = wm(i) - dv
            s = real(cu(i+1,j,k),8)*fu(i+1,k) - real(cu(i,j,k),8)*fu(i,k)&
            & + real(cv(i,j+1,k),8)*fvn(i,k) - real(cv(i,j,k),8)*fvs(i,k)&
            & + real(czt(i,j,k),8)*w - real(czb(i,j,k),8)*wm(i)
            wm(i) = w
            qq = real(wr(i,j,k),8)*pr(i,k,r1) + c2*real(rczk(i,j,k),8)*s
            qo(i,j,k) = qq
            pq = pq + pr(i,k,r1)*qq
          enddo
        enddo
      else
        do k=1,nz
          do i=ib0,ib1
            dv = fu(i+1,k) - fu(i,k) + fvn(i,k) - fvs(i,k)
            w = 0._8
            if (k < nz) w = wm(i) - dv
            s = real(cu(i+1,j,k),8)*fu(i+1,k) - real(cu(i,j,k),8)*fu(i,k)&
            & + real(cv(i,j+1,k),8)*fvn(i,k) - real(cv(i,j,k),8)*fvs(i,k)&
            & + real(czt(i,j,k),8)*w - real(czb(i,j,k),8)*wm(i)
            wm(i) = w
            qs = real(real(wr(i,j,k),8)*pr(i,k,r1) + c2*real(rczk(i,j,k),8)*s, 4)
            q(i,j,k) = qs
            pq = pq + pr(i,k,r1)*real(qs,8)
          enddo
        enddo
        if (redu_on) then                         ! imex_redu: the row's column partials of <p,q>
          do i=ib0,ib1
            rd_c(i,j,1) = 0._8
          enddo
          do k=1,nz
            !DIR$ NOVECTOR
            do i=ib0,ib1
              rd_c(i,j,1) = rd_c(i,j,1) + real(p(i,j,k),8)*real(q(i,j,k),8)
            enddo
          enddo
        end if
      end if
      fvs = fvn
      rt = r0 ; r0 = r1 ; r1 = r2 ; r2 = rt  ! rotate row slots
    enddo
  contains
    subroutine col_row(jr, rs)
      ! operand of row jr (and, modes 1 and 2, p formed and stored), zc and dbar, columns
      ! ib0-1:ib1+1, into slot rs
      integer(kind=4), intent(in) :: jr, rs
      integer(kind=4) :: ii, kk
      real(4) :: ps
      do kk=1,nz
        if (mode == 0) then
          !DIR$ IVDEP
          do ii=ia,ib
            pr(ii,kk,rs) = xo(ii,jr,kk)
          enddo
        else if (mode == 1) then
          !DIR$ IVDEP
          do ii=ia,ib
            p(ii,jr,kk) = z(ii,jr,kk)
            pr(ii,kk,rs) = real(z(ii,jr,kk),8)
          enddo
        else
          if (jr >= jb0 .and. jr <= jb1) then
            !DIR$ IVDEP
            do ii=ib0,ib1
              x(ii,jr,kk) = x(ii,jr,kk) + alpha*real(p(ii,jr,kk),8)
            enddo
          end if
          if (lr) then                       ! x's halo ring (no corners) as the neighbour's interior
            if (jr >= jb0 .and. jr <= jb1) then
              if (.not. w_edge) x(ia,jr,kk) = x(ia,jr,kk) + alpha*real(p(ia,jr,kk),8)
              if (.not. e_edge) x(ib,jr,kk) = x(ib,jr,kk) + alpha*real(p(ib,jr,kk),8)
            else if ((jr < jb0 .and. .not. s_edge) .or. (jr > jb1 .and. .not. n_edge)) then
              !DIR$ IVDEP
              do ii=ib0,ib1
                x(ii,jr,kk) = x(ii,jr,kk) + alpha*real(p(ii,jr,kk),8)
              enddo
            end if
          end if
          !DIR$ IVDEP
          do ii=ia,ib
            ps = real(real(z(ii,jr,kk),8) + beta*real(p(ii,jr,kk),8), 4)
            p(ii,jr,kk) = ps
            pr(ii,kk,rs) = real(ps,8)
          enddo
        end if
        !DIR$ IVDEP
        do ii=ia,ib
          zr(ii,kk,rs) = real(rczk(ii,jr,kk),8)*pr(ii,kk,rs)
        enddo
      enddo
      !DIR$ IVDEP
      do ii=ia,ib
        db(ii,nz,rs) = 0._8 ; sg(ii) = 0._8
      enddo
      do kk=nz-1,1,-1
        !DIR$ IVDEP
        do ii=ia,ib
          sg(ii) = sg(ii) + real(czt(ii,jr,kk),8)*zr(ii,kk,rs) - real(czb(ii,jr,kk+1),8)*zr(ii,kk+1,rs)
          db(ii,kk,rs) = -sg(ii)
        enddo
      enddo
    end subroutine col_row
    subroutine vfaces(jf, rsl, rsh, f)
      ! F at the v-faces of row jf (between rows jf-1 in slot rsl and jf in rsh)
      integer(kind=4), intent(in) :: jf, rsl, rsh
      real(kind=8), intent(out) :: f(ia:ib,nz)
      integer(kind=4) :: ii, kk
      sg = 0._8
      do kk=1,nz
        do ii=ib0,ib1
          g(ii,kk) = real(cv(ii,jf,kk),8)*(zr(ii,kk,rsl) - zr(ii,kk,rsh)) + db(ii,kk,rsl) - db(ii,kk,rsh)
          sg(ii) = sg(ii) + 0.5_8*(real(hz(ii,jf,kk),8)+real(hz(ii,jf-1,kk),8))*g(ii,kk)
        enddo
      enddo
      do ii=ib0,ib1
        sg(ii) = sg(ii)*rv(ii,jf)
      enddo
      do kk=1,nz
        do ii=ib0,ib1
          f(ii,kk) = 0.5_8*(real(hz(ii,jf,kk),8)+real(hz(ii,jf-1,kk),8))*cyo(ii,jf)*(g(ii,kk) - sg(ii))
        enddo
      enddo
      if (imex_obc_modal) call obm_vfx(jf, ia, ib, g, f, c2)   ! 'modal': open v-faces
    end subroutine vfaces
  end subroutine imex_pf_op4

  !----------------------------------------------------------------------
  subroutine imex_pf_up4(alpha, r, q, dinv, z, rz)
    ! Sweep 2 of imex_pcgf4: rt -= alpha qt (FP64), z = dt rt (stored real(4)), local <rt,z>
    !DIR$ ATTRIBUTES NOINLINE :: imex_pf_up4
    use param, only: lm, mm, nz
    implicit none
    real(kind=8), intent(in) :: alpha
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: r
    real(4), dimension(GLOBAL_2D_ARRAY,nz), intent(in)    :: q, dinv
    real(4), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: z
    real(kind=8), intent(out) :: rz
    integer(kind=4) :: i, j, k, m, jj
    real(kind=8) :: rr
    real(4) :: zs
    rz = 0._8
    if (pcm_on .and. pcm_k > 0) then         ! 'modes': z holds z_J = d_K^-1 rt; also pcm_rc = Phi^T rt
      pcm_rc = 0._8
      if (redu_on) then
        do j=jb0,jb1
          do i=ib0,ib1
            rd_c(i,j,1) = 0._8
          enddo
        enddo
      end if
      do k=1,nz
        do j=jb0,jb1
          jj = j - jb0 + 1
          do i=ib0,ib1
            rr = r(i,j,k) - alpha*real(q(i,j,k),8)
            r(i,j,k) = rr
            zs = real(rr*real(dinv(i,j,k),8), 4)
            z(i,j,k) = zs
            rz = rz + rr*real(zs,8)
          enddo
          if (redu_on) then
            !DIR$ NOVECTOR
            do i=ib0,ib1
              rd_c(i,j,1) = rd_c(i,j,1) + r(i,j,k)*real(z(i,j,k),8)
            enddo
          end if
          do m=1,pcm_k
            do i=ib0,ib1
              pcm_rc(i-ib0+1,jj,m) = pcm_rc(i-ib0+1,jj,m) + real(pcm_phi4(i,j,k,m),8)*r(i,j,k)
            enddo
          enddo
        enddo
      enddo
      return
    end if
    if (redu_on) then                        ! imex_redu: column partials of <rt,z> in rd_c(:,:,1)
      do j=jb0,jb1
        do i=ib0,ib1
          rd_c(i,j,1) = 0._8
        enddo
      enddo
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            rr = r(i,j,k) - alpha*real(q(i,j,k),8)
            r(i,j,k) = rr
            zs = real(rr*real(dinv(i,j,k),8), 4)
            z(i,j,k) = zs
          enddo
          !DIR$ NOVECTOR
          do i=ib0,ib1                       ! (scalar: the same instructions for every column)
            rd_c(i,j,1) = rd_c(i,j,1) + r(i,j,k)*real(z(i,j,k),8)
          enddo
        enddo
      enddo
      return
    end if
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          rr = r(i,j,k) - alpha*real(q(i,j,k),8)
          r(i,j,k) = rr
          zs = real(rr*real(dinv(i,j,k),8), 4)
          z(i,j,k) = zs
          rz = rz + rr*real(zs,8)
        enddo
      enddo
    enddo
  end subroutine imex_pf_up4

  !----------------------------------------------------------------------
  subroutine imex_sf_rhs8(stage, dts, cm, w, ua, ub, uc, va, vb, vc, mom, bfx, wmo, um, vm, mem, q0, qmode,&
  &                        mx, rczk, wr, czt, czb, cu, cv, dinv, z, loc)
    ! imex_stage_fused = 1, solver storage kind 8: the stage rhs and the start-up of the solve
    ! in one row-by-row sweep (replaces imex_rhs_transport, imex_stage_increment, the memory
    ! term pass and the start-up pass of imex_pcgf8). Per row j: the projected stage transports
    ! at the row's u-faces and north v-faces (the south ones kept from the previous row), as
    ! imex_rhs_transport (current Hz, rshu, rshv; open-boundary momentum fix bfx), then on the
    ! row's cells, in the W-scaled form of the solve,
    !   W act b = act (dts rczk S(F) - cm wr mem),
    ! S the operator's flux divergence (imex_pf_op8's cell part with cu, cv, czt, czb), mem the
    ! memory term (predictor dpw with cm = cfbak, corrector dps with cm = 1). This is W act b of
    ! the reference path (b = act r0/n2c, r0 = act dts n2c D(F) - cm mem) through W en2 = act/n2k:
    ! no en2, n2c or Hz-weight read, no division. Then rt = W act b - q, q = W M x0 (qmode 0: 0;
    ! 1: q0; 2: mx, the stored W M x of the stage's previous solve), z = dt rt, the local <rt,z>
    ! and <W act b, dt W act b> (loc); mx := W act b (imex_sf_fin8 completes W M x = mx - rt).
    !DIR$ ATTRIBUTES NOINLINE :: imex_sf_rhs8
    use param, only: lm, mm, nz
    use grid, only: dn_u, dm_v
    use ocean_vars, only: hz
    implicit none
    integer(kind=4), intent(in) :: stage, qmode
    real(kind=8), intent(in) :: dts, cm, w(3), wmo
    logical, intent(in) :: mom, bfx
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: ua, ub, uc, va, vb, vc, um, vm, mem, q0
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: mx
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: rczk, wr, czt, czb, cu, cv, dinv
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: z
    real(kind=8), intent(out) :: loc(2)
    real(kind=8), allocatable, save :: fu(:,:), fvs(:,:), fvn(:,:), sf(:), wm(:)
    integer(kind=4), save :: na0 = 0, na1 = -1
    integer(kind=4) :: i, j, k, m
    real(kind=8) :: d, dv, ww, s, wab, rt, q, l1, l2
    real(kind=8) :: zs
    if (.not. allocated(fu) .or. na0 /= ib0 .or. na1 /= ib1) then
      if (allocated(fu)) deallocate(fu, fvs, fvn, sf, wm)
      allocate( fu(ib0:ib1+1,nz), fvs(ib0:ib1,nz), fvn(ib0:ib1,nz), sf(ib0:ib1+1), wm(ib0:ib1) )
      na0 = ib0 ; na1 = ib1
    end if
    l1 = 0._8 ; l2 = 0._8
    if (pcm_on .and. pcm_k > 0) pcm_rc = 0._8
    call vrow(jb0, fvs)
    do j=jb0,jb1
      call vrow(j+1, fvn)
      sf = 0._8                                   ! u-faces of row j
      do k=1,nz
        do i=ib0,ib1+1
          fu(i,k) = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)*( w(1)*ua(i,j,k) + w(2)*ub(i,j,k) + w(3)*uc(i,j,k) )
        enddo
        if (mom) then
          do i=ib0,ib1+1
            fu(i,k) = fu(i,k) + wmo*dn_u(i,j)*um(i,j,k)
          enddo
        end if
        do i=ib0,ib1+1
          sf(i) = sf(i) + fu(i,k)
        enddo
      enddo
      if (bfx) then
        do k=1,nz
          if (w_edge) call bfix_u(ib0, j, k)
          if (e_edge) call bfix_u(ib1+1, j, k)
        enddo
      end if
      do k=1,nz
        do i=ib0,ib1+1
          if (cx(i,j) > 0._8) then
            fu(i,k) = fu(i,k) - 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*sf(i)*rshu(i,j)
          else
            fu(i,k) = 0._8
          end if
        enddo
      enddo
      wm = 0._8                                   ! cells of row j
      do k=1,nz
        !DIR$ IVDEP
        do i=ib0,ib1
          dv = fu(i+1,k) - fu(i,k) + fvn(i,k) - fvs(i,k)
          ww = 0._8
          if (k < nz) ww = wm(i) - dv
          s = real(cu(i+1,j,k),8)*fu(i+1,k) - real(cu(i,j,k),8)*fu(i,k)&
          & + real(cv(i,j+1,k),8)*fvn(i,k) - real(cv(i,j,k),8)*fvs(i,k)&
          & + real(czt(i,j,k),8)*ww - real(czb(i,j,k),8)*wm(i)
          wm(i) = ww
          wab = act(i,j)*(dts*real(rczk(i,j,k),8)*s - cm*real(wr(i,j,k),8)*mem(i,j,k))
          q = 0._8
          if (qmode == 1) q = q0(i,j,k)
          if (qmode == 2) q = mx(i,j,k)
          rt = wab - q
          mx(i,j,k) = wab
          zs = real(rt*real(dinv(i,j,k),8), 8)
          wk_r(i,j,k) = rt ; z(i,j,k) = zs
          l1 = l1 + rt*real(zs,8)
          l2 = l2 + wab*wab*real(dinv(i,j,k),8)
        enddo
      enddo
      if (pcm_on .and. pcm_k > 0) then            ! 'modes': the row's rc = Phi^T rt (pcm_post follows)
        do m=1,pcm_k
          do k=1,nz
            do i=ib0,ib1
              pcm_rc(i-ib0+1,j-jb0+1,m) = pcm_rc(i-ib0+1,j-jb0+1,m) + pcm_phi(i,j,k,m)*wk_r(i,j,k)
            enddo
          enddo
        enddo
      end if
      if (redu_on) then                           ! imex_redu: the row's column partials (k ascending)
        do i=ib0,ib1
          rd_c(i,j,1) = 0._8 ; rd_c(i,j,2) = 0._8
        enddo
        do k=1,nz
          !DIR$ NOVECTOR
          do i=ib0,ib1
            rd_c(i,j,1) = rd_c(i,j,1) + wk_r(i,j,k)*real(z(i,j,k),8)
            rd_c(i,j,2) = rd_c(i,j,2) + mx(i,j,k)*mx(i,j,k)*real(dinv(i,j,k),8)
          enddo
        enddo
      end if
      fvs = fvn
    enddo
    loc(1) = l1 ; loc(2) = l2
  contains
    subroutine vrow(jf, f)
      ! projected transports at the v-faces of face row jf (cells jf-1 and jf)
      integer(kind=4), intent(in) :: jf
      real(kind=8), intent(out) :: f(ib0:ib1,nz)
      integer(kind=4) :: ii, kk
      real(kind=8) :: dd, vbv
      sf(ib0:ib1) = 0._8
      do kk=1,nz
        do ii=ib0,ib1
          f(ii,kk) = 0.5_8*(Hz(ii,jf,kk)+Hz(ii,jf-1,kk))*dm_v(ii,jf)&
          &*( w(1)*va(ii,jf,kk) + w(2)*vb(ii,jf,kk) + w(3)*vc(ii,jf,kk) )
        enddo
        if (mom) then
          do ii=ib0,ib1
            f(ii,kk) = f(ii,kk) + wmo*dm_v(ii,jf)*vm(ii,jf,kk)
          enddo
        end if
        do ii=ib0,ib1
          sf(ii) = sf(ii) + f(ii,kk)
        enddo
      enddo
      if (bfx .and. ((s_edge .and. jf == jb0) .or. (n_edge .and. jf == jb1+1))) then
        do kk=1,nz
          if (imex_obc_modal) then                ! ('modal': the explicit value obm_explicit)
            do ii=ib0,ib1
              vbv = obm_face_val(ii, jf, kk, 2, va(ii,jf,kk))
              dd = wmo*dm_v(ii,jf)*( 0.5_8*(Hz(ii,jf,kk)+Hz(ii,jf-1,kk))*vbv - vm(ii,jf,kk) )
              f(ii,kk) = f(ii,kk) + dd ; sf(ii) = sf(ii) + dd
            enddo
            cycle
          end if
          do ii=ib0,ib1
            dd = wmo*dm_v(ii,jf)*( 0.5_8*(Hz(ii,jf,kk)+Hz(ii,jf-1,kk))*va(ii,jf,kk) - vm(ii,jf,kk) )
            f(ii,kk) = f(ii,kk) + dd ; sf(ii) = sf(ii) + dd
          enddo
        enddo
      end if
      do kk=1,nz
        do ii=ib0,ib1
          if (cy(ii,jf) > 0._8) then
            f(ii,kk) = f(ii,kk) - 0.5_8*(Hz(ii,jf,kk)+Hz(ii,jf-1,kk))*sf(ii)*rshv(ii,jf)
          else
            f(ii,kk) = 0._8
          end if
        enddo
      enddo
    end subroutine vrow
    subroutine bfix_u(ii, jj, kk)
      ! ('modal': the face's explicit value obm_explicit instead of u*)
      integer(kind=4), intent(in) :: ii, jj, kk
      real(kind=8) :: dd
      if (imex_obc_modal) then
        dd = wmo*dn_u(ii,jj)*( 0.5_8*(Hz(ii,jj,kk)+Hz(ii-1,jj,kk))*obm_face_val(ii, jj, kk, 1, ua(ii,jj,kk))&
        &  - um(ii,jj,kk) )
      else
        dd = wmo*dn_u(ii,jj)*( 0.5_8*(Hz(ii,jj,kk)+Hz(ii-1,jj,kk))*ua(ii,jj,kk) - um(ii,jj,kk) )
      end if
      fu(ii,kk) = fu(ii,kk) + dd ; sf(ii) = sf(ii) + dd
    end subroutine bfix_u
  end subroutine imex_sf_rhs8

  !----------------------------------------------------------------------
  subroutine imex_sf_fin8(stage, tdt, alpha, pend, x, p, rczk, czt, czb, cu, cv, mx)
    ! imex_stage_fused = 1, storage kind 8: the end of the stage solve and the correction in one
    ! row-by-row sweep (replaces the last x update, the W M x store and the x exchange of
    ! imex_pcgf8, the copies wk_dp, dps, dpw and imex_correct_fused). Per row: the pending
    ! x += alpha p on the interior and on the halo ring without corners where the ring is a
    ! neighbour's interior (not at a non-periodic domain edge, where x stays 0): p's ring is the
    ! neighbour's p and the sweeps (imex_pf_op8 with ring) update x's ring as the neighbour
    ! updates its interior, so x's halo needs no exchange; mx := mx - rt (W M x of this solve);
    ! dps := x (predictor) or dpw := dps + x (corrector) on the interior; D^T x (zc = rczk x,
    ! dbar) and the correction at the row's u-faces and south v-faces as imex_correct_fused,
    ! with the solver's coefficient set (rczk, czt, czb, cu, cv) and the current Hz, rshu, rshv.
    !DIR$ ATTRIBUTES NOINLINE :: imex_sf_fin8
    use param, only: lm, mm, nz
    use grid, only: dm_u, dn_v
    use grid, only: umask, vmask
    use ocean_vars, only: u, v, hz
    use scalars, only: nnew
    implicit none
    integer(kind=4), intent(in) :: stage
    real(kind=8), intent(in) :: tdt, alpha
    logical, intent(in) :: pend
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: x, mx
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: p, rczk, czt, czb, cu, cv
    real(kind=8), allocatable, save :: zr(:,:,:), db(:,:,:), g(:,:), sg(:)
    integer(kind=4), save :: na0 = 0, na1 = -1
    integer(kind=4) :: i, j, k, ia, ib, iu0, jv0, s0, s1, st, ir0, ir1
    real(kind=8) :: du, hf, fm
    logical :: pred
    pred = (stage == 1)
    ia = ib0 - 1 ; ib = ib1 + 1
    if (.not. allocated(zr) .or. na0 /= ia .or. na1 /= ib) then
      if (allocated(zr)) deallocate(zr, db, g, sg)
      allocate( zr(ia:ib,nz,2), db(ia:ib,nz,2), g(ia:ib,nz), sg(ia:ib) )
      na0 = ia ; na1 = ib
    end if
    ir0 = ia ; ir1 = ib                           ! x's ring columns updated (not at a domain edge)
    if (w_edge) ir0 = ib0
    if (e_edge) ir1 = ib1
    iu0 = ib0 ; jv0 = jb0
    if (w_edge) iu0 = ib0+1
    if (s_edge) jv0 = jb0+1
    s0 = 1 ; s1 = 2
    call col_row(jb0-1, s0)
    do j=jb0,jb1
      call col_row(j, s1)
      sg = 0._8                                   ! u-faces of row j
      do k=1,nz
        do i=iu0,ib1
          g(i,k) = real(cu(i,j,k),8)*(zr(i-1,k,s1) - zr(i,k,s1)) + db(i-1,k,s1) - db(i,k,s1)
          sg(i) = sg(i) + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*g(i,k)
        enddo
      enddo
      do i=iu0,ib1
        sg(i) = sg(i)*rshu(i,j)
      enddo
      do k=1,nz
        do i=iu0,ib1
          fm = merge(1._8, 0._8, cxo(i,j) > 0._8)
          du = -tdt*fm*(g(i,k) - sg(i))/dm_u(i,j)
          du = du*umask(i,j)
          if (pred) then
            u(i,j,k,nnew) = u(i,j,k,nnew) + du
          else
            hf = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))
            u(i,j,k,nnew) = u(i,j,k,nnew) + hf*du
          end if
          if (abs(du) > st_du(stage)) then
            st_du(stage) = abs(du) ; st_duloc(:,stage) = [i, j, k]
          end if
        enddo
      enddo
      if (j >= jv0) then                          ! v-faces of row j (rows j-1, j)
        sg = 0._8
        do k=1,nz
          do i=ib0,ib1
            g(i,k) = real(cv(i,j,k),8)*(zr(i,k,s0) - zr(i,k,s1)) + db(i,k,s0) - db(i,k,s1)
            sg(i) = sg(i) + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*g(i,k)
          enddo
        enddo
        do i=ib0,ib1
          sg(i) = sg(i)*rshv(i,j)
        enddo
        do k=1,nz
          do i=ib0,ib1
            fm = merge(1._8, 0._8, cyo(i,j) > 0._8)
            du = -tdt*fm*(g(i,k) - sg(i))/dn_v(i,j)
            du = du*vmask(i,j)
            if (pred) then
              v(i,j,k,nnew) = v(i,j,k,nnew) + du
            else
              hf = 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
              v(i,j,k,nnew) = v(i,j,k,nnew) + hf*du
            end if
            if (abs(du) > st_du(stage)) then
              st_du(stage) = abs(du) ; st_duloc(:,stage) = [i, j, k]
            end if
          enddo
        enddo
      end if
      st = s0 ; s0 = s1 ; s1 = st
    enddo
    if (pend .and. .not. n_edge) then             ! x's north ring row
      do k=1,nz
        !DIR$ IVDEP
        do i=ib0,ib1
          x(i,jb1+1,k) = x(i,jb1+1,k) + alpha*real(p(i,jb1+1,k),8)
        enddo
      enddo
    end if
  contains
    subroutine col_row(jr, rs)
      integer(kind=4), intent(in) :: jr, rs
      integer(kind=4) :: ii, kk
      do kk=1,nz
        if (pend) then
          if (jr >= jb0) then
            !DIR$ IVDEP
            do ii=ir0,ir1
              x(ii,jr,kk) = x(ii,jr,kk) + alpha*real(p(ii,jr,kk),8)
            enddo
          else if (.not. s_edge) then
            !DIR$ IVDEP
            do ii=ib0,ib1
              x(ii,jr,kk) = x(ii,jr,kk) + alpha*real(p(ii,jr,kk),8)
            enddo
          end if
        end if
        if (jr >= jb0) then
          if (pred) then
            !DIR$ IVDEP
            do ii=ib0,ib1
              mx(ii,jr,kk) = mx(ii,jr,kk) - wk_r(ii,jr,kk)
              dps(ii,jr,kk) = x(ii,jr,kk)
            enddo
          else
            !DIR$ IVDEP
            do ii=ib0,ib1
              mx(ii,jr,kk) = mx(ii,jr,kk) - wk_r(ii,jr,kk)
              dpw(ii,jr,kk) = dps(ii,jr,kk) + x(ii,jr,kk)
            enddo
          end if
        end if
        !DIR$ IVDEP
        do ii=ia,ib
          zr(ii,kk,rs) = real(rczk(ii,jr,kk),8)*x(ii,jr,kk)
        enddo
      enddo
      !DIR$ IVDEP
      do ii=ia,ib
        db(ii,nz,rs) = 0._8 ; sg(ii) = 0._8
      enddo
      do kk=nz-1,1,-1
        !DIR$ IVDEP
        do ii=ia,ib
          sg(ii) = sg(ii) + real(czt(ii,jr,kk),8)*zr(ii,kk,rs) - real(czb(ii,jr,kk+1),8)*zr(ii,kk+1,rs)
          db(ii,kk,rs) = -sg(ii)
        enddo
      enddo
    end subroutine col_row
  end subroutine imex_sf_fin8

  !----------------------------------------------------------------------
  subroutine imex_sf_rhs4(stage, dts, cm, w, ua, ub, uc, va, vb, vc, mom, bfx, wmo, um, vm, mem, q0, qmode,&
  &                        mx, rczk, wr, czt, czb, cu, cv, dinv, z, loc)
    ! imex_stage_fused = 1, solver storage kind 4: the stage rhs and the start-up of the solve
    ! in one row-by-row sweep (replaces imex_rhs_transport, imex_stage_increment, the memory
    ! term pass and the start-up pass of imex_pcgf4). Per row j: the projected stage transports
    ! at the row's u-faces and north v-faces (the south ones kept from the previous row), as
    ! imex_rhs_transport (current Hz, rshu, rshv; open-boundary momentum fix bfx), then on the
    ! row's cells, in the W-scaled form of the solve,
    !   W act b = act (dts rczk S(F) - cm wr mem),
    ! S the operator's flux divergence (imex_pf_op4's cell part with cu, cv, czt, czb), mem the
    ! memory term (predictor dpw with cm = cfbak, corrector dps with cm = 1). This is W act b of
    ! the reference path (b = act r0/n2c, r0 = act dts n2c D(F) - cm mem) through W en2 = act/n2k:
    ! no en2, n2c or Hz-weight read, no division. Then rt = W act b - q, q = W M x0 (qmode 0: 0;
    ! 1: q0; 2: mx, the stored W M x of the stage's previous solve), z = dt rt, the local <rt,z>
    ! and <W act b, dt W act b> (loc); mx := W act b (imex_sf_fin4 completes W M x = mx - rt).
    !DIR$ ATTRIBUTES NOINLINE :: imex_sf_rhs4
    use param, only: lm, mm, nz
    use grid, only: dn_u, dm_v
    use ocean_vars, only: hz
    implicit none
    integer(kind=4), intent(in) :: stage, qmode
    real(kind=8), intent(in) :: dts, cm, w(3), wmo
    logical, intent(in) :: mom, bfx
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: ua, ub, uc, va, vb, vc, um, vm, mem, q0
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: mx
    real(4), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: rczk, wr, czt, czb, cu, cv, dinv
    real(4), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: z
    real(kind=8), intent(out) :: loc(2)
    real(kind=8), allocatable, save :: fu(:,:), fvs(:,:), fvn(:,:), sf(:), wm(:)
    integer(kind=4), save :: na0 = 0, na1 = -1
    integer(kind=4) :: i, j, k, m
    real(kind=8) :: d, dv, ww, s, wab, rt, q, l1, l2
    real(4) :: zs
    if (.not. allocated(fu) .or. na0 /= ib0 .or. na1 /= ib1) then
      if (allocated(fu)) deallocate(fu, fvs, fvn, sf, wm)
      allocate( fu(ib0:ib1+1,nz), fvs(ib0:ib1,nz), fvn(ib0:ib1,nz), sf(ib0:ib1+1), wm(ib0:ib1) )
      na0 = ib0 ; na1 = ib1
    end if
    l1 = 0._8 ; l2 = 0._8
    if (pcm_on .and. pcm_k > 0) pcm_rc = 0._8
    call vrow(jb0, fvs)
    do j=jb0,jb1
      call vrow(j+1, fvn)
      sf = 0._8                                   ! u-faces of row j
      do k=1,nz
        do i=ib0,ib1+1
          fu(i,k) = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)*( w(1)*ua(i,j,k) + w(2)*ub(i,j,k) + w(3)*uc(i,j,k) )
        enddo
        if (mom) then
          do i=ib0,ib1+1
            fu(i,k) = fu(i,k) + wmo*dn_u(i,j)*um(i,j,k)
          enddo
        end if
        do i=ib0,ib1+1
          sf(i) = sf(i) + fu(i,k)
        enddo
      enddo
      if (bfx) then
        do k=1,nz
          if (w_edge) call bfix_u(ib0, j, k)
          if (e_edge) call bfix_u(ib1+1, j, k)
        enddo
      end if
      do k=1,nz
        do i=ib0,ib1+1
          if (cx(i,j) > 0._8) then
            fu(i,k) = fu(i,k) - 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*sf(i)*rshu(i,j)
          else
            fu(i,k) = 0._8
          end if
        enddo
      enddo
      wm = 0._8                                   ! cells of row j
      do k=1,nz
        !DIR$ IVDEP
        do i=ib0,ib1
          dv = fu(i+1,k) - fu(i,k) + fvn(i,k) - fvs(i,k)
          ww = 0._8
          if (k < nz) ww = wm(i) - dv
          s = real(cu(i+1,j,k),8)*fu(i+1,k) - real(cu(i,j,k),8)*fu(i,k)&
          & + real(cv(i,j+1,k),8)*fvn(i,k) - real(cv(i,j,k),8)*fvs(i,k)&
          & + real(czt(i,j,k),8)*ww - real(czb(i,j,k),8)*wm(i)
          wm(i) = ww
          wab = act(i,j)*(dts*real(rczk(i,j,k),8)*s - cm*real(wr(i,j,k),8)*mem(i,j,k))
          q = 0._8
          if (qmode == 1) q = q0(i,j,k)
          if (qmode == 2) q = mx(i,j,k)
          rt = wab - q
          mx(i,j,k) = wab
          zs = real(rt*real(dinv(i,j,k),8), 4)
          wk_r(i,j,k) = rt ; z(i,j,k) = zs
          l1 = l1 + rt*real(zs,8)
          l2 = l2 + wab*wab*real(dinv(i,j,k),8)
        enddo
      enddo
      if (pcm_on .and. pcm_k > 0) then            ! 'modes': the row's rc = Phi^T rt (pcm_post follows)
        do m=1,pcm_k
          do k=1,nz
            do i=ib0,ib1
              pcm_rc(i-ib0+1,j-jb0+1,m) = pcm_rc(i-ib0+1,j-jb0+1,m) + real(pcm_phi4(i,j,k,m),8)*wk_r(i,j,k)
            enddo
          enddo
        enddo
      end if
      if (redu_on) then                           ! imex_redu: the row's column partials (k ascending)
        do i=ib0,ib1
          rd_c(i,j,1) = 0._8 ; rd_c(i,j,2) = 0._8
        enddo
        do k=1,nz
          !DIR$ NOVECTOR
          do i=ib0,ib1
            rd_c(i,j,1) = rd_c(i,j,1) + wk_r(i,j,k)*real(z(i,j,k),8)
            rd_c(i,j,2) = rd_c(i,j,2) + mx(i,j,k)*mx(i,j,k)*real(dinv(i,j,k),8)
          enddo
        enddo
      end if
      fvs = fvn
    enddo
    loc(1) = l1 ; loc(2) = l2
  contains
    subroutine vrow(jf, f)
      ! projected transports at the v-faces of face row jf (cells jf-1 and jf)
      integer(kind=4), intent(in) :: jf
      real(kind=8), intent(out) :: f(ib0:ib1,nz)
      integer(kind=4) :: ii, kk
      real(kind=8) :: dd, vbv
      sf(ib0:ib1) = 0._8
      do kk=1,nz
        do ii=ib0,ib1
          f(ii,kk) = 0.5_8*(Hz(ii,jf,kk)+Hz(ii,jf-1,kk))*dm_v(ii,jf)&
          &*( w(1)*va(ii,jf,kk) + w(2)*vb(ii,jf,kk) + w(3)*vc(ii,jf,kk) )
        enddo
        if (mom) then
          do ii=ib0,ib1
            f(ii,kk) = f(ii,kk) + wmo*dm_v(ii,jf)*vm(ii,jf,kk)
          enddo
        end if
        do ii=ib0,ib1
          sf(ii) = sf(ii) + f(ii,kk)
        enddo
      enddo
      if (bfx .and. ((s_edge .and. jf == jb0) .or. (n_edge .and. jf == jb1+1))) then
        do kk=1,nz
          if (imex_obc_modal) then                ! ('modal': the explicit value obm_explicit)
            do ii=ib0,ib1
              vbv = obm_face_val(ii, jf, kk, 2, va(ii,jf,kk))
              dd = wmo*dm_v(ii,jf)*( 0.5_8*(Hz(ii,jf,kk)+Hz(ii,jf-1,kk))*vbv - vm(ii,jf,kk) )
              f(ii,kk) = f(ii,kk) + dd ; sf(ii) = sf(ii) + dd
            enddo
            cycle
          end if
          do ii=ib0,ib1
            dd = wmo*dm_v(ii,jf)*( 0.5_8*(Hz(ii,jf,kk)+Hz(ii,jf-1,kk))*va(ii,jf,kk) - vm(ii,jf,kk) )
            f(ii,kk) = f(ii,kk) + dd ; sf(ii) = sf(ii) + dd
          enddo
        enddo
      end if
      do kk=1,nz
        do ii=ib0,ib1
          if (cy(ii,jf) > 0._8) then
            f(ii,kk) = f(ii,kk) - 0.5_8*(Hz(ii,jf,kk)+Hz(ii,jf-1,kk))*sf(ii)*rshv(ii,jf)
          else
            f(ii,kk) = 0._8
          end if
        enddo
      enddo
    end subroutine vrow
    subroutine bfix_u(ii, jj, kk)
      ! ('modal': the face's explicit value obm_explicit instead of u*)
      integer(kind=4), intent(in) :: ii, jj, kk
      real(kind=8) :: dd
      if (imex_obc_modal) then
        dd = wmo*dn_u(ii,jj)*( 0.5_8*(Hz(ii,jj,kk)+Hz(ii-1,jj,kk))*obm_face_val(ii, jj, kk, 1, ua(ii,jj,kk))&
        &  - um(ii,jj,kk) )
      else
        dd = wmo*dn_u(ii,jj)*( 0.5_8*(Hz(ii,jj,kk)+Hz(ii-1,jj,kk))*ua(ii,jj,kk) - um(ii,jj,kk) )
      end if
      fu(ii,kk) = fu(ii,kk) + dd ; sf(ii) = sf(ii) + dd
    end subroutine bfix_u
  end subroutine imex_sf_rhs4

  !----------------------------------------------------------------------
  subroutine imex_sf_fin4(stage, tdt, alpha, pend, x, p, rczk, czt, czb, cu, cv, mx)
    ! imex_stage_fused = 1, storage kind 4: the end of the stage solve and the correction in one
    ! row-by-row sweep (replaces the last x update, the W M x store and the x exchange of
    ! imex_pcgf4, the copies wk_dp, dps, dpw and imex_correct_fused). Per row: the pending
    ! x += alpha p on the interior and on the halo ring without corners where the ring is a
    ! neighbour's interior (not at a non-periodic domain edge, where x stays 0): p's ring is the
    ! neighbour's p and the sweeps (imex_pf_op4 with ring) update x's ring as the neighbour
    ! updates its interior, so x's halo needs no exchange; mx := mx - rt (W M x of this solve);
    ! dps := x (predictor) or dpw := dps + x (corrector) on the interior; D^T x (zc = rczk x,
    ! dbar) and the correction at the row's u-faces and south v-faces as imex_correct_fused,
    ! with the solver's coefficient set (rczk, czt, czb, cu, cv) and the current Hz, rshu, rshv.
    !DIR$ ATTRIBUTES NOINLINE :: imex_sf_fin4
    use param, only: lm, mm, nz
    use grid, only: dm_u, dn_v
    use grid, only: umask, vmask
    use ocean_vars, only: u, v, hz
    use scalars, only: nnew
    implicit none
    integer(kind=4), intent(in) :: stage
    real(kind=8), intent(in) :: tdt, alpha
    logical, intent(in) :: pend
    real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: x, mx
    real(4), dimension(GLOBAL_2D_ARRAY,nz), intent(in) :: p, rczk, czt, czb, cu, cv
    real(kind=8), allocatable, save :: zr(:,:,:), db(:,:,:), g(:,:), sg(:)
    integer(kind=4), save :: na0 = 0, na1 = -1
    integer(kind=4) :: i, j, k, ia, ib, iu0, jv0, s0, s1, st, ir0, ir1
    real(kind=8) :: du, hf, fm
    logical :: pred
    logical :: skc               ! (SL_OPF, sl_hk2 part 10) pass 0 of imex_corr_bt = 3: no correction (zr, db, faces)
    pred = (stage == 1)
    skc = hk_p0 .and. fd_p0 .and. .not. pred
    ia = ib0 - 1 ; ib = ib1 + 1
    if (.not. allocated(zr) .or. na0 /= ia .or. na1 /= ib) then
      if (allocated(zr)) deallocate(zr, db, g, sg)
      allocate( zr(ia:ib,nz,2), db(ia:ib,nz,2), g(ia:ib,nz), sg(ia:ib) )
      na0 = ia ; na1 = ib
    end if
    ir0 = ia ; ir1 = ib                           ! x's ring columns updated (not at a domain edge)
    if (w_edge) ir0 = ib0
    if (e_edge) ir1 = ib1
    iu0 = ib0 ; jv0 = jb0
    if (w_edge) iu0 = ib0+1
    if (s_edge) jv0 = jb0+1
    s0 = 1 ; s1 = 2
    call col_row(jb0-1, s0)
    do j=jb0,jb1
      call col_row(j, s1)
      if (skc) cycle                              ! (SL_OPF) pass 0: x, mx, dpw only
      sg = 0._8                                   ! u-faces of row j
      do k=1,nz
        do i=iu0,ib1
          g(i,k) = real(cu(i,j,k),8)*(zr(i-1,k,s1) - zr(i,k,s1)) + db(i-1,k,s1) - db(i,k,s1)
          sg(i) = sg(i) + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*g(i,k)
        enddo
      enddo
      do i=iu0,ib1
        sg(i) = sg(i)*rshu(i,j)
      enddo
      do k=1,nz
        do i=iu0,ib1
          fm = merge(1._8, 0._8, cxo(i,j) > 0._8)
          du = -tdt*fm*(g(i,k) - sg(i))/dm_u(i,j)
          du = du*umask(i,j)
          if (pred) then
            u(i,j,k,nnew) = u(i,j,k,nnew) + du
          else
            hf = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))
            u(i,j,k,nnew) = u(i,j,k,nnew) + hf*du
          end if
          if (abs(du) > st_du(stage)) then
            st_du(stage) = abs(du) ; st_duloc(:,stage) = [i, j, k]
          end if
        enddo
      enddo
      if (j >= jv0) then                          ! v-faces of row j (rows j-1, j)
        sg = 0._8
        do k=1,nz
          do i=ib0,ib1
            g(i,k) = real(cv(i,j,k),8)*(zr(i,k,s0) - zr(i,k,s1)) + db(i,k,s0) - db(i,k,s1)
            sg(i) = sg(i) + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*g(i,k)
          enddo
        enddo
        do i=ib0,ib1
          sg(i) = sg(i)*rshv(i,j)
        enddo
        do k=1,nz
          do i=ib0,ib1
            fm = merge(1._8, 0._8, cyo(i,j) > 0._8)
            du = -tdt*fm*(g(i,k) - sg(i))/dn_v(i,j)
            du = du*vmask(i,j)
            if (pred) then
              v(i,j,k,nnew) = v(i,j,k,nnew) + du
            else
              hf = 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
              v(i,j,k,nnew) = v(i,j,k,nnew) + hf*du
            end if
            if (abs(du) > st_du(stage)) then
              st_du(stage) = abs(du) ; st_duloc(:,stage) = [i, j, k]
            end if
          enddo
        enddo
      end if
      st = s0 ; s0 = s1 ; s1 = st
    enddo
    if (pend .and. .not. n_edge) then             ! x's north ring row
      do k=1,nz
        !DIR$ IVDEP
        do i=ib0,ib1
          x(i,jb1+1,k) = x(i,jb1+1,k) + alpha*real(p(i,jb1+1,k),8)
        enddo
      enddo
    end if
  contains
    subroutine col_row(jr, rs)
      integer(kind=4), intent(in) :: jr, rs
      integer(kind=4) :: ii, kk
      do kk=1,nz
        if (pend) then
          if (jr >= jb0) then
            !DIR$ IVDEP
            do ii=ir0,ir1
              x(ii,jr,kk) = x(ii,jr,kk) + alpha*real(p(ii,jr,kk),8)
            enddo
          else if (.not. s_edge) then
            !DIR$ IVDEP
            do ii=ib0,ib1
              x(ii,jr,kk) = x(ii,jr,kk) + alpha*real(p(ii,jr,kk),8)
            enddo
          end if
        end if
        if (jr >= jb0) then
          if (pred) then
            !DIR$ IVDEP
            do ii=ib0,ib1
              mx(ii,jr,kk) = mx(ii,jr,kk) - wk_r(ii,jr,kk)
              dps(ii,jr,kk) = x(ii,jr,kk)
            enddo
          else
            !DIR$ IVDEP
            do ii=ib0,ib1
              mx(ii,jr,kk) = mx(ii,jr,kk) - wk_r(ii,jr,kk)
              dpw(ii,jr,kk) = dps(ii,jr,kk) + x(ii,jr,kk)
            enddo
          end if
        end if
        if (skc) cycle                            ! (SL_OPF) pass 0: no zr, db (only the correction reads them)
        !DIR$ IVDEP
        do ii=ia,ib
          zr(ii,kk,rs) = real(rczk(ii,jr,kk),8)*x(ii,jr,kk)
        enddo
      enddo
      if (skc) return
      !DIR$ IVDEP
      do ii=ia,ib
        db(ii,nz,rs) = 0._8 ; sg(ii) = 0._8
      enddo
      do kk=nz-1,1,-1
        !DIR$ IVDEP
        do ii=ia,ib
          sg(ii) = sg(ii) + real(czt(ii,jr,kk),8)*zr(ii,kk,rs) - real(czb(ii,jr,kk+1),8)*zr(ii,kk+1,rs)
          db(ii,kk,rs) = -sg(ii)
        enddo
      enddo
    end subroutine col_row
  end subroutine imex_sf_fin4

  !----------------------------------------------------------------------
  subroutine imex_rh_line(stage, iters, warm, rho0, bnorm)
    ! imex_verbose >= 2: one IMEX_RH line per stage solve (rank 0): step, stage, iterations,
    ! the start residual and the residual after each iteration, all relative to the right-hand
    ! side, sqrt(<r,z>/<b,z_b>) in the norm of the stopping test (warm start: rho0 = <r0,z0> and
    ! bnorm = <b,D^-1 b>; cold start: the start residual is 1). The last value is the IMEX_SOLVE
    ! resid. The scalars come from the solve's own reductions (rh_res): no extra communication.
    !DIR$ ATTRIBUTES NOINLINE :: imex_rh_line
    use param, only: mynode
    use scalars, only: iic
    implicit none
    integer(kind=4), intent(in) :: stage, iters
    logical, intent(in) :: warm
    real(kind=8), intent(in) :: rho0, bnorm
    real(kind=8) :: r0
    integer(kind=4) :: it
    if (mynode /= 0) return
    r0 = 1._8
    if (warm) r0 = sqrt(rho0/max(bnorm,1.e-300_8))
    write(*,'(1x,A,I7,I2,I4,*(ES10.3))') 'IMEX_RH', iic, stage, iters, r0,&
    &  (r0*sqrt(abs(rh_res(it))/max(rho0,1.e-300_8)), it=1,min(iters,rh_n))
  end subroutine imex_rh_line

  !----------------------------------------------------------------------
  subroutine imex_solve_line(stage, iters, resid, tw)
    ! imex_verbose >= 1: one IMEX_SOLVE line per stage solve (rank 0):
    ! iterations, relative preconditioned residual, wall time of the whole
    ! solve tw (warm start included) [ms], this solve's operator and
    ! preconditioner applications (count, ms each) and column-block build [ms].
    !DIR$ ATTRIBUTES NOINLINE :: imex_solve_line
    use param, only: mynode
    use scalars, only: iic
    implicit none
    integer(kind=4), intent(in) :: stage, iters
    real(kind=8), intent(in) :: resid, tw
    real(kind=8) :: no, np, lmn, lmx
    no = op_napply - sv_t(2) ; np = pc_napply - sv_t(4)
    if (mynode == 0) write(*,'(1x,A,I6,I2,A,I5,A,ES10.2,A,F9.2,A,I5,F8.3,A,I5,F8.3,A,F9.2)') 'IMEX_SOLVE',&
    &iic, stage, ' its', iters, ' resid', resid, ' t_solve[ms]', 1.e3_8*tw, ' op n,ms', nint(no),&
    &1.e3_8*(op_tapply-sv_t(1))/max(no,1._8), ' pc n,ms', nint(np),&
    &1.e3_8*((pc_tapply-sv_t(3)) - (cb_tbuild-sv_t(5)))/max(np,1._8),&
    &' col build[ms]', 1.e3_8*(cb_tbuild-sv_t(5))
    ! the IMEX_COND line (rank 0, after a solve of imex_pcgf4): the extreme eigenvalues of the solve's
    ! Lanczos tridiagonal (from its alpha, beta: no communication), estimates of those of the preconditioned
    ! operator, and their ratio, the condition number estimate
    if (mynode == 0 .and. cn_m > 0) then
      call cn_ext(lmn, lmx)
      write(*,'(1x,A,I6,I2,A,I5,A,2ES11.3,A,ES11.3)') 'IMEX_COND', iic, stage, ' m', cn_m, ' lambda min, max',&
      &  lmn, lmx, ' kappa', lmx/max(lmn, 1.e-300_8)
    end if
    cn_m = 0
  contains
    subroutine cn_ext(emin, emax)
      ! T(k,k) = 1/al(k) + be(k-1)/al(k-1), T(k,k+1) = sqrt(be(k))/al(k); extremes by Sturm bisection
      real(kind=8), intent(out) :: emin, emax
      real(kind=8) :: d(cn_nmax), e(cn_nmax), lo, hi, a, b, xm, r
      integer(kind=4) :: k, it, m
      m = cn_m
      do k=1,m
        d(k) = 1._8/cn_al(k)
        if (k > 1) d(k) = d(k) + cn_be(k-1)/cn_al(k-1)
        e(k) = 0._8
        if (k < m) e(k) = sqrt(max(cn_be(k), 0._8))/cn_al(k)
      enddo
      lo = huge(1._8) ; hi = -huge(1._8)
      do k=1,m
        r = abs(e(k))
        if (k > 1) r = r + abs(e(k-1))
        lo = min(lo, d(k) - r) ; hi = max(hi, d(k) + r)
      enddo
      a = lo ; b = hi
      do it=1,100
        xm = 0.5_8*(a + b)
        if (nbelow(xm) >= 1) then
          b = xm
        else
          a = xm
        end if
      enddo
      emin = b
      a = lo ; b = hi
      do it=1,100
        xm = 0.5_8*(a + b)
        if (nbelow(xm) >= m) then
          b = xm
        else
          a = xm
        end if
      enddo
      emax = b
    end subroutine cn_ext
    integer(kind=4) function nbelow(x) result(nb)
      ! the number of eigenvalues of T below x (the negative pivots of T - x I)
      real(kind=8), intent(in) :: x
      real(kind=8) :: q, d1, e1
      integer(kind=4) :: k
      nb = 0
      q = 0._8
      do k=1,cn_m
        d1 = 1._8/cn_al(k)
        if (k > 1) d1 = d1 + cn_be(k-1)/cn_al(k-1)
        if (k == 1) then
          q = d1 - x
        else
          e1 = cn_be(k-1)/cn_al(k-1)**2               ! T(k-1,k)^2
          if (q == 0._8) q = tiny(1._8)
          q = d1 - x - e1/q
        end if
        if (q < 0._8) nb = nb + 1
      enddo
    end function nbelow
  end subroutine imex_solve_line

  !----------------------------------------------------------------------
  subroutine imex_selftest_dw(tag, rel)
    ! imex_selftest = 1: D against -w_true (sigma-consistent route, cell
    ! average) for the projected transport Hz_u dn_u G x1 of the manufactured
    ! x1, on the current coefficients (ad_*): relL2 (returned in rel), the
    ! error share and cell count per class, and the 10 largest |D + w|
    ! cells with their neighbourhood. Classes, in this order: (a) within 2
    ! cells of an open (physical) edge, (b) within 2 cells of land, (e)
    ! n2c < 1e-6 s-2, (c) the model's Wi nonzero at an interface of the
    ! cell, (d) the rest. D_h, D_v: the c2 operator's horizontal and
    ! vertical flux parts (from ad_cu, ad_cv, ad_cz).
    !DIR$ ATTRIBUTES NOINLINE :: imex_selftest_dw
    use param, only: lm, mm, nz, llm, mmm, isw_corn, jsw_corn, mynode, ocean_grid_comm
    use grid, only: pm, pn, dn_u, dm_u, dn_v, dm_v, h
    use grid, only: rmask, umask, vmask
    use ocean_vars, only: hz, we, wi
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_allgather, mpi_comm_size, mpi_double_precision,&
    &                  mpi_sum
    implicit none
    character(len=*), intent(in) :: tag
    real(kind=8), intent(out) :: rel
    integer(kind=4), parameter :: nf = 23, ntop = 10
    real(kind=8), parameter :: pi = 3.14159265358979323846_8
    real(kind=8), allocatable, dimension(:,:,:) :: xa, xb
    real(kind=8), allocatable :: allr(:,:,:)
    real(kind=8) :: top(nf,ntop), loc(15), glob(15), wb, wbm, e, w, wv, wvm, dh, dv, ww, rm(4), fm(4)
    real(kind=8) :: best(nf,ntop)
    integer(kind=4) :: i, j, k, ig, jg, ierr, np, cls, dist, n, m, ii, jj, kk
    logical :: coast
    character(len=1), parameter :: cname(5) = ['a', 'b', 'e', 'c', 'd']

    allocate( xa(GLOBAL_2D_ARRAY,nz), xb(GLOBAL_2D_ARRAY,nz) ) ; xa = 0._8 ; xb = 0._8
    do k=1,nz
      do j=jb0,jb1
        jg = jsw_corn + j
        do i=ib0,ib1
          ig = isw_corn + i
          xa(i,j,k) = act(i,j)*cos(pi*k/nz)*sin(2._8*pi*ig/llm)*sin(2._8*pi*jg/mmm)
        enddo
      enddo
    enddo
    call imex_project(xa)
    call exchange_xxx(xa)
    call imex_grad(xa, wk_gx, wk_gy)
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          wk_fu(i,j,k) = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)*wk_gx(i,j,k)
        enddo
      enddo
      do j=jb0,jb1+1
        do i=ib0,ib1
          wk_fv(i,j,k) = 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*dm_v(i,j)*wk_gy(i,j,k)
        enddo
      enddo
    enddo
    call dw_project(wk_fu, wk_fv)
    call imex_adj_core(wk_fu, wk_fv, xb)
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          wk_gx(i,j,k) = dm_u(i,j)*wk_fu(i,j,k)
        enddo
      enddo
      do j=jb0,jb1+1
        do i=ib0,ib1
          wk_gy(i,j,k) = dn_v(i,j)*wk_fv(i,j,k)
        enddo
      enddo
    enddo
    call imex_gradT(wk_gx, wk_gy, wk_div)
    loc = 0._8 ; top = 0._8
    do j=jb0,jb1
      do i=ib0,ib1
        if (act(i,j) <= 0._8) cycle
        dist = 99
        if (w_edge) dist = min(dist, i-ib0)
        if (e_edge) dist = min(dist, ib1-i)
        if (s_edge) dist = min(dist, j-jb0)
        if (n_edge) dist = min(dist, jb1-j)
        coast = .false.
        do jj=max(j-2,jb0-2),min(j+2,jb1+2)
          do ii=max(i-2,ib0-2),min(i+2,ib1+2)
            if (rmask(ii,jj) <= 0._8) coast = .true.
          enddo
        enddo
        wb = 0._8 ; wv = 0._8
        do k=1,nz
          wbm = wb ; wvm = wv
          if (k < nz) then
            wb = wb + pm(i,j)*pn(i,j)*wk_div(i,j,k)
            wv = wvm - ( wk_fu(i+1,j,k)-wk_fu(i,j,k) + wk_fv(i,j+1,k)-wk_fv(i,j,k) )
          else
            wb = 0._8 ; wv = 0._8
          end if
          w = -0.5_8*(wb+wbm)                   ! -(D target)
          w = ad_n2t(i,j,k)*w                   ! 'eta': D_b against -N2 w_true
          e = xb(i,j,k) - w
          ww = darea(i,j)*Hz(i,j,k)
          if (dist <= 2) then
            cls = 1
          else if (coast) then
            cls = 2
          else if (ad_n2t(i,j,k) < 1.e-6_8) then
            cls = 3
          else if (abs(Wi(i,j,k)) > 0._8 .or. abs(Wi(i,j,k-1)) > 0._8) then
            cls = 4
          else
            cls = 5
          end if
          loc(1) = loc(1) + ww*e*e ; loc(2) = loc(2) + ww*w*w
          loc(2+cls) = loc(2+cls) + ww*e*e ; loc(7+cls) = loc(7+cls) + 1._8
          if (ad_n2t(i,j,k) <= 1.0001_8*imex_n2_reg) then   ! N2 floor
            loc(13) = loc(13) + ww*e*e
          else
            loc(14) = loc(14) + ww*e*e ; loc(15) = loc(15) + ww*w*w
          end if
          if (abs(e) > top(1,ntop)) then           ! insert into the local top list
            dh = -ad_en2(i,j,k)*( ad_cu(i+1,j,k)*wk_fu(i+1,j,k) - ad_cu(i,j,k)*wk_fu(i,j,k)&
            &  + ad_cv(i,j+1,k)*wk_fv(i,j+1,k) - ad_cv(i,j,k)*wk_fv(i,j,k) )
            dv = -ad_en2(i,j,k)*( ad_czt(i,j,k)*wv - ad_czb(i,j,k)*wvm )
            rm = 1._8 ; fm = 1._8
            rm = [rmask(i-1,j), rmask(i+1,j), rmask(i,j-1), rmask(i,j+1)]
            fm = [umask(i,j), umask(i+1,j), vmask(i,j), vmask(i,j+1)]
            n = ntop
            do while (n > 1)
              if (abs(e) <= top(1,n-1)) exit
              top(:,n) = top(:,n-1) ; n = n - 1
            enddo
            top(:,n) = [abs(e), dble(isw_corn+i), dble(jsw_corn+j), dble(k), h(i,j), rm, dble(dist), fm,&
            &          w, xb(i,j,k), dh, dv, ad_n2t(i,j,k), We(i,j,k), Wi(i,j,k), Wi(i,j,k-1), dble(cls)]
          end if
        enddo
      enddo
    enddo
    call mpi_allreduce(loc, glob, 15, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    rel = sqrt(glob(1)/max(glob(2),1.e-300_8))
    call mpi_comm_size(ocean_grid_comm, np, ierr)
    allocate( allr(nf,ntop,np) )
    call mpi_allgather(top, nf*ntop, mpi_double_precision, allr, nf*ntop, mpi_double_precision,&
    &                  ocean_grid_comm, ierr)
    if (mynode == 0) then
      best = 0._8
      do m=1,np
        do kk=1,ntop
          if (allr(1,kk,m) <= best(1,ntop)) cycle
          n = ntop
          do while (n > 1)
            if (allr(1,kk,m) <= best(1,n-1)) exit
            best(:,n) = best(:,n-1) ; n = n - 1
          enddo
          best(:,n) = allr(:,kk,m)
        enddo
      enddo
      write(*,'(1x,A,A,A,ES11.3,A,F8.4,A,ES11.3)') 'IMEX_SELFTEST_DW [', trim(tag), '] relL2 D vs -w_true =', rel,&
      &'  share of err^2 at the N2 floor', glob(13)/max(glob(1),1.e-300_8),&
      &'  relL2 without floor cells', sqrt(glob(14)/max(glob(15),1.e-300_8))
      do cls=1,5
        write(*,'(1x,A,A,A,A,A,F8.4,A,I9)') 'IMEX_SELFTEST_DW [', trim(tag), '] class ', cname(cls),&
        &': share of err^2', glob(2+cls)/max(glob(1),1.e-300_8), '  cells', nint(glob(7+cls))
      enddo
      write(*,'(1x,A)') 'IMEX_SELFTEST_DW top: |e| i j k h rmask(W,E,S,N) obc_dist umask(W,E) vmask(S,N)'&
      &//' w D D_h D_v n2c We(k) Wi(k) Wi(k-1) class'
      do n=1,ntop
        write(*,'(1x,A,ES10.3,3I5,F8.1,4F3.0,I4,4F3.0,8ES11.3,1x,A)') 'IMEX_SELFTEST_DW top', best(1,n),&
        &nint(best(2:4,n)), best(5,n), best(6:9,n), nint(best(10,n)), best(11:14,n), best(15:22,n),&
        &cname(max(1,min(5,nint(best(23,n)))))
      enddo
    end if
    deallocate(xa, xb, allr)
  contains
    subroutine dw_project(qu, qv)
      ! remove the Hz_u-weighted column mean of the face transports
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: qu, qv
      real(kind=8), dimension(GLOBAL_2D_ARRAY) :: sq
      integer(kind=4) :: i, j, k
      sq = 0._8
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1+1
            sq(i,j) = sq(i,j) + qu(i,j,k)
          enddo
        enddo
      enddo
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1+1
            qu(i,j,k) = qu(i,j,k) - 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*sq(i,j)*rshu(i,j)
          enddo
        enddo
      enddo
      sq = 0._8
      do k=1,nz
        do j=jb0,jb1+1
          do i=ib0,ib1
            sq(i,j) = sq(i,j) + qv(i,j,k)
          enddo
        enddo
      enddo
      do k=1,nz
        do j=jb0,jb1+1
          do i=ib0,ib1
            qv(i,j,k) = qv(i,j,k) - 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*sq(i,j)*rshv(i,j)
          enddo
        enddo
      enddo
    end subroutine dw_project
  end subroutine imex_selftest_dw

  !----------------------------------------------------------------------
  subroutine imex_selftest_dw_linb
    ! imex_selftest = 1: imex_selftest_dw with the background buoyancy
    ! replaced by bb = N0^2 z_r (N0^2 = 1e-5 s-2, all cells incl. halos and
    ! physical ghosts): D = -w_true is then an identity of a correct
    ! operator (flat isopycnals, uniform N2), at every face incl. open edges
    ! and coasts. The model's coefficients are restored afterwards.
    !DIR$ ATTRIBUTES NOINLINE :: imex_selftest_dw_linb
    use ocean_vars, only: z_r, hz
    use grid, only: pm, pn
    use param, only: nz
    implicit none
    real(kind=8), parameter :: n0sq = 1.e-5_8
    real(kind=8) :: rel
    integer(kind=4) :: i, j, k, kp, km
    ad_bb = n0sq*z_r
    do j=jb0-1,jb1+1
      do i=ib0-1,ib1+1
        do k=1,nz
          kp = min(k+1,nz) ; km = max(k-1,1)
          ad_n2c(i,j,k) = max(dza(i,j,k)*(ad_bb(i,j,kp)-ad_bb(i,j,km)), imex_n2_min)
          ad_en2(i,j,k) = ad_act(i,j)*pm(i,j)*pn(i,j)/(Hz(i,j,k)*ad_n2c(i,j,k))
        enddo
      enddo
    enddo
    ad_n2k = ad_n2c ; ad_n2t = ad_n2c
    call imex_eta_setup(1)
    call imex_bcoef(ad_bb, ad_cu, ad_cv, ad_cz)
    call imex_cz_split(.false.)
    call imex_selftest_dw('linear b', rel)
    ! the same with second-order face and interface values (no C4
    ! curvature terms): isolates the C4 interpolation of z along s
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          ad_cu(i,j,k) = 0.5_8*(ad_bb(i,j,k)+ad_bb(i-1,j,k))
        enddo
      enddo
      do j=jb0,jb1+1
        do i=ib0,ib1
          ad_cv(i,j,k) = 0.5_8*(ad_bb(i,j,k)+ad_bb(i,j-1,k))
        enddo
      enddo
    enddo
    do j=jb0-1,jb1+1
      do i=ib0-1,ib1+1
        do k=1,nz-1
          ad_cz(i,j,k) = (Hz(i,j,k+1)*ad_bb(i,j,k) + Hz(i,j,k)*ad_bb(i,j,k+1))/(Hz(i,j,k)+Hz(i,j,k+1))
        enddo
      enddo
    enddo
    call imex_cz_split(.false.)
    call imex_selftest_dw('linear b, 2nd-order face values', rel)
    call imex_step_setup(force=.true.)
  end subroutine imex_selftest_dw_linb

  !----------------------------------------------------------------------
  subroutine imex_selftest_adj
    ! T1 in the adjoint force mode (imex_selftest = 1): on the model state
    ! after initialization,
    ! - D against -W_true (cell average of the sigma-consistent route, and
    !   of the plain divergence) for the projected transport Hz_u dn_u G x1
    !   of the manufactured x1 (flat: interpolation order);
    ! - the pair: |<D u, y>_V - <u, D^T y>_Vu| / |<D u, y>_V| for random u, y;
    ! - symmetry of M at c2 = (theta_c dt)^2 and (3 theta_c dt)^2;
    ! - the column-structure diagonal of D D^T against probing (2 nz
    !   checkerboard probes of D^T);
    ! - manufactured solve: b = M x, PCG to imex_tol_corr: iterations, error.
    use param, only: lm, mm, nz, llm, mmm, isw_corn, jsw_corn, mynode, ocean_grid_comm
    use scalars, only: dt
    use grid, only: pm, pn, dn_u, dm_u, dn_v, dm_v
    use ocean_vars, only: hz
    use roms_mpi, only: exchange_xxx
    use mpi_f08, only: mpi_allreduce, mpi_barrier, mpi_wtime, mpi_double_precision, mpi_sum, mpi_max
    implicit none
    real(kind=8), allocatable, dimension(:,:,:) :: xa, xb, ya, ua, va, ub, vb, est
    real(kind=8), parameter :: pi = 3.14159265358979323846_8
    character(len=30), parameter :: plab(3) = [character(len=30) :: ' (model coefficients)',&
    &                                          ' (y scaled by N2)',&
    &                                          ' (y x N2, random coefficients)']
    real(kind=8) :: loc(4), glob(4), c2, fac, wb, wa, wbm, wam, hu, resid, rres, t0, tsolve, erra, err
    real(kind=8) :: rel_dw
    integer(kind=4) :: i, j, k, ig, jg, ic, iters, ierr, k0, icol, i1u, j1v

    allocate( xa(GLOBAL_2D_ARRAY,nz), xb(GLOBAL_2D_ARRAY,nz), ya(GLOBAL_2D_ARRAY,nz),&
    &         ua(GLOBAL_2D_ARRAY,nz), va(GLOBAL_2D_ARRAY,nz), ub(GLOBAL_2D_ARRAY,nz),&
    &         vb(GLOBAL_2D_ARRAY,nz), est(GLOBAL_2D_ARRAY,nz) )
    xa = 0._8 ; xb = 0._8 ; ya = 0._8 ; ua = 0._8 ; va = 0._8 ; ub = 0._8 ; vb = 0._8 ; est = 0._8
    call mpi_barrier(ocean_grid_comm, ierr)
    t0 = mpi_wtime()
    call imex_step_setup(force=.true.)
    loc(1) = mpi_wtime() - t0
    call mpi_allreduce(loc(1), glob(1), 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (mynode == 0) write(*,'(/1x,A,F8.3,A)') 'IMEX_SELFTEST adjoint force mode: per-step setup =',&
    &1.e3_8*glob(1), ' ms (max over ranks)'
    i1u = ib1 ; j1v = jb1                   ! faces owned by this tile
    if (e_edge) i1u = ib1+1
    if (n_edge) j1v = jb1+1

    ! (1) D vs -W_true for the projected transport of G x1
    do k=1,nz
      do j=jb0,jb1
        jg = jsw_corn + j
        do i=ib0,ib1
          ig = isw_corn + i
          xa(i,j,k) = act(i,j)*cos(pi*k/nz)*sin(2._8*pi*ig/llm)*sin(2._8*pi*jg/mmm)
        enddo
      enddo
    enddo
    call imex_project(xa)
    call exchange_xxx(xa)
    call imex_grad(xa, wk_gx, wk_gy)
    do k=1,nz                               ! wk_f* = projected Hz_u dn_u G x1
      do j=jb0,jb1
        do i=ib0,ib1+1
          wk_fu(i,j,k) = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)*wk_gx(i,j,k)
        enddo
      enddo
      do j=jb0,jb1+1
        do i=ib0,ib1
          wk_fv(i,j,k) = 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*dm_v(i,j)*wk_gy(i,j,k)
        enddo
      enddo
    enddo
    call adj_project_t(wk_fu, wk_fv)
    call imex_adj_core(wk_fu, wk_fv, xb)
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1+1
          wk_gx(i,j,k) = dm_u(i,j)*wk_fu(i,j,k)
        enddo
      enddo
      do j=jb0,jb1+1
        do i=ib0,ib1
          wk_gy(i,j,k) = dn_v(i,j)*wk_fv(i,j,k)
        enddo
      enddo
    enddo
    call imex_gradT(wk_gx, wk_gy, wk_div)
    loc = 0._8
    do j=jb0,jb1
      do i=ib0,ib1
        wb = 0._8 ; wa = 0._8
        do k=1,nz
          wbm = wb ; wam = wa
          if (k < nz) then
            wb = wb + pm(i,j)*pn(i,j)*wk_div(i,j,k)
            wa = wa - pm(i,j)*pn(i,j)*( wk_fu(i+1,j,k)-wk_fu(i,j,k)+wk_fv(i,j+1,k)-wk_fv(i,j,k) )
          else
            wb = 0._8 ; wa = 0._8
          end if
          ! D = R/N2 = -w: compare D with -(cell average of W)
          loc(1) = loc(1) + darea(i,j)*Hz(i,j,k)*(xb(i,j,k) + 0.5_8*(wb+wbm))**2
          loc(2) = loc(2) + darea(i,j)*Hz(i,j,k)*(0.5_8*(wb+wbm))**2
          loc(3) = loc(3) + darea(i,j)*Hz(i,j,k)*(xb(i,j,k) + 0.5_8*(wa+wam))**2
          loc(4) = loc(4) + darea(i,j)*Hz(i,j,k)*(0.5_8*(wa+wam))**2
        enddo
      enddo
    enddo
    call mpi_allreduce(loc, glob, 4, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    if (mynode == 0) write(*,'(1x,A,ES11.3,A,ES11.3)') 'IMEX_SELFTEST adj D vs -W_true (cell avg), G x1:'&
    &//' relL2 sigma-consistent route =', sqrt(glob(1)/max(glob(2),1.e-300_8)),&
    &'  along-s route =', sqrt(glob(3)/max(glob(4),1.e-300_8))
    call imex_selftest_dw('model b', rel_dw)          ! classes and the largest cells
    call imex_selftest_dw_linb                        ! the identity with flat, uniform N2

    ! (2) the pair D, D^T: random faces u and cells y (set on owned points and
    ! exchanged, so that shared faces and halo cells hold the owner's values)
    do k=1,nz
      do j=jb0,jb1
        jg = jsw_corn + j
        do i=ib0,ib1+1
          ig = isw_corn + i
          ua(i,j,k) = imex_hash01(ig, jg, k, 3)
          ya(i,j,k) = imex_hash01(ig, jg, k, 5)
        enddo
      enddo
      do j=jb0,jb1+1
        jg = jsw_corn + j
        do i=ib0,ib1
          ig = isw_corn + i
          va(i,j,k) = imex_hash01(ig, jg, k, 4)
        enddo
      enddo
      do j=jb0,jb1
        do i=ib0,ib1
          ya(i,j,k) = act(i,j)*ya(i,j,k)
        enddo
      enddo
    enddo
    call exchange_xxx(ua, va, ya)
    do ic=1,3
      if (ic == 2) then                    ! y scaled by N2 (weakly stratified cells weigh 1/N2)
        do k=1,nz
          do j=jb0,jb1
            do i=ib0,ib1
              ya(i,j,k) = ya(i,j,k)*ad_n2c(i,j,k)
            enddo
          enddo
        enddo
        call exchange_xxx(ya)
      else if (ic == 3) then               ! pseudo-random O(1) coefficients, n2c = 1: the
        do k=1,nz                          ! identity is algebraic in the coefficients
          do j=jb0,jb1+1
            jg = jsw_corn + j
            do i=ib0,ib1+1
              ig = isw_corn + i
              ad_cu(i,j,k) = imex_hash01(ig, jg, k, 6) ; ad_cv(i,j,k) = imex_hash01(ig, jg, k, 7)
              ad_cz(i,j,k) = imex_hash01(ig, jg, k, 8)
              if (k == nz) ad_cz(i,j,k) = 0._8
            enddo
          enddo
        enddo
        call exchange_xxx(ad_cu, ad_cv)
        call exchange_xxx(ad_cz(:,:,1:nz))
        call imex_cz_split(.false.)
        ! independent top and bottom values of each cell
        do k=1,nz
          do j=jb0,jb1+1
            jg = jsw_corn + j
            do i=ib0,ib1+1
              ig = isw_corn + i
              if (k > 1) ad_czb(i,j,k) = imex_hash01(ig, jg, k, 9)
            enddo
          enddo
        enddo
        call exchange_xxx(ad_czb)
        ad_n2c = 1._8 ; ad_n2k = 1._8
        do k=1,nz
          do j=jb0-1,jb1+1
            do i=ib0-1,ib1+1
              ad_en2(i,j,k) = ad_act(i,j)*pm(i,j)*pn(i,j)/Hz(i,j,k)
            enddo
          enddo
        enddo
      end if
      call imex_adj_d(ua, va, xb)
      call imex_adj_dt(ya, ub, vb)
      loc = 0._8
      loc(1) = imex_vdot(xb, ya)
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,i1u
            hu = 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))
            loc(2) = loc(2) + hu*dn_u(i,j)*dm_u(i,j)*ua(i,j,k)*ub(i,j,k)
          enddo
        enddo
        do j=jb0,j1v
          do i=ib0,ib1
            hu = 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))
            loc(2) = loc(2) + hu*dn_v(i,j)*dm_v(i,j)*va(i,j,k)*vb(i,j,k)
          enddo
        enddo
      enddo
      call mpi_allreduce(loc(1:2), glob(1:2), 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      if (mynode == 0) write(*,'(1x,A,A,A,ES12.4,A,2ES14.6)') 'IMEX_SELFTEST adj pair |<Du,y>-<u,D^T y>|/|<Du,y>|',&
      &plab(ic), ' =', abs(glob(1)-glob(2))/max(abs(glob(1)),1.e-300_8), '  values', glob(1:2)
    enddo
    call imex_step_setup(force=.true.)       ! restore the coefficients

    ! (3) symmetry of M
    do ic=1,2
      fac = merge(1._8, 3._8, ic == 1)
      c2 = (imex_theta_c*fac*dt)**2
      do k=1,nz
        do j=jb0,jb1
          jg = jsw_corn + j
          do i=ib0,ib1
            ig = isw_corn + i
            xa(i,j,k) = act(i,j)*imex_hash01(ig, jg, k, 1)
            ya(i,j,k) = act(i,j)*( 0.5_8*xa(i,j,k) + imex_hash01(ig, jg, k, 2) )
          enddo
        enddo
      enddo
      call exchange_xxx(xa, ya)
      call imex_adj_apply(xa, xb, c2, loc(3))
      call imex_adj_apply(ya, est, c2, loc(4))
      loc(1:2) = [imex_vdot(xb, ya), imex_vdot(xa, est)]
      call mpi_allreduce(loc(1:2), glob(1:2), 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      if (mynode == 0) write(*,'(1x,A,F5.1,A,ES12.4,A,ES12.4)') 'IMEX_SELFTEST adj', fac, '  c2 =', c2,&
      &'  symmetry |<Mu,v>-<u,Mv>|/|<Mu,v>| =', abs(glob(1)-glob(2))/max(abs(glob(1)),1.e-300_8)
    enddo

    ! (4) diagonal of D D^T: column formula vs probing
    est = 0._8
    do icol=0,1
      do k0=1,nz
        ya = 0._8
        do j=jb0,jb1
          do i=ib0,ib1
            if (mod(isw_corn+i+jsw_corn+j, 2) == icol) ya(i,j,k0) = act(i,j)
          enddo
        enddo
        call exchange_xxx(ya)
        call imex_adj_dt(ya, ub, vb)
        do j=jb0,jb1
          do i=ib0,ib1
            if (mod(isw_corn+i+jsw_corn+j, 2) /= icol .or. act(i,j) <= 0._8) cycle
            do k=1,nz
              est(i,j,k0) = est(i,j,k0)&
              & + 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*dn_u(i,j)*dm_u(i,j)*ub(i,j,k)**2&
              & + 0.5_8*(Hz(i+1,j,k)+Hz(i,j,k))*dn_u(i+1,j)*dm_u(i+1,j)*ub(i+1,j,k)**2&
              & + 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*dn_v(i,j)*dm_v(i,j)*vb(i,j,k)**2&
              & + 0.5_8*(Hz(i,j+1,k)+Hz(i,j,k))*dn_v(i,j+1)*dm_v(i,j+1)*vb(i,j+1,k)**2
            enddo
            est(i,j,k0) = est(i,j,k0)/(Hz(i,j,k0)/(pm(i,j)*pn(i,j)))
          enddo
        enddo
      enddo
    enddo
    loc(1:2) = 0._8
    do k=1,nz
      do j=jb0,jb1
        do i=ib0,ib1
          if (act(i,j) <= 0._8) cycle
          loc(1) = max(loc(1), abs(est(i,j,k)-ad_dd(i,j,k)))
          loc(2) = max(loc(2), abs(est(i,j,k)))
        enddo
      enddo
    enddo
    call mpi_allreduce(loc(1:2), glob(1:2), 2, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    if (mynode == 0) write(*,'(1x,A,ES12.4,A,ES12.4)') 'IMEX_SELFTEST adj diag(D D^T): max|formula-probe|/max ='&
    &, glob(1)/max(glob(2),1.e-300_8), '  max =', glob(2)

    ! (5) manufactured solve
    do ic=1,2
      fac = merge(1._8, 3._8, ic == 1)
      c2 = (imex_theta_c*fac*dt)**2
      do k=1,nz
        do j=jb0,jb1
          jg = jsw_corn + j
          do i=ib0,ib1
            ig = isw_corn + i
            xa(i,j,k) = act(i,j)*cos(pi*k/nz)*sin(2._8*pi*ig/llm)*sin(2._8*pi*jg/mmm)*1.e-3_8
          enddo
        enddo
      enddo
      call exchange_xxx(xa)
      call imex_adj_apply(xa, ya, c2, loc(1))
      call mpi_barrier(ocean_grid_comm, ierr)
      t0 = mpi_wtime()
      call imex_pcg(ya, xb, c2, imex_tol_corr, imex_maxit, iters, resid, rres=rres)
      call mpi_barrier(ocean_grid_comm, ierr)
      tsolve = mpi_wtime() - t0
      if (ic == 1) t_selftest_solve = tsolve
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1
            est(i,j,k) = xb(i,j,k) - xa(i,j,k)
          enddo
        enddo
      enddo
      call exchange_xxx(est)
      call imex_adj_apply(est, ub, c2, loc(1))
      loc(2) = imex_vdot(xa, ya)
      loc(3) = maxval(abs(est(ib0:ib1,jb0:jb1,:))) ; loc(4) = maxval(abs(xa(ib0:ib1,jb0:jb1,:)))
      call mpi_allreduce(loc(1:2), glob(1:2), 2, mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
      erra = sqrt(max(glob(1),0._8)/max(glob(2),1.e-300_8))
      call mpi_allreduce(loc(3:4), glob(3:4), 2, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
      err = glob(3)/max(glob(4),1.e-300_8)
      if (mynode == 0) write(*,'(1x,A,F5.1,A,ES12.4,A,I5,A,4ES12.4,A)') 'IMEX_SELFTEST adj solve', fac,&
      &'  c2 =', c2, '  iters', iters, '  resid, ||r||/||r0||, err/max|x|, err_M/|x|_M =', resid, rres, err,&
      &erra, ''
      if (mynode == 0) write(*,'(1x,A,F9.4,A)') 'IMEX_SELFTEST adj   solve time', tsolve, ' s'
    enddo
    if (imex_obc_modal) call obm_selftest
    if (mynode == 0) write(*,*)
    deallocate(xa, xb, ya, ua, va, ub, vb, est)
  contains
    subroutine adj_project_t(qu, qv)
      ! remove the Hz_u-weighted column mean of the face transports
      real(kind=8), dimension(GLOBAL_2D_ARRAY,nz), intent(inout) :: qu, qv
      real(kind=8), dimension(GLOBAL_2D_ARRAY) :: sq
      integer(kind=4) :: i, j, k
      sq = 0._8
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1+1
            sq(i,j) = sq(i,j) + qu(i,j,k)
          enddo
        enddo
      enddo
      do k=1,nz
        do j=jb0,jb1
          do i=ib0,ib1+1
            qu(i,j,k) = qu(i,j,k) - 0.5_8*(Hz(i,j,k)+Hz(i-1,j,k))*sq(i,j)*rshu(i,j)
          enddo
        enddo
      enddo
      sq = 0._8
      do k=1,nz
        do j=jb0,jb1+1
          do i=ib0,ib1
            sq(i,j) = sq(i,j) + qv(i,j,k)
          enddo
        enddo
      enddo
      do k=1,nz
        do j=jb0,jb1+1
          do i=ib0,ib1
            qv(i,j,k) = qv(i,j,k) - 0.5_8*(Hz(i,j,k)+Hz(i,j-1,k))*sq(i,j)*rshv(i,j)
          enddo
        enddo
      enddo
    end subroutine adj_project_t
  end subroutine imex_selftest_adj


  !----------------------------------------------------------------------
  function imex_hash01(ig, jg, k, seed) result(h)
    ! Decomposition-independent pseudo-random value in [-0.5, 0.5).
    implicit none
    integer(kind=4), intent(in) :: ig, jg, k, seed
    real(kind=8) :: h, s
    s = sin(12.9898_8*ig + 78.233_8*jg + 37.719_8*k + 4.581_8*seed)*43758.5453_8
    h = s - floor(s) - 0.5_8
  end function imex_hash01

end module imex_igw
