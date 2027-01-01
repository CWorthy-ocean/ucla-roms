module precheck

  ! A place to conduct runtime checking of inputs and settings

#include "set_global_definitions.h"
  use error_handling_mod, only: error_log
  use netcdf, only: nf90_double
  use extract_data, only:&
  &do_extract, output_period_extract, nrpf_extract
#ifdef MARBL
  use bgc_shared_vars, only: bgc_precheck,&
  &wrt_bgc_his, wrt_bgc_avg, wrt_bgc_dia_his, wrt_bgc_dia_avg,&
  &output_period_bgc_his, nrpf_bgc_his,&
  &output_period_bgc_avg, nrpf_bgc_avg,&
  &output_period_bgc_dia_his, nrpf_bgc_dia_his,&
  &output_period_bgc_dia_avg, nrpf_bgc_dia_avg
#endif
  use basic_output, only:&
  &output_period_rst, wrt_file_rst, monthly_restarts,&
  &output_period_his, nrpf_his, wrt_file_his,&
  &output_period_avg, nrpf_avg, wrt_file_avg
  use frc_output, only: wrt_frc, output_period_frc, nrpf_frc
  use random_output, only:&
  &do_random, output_period_random, nrpf_random
  use zslice_output, only:&
  &do_zslice, output_period_zslice, nrpf_zslice
  use surf_flux, only:&
  &do_sflx, output_period_sflx, nrpf_sflx
  use particles, only: floats, output_period_particles, nrpf_particles
  use sponge_tune, only:&
  &apply_sponge_tune, wrt_sponge, output_period_sponge, nrpf_sponge
  use diagnostics, only:&
  &diag_uv, diag_trc, output_period_diag, nrpf_diag
#ifdef MARBL
  use cdr_output, only:&
  &do_cdr_output, output_period_cdr, nrpf_cdr,&
  &wrt_cdr_avg, cdr_monthly_averages
#endif
  use scalars, only: period_is_whole
#ifdef MARBL
  use scalars, only: dt
  use marbl_driver, only: marbl_timestep_ratio
#endif
  use cdr_lite_output, only:&
  &do_cdr_lite_output, output_period_cdr_lite, nrpf_cdr_lite
#ifdef MARBL
  use cdr_gas_exch_output, only:&
  &do_cdr_gas_exch_output, output_period_cdr_gas, nrpf_cdr_gas
#endif
  use upscale_output, only:&
  &do_upscale, output_period_upscale, nrpf_upscale
  use param, only: use_marbl

  implicit none
  private

  character(len=8) :: module_name="precheck"

  public do_precheck

contains
!---------------------------------------------------
  subroutine do_precheck

    implicit none

    ! File-rollover frequency (nrpf * output_period) must evenly divide
    ! the restart frequency so a restart does not leave a partial file.
    call check_output_divides_rst(do_extract,&
    &output_period_extract, nrpf_extract, 'extract')
    call check_output_divides_rst(wrt_file_his,&
    &output_period_his, nrpf_his, 'his')
    call check_output_divides_rst(wrt_file_avg,&
    &output_period_avg, nrpf_avg, 'avg')
    call check_output_divides_rst(wrt_frc,&
    &output_period_frc, nrpf_frc, 'frc')
    call check_output_divides_rst(do_random,&
    &output_period_random, nrpf_random, 'random')
    call check_output_divides_rst(do_zslice,&
    &output_period_zslice, nrpf_zslice, 'zslice')
    call check_output_divides_rst(do_sflx,&
    &output_period_sflx, nrpf_sflx, 'sflx')
    call check_output_divides_rst(floats,&
    &output_period_particles, nrpf_particles, 'particles')
    call check_output_divides_rst(apply_sponge_tune .and. wrt_sponge,&
    &output_period_sponge, nrpf_sponge, 'sponge')
    call check_output_divides_rst(diag_uv.or.diag_trc,&
    &real(output_period_diag, kind=8), nrpf_diag, 'diagnostics')
#ifdef MARBL
    call check_output_divides_rst(do_cdr_output,&
    &output_period_cdr, nrpf_cdr, 'cdr')
#endif
    call check_output_divides_rst(do_cdr_lite_output,&
    &output_period_cdr_lite, nrpf_cdr_lite, 'cdrtrc')
#ifdef MARBL
    call check_output_divides_rst(do_cdr_gas_exch_output,&
    &output_period_cdr_gas, nrpf_cdr_gas, 'cdrgas')
#endif
    call check_output_divides_rst(do_upscale,&
    &output_period_upscale, nrpf_upscale, 'upscale')
#ifdef MARBL
    ! MARBL's outputs (BGC_SETTINGS is read in every build, but its outputs are
    ! off without use_marbl, like the CDR outputs)
    if (use_marbl) then
      call check_output_divides_rst(wrt_bgc_his,&
      &output_period_bgc_his, nrpf_bgc_his, 'bgc_his')
      call check_output_divides_rst(wrt_bgc_avg,&
      &output_period_bgc_avg, nrpf_bgc_avg, 'bgc_avg')
      call check_output_divides_rst(wrt_bgc_dia_his,&
      &output_period_bgc_dia_his, nrpf_bgc_dia_his, 'bgc_his_dia')
      call check_output_divides_rst(wrt_bgc_dia_avg,&
      &output_period_bgc_dia_avg, nrpf_bgc_dia_avg, 'bgc_avg_dia')
      call check_avg_ends_on_marbl_step(do_cdr_output .and. wrt_cdr_avg&
      &.and. .not. cdr_monthly_averages,&
      &output_period_cdr, 'output_period_cdr')
      call check_avg_ends_on_marbl_step(wrt_bgc_dia_avg,&
      &output_period_bgc_dia_avg, 'output_period_bgc_dia_avg')
      call bgc_precheck
    end if
#endif
    call error_log%abort_check()

  end subroutine do_precheck
!---------------------------------------------------
  subroutine check_output_divides_rst(write_enabled, rec_period,&
  &recs_per_file, label)
    ! nrpf * output_period must evenly divide output_period_rst when
    ! both restarts and this output file are enabled. Monthly restarts
    ! do not use output_period_rst.
    logical, intent(in) :: write_enabled
    real(kind=8), intent(in) :: rec_period
    integer(kind=4), intent(in) :: recs_per_file
    character(len=*), intent(in) :: label

    character(len=25) :: sr_name = "check_output_divides_rst"
    character(len=1024) :: error_info
    real(kind=8) :: newfile_freq

    if (.not. wrt_file_rst .or. monthly_restarts) return
    if (.not. write_enabled) return

    newfile_freq = real(recs_per_file, kind=8) * rec_period

    if (newfile_freq <= 0.0_8) then
      write(error_info,*) trim(label)//" frequency = ", newfile_freq,&
      &". Restart frequency = ", output_period_rst, ". The frequency of",&
      &" writing the "//trim(label)//" file must be positive and evenly",&
      &" divide the restart frequency (this prevents writing partial "//&
      &trim(label)//" files)."
      call error_log%raise_global(&
      &context=module_name//"/"//sr_name,&
      &info=error_info)
    else if (.not. period_is_whole(output_period_rst, newfile_freq)) then   ! not mod: decimal periods
      write(error_info,*) trim(label)//" frequency = ", newfile_freq,&
      &". Restart frequency = ", output_period_rst, ". The frequency of",&
      &" writing the "//trim(label)//" file must evenly divide the ",&
      &"restart frequency (this prevents writing partial "//&
      &trim(label)//" files)."
      call error_log%raise_global(&
      &context=module_name//"/"//sr_name,&
      &info=error_info)
    endif
  end subroutine check_output_divides_rst
!---------------------------------------------------
#ifdef MARBL
  subroutine check_avg_ends_on_marbl_step(avg_enabled, avg_period, label)
    ! An averaging period must be a whole multiple of the MARBL timestep
    ! ROMS uses (dt*marbl_timestep_ratio, set in marbldrv_configure_tracers
    ! before this runs). MARBL updates its fluxes and diagnostics only on
    ! MARBL steps and applies them for the whole MARBL timestep, so only a
    ! window that ends on a MARBL step averages the fluxes MARBL applied in
    ! it, and only then does a restart at a window end give bit-identical
    ! averages.
    logical, intent(in) :: avg_enabled
    real(kind=8), intent(in) :: avg_period
    character(len=*), intent(in) :: label

    character(len=28) :: sr_name = "check_avg_ends_on_marbl_step"
    character(len=1024) :: error_info
    real(kind=8) :: marbl_dt

    if (.not. avg_enabled) return

    marbl_dt = dt*marbl_timestep_ratio
    if (.not. period_is_whole(avg_period, marbl_dt)) then
      write(error_info,*) trim(label)//" = ", avg_period,&
      &" s is not a whole multiple of the MARBL timestep ROMS uses",&
      &" (marbl_timestep rounded to a multiple of dt) = ", marbl_dt,&
      &" s. An averaging window must end on a MARBL step to average",&
      &" the fluxes MARBL applied in it and to give bit-identical restarts."
      call error_log%raise_global(&
      &context=module_name//"/"//sr_name,&
      &info=error_info)
    endif
  end subroutine check_avg_ends_on_marbl_step
!---------------------------------------------------
#endif


end module precheck
