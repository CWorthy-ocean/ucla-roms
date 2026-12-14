module tides

#include "set_global_definitions.h"
  use namelist_open_mod, only: open_namelist_file
  use dimensions, only: inode, jnode, x_,x0,x1,y_,y0,y1
  use param, only:&
  &mynode, ieast, iwest, jnorth, jsouth, lm, mm, np_xi, np_eta
  use scalars, only: g, pi, dt, time
! For iic, ntstart, deg2rad, only:
  use roms_read_write, only:&
  &force_info, frctype, max_frc,&
  &tide_opt, frcfiles, store_string_att
  use grid, only: xr, yr
#ifdef PARALLEL_IO
  use pio_roms, only: pio_FileDesc, pio_IoSystem, pio_type, pio_open_or_abort
  use pio, only : PIO_closefile
#endif
  use error_handling_mod, only: error_log

  use open_boundary_mod, only: obc_west, obc_east, obc_south, obc_north,&
  &  obc_m2_flather, use_m2_boundary_data, ew_periodic, ns_periodic
  implicit none

  private                                              ! default variables private to module
  character(len=5) :: module_name = "tides"

  integer(kind=4) :: ntides = 0
  logical, public :: pot_tides = .false., bry_tides = .false., ana_tides = .false.
  namelist /TIDAL_FRC_SETTINGS/ ntides, pot_tides, bry_tides, ana_tides

  real(kind=8), dimension(:)    ,allocatable :: ftide
  real(kind=8), dimension(:,:,:),allocatable :: ztide_r,ztide_i
  real(kind=8), dimension(:,:,:),allocatable :: utide_r,utide_i
  real(kind=8), dimension(:,:,:),allocatable :: vtide_r,vtide_i
  real(kind=8), dimension(:,:,:),allocatable :: ptide_r,ptide_i
  real(kind=8), public,dimension(:,:),  allocatable :: ptide
  real(kind=8) :: ptide_time = -1.0d99   ! model time ptide was last computed for

  public set_tides, read_nml_tides

contains

!-----------------------------------------------------------------------
  subroutine read_nml_tides
    use, intrinsic :: iso_fortran_env, only: iostat_end

!     Read the "TIDAL_FRC_SETTINGS" section of the namelist file
    integer(kind=4) ::  namelist_unit, ios
    character(len=20) :: sr_name = "read_nml_tides"
    character(len=512) :: msg = ""
    ! Read namelist
    call open_namelist_file(namelist_unit)
    rewind(namelist_unit)

    read (unit=namelist_unit, nml=TIDAL_FRC_SETTINGS, iostat=ios, iomsg=msg)

    if (ios /= 0 .and. ios /= iostat_end) then   ! optional group: absent, the defaults apply
      call error_log%raise_global(&
      &context = module_name//'/'//sr_name,&
      &info='could not read TIDAL_FRC_SETTINGS'&
      &//' section of namelist file: '&
      &//trim(msg)&
      &)
    end if
    close(namelist_unit)

  end subroutine read_nml_tides

  subroutine init_tides  ![
    ! allocate tidal variables and read tidal data
    implicit none

    character(len=30) :: string

    if (.not.pot_tides.and..not.bry_tides) then
      return
    endif

    allocate(ftide(ntides))

    if (bry_tides) then
      allocate(ztide_r(GLOBAL_2D_ARRAY,ntides)); ztide_r = 0
      allocate(ztide_i(GLOBAL_2D_ARRAY,ntides)); ztide_i = 0
      allocate(utide_r(GLOBAL_2D_ARRAY,ntides)); utide_r = 0
      allocate(utide_i(GLOBAL_2D_ARRAY,ntides)); utide_i = 0
      allocate(vtide_r(GLOBAL_2D_ARRAY,ntides)); vtide_r = 0
      allocate(vtide_i(GLOBAL_2D_ARRAY,ntides)); vtide_i = 0
    endif

    if (pot_tides) then
      allocate(ptide_r(GLOBAL_2D_ARRAY,ntides)); ptide_r = 0
      allocate(ptide_i(GLOBAL_2D_ARRAY,ntides)); ptide_i = 0
      allocate(ptide(GLOBAL_2D_ARRAY)); ptide = 0
    endif

    if (pot_tides.or.bry_tides) then
      if (ana_tides) then
        call make_tides
      else
        call read_tides
      endif
    endif

    ! Print user options (tides.opt) to netcdf attributes
    tide_opt = ''
    write(string, '(A, I2)') '# of constituents:', ntides
    call store_string_att(tide_opt, string)

    if (ana_tides) then
      call store_string_att(tide_opt, ', analytical')
    else
      call store_string_att(tide_opt, ', real')
    endif

    if (pot_tides) call store_string_att(tide_opt, ', tidalpotential')
    if (bry_tides) call store_string_att(tide_opt,&
    &', barotropictide@boundary')

    tide_opt = trim(adjustl(tide_opt))


  end subroutine init_tides  !]
!-----------------------------------------------------------------------
  subroutine set_tides(tile, bry_phase, pot_phase)  ![
    ! computes current forcing for boundaries and surface tidal
    ! potential
    ! bry_phase (optional, units of dt): time of the boundary tidal
    ! harmonics, time + bry_phase*dt. Default 0.5 (n+1/2).
    ! pot_phase (optional, units of dt): time of the tidal potential,
    ! time + pot_phase*dt. Default 0.5 (n+1/2, where prsgrd uses it).
    ! Both calls in roms_step use n+1/2 for the split fast loop, which
    ! runs from n to n+1 with the harmonics (2D boundary conditions) held
    ! fixed; the implicit free surface passes its own times for both
    ! (implicit_fs_mod: fs_bry_phase, fs_pot_phase; see the calls there).
    ! DevinD created seperate step as can't have compute_tile_bounds
    ! and compute_auxilliary_bounds in the same subroutine as they both
    ! declare and compute. Fortan doesn't allow.

    use private_scratch, only: nsub_e, nsub_x
    implicit none

    integer(kind=4) :: tile
    real(kind=8), intent(in), optional :: bry_phase, pot_phase
    real(kind=8) :: bphase, pphase

#include "compute_tile_bounds.h"

    bphase = 0.5_8
    if (present(bry_phase)) bphase = bry_phase
    pphase = 0.5_8
    if (present(pot_phase)) pphase = pot_phase
    call set_tides_tile(istr,iend,jstr,jend,bphase,pphase)

  end subroutine set_tides  !]
!-----------------------------------------------------------------------
  subroutine set_tides_tile(istr,iend,jstr,jend,bphase,pphase)  ![

    use boundary, only:&
    &zeta_west, ubar_west, vbar_west, zeta_east,&
    &ubar_east, vbar_east, zeta_south, ubar_south, vbar_south,&
    &zeta_north, ubar_north, vbar_north

    implicit none

    ! input/outputs
    integer(kind=4),intent(in) :: istr,iend,jstr,jend
    real(kind=8),intent(in) :: bphase   ! boundary harmonics at time+bphase*dt
    real(kind=8),intent(in) :: pphase   ! tidal potential at time+pphase*dt
    ! local
    integer(kind=4) :: tile, itide, i, j
    real(kind=8) :: omT, omTp
    logical :: do_pot

#include "compute_auxiliary_bounds.h"

    if (.not.allocated(ftide)) then
      call init_tides
    endif

    ! set_tides is called twice per step with the same `time`. The boundary
    ! part must rerun (set_bry_all refreshes those arrays in between), but
    ! the potential depends only on time, so compute it once per step.
    do_pot = pot_tides .and. (time /= ptide_time)
    if (do_pot) ptide_time = time

    do itide=1,ntides

      omT  = ftide(itide)*(time+bphase*dt)   ! boundary harmonics
      omTp = ftide(itide)*(time+pphase*dt)   ! tidal potential

      if (bry_tides .and. use_m2_boundary_data) then

        if (obc_west) then
          if (WESTERN_EDGE) THEN
            i=istr-1
            if (obc_m2_flather) then
              do j=jstrR,jendR
                zeta_west(j) =zeta_west(j)&
                &+ ztide_r(i,j,itide)*cos(omT)- ztide_i(i,j,itide)*sin(omT)
              enddo
            endif
            i=istrU-1
            do j=jstrR,jendR
              ubar_west(j)=ubar_west(j)&
              &+ utide_r(i,j,itide)*cos(omT)- utide_i(i,j,itide)*sin(omT)
            enddo
            i=istr-1
            do j=jstr,jendR
              vbar_west(j)=vbar_west(j)&
              &+ vtide_r(i,j,itide)*cos(omT)- vtide_i(i,j,itide)*sin(omT)
            enddo
          endif
        endif

        if (obc_east) then
          if (EASTERN_EDGE) THEN
            i = iend+1
            if (obc_m2_flather) then
              do j=jstrR,jendR
                zeta_east(j) =zeta_east(j)&
                &+ ztide_r(i,j,itide)*cos(omT)- ztide_i(i,j,itide)*sin(omT)
              enddo
            endif
            do j=jstrR,jendR
              ubar_east(j)=ubar_east(j)&
              &+ utide_r(i,j,itide)*cos(omT)- utide_i(i,j,itide)*sin(omT)
            enddo
            do j=jstr,jendR
              vbar_east(j)=vbar_east(j)&
              &+ vtide_r(i,j,itide)*cos(omT)- vtide_i(i,j,itide)*sin(omT)
            enddo
          endif
        endif

        if (obc_south) then
          if (SOUTHERN_EDGE) THEN
            j=jstr-1
            if (obc_m2_flather) then
              do i=istrR,iendR
                zeta_south(i)=zeta_south(i)&
                &+ ztide_r(i,j,itide)*cos(omT)- ztide_i(i,j,itide)*sin(omT)
              enddo
            endif
            j=jstr-1
            do i=istr,iendR
              ubar_south(i)=ubar_south(i)&
              &+ utide_r(i,j,itide)*cos(omT)- utide_i(i,j,itide)*sin(omT)
            enddo
            j=jstrV-1
            do i=istrR,iendR
              vbar_south(i)=vbar_south(i)&
              &+ vtide_r(i,j,itide)*cos(omT)- vtide_i(i,j,itide)*sin(omT)
            enddo
          endif
        endif
        if (obc_north) then
          if (NORTHERN_EDGE) THEN
            j=jend+1
            if (obc_m2_flather) then
              do i=istrR,iendR
                zeta_north(i)=zeta_north(i)&
                &+ ztide_r(i,j,itide)*cos(omT)- ztide_i(i,j,itide)*sin(omT)
              enddo
            endif
            do i=istr,iendR
              ubar_north(i)=ubar_north(i)&
              &+ utide_r(i,j,itide)*cos(omT)- utide_i(i,j,itide)*sin(omT)
            enddo
            do i=istrR,iendR
              vbar_north(i)=vbar_north(i)&
              &+ vtide_r(i,j,itide)*cos(omT)- vtide_i(i,j,itide)*sin(omT)
            enddo
          endif
        endif
      endif  ! bry_tides

      if (do_pot) then
!-----------------------------------------------------------------------
!  Compute tidal potential (m)
!  -- > to be applied as a pressure-gradient force
!       in prsgrd
!-----------------------------------------------------------------------
        if (itide==1) then ! initialize at the first tidal component
          do j=jstrR-1,jendR
            do i=istrR-1,iendR
              ptide(i,j)=&
              &+ ptide_r(i,j,itide)*cos(omTp)- ptide_i(i,j,itide)*sin(omTp)
            enddo
          enddo
        else
          do j=jstrR-1,jendR ! DevinD does jstrR-1 not go beyond computational margin?
            do i=istrR-1,iendR
              ptide(i,j)= ptide(i,j)&
              &+ ptide_r(i,j,itide)*cos(omTp)-ptide_i(i,j,itide)*sin(omTp)
            enddo
          enddo
        endif

      endif  ! pot_tides

    enddo  !  itide=1,ntides

  end subroutine set_tides_tile  !]
!-----------------------------------------------------------------------
  subroutine read_tides  ![
    ! read tides from forcing file. Only read once at first timestep.

    use netcdf, only:&
    &nf90_global, nf90_nowrite, nf90_open, nf90_close,&
    &nf90_inq_varid, nf90_get_var, nf90_get_att, nf90_noerr
    use dimensions, only: i0, i1, j0, j1
    use roms_mpi, only: exchange_xxx
    use nc_read_write, only: ncread
    use pio_roms, only: use_pio, pio_gtype
    implicit none
    character(len=10) :: sr_name = "read_tides"
    ! local
    integer(kind=4) :: i,j
    integer(kind=4) :: ierr, var_file_indx, ncid, var_id, itide, found_rec
    integer(kind=4),dimension(3) :: start
    character(len=100) :: info
    character(len=300) :: frcstr


    found_rec = 0                                        ! set found variable flag to not found
    var_file_indx = 1                                    ! forcing file index number

    ! since tides are only read once, don't need to store netcdf vars
    ! continue searching while tides not found & still more files to check
    ! search for forcing file with tidal information
    do while ((found_rec==0).and.(var_file_indx <= max_frc))

      ierr=nf90_open(frcfiles(var_file_indx), nf90_nowrite, ncid)
      if(ierr/=0) then
        call error_log%check_netcdf_status(netcdf_status=ierr,&
        &context=module_name//"/"//sr_name,&
        &info="error opening tidal forcing file")
        var_file_indx = var_file_indx +1
        cycle
      end if
      ierr=nf90_inq_varid(ncid, 'omega', var_id)
      if(ierr/=0) then
        ierr=nf90_close(ncid) ! not the tide file
        var_file_indx = var_file_indx +1
      else
        found_rec=1 ! Set to 1 to exit do while loop
      endif
    enddo

    if (found_rec==0) then
      call error_log%raise_from_rank(&
      &context=module_name//"/"//sr_name,&
      &info="tide input data not found")
    endif
    call error_log%abort_check()
    start = 1                                                      ! netcdf start indices

#ifdef PARALLEL_IO
    ! open once for all constituents (re-opening per constituent leaked
    ! the previous PIO file handle)
    call pio_open_or_abort(frcfiles(var_file_indx), module_name//"/"//sr_name)
#endif

    do itide = 1,ntides

      ierr=nf90_inq_varid(ncid, 'omega', var_id)
      ierr=nf90_get_var(ncid,var_id,ftide(itide),(/itide/))
      if(ierr/=0) then
        call error_log%check_netcdf_status(netcdf_status=ierr,&
        &info="unable to get var 'omega' from tidal file",&
        &context=module_name//"/"//sr_name)
      end if
      call error_log%abort_check()
      start(3) = itide

      if (bry_tides) then
        pio_gtype = '2Drr'
        call ncread(ncid,'ssh_Re',ztide_r(x0:x1,y0:y1,itide),start=start)!,fname=frcfiles(var_file_indx))
        call ncread(ncid,'ssh_Im',ztide_i(x0:x1,y0:y1,itide),start=start)!,fname=frcfiles(var_file_indx))

        pio_gtype = '2Dur'
        call ncread(ncid,'u_Re',utide_r(x_:x1,y0:y1,itide),start=start)!,fname=frcfiles(var_file_indx))
        call ncread(ncid,'u_Im',utide_i(x_:x1,y0:y1,itide),start=start)!,fname=frcfiles(var_file_indx))

        pio_gtype = '2Dvr'
        call ncread(ncid,'v_Re',vtide_r(x0:x1,y_:y1,itide),start=start)!,fname=frcfiles(var_file_indx))
        call ncread(ncid,'v_Im',vtide_i(x0:x1,y_:y1,itide),start=start)!,fname=frcfiles(var_file_indx))
      endif

      if (pot_tides) then
        pio_gtype = '2Drr'
        call ncread(ncid,'pot_Re',ptide_r(x0:x1,y0:y1,itide),start=start)!,fname=frcfiles(var_file_indx))
        call ncread(ncid,'pot_Im',ptide_i(x0:x1,y0:y1,itide),start=start)!,fname=frcfiles(var_file_indx))
      endif
    end do                    ! <-- itide=1,ntides

    ! add tide info to forcing attributes - embedded in here due to tides init
    if (mynode == 0) then
      ! a missing data_source left info unset: clear it, and skip a missing attribute
      ! (as the forcing readers in roms_read_write do)
      info = ''
      ierr = nf90_get_att(ncid,nf90_global,'data_source',info)
      if (ierr == nf90_noerr .and. len_trim(info) /= 0) then
        if (index(force_info,trim(info)) == 0) then
          frctype = 'TIDES:'
          write(frcstr,'(2A)') trim(adjustl(frctype)),&
          &trim(adjustl(info))
          call store_string_att(force_info,frcstr)
        endif
      endif
    endif

    ierr=nf90_close(ncid)
    if(ierr/=0) then
      call error_log%check_netcdf_status(netcdf_status=ierr,&
      &context=module_name//"/"//sr_name,&
      &info="error closing tidal forcing file")
    end if
    call error_log%abort_check()

    if (bry_tides) then
      call exchange_xxx(ztide_r,ztide_i)!,skip=use_pio)
      call exchange_xxx(utide_r,utide_i)!,skip=use_pio)
      call exchange_xxx(vtide_r,vtide_i)!,skip=use_pio)
    endif
    if (pot_tides) then
      call exchange_xxx(ptide_r,ptide_i)!,skip=use_pio)
    endif

    if(mynode==0) write(*,'(7x,A)')'tides :: read all tides'

#ifdef PARALLEL_IO
    call PIO_closefile(pio_FileDesc)
#endif

  end subroutine read_tides  !]
!-----------------------------------------------------------------------
  subroutine make_tides  ![
    ! Construct an analytical tidal forcing

    use dimensions, only: nx, ny
    implicit none

    ! local

#include "ana_tide.h"

    if(mynode==0) write(*,*) 'tides :: constructed analytical tides'

  end subroutine make_tides  !]
!-----------------------------------------------------------------------

end module tides
