module settings_record_mod
  ! The record of a run's settings that replaced the former cpp keys: the build options
  ! (make MARBL=yes, make PIO=yes) and the namelist settings that took over what a key of
  ! cppdefs.opt decided. It is one line of blank-separated key=value pairs, with each value
  ! as the namelist would write it ('nonlinear', .true., 0), so a pair can be pasted into a
  ! namelist. main.F90 fills it once the namelists are read (record_settings); ROMS prints it
  ! at start-up and writes it as the global attribute "settings" of every output file.
  ! This module only holds the line, so that the output routines can use it without
  ! depending on the modules that hold the settings.
  implicit none
  private

  character(len=:), allocatable, public :: settings_record

  public :: add_setting, add_build_option

  interface add_setting
    module procedure add_logical, add_string, add_integer
  end interface add_setting

contains

  subroutine append(pair)
    character(len=*), intent(in) :: pair
    if (.not. allocated(settings_record)) settings_record = ''
    if (len(settings_record) == 0) then
      settings_record = pair
    else
      settings_record = settings_record//' '//pair
    end if
  end subroutine append

  subroutine add_build_option(name, on)
    ! A make option, written as on the make command line: MARBL=yes
    character(len=*), intent(in) :: name
    logical, intent(in) :: on
    if (on) then
      call append(name//'=yes')
    else
      call append(name//'=no')
    end if
  end subroutine add_build_option

  subroutine add_logical(key, value)
    character(len=*), intent(in) :: key
    logical, intent(in) :: value
    if (value) then
      call append(key//'=.true.')
    else
      call append(key//'=.false.')
    end if
  end subroutine add_logical

  subroutine add_string(key, value)
    character(len=*), intent(in) :: key, value
    call append(key//"='"//trim(value)//"'")
  end subroutine add_string

  subroutine add_integer(key, value)
    character(len=*), intent(in) :: key
    integer(kind=4), intent(in) :: value
    character(len=16) :: buf
    write(buf, '(I0)') value
    call append(key//'='//trim(buf))
  end subroutine add_integer

end module settings_record_mod
