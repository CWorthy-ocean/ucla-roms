program test_vertical_remapping
  ! Remaps the columns given on standard input (test_vertical_remapping.py): per column the
  ! switch (0: as is, 1: monotone), N_src, N_tgt, H_src, t_src and H_tgt. Prints t_tgt, one column a line.
  use vertical_remapping, only: remap_src_to_grid
  implicit none
  integer(kind=4) :: monotone, n_src, n_tgt, ios
  real(kind=8), allocatable :: h_src(:), t_src(:), h_tgt(:), t_tgt(:)
  do
    read(*,*,iostat=ios) monotone, n_src, n_tgt
    if (ios /= 0) exit
    allocate(h_src(n_src), t_src(n_src), h_tgt(n_tgt), t_tgt(n_tgt))
    read(*,*) h_src
    read(*,*) t_src
    read(*,*) h_tgt
    if (monotone == 0) then
      call remap_src_to_grid(n_src, h_src, t_src, n_tgt, h_tgt, t_tgt)
    else
      call remap_src_to_grid(n_src, h_src, t_src, n_tgt, h_tgt, t_tgt, .true.)
    endif
    write(*,'(*(ES26.17E3))') t_tgt
    deallocate(h_src, t_src, h_tgt, t_tgt)
  enddo
end program test_vertical_remapping
