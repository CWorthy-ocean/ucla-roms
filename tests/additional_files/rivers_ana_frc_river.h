      implicit none

      riv_vol(1)   = 5e2  ! Volume flux in m3/s
      riv_trc(1,1) = 24.0 ! Temperature in  Degrees C
      if (salinity) riv_trc(1,2) =  1.0  ! Salinity in PSU
