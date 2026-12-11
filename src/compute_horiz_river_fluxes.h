! River faces of the horizontal tracer fluxes: the river water enters with the
! river concentration through the faces between a masked and an unmasked cell.
! Shared by compute_horiz_tracer_fluxes.h and the split-flux schemes of
! tracer_adv_schemes_mod (called from step3d_t), so both set river faces
! identically. Overwrites FX(istr:iend+1,jstr:jend), FE(istr:iend,jstr:jend+1)
! of level k for tracer itrc.
if (river_source) then
  ! Loop over the river faces only (lists built in calc_river_flux)
  do iface=1,nriv_u
    i = riv_u_i(iface); j = riv_u_j(iface)
    if (i < istr .or. i > iend+1 .or. j < jstr .or. j > jend) cycle
    riv_depth = 0.5_8*( z_w(i-1,j,nz)-z_w(i-1,j,0)&
    &+ z_w(i  ,j,nz)-z_w(i  ,j,0) )
    iriver = nint(riv_uflx(i,j)/10)
    riv_uvel = riv_vol(iriver)*(riv_uflx(i,j)-10*iriver)/riv_depth
    FX(i,j)= riv_trc(iriver,itrc)*&
    &0.5_8*(Hz(i-1,j,k)+Hz(i,j,k))*riv_uvel
  enddo
  do iface=1,nriv_v
    i = riv_v_i(iface); j = riv_v_j(iface)
    if (i < istr .or. i > iend .or. j < jstr .or. j > jend+1) cycle
    riv_depth = 0.5_8*( z_w(i,j-1,nz)-z_w(i,j-1,0)&
    &+ z_w(i  ,j,nz)-z_w(i  ,j,0) )
    iriver = nint(riv_vflx(i,j)/10)
    riv_vvel = riv_vol(iriver)*(riv_vflx(i,j)-10*iriver)/riv_depth
    FE(i,j)= riv_trc(iriver,itrc)*&
    &0.5_8*(Hz(i,j-1,k)+Hz(i,j,k))*riv_vvel
  enddo
endif  !<-- river_source
