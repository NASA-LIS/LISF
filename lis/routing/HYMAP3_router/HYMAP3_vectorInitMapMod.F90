!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
module HYMAP3_vectorInitMapMod
  !ag(23Nov2026) Thin LIS adapter for the vector-centroid runoff lookup.
  ! Inputs are GLOBAL vector centroids and GLOBAL catchment MPI owners.
  ! Builds an existing HYMAP3_catchment_transfer_dec so no new forcing
  ! exchange protocol is needed. This helper does NOT activate native
  ! vector-mode routing or replace the current gridded initialization.
  use LIS_coreMod, only: LIS_rc,LIS_domain,LIS_npes,LIS_localPet, &
       LIS_ews_ind,LIS_ewe_ind,LIS_nss_ind,LIS_nse_ind
  use HYMAP3_vectorLISMapMod
  use HYMAP3_vectorAreaMapMod, only: HYMAP3_vector_area_map_dec, &
       HYMAP3_vector_allocate_area
  use HYMAP3_catchmentMapMod, only: HYMAP3_catchment_transfer_dec, &
       HYMAP3_catchment_build_transfer
  implicit none
  private
  public :: HYMAP3_vector_init_lis_map, HYMAP3_vector_init_lis_area_map
contains
  subroutine HYMAP3_vector_init_lis_map(n,vec_lon,vec_lat,owner, &
       plan,gx,gy,distance_km,ierr,message,active)
    integer, intent(in) :: n,owner(:)
    real, intent(in) :: vec_lon(:),vec_lat(:)
    type(HYMAP3_catchment_transfer_dec), intent(out) :: plan
    integer, allocatable, intent(out) :: gx(:),gy(:)
    real, allocatable, intent(out) :: distance_km(:)
    integer, intent(out) :: ierr
    character(*), intent(out) :: message
    logical, intent(in), optional :: active(:) ! LIS grid cells eligible to
                                               ! supply runoff
    integer, allocatable :: nearest(:),source(:)
    integer :: nr,ncell
    ierr=0
    message='OK'
    nr=size(owner)
    if(n<1.or.n>size(LIS_domain).or.nr<1.or. &
         size(vec_lon)/=nr.or.size(vec_lat)/=nr)then
       ierr=1
       message='Invalid nest or river-array sizes for centroid mapping'
       return
    endif
    ncell=LIS_rc%gnc(n)*LIS_rc%gnr(n)
    if(.not.allocated(LIS_domain(n)%glon).or. &
         .not.allocated(LIS_domain(n)%glat))then
       ierr=2
       message='LIS geographic grid centers are not initialized'
       return
    endif
    if(size(LIS_domain(n)%glon)/=ncell.or. &
         size(LIS_domain(n)%glat)/=ncell)then
       ierr=3
       message='LIS global grid centers have unexpected shape'
       return
    endif
    allocate(nearest(nr),source(nr),gx(nr),gy(nr),distance_km(nr))
    call HYMAP3_vector_nearest_LIS(LIS_domain(n)%glon, &
         LIS_domain(n)%glat,vec_lon,vec_lat,nearest,distance_km, &
         ierr,message,active=active)
    if(ierr/=0)return
    call HYMAP3_vector_map_LIS_owners(LIS_rc%gnc(n),LIS_rc%gnr(n), &
         nearest,LIS_ews_ind(n,:),LIS_ewe_ind(n,:), &
         LIS_nss_ind(n,:),LIS_nse_ind(n,:),gx,gy,source,ierr,message)
    if(ierr/=0)return
    call HYMAP3_catchment_build_transfer(source,owner,LIS_npes, &
         LIS_localPet,plan,ierr,message)
  end subroutine HYMAP3_vector_init_lis_map

  !ag(23Nov2026) Optional multi-LIS-cell, area-constrained vector mapping.
  ! Both the vector area_map and existing MPI transfer plan use a global
  ! EDGE identifier (one reach may have several edges/LIS grid cells).
  ! The transfer planner runs ONCE; each timestep HYMAP3_catchment_forward
  ! delivers the edge runoff rates, which HYMAP3_vector_weighted_local_rates
  ! then aggregates to locally owned reaches. Gridded mode is untouched.
  subroutine HYMAP3_vector_init_lis_area_map(n,vec_lon,vec_lat, &
       local_area_m2,lis_area_m2,owner,n_candidate,area_map,plan, &
       gx,gy,ierr,message,active,max_distance_km)
    integer, intent(in) :: n,n_candidate,owner(:)
    real, intent(in) :: vec_lon(:),vec_lat(:)
    real(kind=8), intent(in) :: local_area_m2(:),lis_area_m2(:)
    type(HYMAP3_vector_area_map_dec), intent(out) :: area_map
    type(HYMAP3_catchment_transfer_dec), intent(out) :: plan
    integer, allocatable, intent(out) :: gx(:),gy(:)
    integer, intent(out) :: ierr
    character(*), intent(out) :: message
    logical, intent(in), optional :: active(:)
    real(kind=8), intent(in), optional :: max_distance_km
    integer, allocatable :: source(:),dest(:)
    integer :: ncell,nedge
    ierr=0
    message='OK'
    if(n<1.or.n>size(LIS_domain))then
       ierr=1
       message='Invalid LIS nest for area-constrained vector mapping'
       return
    endif
    if(size(owner)/=size(vec_lon).or.size(local_area_m2)/=size(vec_lon))then
       ierr=2
       message='Invalid vector owner/local-area lengths'
       return
    endif
    ncell=LIS_rc%gnc(n)*LIS_rc%gnr(n)
    if(.not.allocated(LIS_domain(n)%glon).or. &
         .not.allocated(LIS_domain(n)%glat))then
       ierr=3
       message='LIS global grid centers not initialized'
       return
    endif
    if(size(LIS_domain(n)%glon)/=ncell.or. &
         size(LIS_domain(n)%glat)/=ncell.or.size(lis_area_m2)/=ncell)then
       ierr=4
       message='Unexpected LIS grid coordinates/area lengths'
       return
    endif
    if(present(active))then
       call HYMAP3_vector_allocate_area(LIS_domain(n)%glon, &
            LIS_domain(n)%glat,lis_area_m2,vec_lon,vec_lat, &
            local_area_m2,n_candidate,area_map,ierr,message, &
            lis_active=active,max_distance_km=max_distance_km)
    else
       call HYMAP3_vector_allocate_area(LIS_domain(n)%glon, &
            LIS_domain(n)%glat,lis_area_m2,vec_lon,vec_lat, &
            local_area_m2,n_candidate,area_map,ierr,message, &
            max_distance_km=max_distance_km)
    endif
    if(ierr/=0)return
    nedge=size(area_map%lis_id)
    allocate(gx(nedge),gy(nedge),source(nedge),dest(nedge))
    dest=owner(area_map%reach_id)
    call HYMAP3_vector_map_LIS_owners(LIS_rc%gnc(n),LIS_rc%gnr(n), &
         area_map%lis_id,LIS_ews_ind(n,:),LIS_ewe_ind(n,:), &
         LIS_nss_ind(n,:),LIS_nse_ind(n,:),gx,gy,source,ierr,message)
    if(ierr/=0)return
    call HYMAP3_catchment_build_transfer(source,dest,LIS_npes, &
         LIS_localPet,plan,ierr,message)
  end subroutine HYMAP3_vector_init_lis_area_map

end module HYMAP3_vectorInitMapMod
