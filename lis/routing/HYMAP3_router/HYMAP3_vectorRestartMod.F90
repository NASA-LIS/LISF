!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
module HYMAP3_vectorRestartMod
  !ag(23Nov2026) Native vector restarts use existing HyMAP3 1D state I/O,
  ! indexed by permanent compact river IDs. Add immutable domain metadata
  ! to detect accidental restart files from another vector network.
  use HYMAP3_routingMod, only: HYMAP3_routing_struc
  use LIS_coreMod
  use LIS_logMod
  !ag(23Nov2026) Native vector I/O uses LIS NetCDF-Fortran directly.
  ! Do not gate this module on USE_NETCDF3/4: Discover may not
  ! define those macros when compiling newly added source files.
  use netcdf
  implicit none
  private
  public :: HYMAP3_vector_annotate_restart,HYMAP3_vector_verify_restart
contains
  subroutine HYMAP3_vector_annotate_restart(n,ncid)
    integer,intent(in) :: n,ncid
    integer :: dim,nriver,v_id,v_lon,v_lat,v_area,v_next,i,nfile
    if(HYMAP3_routing_struc(n)%vecflag/=1)return
    if(.not.LIS_masterproc)return
    nriver=HYMAP3_routing_struc(n)%vector_global_count
    call check(nf90_inq_dimid(ncid,'ntiles',dim),'lookup restart ntiles')
    call check(nf90_inquire_dimension(ncid,dim,len=nfile), &
         'read restart ntiles')
    if(nfile/=nriver)then
       write(LIS_logunit,*) &
            '[ERR] Native vector restart count differs from vector domain'
       call LIS_endrun()
    endif
    call check(nf90_redef(ncid),'redefine vector restart header')
    call check(nf90_def_var(ncid,'river_id',NF90_INT,(/dim/),v_id), &
         'define river ID')
    call check(nf90_def_var(ncid,'lon',NF90_FLOAT,(/dim/),v_lon), &
         'define vector lon')
    call check(nf90_def_var(ncid,'lat',NF90_FLOAT,(/dim/),v_lat), &
         'define vector lat')
    call check(nf90_def_var(ncid,'HYMAP_grid_area',NF90_FLOAT, &
         (/dim/),v_area),'define vector area')
    call check(nf90_def_var(ncid,'HYMAP_next_global',NF90_INT, &
         (/dim/),v_next),'define global next')
    call check(nf90_put_att(ncid,NF90_GLOBAL,'domain_representation', &
         'global river elements; 1-based compact IDs'), &
         'vector restart representation')
    call check(nf90_put_att(ncid,v_area,'units','m2'), &
         'vector restart area units')
    call check(nf90_put_att(ncid,v_lon,'units','degrees_east'), &
         'vector restart lon units')
    call check(nf90_put_att(ncid,v_lat,'units','degrees_north'), &
         'vector restart lat units')
    call check(nf90_enddef(ncid),'end vector restart header')
    call check(nf90_put_var(ncid,v_id,[(i,i=1,nriver)]),'write river IDs')
    call check(nf90_put_var(ncid,v_lon,HYMAP3_routing_struc(n)%vector_lon), &
         'write lon')
    call check(nf90_put_var(ncid,v_lat,HYMAP3_routing_struc(n)%vector_lat), &
         'write lat')
    call check(nf90_put_var(ncid,v_area, &
         HYMAP3_routing_struc(n)%vector_grarea_glb),'write area')
    call check(nf90_put_var(ncid,v_next, &
         HYMAP3_routing_struc(n)%vector_next_glb),'write next')
  end subroutine HYMAP3_vector_annotate_restart

  subroutine HYMAP3_vector_verify_restart(n,ncid)
    integer,intent(in) :: n,ncid
    integer :: nriver,vid,st,i
    integer, allocatable :: ids(:),down(:)
    real, allocatable :: area(:),coords(:)
    if(HYMAP3_routing_struc(n)%vecflag/=1)return
    nriver=HYMAP3_routing_struc(n)%vector_global_count
    allocate(ids(nriver),down(nriver),area(nriver),coords(nriver))
    st=nf90_inq_varid(ncid,'river_id',vid)
    if(st/=NF90_NOERR)then
       write(LIS_logunit,*) &
            '[ERR] Native vector restart missing river_id; ' // &
            'wrong domain/restart format'
       call LIS_endrun()
    endif
    call check(nf90_get_var(ncid,vid,ids),'read restart river IDs')
    if(any(ids/=[(i,i=1,nriver)]))then
       write(LIS_logunit,*) '[ERR] Native vector restart river ID mismatch'
       call LIS_endrun()
    endif
    call check(nf90_inq_varid(ncid,'HYMAP_next_global',vid), &
         'lookup restart connectivity')
    call check(nf90_get_var(ncid,vid,down),'read restart connectivity')
    if(any(down/=HYMAP3_routing_struc(n)%vector_next_glb))then
       write(LIS_logunit,*) &
            '[ERR] Native vector restart network differs from domain'
       call LIS_endrun()
    endif
    call check(nf90_inq_varid(ncid,'HYMAP_grid_area',vid), &
         'lookup restart cell area')
    call check(nf90_get_var(ncid,vid,area),'read restart cell area')
    if(any(abs(area-HYMAP3_routing_struc(n)%vector_grarea_glb)> &
         max(1.e-4,abs(HYMAP3_routing_struc(n)%vector_grarea_glb)*1.e-6)))then
       write(LIS_logunit,*) &
            '[ERR] Native vector restart cell areas differ from domain'
       call LIS_endrun()
    endif
    !ag(23Nov2026) An altered reach centroid changes its contributing
    ! LIS runoff even if connectivity and local cell area are unchanged.
    call check(nf90_inq_varid(ncid,'lon',vid),'lookup restart longitude')
    call check(nf90_get_var(ncid,vid,coords),'read restart longitude')
    if(any(abs(coords-HYMAP3_routing_struc(n)%vector_lon)>1.e-5))then
       write(LIS_logunit,*) &
            '[ERR] Native vector restart longitudes differ from domain'
       call LIS_endrun()
    endif
    call check(nf90_inq_varid(ncid,'lat',vid),'lookup restart latitude')
    call check(nf90_get_var(ncid,vid,coords),'read restart latitude')
    if(any(abs(coords-HYMAP3_routing_struc(n)%vector_lat)>1.e-5))then
       write(LIS_logunit,*) &
            '[ERR] Native vector restart latitudes differ from domain'
       call LIS_endrun()
    endif
  end subroutine HYMAP3_vector_verify_restart
  subroutine check(ierr,description)
    integer,intent(in) :: ierr
    character(*),intent(in) :: description
    if(ierr/=NF90_NOERR)then
       write(LIS_logunit,*) '[ERR] Native vector restart ', &
            trim(description),': ', &
            trim(nf90_strerror(ierr))
       call LIS_endrun()
    endif
  end subroutine check
end module HYMAP3_vectorRestartMod
