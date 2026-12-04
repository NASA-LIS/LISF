!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
module HYMAP3_vectorNativeMod
  !ag(23Nov2026) Read a GLOBAL river graph from native vector NetCDF.
  ! Global IDs are compact, 1-based indices. SWORD reach IDs may be 64-bit
  ! external identifiers and must not be mistaken for these array indices.
  ! Legacy per-processor indices are normalized with the original converter.
  use HYMAP3_vectorConnMod, only: HYMAP3_vector_check_global, &
       HYMAP3_vector_legacy_to_global
  !ag(23Nov2026) Native vector I/O uses LIS NetCDF-Fortran directly.
  ! Do not gate this module on USE_NETCDF3/4: Discover may not
  ! define those macros when compiling newly added source files.
  use netcdf
  implicit none
  private
  public :: HYMAP3_vector_load_graph, HYMAP3_vector_read_owned_real
contains
  subroutine HYMAP3_vector_load_graph(filename, nriver, next_global, outlet, &
       lon, lat, grid_area, ierr, message)
    character(*), intent(in) :: filename
    integer, intent(in) :: nriver
    integer, intent(out) :: next_global(nriver), outlet(nriver), ierr
    real, intent(out) :: lon(nriver), lat(nriver), grid_area(nriver)
    character(*), intent(out) :: message
    integer :: nc,vid,status,nproc,did
    integer, allocatable :: local_id(:),proc_id(:),next_id(:),next_proc(:), &
         delta(:),offset(:)
    real, allocatable :: fproc(:)
    status=nf90_open(trim(filename),NF90_NOWRITE,nc)
    if(status/=nf90_noerr)then
       ierr=1
       message='Open vector domain: '//trim(nf90_strerror(status))
       return
    endif
    call read_real('lon',lon)
    if(ierr/=0)goto 900
    call read_real('lat',lat)
    if(ierr/=0)goto 900
    call read_real('HYMAP_grid_area',grid_area)
    if(ierr/=0)goto 900
    if(any(grid_area<=0.).or.any(abs(lat)>90.).or.any(abs(lon)>360.))then
       ierr=2; message='Invalid vector centroid or HYMAP_grid_area';goto 900
    endif
    ierr=0
    status=nf90_inq_varid(nc,'HYMAP_next_global',vid)
    if(status==nf90_noerr)then
       status=nf90_get_var(nc,vid,next_global)
       if(status/=nf90_noerr)then
          ierr=3
          message='Read HYMAP_next_global: '//trim(nf90_strerror(status))
          goto 900
       endif
    else
       status=nf90_inq_dimid(nc,'nproc',did)
       if(status/=nf90_noerr)then
          ierr=4
          message='Legacy vectors require nproc and HYMAP_next_global ' // &
               'is absent'
          goto 900
       endif
       status=nf90_inquire_dimension(nc,did,len=nproc)
       if(status/=nf90_noerr.or.nproc<1)then
          ierr=5
          message='Invalid legacy processor dimension'
          goto 900
       endif
       allocate(local_id(nriver),proc_id(nriver),next_id(nriver), &
            next_proc(nriver), &
            delta(nproc),offset(nproc),fproc(nproc))
       call read_int('HYMAP_sindex',local_id)
       if(ierr/=0)goto 900
       call read_int('HYMAP_procID',proc_id)
       if(ierr/=0)goto 900
       call read_int('HYMAP_next',next_id)
       if(ierr/=0)goto 900
       call read_int('HYMAP_next_proc',next_proc)
       if(ierr/=0)goto 900
       call read_proc_real('HYMAP_delta',fproc)
       if(ierr/=0)goto 900
       delta=nint(fproc)
       call read_proc_real('HYMAP_offset',fproc)
       if(ierr/=0)goto 900
       offset=nint(fproc)
       call HYMAP3_vector_legacy_to_global(local_id,proc_id,next_id, &
            next_proc,delta,offset,next_global,ierr,message)
       if(ierr/=0)goto 900
    endif
    call HYMAP3_vector_check_global(next_global,ierr,message)
    if(ierr/=0)goto 900
    status=nf90_inq_varid(nc,'HYMAP_outlet',vid)
    if(status==nf90_noerr)then
       ! Use source-specific outlet flags, retaining valid 0/1 semantics.
       status=nf90_get_var(nc,vid,outlet)
       if(status/=nf90_noerr)then
          ierr=6
          message='Read HYMAP_outlet: '//trim(nf90_strerror(status))
          goto 900
       endif
    else
       where(next_global==0)
          outlet=1
       elsewhere
          outlet=0
       end where
    endif
    ierr=0;message='OK'
900 continue
    status=nf90_close(nc)
  contains
    subroutine read_real(name,data)
      character(*), intent(in) :: name
      real, intent(out) :: data(:)
      integer :: iv,is
      ierr=0
      is=nf90_inq_varid(nc,trim(name),iv)
      if(is==nf90_noerr)is=nf90_get_var(nc,iv,data)
      if(is/=nf90_noerr)then
         ierr=20
         message='Read '//trim(name)//': '//trim(nf90_strerror(is))
      endif
    end subroutine
    subroutine read_int(name,data)
      character(*), intent(in) :: name
      integer, intent(out) :: data(:)
      integer :: iv,is
      ierr=0
      is=nf90_inq_varid(nc,trim(name),iv)
      if(is==nf90_noerr)is=nf90_get_var(nc,iv,data)
      if(is/=nf90_noerr)then
         ierr=21
         message='Read '//trim(name)//': '//trim(nf90_strerror(is))
      endif
    end subroutine
    subroutine read_proc_real(name,data)
      character(*), intent(in) :: name
      real, intent(out) :: data(:)
      integer :: iv,is
      ierr=0
      is=nf90_inq_varid(nc,trim(name),iv)
      if(is==nf90_noerr)is=nf90_get_var(nc,iv,data)
      if(is/=nf90_noerr)then
         ierr=22
         message='Read '//trim(name)//': '//trim(nf90_strerror(is))
      endif
    end subroutine
  end subroutine HYMAP3_vector_load_graph

  subroutine HYMAP3_vector_read_owned_real(filename,name,global_count,gid, &
       values,ierr,message)
    !ag(23Nov2026) Preserve existing vector parameter names; select the
    ! locally owned elements in global-ID order, not in legacy proc order.
    character(*), intent(in) :: filename,name
    integer, intent(in) :: global_count,gid(:)
    real, intent(out) :: values(:,:)
    integer, intent(out) :: ierr
    character(*), intent(out) :: message
    integer :: nc,v,is,i,k,ng,nz
    real, allocatable :: global_values(:,:),global_1d(:)
    ierr=0;message='OK'
    ng=size(gid);nz=size(values,2)
    if(size(values,1)/=ng.or.any(gid<1).or.any(gid>global_count))then
       ierr=1;message='Invalid owned-vector parameter indices';return
    endif
    is=nf90_open(trim(filename),NF90_NOWRITE,nc)
    if(is/=nf90_noerr)then
       ierr=2;message=trim(nf90_strerror(is));return
    endif
    is=nf90_inq_varid(nc,trim(name),v)
    if(is==nf90_noerr)then
       !ag(23Nov2026) The source file stores ordinary parameters as 1D
       ! variables. Use a rank-1 NetCDF buffer for those variables; the
       ! native NetCDF-Fortran generic differentiates rank-1 and rank-2.
       if(nz==1)then
          allocate(global_1d(global_count))
          is=nf90_get_var(nc,v,global_1d)
          if(is==nf90_noerr)values(:,1)=global_1d(gid)
       else
          allocate(global_values(global_count,nz))
          is=nf90_get_var(nc,v,global_values)
          if(is==nf90_noerr)then
             do i=1,ng
                values(i,:)=global_values(gid(i),:)
             enddo
          endif
       endif
    endif
    if(is/=nf90_noerr)then
       ierr=3
       message='Read '//trim(name)//': '//trim(nf90_strerror(is))
    endif
    k=nf90_close(nc)
  end subroutine HYMAP3_vector_read_owned_real
end module HYMAP3_vectorNativeMod
