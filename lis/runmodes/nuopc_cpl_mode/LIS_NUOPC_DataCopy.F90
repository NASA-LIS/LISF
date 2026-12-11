!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
#define FILENAME "lis_nuopc_datacopy"
#define MODNAME "lis_nuopc_datacopy"
#include "LIS_NUOPC_Macros.h"
#include "LIS_plugins.h"

!> @file LIS_NUOPC_DataCopy.F90 LIS NUOPC Cap data copy interfaces
module LIS_NUOPC_DataCopy
!BOP
!
! !MODULE: LIS_NUOPC_DataCopy
!
! !DESCRIPTION:
!   This module contains data copy subroutines
!
! !REVISION HISTORY:
!  2017Jan06    Dan Rosen    Split from gluecode
!  2026Sep16    Cenlin He    Added NoahMP 5.0
!  2026Oct16    David Mocko  Added NoahMP 5.2
!
! !USES:
  use ESMF
  use NUOPC
  use LIS_NUOPC_Flags
  use LIS_coreMod, only: &
    LIS_rc, &
    LIS_domain
#ifdef SM_NOAH_3_3
  use noah33_lsmMod
#endif
#ifdef SM_NOAHMP_3_6
  use NoahMP36_lsmMod
#endif
#ifdef SM_NOAHMP_4_0_1
  use NoahMP401_lsmMod
#endif
#ifdef SM_NOAHMP_5_0
  use NoahMP50_lsmMod
#endif
#ifdef SM_NOAHMP_5_2
  use noahmp52_lsmMod
#endif

  IMPLICIT NONE

  PRIVATE
!-----------------------------------------------------------------------------
! !PUBLIC MEMBER FUNCTIONS:
!-----------------------------------------------------------------------------
  public :: LIS_CopyToLIS
#ifdef SM_NOAH_3_3
  public :: LIS_CopyToNoah_3_3
#endif
#ifdef SM_NOAHMP_3_6
  public :: LIS_CopyToNoahMP_3_6
#endif
#ifdef SM_NOAHMP_4_0_1
  public :: LIS_CopyToNoahMP_4_0_1
#endif
#ifdef SM_NOAHMP_5_0
  public :: LIS_CopyToNoahMP_5_0
#endif
#ifdef SM_NOAHMP_5_2
  public :: LIS_CopyToNoahMP_5_2
#endif
  public :: LIS_CopyFromLIS

!-----------------------------------------------------------------------------
! Interface definitions for copy from LIS 1D tiled data to 2D
!-----------------------------------------------------------------------------

!> @cond IGNORE_INTERFACES
  interface LIS_CopyToLIS
     module procedure LIS_FieldCopyToLisField
     module procedure LIS_FieldCopyToLisFarray
     module procedure LIS_ArrayCopyToLisArray
     module procedure LIS_ArrayCopyToLisFarray
     module procedure LIS_FarrayI4CopyToLisFarrayI4
     module procedure LIS_FarrayI8CopyToLisFarrayI8
     module procedure LIS_FarrayR8CopyToLisFarrayR4
     module procedure LIS_FarrayR4CopyToLisFarrayR4
     module procedure LIS_FarrayR8CopyToLisFarrayR8
     module procedure LIS_EnsFarrayI4CopyToLisFarrayI4
     module procedure LIS_EnsFarrayI8CopyToLisFarrayI8
     module procedure LIS_EnsFarrayR8CopyToLisFarrayR4
     module procedure LIS_EnsFarrayR4CopyToLisFarrayR4
     module procedure LIS_EnsFarrayR8CopyToLisFarrayR8
  end interface LIS_CopyToLIS

#ifdef SM_NOAH_3_3
  interface LIS_CopyToNoah_3_3
     module procedure LIS_FieldCopyToNoah_3_3
     module procedure LIS_FarrayCopyToNoah_3_3
     module procedure LIS_EnsFarrayCopyToNoah_3_3
  end interface LIS_CopyToNoah_3_3
#endif

#ifdef SM_NOAHMP_3_6
  interface LIS_CopyToNoahMP_3_6
     module procedure LIS_FieldCopyToNoahMP_3_6
     module procedure LIS_FarrayCopyToNoahMP_3_6
     module procedure LIS_EnsFarrayCopyToNoahMP_3_6
  end interface LIS_CopyToNoahMP_3_6
#endif

#ifdef SM_NOAHMP_4_0_1
  interface LIS_CopyToNoahMP_4_0_1
     module procedure LIS_FieldCopyToNoahMP_4_0_1
     module procedure LIS_FarrayCopyToNoahMP_4_0_1
     module procedure LIS_EnsFarrayCopyToNoahMP_4_0_1
  end interface LIS_CopyToNoahMP_4_0_1
#endif

#ifdef SM_NOAHMP_5_0
  interface LIS_CopyToNoahMP_5_0
     module procedure LIS_FieldCopyToNoahMP_5_0
     module procedure LIS_FarrayCopyToNoahMP_5_0
     module procedure LIS_EnsFarrayCopyToNoahMP_5_0
  end interface LIS_CopyToNoahMP_5_0
#endif

#ifdef SM_NOAHMP_5_2
  interface LIS_CopyToNoahMP_5_2
     module procedure LIS_FieldCopyToNoahMP_5_2
     module procedure LIS_FarrayCopyToNoahMP_5_2
     module procedure LIS_EnsFarrayCopyToNoahMP_5_2
  end interface LIS_CopyToNoahMP_5_2
#endif

  interface LIS_CopyFromLIS
     module procedure LIS_FieldCopyFromLisField
     module procedure LIS_FieldCopyFromLisFarray
     module procedure LIS_ArrayCopyFromLisArray
     module procedure LIS_ArrayCopyFromLisFarray
     module procedure LIS_FarrayI4CopyFromLisFarrayI4
     module procedure LIS_FarrayI8CopyFromLisFarrayI8
     module procedure LIS_FarrayR8CopyFromLisFarrayR4
     module procedure LIS_FarrayR4CopyFromLisFarrayR4
     module procedure LIS_FarrayR8CopyFromLisFarrayR8
     module procedure LIS_EnsFarrayI4CopyFromLisFarrayI4
     module procedure LIS_EnsFarrayI8CopyFromLisFarrayI8
     module procedure LIS_EnsFarrayR8CopyFromLisFarrayR4
     module procedure LIS_EnsFarrayR4CopyFromLisFarrayR4
     module procedure LIS_EnsFarrayR8CopyFromLisFarrayR8
  end interface LIS_CopyFromLIS
!> @endcond

!-----------------------------------------------------------------------------
! !LOCAL VARIABLES:
!-----------------------------------------------------------------------------

contains

  !----------------------------------------------------------------------------
  ! Copy Data To/From LIS 1D Array and 2D Array
  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_FieldCopyToLisField"

  subroutine LIS_FieldCopyToLisField(field,fieldLIS,nest,rc)
! !ARGUMENTS:
    type(ESMF_Field),intent(in)            :: field
    type(ESMF_Field),intent(inout)         :: fieldLIS
    integer,intent(in)                     :: nest
    integer,intent(out)                    :: rc
! !ARGUMENTS:
    type(ESMF_Array)                        :: array
    type(ESMF_Array)                        :: arrayLIS

    rc = ESMF_SUCCESS

    call ESMF_FieldGet(field=field,array=array,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return
    call ESMF_FieldGet(field=fieldLIS,array=arrayLIS,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return
    call LIS_CopyToLIS(array=array,arrayLIS=arrayLIS,nest=nest,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return
  end subroutine

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_FieldCopyToLisFarray"

  subroutine LIS_FieldCopyToLisFarray(field,farrayLIS,nest,rc)
! !ARGUMENTS:
    type(ESMF_Field),intent(in)            :: field
    real,intent(inout),pointer             :: farrayLIS(:)
    integer,intent(in)                     :: nest
    integer,intent(out)                    :: rc
! !ARGUMENTS:
    type(ESMF_Array)                        :: array

    rc = ESMF_SUCCESS

    call ESMF_FieldGet(field=field,array=array,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return
    call LIS_CopyToLIS(array=array,farrayLIS=farrayLIS,nest=nest,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return
  end subroutine

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_FieldCopyFromLisField"

  subroutine LIS_FieldCopyFromLisField(fieldLIS,field,nest,fillVal,rc)
! !ARGUMENTS:
    type(ESMF_Field),intent(in)            :: fieldLIS
    type(ESMF_Field),intent(inout)         :: field
    integer,intent(in)                     :: nest
    real(ESMF_KIND_R4),intent(in),optional :: fillVal
    integer,intent(out)                    :: rc
! !ARGUMENTS:
    type(ESMF_Array)                       :: arrayLIS
    type(ESMF_Array)                       :: array

    rc = ESMF_SUCCESS

    call ESMF_FieldGet(field=fieldLIS,array=arrayLIS,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return
    call ESMF_FieldGet(field=field,array=array,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return
    call LIS_CopyFromLIS(arrayLIS=arrayLIS,array=array,nest=nest,&
         fillVal=fillVal,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return
  end subroutine

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_FieldCopyFromLisFarray"

  subroutine LIS_FieldCopyFromLisFarray(farrayLIS,field,nest,fillVal,rc)
! !ARGUMENTS:
    real,intent(in),pointer                :: farrayLIS(:)
    type(ESMF_Field),intent(inout)         :: field
    integer,intent(in)                     :: nest
    real(ESMF_KIND_R4),intent(in),optional :: fillVal
    integer,intent(out)                    :: rc
! !ARGUMENTS:
    type(ESMF_Array)                       :: array

    rc = ESMF_SUCCESS

    call ESMF_FieldGet(field=field,array=array,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return
    call LIS_CopyFromLIS(farrayLIS=farrayLIS,array=array,nest=nest,&
         fillVal=fillVal,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return
  end subroutine LIS_FieldCopyFromLisFarray

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_ArrayCopyToLisArray"

  subroutine LIS_ArrayCopyToLisArray(array,arrayLIS,nest,rc)
! !ARGUMENTS:
    type(ESMF_Array),intent(in)             :: array
    type(ESMF_Array),intent(inout)          :: arrayLIS
    integer,intent(in)                      :: nest
    integer,intent(out)                     :: rc
! !LOCAL VARIABLES:
    integer                         :: localDeCount, localDeCountLIS
    type(ESMF_TypeKind_Flag)        :: typekind, typekindLIS
    integer                         :: rank,rankLIS
    integer                         :: deIndex
    integer(ESMF_KIND_I4),pointer   :: farrayLIS_I4(:)
    integer(ESMF_KIND_I8),pointer   :: farrayLIS_I8(:)
    real(ESMF_KIND_R4),pointer      :: farrayLIS_R4(:)
    real(ESMF_KIND_R8),pointer      :: farrayLIS_R8(:)
    integer(ESMF_KIND_I4),pointer   :: farray_I4(:,:)
    integer(ESMF_KIND_I8),pointer   :: farray_I8(:,:)
    real(ESMF_KIND_R4),pointer      :: farray_R4(:,:)
    real(ESMF_KIND_R8),pointer      :: farray_R8(:,:)
    integer(ESMF_KIND_I4),pointer   :: farray3D_I4(:,:,:)
    integer(ESMF_KIND_I8),pointer   :: farray3D_I8(:,:,:)
    real(ESMF_KIND_R4),pointer      :: farray3D_R4(:,:,:)
    real(ESMF_KIND_R8),pointer      :: farray3D_R8(:,:,:)
!
! !DESCRIPTION:
!  This routine copies from the cap to LIS or from LIS to the cap
!
!EOP
    rc = ESMF_SUCCESS

    call ESMF_ArrayGet(arrayLIS,typekind=typekindLIS,rank=rankLIS, &
         localDeCount=localDeCountLIS,rc=rc)
    if (ESMF_STDERRORCHECK(rc)) return
    call ESMF_ArrayGet(array,typekind=typekind,rank=rank, &
         localDeCount=localDeCount,rc=rc)
    if (ESMF_STDERRORCHECK(rc)) return

    if (rank /= 2 .AND. rank /= 3) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Array is not a 2D or 3D array.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (rankLIS /= 1) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. LIS array is not a 1D tile array.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (localDeCount /= localDeCountLIS) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. LIS array does not match array decomposition.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (typekind /= typekindLIS) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. LIS array typekind does not match array " // &
            "typekind.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif

    if(typekind==ESMF_TYPEKIND_I4) then
       call ESMF_ArrayGet(arrayLIS,farrayPtr=farrayLIS_I4,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       if(rank==2) then
          call ESMF_ArrayGet(array,farrayPtr=farray_I4,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyToLIS(farray=farray_I4,farrayLIS=farrayLIS_I4, &
               nest=nest,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       else
          call ESMF_ArrayGet(array,farrayPtr=farray3D_I4,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyToLIS(farray=farray3D_I4,farrayLIS=farrayLIS_I4, &
               nest=nest,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       endif
    elseif(typekind==ESMF_TYPEKIND_I8) then
       call ESMF_ArrayGet(arrayLIS,farrayPtr=farrayLIS_I8,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       if(rank==2) then
          call ESMF_ArrayGet(array,farrayPtr=farray_I8,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyToLIS(farray=farray_I8,farrayLIS=farrayLIS_I8, &
               nest=nest,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       else
          call ESMF_ArrayGet(array,farrayPtr=farray3D_I8,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyToLIS(farray=farray3D_I8,farrayLIS=farrayLIS_I8, &
               nest=nest,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       endif
    elseif(typekind==ESMF_TYPEKIND_R4) then
       call ESMF_ArrayGet(arrayLIS,farrayPtr=farrayLIS_R4,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       if(rank==2) then
          call ESMF_ArrayGet(array,farrayPtr=farray_R4,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyToLIS(farray=farray_R4,farrayLIS=farrayLIS_R4, &
               nest=nest,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       else
          call ESMF_ArrayGet(array,farrayPtr=farray3D_R4,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyToLIS(farray=farray3D_R4,farrayLIS=farrayLIS_R4, &
               nest=nest,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       endif
    elseif(typekind==ESMF_TYPEKIND_R8) then
       call ESMF_ArrayGet(arrayLIS,farrayPtr=farrayLIS_R8,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       if(rank==2) then
          call ESMF_ArrayGet(array,farrayPtr=farray_R8,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyToLIS(farray=farray_R8,farrayLIS=farrayLIS_R8, &
               nest=nest,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       else
          call ESMF_ArrayGet(array,farrayPtr=farray3D_R8,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyToLIS(farray=farray3D_R8,farrayLIS=farrayLIS_R8, &
               nest=nest,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       endif
    else
       call ESMF_LogSetError(ESMF_RC_NOT_IMPL, &
            msg="Typekind copy not implemented.",rcToReturn=rc)
       return
    endif
  end subroutine LIS_ArrayCopyToLisArray

  !----------------------------------------------------------------------------

#undef METHOD

#ifdef SM_NOAH_3_3
#define METHOD "LIS_FieldCopyToNoah_3_3"

!> @brief Copy ESMF field to Noah v3.3 LSM
  subroutine LIS_FieldCopyToNoah_3_3(field,stdName,nest,missing,rc)
! !ARGUMENTS:
    type(ESMF_Field),intent(in)             :: field
    character(*),intent(in)                 :: stdName
    integer,intent(in)                      :: nest
    type(missingval_flag),intent(in)        :: missing
    integer,intent(out)                     :: rc
! !LOCAL VARIABLES:
    type(ESMF_Array)                 :: array
    integer                         :: localDeCount
    type(ESMF_TypeKind_Flag)        :: typekind
    integer                         :: rank
    real(ESMF_KIND_FIELD),pointer   :: farray(:,:)
    real(ESMF_KIND_FIELD),pointer   :: farray3D(:,:,:)
!
! !DESCRIPTION:
!
!
!EOP
    rc = ESMF_SUCCESS

    call ESMF_FieldGet(field=field,array=array,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return
    call ESMF_ArrayGet(array,typekind=typekind,rank=rank, &
         localDeCount=localDeCount,rc=rc)
    if (ESMF_STDERRORCHECK(rc)) return
    if (rank /= 2 .AND. rank /= 3) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Array is not a 2D or 3D array.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (localDeCount /= 1) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Local DE count is not 1.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if(rank==2) then
       call ESMF_ArrayGet(array,farrayPtr=farray,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       call LIS_CopyToNoah_3_3(farray=farray,stdName=stdName,nest=nest, &
            missing=missing,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
    else
       call ESMF_ArrayGet(array,farrayPtr=farray3D,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       call LIS_CopyToNoah_3_3(farray=farray3D,stdName=stdName,nest=nest, &
            missing=missing,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
    endif
  end subroutine LIS_FieldCopyToNoah_3_3

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#ifdef SM_NOAHMP_3_6
#define METHOD "LIS_FieldCopyToNoahMP_3_6"

  subroutine LIS_FieldCopyToNoahMP_3_6(field,stdName,nest,missing,rc)
! !ARGUMENTS:
    type(ESMF_Field),intent(in)             :: field
    character(*),intent(in)                 :: stdName
    integer,intent(in)                      :: nest
    type(missingval_flag),intent(in)        :: missing
    integer,intent(out)                     :: rc
! !LOCAL VARIABLES:
    type(ESMF_Array)                :: array
    integer                         :: localDeCount
    type(ESMF_TypeKind_Flag)        :: typekind
    integer                         :: rank
    real(ESMF_KIND_FIELD),pointer      :: farray(:,:)
    real(ESMF_KIND_FIELD),pointer      :: farray3D(:,:,:)
!
! !DESCRIPTION:
!
!
!EOP
    rc = ESMF_SUCCESS

    call ESMF_FieldGet(field=field,array=array,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return

    call ESMF_ArrayGet(array,typekind=typekind,rank=rank, &
         localDeCount=localDeCount,rc=rc)
    if (ESMF_STDERRORCHECK(rc)) return

    if (rank /= 2 .AND. rank /= 3) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Array is not a 2D or 3D array.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (localDeCount /= 1) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Local DE count is not 1.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif

    if(rank==2) then
       call ESMF_ArrayGet(array,farrayPtr=farray,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       call LIS_CopyToNoahMP_3_6(farray=farray,stdName=stdName,nest=nest, &
            missing=missing,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
    else
       call ESMF_ArrayGet(array,farrayPtr=farray3D,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       call LIS_CopyToNoahMP_3_6(farray=farray3D,stdName=stdName,nest=nest, &
            missing=missing,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
    endif
  end subroutine LIS_FieldCopyToNoahMP_3_6

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#ifdef SM_NOAHMP_4_0_1
#define METHOD "LIS_FieldCopyToNoahMP_4_0_1"

  subroutine LIS_FieldCopyToNoahMP_4_0_1(field,stdName,nest,missing,rc)
! !ARGUMENTS:
    type(ESMF_Field),intent(in)             :: field
    character(*),intent(in)                 :: stdName
    integer,intent(in)                      :: nest
    type(missingval_flag),intent(in)        :: missing
    integer,intent(out)                     :: rc
! !LOCAL VARIABLES:
    type(ESMF_Array)                :: array
    integer                         :: localDeCount
    type(ESMF_TypeKind_Flag)        :: typekind
    integer                         :: rank
    real(ESMF_KIND_FIELD),pointer   :: farray(:,:)
    real(ESMF_KIND_FIELD),pointer   :: farray3D(:,:,:)
!
! !DESCRIPTION:
!
!
!EOP
    rc = ESMF_SUCCESS

    call ESMF_FieldGet(field=field,array=array,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return

    call ESMF_ArrayGet(array,typekind=typekind,rank=rank, &
         localDeCount=localDeCount,rc=rc)
    if (ESMF_STDERRORCHECK(rc)) return

    if (rank /= 2 .AND. rank /= 3) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Array is not a 2D or 3D array.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (localDeCount /= 1) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Local DE count is not 1.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif

    if(rank==2) then
       call ESMF_ArrayGet(array,farrayPtr=farray,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       call LIS_CopyToNoahMP_4_0_1(farray=farray,stdName=stdName,nest=nest, &
            missing=missing, rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
    else
       call ESMF_ArrayGet(array,farrayPtr=farray3D,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       call LIS_CopyToNoahMP_4_0_1(farray=farray3D,stdName=stdName,nest=nest, &
            missing=missing, rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
    endif
  end subroutine LIS_FieldCopyToNoahMP_4_0_1

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#ifdef SM_NOAHMP_5_0
#define METHOD "LIS_FieldCopyToNoahMP_5_0"

  subroutine LIS_FieldCopyToNoahMP_5_0(field,stdName,nest,missing,rc)
! !ARGUMENTS:
    type(ESMF_Field),intent(in)            :: field
    character(*),intent(in)                :: stdName
    integer,intent(in)                     :: nest
    type(missingval_flag),intent(in)       :: missing
    integer,intent(out)                    :: rc
! !ARGUMENTS:
    type(ESMF_Array)                        :: array
    integer                         :: localDeCount
    type(ESMF_TypeKind_Flag)        :: typekind
    integer                         :: rank
    real(ESMF_KIND_FIELD),pointer   :: farray(:,:)
    real(ESMF_KIND_FIELD),pointer   :: farray3D(:,:,:)
!
! !DESCRIPTION:
!
!
!EOP

    rc = ESMF_SUCCESS

    call ESMF_FieldGet(field=field,array=array,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return

    call ESMF_ArrayGet(array,typekind=typekind,rank=rank, &
         localDeCount=localDeCount,rc=rc)
    if (ESMF_STDERRORCHECK(rc)) return

    if (rank /= 2 .AND. rank /= 3) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Array is not a 2D or 3D array.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (localDeCount /= 1) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Local DE count is not 1.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif

    if(rank==2) then
       call ESMF_ArrayGet(array,farrayPtr=farray,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       call LIS_CopyToNoahMP_5_0(farray=farray,stdName=stdName,nest=nest, &
            missing=missing, rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
    else
       call ESMF_ArrayGet(array,farrayPtr=farray3D,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       call LIS_CopyToNoahMP_5_0(farray=farray3D,stdName=stdName,nest=nest, &
            missing=missing, rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
    endif
  end subroutine LIS_FieldCopyToNoahMP_5_0

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#ifdef SM_NOAHMP_5_2
#define METHOD "LIS_FieldCopyToNoahMP_5_2"

  subroutine LIS_FieldCopyToNoahMP_5_2(field,stdName,nest,missing,rc)
! !ARGUMENTS:
    type(ESMF_Field),intent(in)            :: field
    character(*),intent(in)                :: stdName
    integer,intent(in)                     :: nest
    type(missingval_flag),intent(in)       :: missing
    integer,intent(out)                    :: rc
! !ARGUMENTS:
    type(ESMF_Array)                        :: array
    integer                         :: localDeCount
    type(ESMF_TypeKind_Flag)        :: typekind
    integer                         :: rank
    real(ESMF_KIND_FIELD),pointer   :: farray(:,:)
    real(ESMF_KIND_FIELD),pointer   :: farray3D(:,:,:)
!
! !DESCRIPTION:
!
!
!EOP

    rc = ESMF_SUCCESS

    call ESMF_FieldGet(field=field,array=array,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return

    call ESMF_ArrayGet(array,typekind=typekind,rank=rank, &
         localDeCount=localDeCount,rc=rc)
    if (ESMF_STDERRORCHECK(rc)) return

    if (rank /= 2 .AND. rank /= 3) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Array is not a 2D or 3D array.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (localDeCount /= 1) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Local DE count is not 1.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif

    if(rank==2) then
       call ESMF_ArrayGet(array,farrayPtr=farray,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       call LIS_CopyToNoahMP_5_2(farray=farray,stdName=stdName,nest=nest, &
            missing=missing, rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
    else
       call ESMF_ArrayGet(array,farrayPtr=farray3D,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       call LIS_CopyToNoahMP_5_2(farray=farray3D,stdName=stdName,nest=nest, &
            missing=missing, rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
    endif
  end subroutine LIS_FieldCopyToNoahMP_5_2

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#define METHOD "LIS_ArrayCopyToLisFarray"

  subroutine LIS_ArrayCopyToLisFarray(array,farrayLIS,nest,rc)
! !ARGUMENTS:
    type(ESMF_Array),intent(in)             :: array
    real,intent(inout),pointer              :: farrayLIS(:)
    integer,intent(in)                      :: nest
    integer,intent(out)                     :: rc
! !LOCAL VARIABLES:
    integer                         :: localDeCount
    type(ESMF_TypeKind_Flag)        :: typekind
    integer                         :: rank
    real(ESMF_KIND_R4),pointer      :: farray_R4(:,:)
    real(ESMF_KIND_R8),pointer      :: farray_R8(:,:)
    real(ESMF_KIND_R4),pointer      :: farray3D_R4(:,:,:)
    real(ESMF_KIND_R8),pointer      :: farray3D_R8(:,:,:)
!
! !DESCRIPTION:
!  This routine copies from the cap to LIS or from LIS to the cap
!
!EOP
    rc = ESMF_SUCCESS

    call ESMF_ArrayGet(array,typekind=typekind,rank=rank, &
         localDeCount=localDeCount,rc=rc)
    if (ESMF_STDERRORCHECK(rc)) return

    if (rank /= 2 .AND. rank /= 3) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Array is not a 2D or 3D array.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (localDeCount /= 1) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Array local decomposition count must be 1.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (typekind /= ESMF_TYPEKIND_R4 .AND. typekind /= ESMF_TYPEKIND_R8) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. LIS array typekind does not match array " // &
            "typekind.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif

    if(rank==2) then
       if(typekind==ESMF_TYPEKIND_R4) then
          call ESMF_ArrayGet(array,farrayPtr=farray_R4,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyToLIS(farray=farray_R4,farrayLIS=farrayLIS,nest=nest, &
               rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       elseif(typekind==ESMF_TYPEKIND_R8) then
          call ESMF_ArrayGet(array,farrayPtr=farray_R8,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyToLIS(farray=farray_R8,farrayLIS=farrayLIS,nest=nest, &
               rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       else
          call ESMF_LogSetError(ESMF_RC_NOT_IMPL, &
               msg="Typekind copy not implemented.",rcToReturn=rc)
          return
       endif
    else
       if(typekind==ESMF_TYPEKIND_R4) then
          call ESMF_ArrayGet(array,farrayPtr=farray3D_R4,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyToLIS(farray=farray3D_R4,farrayLIS=farrayLIS,nest=nest,&
               rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       elseif(typekind==ESMF_TYPEKIND_R8) then
          call ESMF_ArrayGet(array,farrayPtr=farray3D_R8,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyToLIS(farray=farray3D_R8,farrayLIS=farrayLIS,nest=nest,&
               rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       else
          call ESMF_LogSetError(ESMF_RC_NOT_IMPL, &
               msg="Typekind copy not implemented.",rcToReturn=rc)
          return
       endif
    endif
  end subroutine LIS_ArrayCopyToLisFarray

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_ArrayCopyFromLisArray"

  subroutine LIS_ArrayCopyFromLisArray(arrayLIS,array,nest,fillVal,rc)
! !ARGUMENTS:
    type(ESMF_Array),intent(inout)          :: arrayLIS
    type(ESMF_Array),intent(in)             :: array
    integer,intent(in)                      :: nest
    real(ESMF_KIND_R4),intent(in),optional  :: fillVal
    integer,intent(out)                     :: rc
! !LOCAL VARIABLES:
    integer                         :: localDeCount, localDeCountLIS
    type(ESMF_TypeKind_Flag)        :: typekind, typekindLIS
    integer                         :: rank,rankLIS
    integer                         :: deIndex
    integer(ESMF_KIND_I4),pointer   :: farrayLIS_I4(:)
    integer(ESMF_KIND_I8),pointer   :: farrayLIS_I8(:)
    real(ESMF_KIND_R4),pointer      :: farrayLIS_R4(:)
    real(ESMF_KIND_R8),pointer      :: farrayLIS_R8(:)
    integer(ESMF_KIND_I4),pointer   :: farray_I4(:,:)
    integer(ESMF_KIND_I8),pointer   :: farray_I8(:,:)
    real(ESMF_KIND_R4),pointer      :: farray_R4(:,:)
    real(ESMF_KIND_R8),pointer      :: farray_R8(:,:)
    integer(ESMF_KIND_I4),pointer   :: farray3D_I4(:,:,:)
    integer(ESMF_KIND_I8),pointer   :: farray3D_I8(:,:,:)
    real(ESMF_KIND_R4),pointer      :: farray3D_R4(:,:,:)
    real(ESMF_KIND_R8),pointer      :: farray3D_R8(:,:,:)
!
! !DESCRIPTION:
!  This routine copies from the cap to LIS or from LIS to the cap
!
!EOP
    rc = ESMF_SUCCESS

    call ESMF_ArrayGet(arrayLIS,typekind=typekindLIS,rank=rankLIS, &
         localDeCount=localDeCountLIS,rc=rc)
    if (ESMF_STDERRORCHECK(rc)) return
    call ESMF_ArrayGet(array,typekind=typekind,rank=rank, &
         localDeCount=localDeCount,rc=rc)
    if (ESMF_STDERRORCHECK(rc)) return

    if (rank /= 2 .AND. rank /= 3) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Array is not a 2D or 3D array.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (rankLIS /= 1) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. LIS array is not a 1D tile array.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (localDeCount /= localDeCountLIS) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. LIS array does not match array decomposition.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (typekind /= typekindLIS) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. LIS array typekind does not match array " // &
            "typekind.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif

    if(typekind==ESMF_TYPEKIND_I4) then
       call ESMF_ArrayGet(arrayLIS,farrayPtr=farrayLIS_I4,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       if(rank==2) then
          call ESMF_ArrayGet(array,farrayPtr=farray_I4,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyFromLIS(farrayLIS=farrayLIS_I4,farray=farray_I4, &
               nest=nest,&
               fillVal=fillVal,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       else
          call ESMF_ArrayGet(array,farrayPtr=farray3D_I4,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyFromLIS(farrayLIS=farrayLIS_I4,farray=farray3D_I4, &
               nest=nest,&
               fillVal=fillVal,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       endif
    elseif(typekind==ESMF_TYPEKIND_I8) then
       call ESMF_ArrayGet(arrayLIS,farrayPtr=farrayLIS_I8,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       if(rank==2) then
          call ESMF_ArrayGet(array,farrayPtr=farray_I8,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyFromLIS(farrayLIS=farrayLIS_I8,farray=farray_I8, &
               nest=nest,&
               fillVal=fillVal,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       else
          call ESMF_ArrayGet(array,farrayPtr=farray3D_I8,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyFromLIS(farrayLIS=farrayLIS_I8,farray=farray3D_I8, &
               nest=nest,&
               fillVal=fillVal,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       endif
    elseif(typekind==ESMF_TYPEKIND_R4) then
       call ESMF_ArrayGet(arrayLIS,farrayPtr=farrayLIS_R4,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       if(rank==2) then
          call ESMF_ArrayGet(array,farrayPtr=farray_R4,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyFromLIS(farrayLIS=farrayLIS_R4,farray=farray_R4, &
               nest=nest,&
               fillVal=fillVal,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       else
          call ESMF_ArrayGet(array,farrayPtr=farray3D_R4,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyFromLIS(farrayLIS=farrayLIS_R4,farray=farray3D_R4, &
               nest=nest,&
               fillVal=fillVal,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       endif
    elseif(typekind==ESMF_TYPEKIND_R8) then
       call ESMF_ArrayGet(arrayLIS,farrayPtr=farrayLIS_R8,rc=rc)
       if(ESMF_STDERRORCHECK(rc)) return
       if (rank==2) then
          call ESMF_ArrayGet(array,farrayPtr=farray_R8,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyFromLIS(farrayLIS=farrayLIS_R8,farray=farray_R8, &
               nest=nest,&
               fillVal=fillVal,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       else
          call ESMF_ArrayGet(array,farrayPtr=farray3D_R8,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyFromLIS(farrayLIS=farrayLIS_R8,farray=farray3D_R8, &
               nest=nest,&
               fillVal=fillVal,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       endif
    else
       call ESMF_LogSetError(ESMF_RC_NOT_IMPL, &
            msg="Typekind copy not implemented.",rcToReturn=rc)
       return
    endif
  end subroutine LIS_ArrayCopyFromLisArray

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_ArrayCopyFromLisFarray"

  subroutine LIS_ArrayCopyFromLisFarray(farrayLIS,array,nest,fillVal,rc)
! !ARGUMENTS:
    real,intent(in),pointer                 :: farrayLIS(:)
    type(ESMF_Array),intent(inout)          :: array
    integer,intent(in)                      :: nest
    real(ESMF_KIND_R4),intent(in),optional  :: fillVal
    integer,intent(out)                     :: rc
! !LOCAL VARIABLES:
    integer                         :: localDeCount
    type(ESMF_TypeKind_Flag)        :: typekind
    integer                         :: rank
    real(ESMF_KIND_R4),pointer      :: farray_R4(:,:)
    real(ESMF_KIND_R8),pointer      :: farray_R8(:,:)
    real(ESMF_KIND_R4),pointer      :: farray3D_R4(:,:,:)
    real(ESMF_KIND_R8),pointer      :: farray3D_R8(:,:,:)
!
! !DESCRIPTION:
!  This routine copies from the cap to LIS or from LIS to the cap
!
!EOP
    rc = ESMF_SUCCESS

    call ESMF_ArrayGet(array,typekind=typekind,rank=rank, &
         localDeCount=localDeCount,rc=rc)
    if (ESMF_STDERRORCHECK(rc)) return

    if (rank /= 2 .AND. rank /= 3) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Array is not a 2D or 3D array.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (localDeCount /= 1) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Local array decomposition count must be 1.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
    if (typekind /= ESMF_TYPEKIND_R4 .AND. typekind /= ESMF_TYPEKIND_R8) then
       call ESMF_LogSetError(ESMF_RC_ARG_OUTOFRANGE, &
            msg="Cannot copy. Array typekind does not match array typekind.", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif

    if(rank==2) then
       if(typekind==ESMF_TYPEKIND_R4) then
          call ESMF_ArrayGet(array,farrayPtr=farray_R4,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyFromLIS(farrayLIS=farrayLIS,farray=farray_R4,nest=nest,&
               fillVal=fillVal,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       elseif(typekind==ESMF_TYPEKIND_R8) then
          call ESMF_ArrayGet(array,farrayPtr=farray_R8,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyFromLIS(farrayLIS=farrayLIS,farray=farray_R8,nest=nest,&
               fillVal=fillVal,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       else
          call ESMF_LogSetError(ESMF_RC_NOT_IMPL, &
               msg="Typekind copy not implemented.",rcToReturn=rc)
          return
       endif
    else
       if(typekind==ESMF_TYPEKIND_R4) then
          call ESMF_ArrayGet(array,farrayPtr=farray3D_R4,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyFromLIS(farrayLIS=farrayLIS,farray=farray3D_R4, &
               nest=nest,&
               fillVal=fillVal,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       elseif(typekind==ESMF_TYPEKIND_R8) then
          call ESMF_ArrayGet(array,farrayPtr=farray3D_R8,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
          call LIS_CopyFromLIS(farrayLIS=farrayLIS,farray=farray3D_R8, &
               nest=nest,&
               fillVal=fillVal,rc=rc)
          if(ESMF_STDERRORCHECK(rc)) return
       else
          call ESMF_LogSetError(ESMF_RC_NOT_IMPL, &
               msg="Typekind copy not implemented.",rcToReturn=rc)
          return
       endif
    endif
  end subroutine LIS_ArrayCopyFromLisFarray

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_FarrayI4CopyToLisFarrayI4"

  subroutine LIS_FarrayI4CopyToLisFarrayI4(farray,farrayLIS,nest,rc)
! !ARGUMENTS:
    integer(ESMF_KIND_I4),intent(in),pointer    :: farray(:,:)
    integer(ESMF_KIND_I4),intent(inout),pointer :: farrayLIS(:)
    integer,intent(in)                          :: nest
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    do tile=1,LIS_rc%ntiles(nest)
      col = LIS_domain(nest)%tile(tile)%col
      row = LIS_domain(nest)%tile(tile)%row
      farrayLIS(tile) = farray(col,row)
    enddo
  end subroutine LIS_FarrayI4CopyToLisFarrayI4

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_FarrayI8CopyToLisFarrayI8"

  subroutine LIS_FarrayI8CopyToLisFarrayI8(farray,farrayLIS,nest,rc)
! !ARGUMENTS:
    integer(ESMF_KIND_I8),intent(in),pointer    :: farray(:,:)
    integer(ESMF_KIND_I8),intent(inout),pointer :: farrayLIS(:)
    integer,intent(in)                          :: nest
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    do tile=1,LIS_rc%ntiles(nest)
      col = LIS_domain(nest)%tile(tile)%col
      row = LIS_domain(nest)%tile(tile)%row
      farrayLIS(tile) = farray(col,row)
    enddo
  end subroutine LIS_FarrayI8CopyToLisFarrayI8

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_FarrayR8CopyToLisFarrayR4"

  subroutine LIS_FarrayR8CopyToLisFarrayR4(farray,farrayLIS,nest,rc)
! !ARGUMENTS:
    real(ESMF_KIND_R8),intent(in),pointer    :: farray(:,:)
    real(ESMF_KIND_R4),intent(inout),pointer :: farrayLIS(:)
    integer,intent(in)                       :: nest
    integer,intent(out)                      :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    do tile=1,LIS_rc%ntiles(nest)
      col = LIS_domain(nest)%tile(tile)%col
      row = LIS_domain(nest)%tile(tile)%row
      farrayLIS(tile) = farray(col,row)
    enddo
  end subroutine LIS_FarrayR8CopyToLisFarrayR4

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_FarrayR4CopyToLisFarrayR4"

  subroutine LIS_FarrayR4CopyToLisFarrayR4(farray,farrayLIS,nest,rc)
! !ARGUMENTS:
    real(ESMF_KIND_R4),intent(in),pointer    :: farray(:,:)
    real(ESMF_KIND_R4),intent(inout),pointer :: farrayLIS(:)
    integer,intent(in)                       :: nest
    integer,intent(out)                      :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    do tile=1,LIS_rc%ntiles(nest)
      col = LIS_domain(nest)%tile(tile)%col
      row = LIS_domain(nest)%tile(tile)%row
      farrayLIS(tile) = farray(col,row)
    enddo
  end subroutine LIS_FarrayR4CopyToLisFarrayR4

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_FarrayR8CopyToLisFarrayR8"

  subroutine LIS_FarrayR8CopyToLisFarrayR8(farray,farrayLIS,nest,rc)
! !ARGUMENTS:
    real(ESMF_KIND_R8),intent(in),pointer    :: farray(:,:)
    real(ESMF_KIND_R8),intent(inout),pointer :: farrayLIS(:)
    integer,intent(in)                       :: nest
    integer,intent(out)                      :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    do tile=1,LIS_rc%ntiles(nest)
      col = LIS_domain(nest)%tile(tile)%col
      row = LIS_domain(nest)%tile(tile)%row
      farrayLIS(tile) = farray(col,row)
    enddo
  end subroutine LIS_FarrayR8CopyToLisFarrayR8

  !----------------------------------------------------------------------------

#undef METHOD

#ifdef SM_NOAH_3_3
#define METHOD "LIS_FarrayCopyToNoah_3_3"

  subroutine LIS_FarrayCopyToNoah_3_3(farray,stdName,nest,missing,rc)
! !ARGUMENTS:
    real(ESMF_KIND_FIELD),intent(in),pointer    :: farray(:,:)
    character(*),intent(in)                     :: stdName
    integer,intent(in)                          :: nest
    type(missingval_flag),intent(in)            :: missing
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    if (missing .eq. MISSINGVAL_SKPCPY) then
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%sh2o(1) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%sh2o(2) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%sh2o(3) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%sh2o(4) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%smc(1) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%smc(2) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%smc(3) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%smc(4) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%stc(1) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%stc(2) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%stc(3) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%stc(4) = farray(col,row)
             endif
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%sfhead1rt = farray(col,row)
             endif
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to noah33 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    elseif ((missing .eq. MISSINGVAL_IGNORE) .or. &
         (missing .eq. MISSINGVAL_FAIL)) then
       if ((missing .eq. MISSINGVAL_FAIL) .and. &
            any(farray .eq. real(MISSINGVALUE,ESMF_KIND_FIELD))) then
          call ESMF_LogSetError(ESMF_RC_VAL_OUTOFRANGE, &
               msg="Invalid import data "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       endif
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noah33_struc(nest)%noah(tile)%sh2o(1) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noah33_struc(nest)%noah(tile)%sh2o(2) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noah33_struc(nest)%noah(tile)%sh2o(3) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noah33_struc(nest)%noah(tile)%sh2o(4) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noah33_struc(nest)%noah(tile)%smc(1) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noah33_struc(nest)%noah(tile)%smc(2) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noah33_struc(nest)%noah(tile)%smc(3) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noah33_struc(nest)%noah(tile)%smc(4) = farray(col,row)
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noah33_struc(nest)%noah(tile)%stc(1) = farray(col,row)
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noah33_struc(nest)%noah(tile)%stc(2) = farray(col,row)
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noah33_struc(nest)%noah(tile)%stc(3) = farray(col,row)
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noah33_struc(nest)%noah(tile)%stc(4) = farray(col,row)
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noah33_struc(nest)%noah(tile)%sfhead1rt = farray(col,row)
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to noah33 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    else
       call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
            msg="Unknown missing value option", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif

  end subroutine LIS_FarrayCopyToNoah_3_3

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#ifdef SM_NOAHMP_3_6
#define METHOD "LIS_FarrayCopyToNoahMP_3_6"

  subroutine LIS_FarrayCopyToNoahMP_3_6(farray,stdName,nest,missing,rc)
! !ARGUMENTS:
    real(ESMF_KIND_FIELD),intent(in),pointer    :: farray(:,:)
    character(*),intent(in)                     :: stdName
    integer,intent(in)                          :: nest
    type(missingval_flag),intent(in)            :: missing
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    if (missing .eq. MISSINGVAL_SKPCPY) then
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sh2o(1) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sh2o(2) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sh2o(3) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sh2o(4) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%smc(1) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%smc(2) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%smc(3) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%smc(4) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                     NOAHMP36_struc(nest)%nsnow+1) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                     NOAHMP36_struc(nest)%nsnow+2) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                     NOAHMP36_struc(nest)%nsnow+3) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                     NOAHMP36_struc(nest)%nsnow+4) = farray(col,row)
             endif
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%wa = farray(col,row)
             endif
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sfcheadrt = farray(col,row)
             endif
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to NoahMP36 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    elseif ((missing .eq. MISSINGVAL_IGNORE) .or. &
         (missing .eq. MISSINGVAL_FAIL)) then
       if ((missing .eq. MISSINGVAL_FAIL) .and. &
            any(farray .eq. real(MISSINGVALUE,ESMF_KIND_FIELD))) then
          call ESMF_LogSetError(ESMF_RC_VAL_OUTOFRANGE, &
               msg="Invalid import data "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       endif
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             NoahMP36_struc(nest)%noahmp36(tile)%sh2o(1) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             NoahMP36_struc(nest)%noahmp36(tile)%sh2o(2) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             NoahMP36_struc(nest)%noahmp36(tile)%sh2o(3) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             NoahMP36_struc(nest)%noahmp36(tile)%sh2o(4) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             NoahMP36_struc(nest)%noahmp36(tile)%smc(1) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             NoahMP36_struc(nest)%noahmp36(tile)%smc(2) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             NoahMP36_struc(nest)%noahmp36(tile)%smc(3) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             NoahMP36_struc(nest)%noahmp36(tile)%smc(4) = farray(col,row)
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                  NOAHMP36_struc(nest)%nsnow+1) = farray(col,row)
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                  NOAHMP36_struc(nest)%nsnow+2) = farray(col,row)
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                  NOAHMP36_struc(nest)%nsnow+3) = farray(col,row)
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                  NOAHMP36_struc(nest)%nsnow+4) = farray(col,row)
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             NoahMP36_struc(nest)%noahmp36(tile)%wa = farray(col,row)
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             NoahMP36_struc(nest)%noahmp36(tile)%sfcheadrt = farray(col,row)
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to NoahMP36 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    else
       call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
            msg="Unknown missing value option", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
  end subroutine LIS_FarrayCopyToNoahMP_3_6

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#ifdef SM_NOAHMP_4_0_1
#define METHOD "LIS_FarrayCopyToNoahMP_4_0_1"

  subroutine LIS_FarrayCopyToNoahMP_4_0_1(farray,stdName,nest,missing,rc)
! !ARGUMENTS:
    real(ESMF_KIND_FIELD),intent(in),pointer    :: farray(:,:)
    character(*),intent(in)                     :: stdName
    integer,intent(in)                          :: nest
    type(missingval_flag),intent(in)            :: missing
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    if (missing .eq. MISSINGVAL_SKPCPY) then
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%sh2o(1) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%sh2o(2) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%sh2o(3) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%sh2o(4) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%smc(1) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%smc(2) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%smc(3) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%smc(4) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%tslb(1) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%tslb(2) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%tslb(3) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%tslb(4) = farray(col,row)
             endif
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%wa = farray(col,row)
             endif
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%sfcheadrt = &
                     farray(col,row)
             endif
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to Noahmp401 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    elseif ((missing .eq. MISSINGVAL_IGNORE) .or. &
         (missing .eq. MISSINGVAL_FAIL)) then
       if ((missing .eq. MISSINGVAL_FAIL) .and. &
            any(farray .eq. real(MISSINGVALUE,ESMF_KIND_FIELD))) then
          call ESMF_LogSetError(ESMF_RC_VAL_OUTOFRANGE, &
               msg="Invalid import data "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       endif
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp401_struc(nest)%noahmp401(tile)%sh2o(1) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp401_struc(nest)%noahmp401(tile)%sh2o(2) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp401_struc(nest)%noahmp401(tile)%sh2o(3) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp401_struc(nest)%noahmp401(tile)%sh2o(4) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp401_struc(nest)%noahmp401(tile)%smc(1) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp401_struc(nest)%noahmp401(tile)%smc(2) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp401_struc(nest)%noahmp401(tile)%smc(3) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp401_struc(nest)%noahmp401(tile)%smc(4) = farray(col,row)
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp401_struc(nest)%noahmp401(tile)%tslb(1) = farray(col,row)
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp401_struc(nest)%noahmp401(tile)%tslb(2) = farray(col,row)
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp401_struc(nest)%noahmp401(tile)%tslb(3) = farray(col,row)
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp401_struc(nest)%noahmp401(tile)%tslb(4) = farray(col,row)
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp401_struc(nest)%noahmp401(tile)%wa = farray(col,row)
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp401_struc(nest)%noahmp401(tile)%sfcheadrt = farray(col,row)
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to Noahmp401 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    else
       call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
            msg="Unknown missing value option", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
  end subroutine LIS_FarrayCopyToNoahMP_4_0_1

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#ifdef SM_NOAHMP_5_0
#define METHOD "LIS_FarrayCopyToNoahMP_5_0"

  subroutine LIS_FarrayCopyToNoahMP_5_0(farray,stdName,nest,missing,rc)
! !ARGUMENTS:
    real(ESMF_KIND_FIELD),intent(in),pointer    :: farray(:,:)
    character(*),intent(in)                     :: stdName
    integer,intent(in)                          :: nest
    type(missingval_flag),intent(in)            :: missing
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    if (missing .eq. MISSINGVAL_SKPCPY) then
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%sh2o(1) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%sh2o(2) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%sh2o(3) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%sh2o(4) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%smc(1) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%smc(2) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%smc(3) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%smc(4) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%tslb(1) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%tslb(2) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%tslb(3) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%tslb(4) = farray(col,row)
             endif
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%wa = farray(col,row)
             endif
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%sfcheadrt = farray(col,row)
             endif
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to Noahmp50 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    elseif ((missing .eq. MISSINGVAL_IGNORE) .or. &
         (missing .eq. MISSINGVAL_FAIL)) then
       if ((missing .eq. MISSINGVAL_FAIL) .and. &
            any(farray .eq. real(MISSINGVALUE,ESMF_KIND_FIELD))) then
          call ESMF_LogSetError(ESMF_RC_VAL_OUTOFRANGE, &
               msg="Invalid import data "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       endif
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp50_struc(nest)%noahmp50(tile)%sh2o(1) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp50_struc(nest)%noahmp50(tile)%sh2o(2) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp50_struc(nest)%noahmp50(tile)%sh2o(3) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp50_struc(nest)%noahmp50(tile)%sh2o(4) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp50_struc(nest)%noahmp50(tile)%smc(1) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp50_struc(nest)%noahmp50(tile)%smc(2) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp50_struc(nest)%noahmp50(tile)%smc(3) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp50_struc(nest)%noahmp50(tile)%smc(4) = farray(col,row)
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp50_struc(nest)%noahmp50(tile)%tslb(1) = farray(col,row)
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp50_struc(nest)%noahmp50(tile)%tslb(2) = farray(col,row)
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp50_struc(nest)%noahmp50(tile)%tslb(3) = farray(col,row)
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp50_struc(nest)%noahmp50(tile)%tslb(4) = farray(col,row)
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp50_struc(nest)%noahmp50(tile)%wa = farray(col,row)
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             Noahmp50_struc(nest)%noahmp50(tile)%sfcheadrt = farray(col,row)
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to Noahmp50 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    else
       call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
            msg="Unknown missing value option", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
  end subroutine LIS_FarrayCopyToNoahMP_5_0

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#ifdef SM_NOAHMP_5_2
#define METHOD "LIS_FarrayCopyToNoahMP_5_2"

  subroutine LIS_FarrayCopyToNoahMP_5_2(farray,stdName,nest,missing,rc)
! !ARGUMENTS:
    real(ESMF_KIND_FIELD),intent(in),pointer    :: farray(:,:)
    character(*),intent(in)                     :: stdName
    integer,intent(in)                          :: nest
    type(missingval_flag),intent(in)            :: missing
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    if (missing .eq. MISSINGVAL_SKPCPY) then
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%sh2o(1) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%sh2o(2) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%sh2o(3) = farray(col,row)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%sh2o(4) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%smc(1) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%smc(2) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%smc(3) = farray(col,row)
             endif
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%smc(4) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%tslb(1) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%tslb(2) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%tslb(3) = farray(col,row)
             endif
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%tslb(4) = farray(col,row)
             endif
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%wa = farray(col,row)
             endif
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             if (farray(col,row) .ne. real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%sfcheadrt = farray(col,row)
             endif
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to NoahMP52 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    elseif ((missing .eq. MISSINGVAL_IGNORE) .or. &
         (missing .eq. MISSINGVAL_FAIL)) then
       if ((missing .eq. MISSINGVAL_FAIL) .and. &
            any(farray .eq. real(MISSINGVALUE,ESMF_KIND_FIELD))) then
          call ESMF_LogSetError(ESMF_RC_VAL_OUTOFRANGE, &
               msg="Invalid import data "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       endif
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noahmp52_struc(nest)%noahmp52(tile)%sh2o(1) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noahmp52_struc(nest)%noahmp52(tile)%sh2o(2) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noahmp52_struc(nest)%noahmp52(tile)%sh2o(3) = farray(col,row)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noahmp52_struc(nest)%noahmp52(tile)%sh2o(4) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noahmp52_struc(nest)%noahmp52(tile)%smc(1) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noahmp52_struc(nest)%noahmp52(tile)%smc(2) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noahmp52_struc(nest)%noahmp52(tile)%smc(3) = farray(col,row)
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noahmp52_struc(nest)%noahmp52(tile)%smc(4) = farray(col,row)
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noahmp52_struc(nest)%noahmp52(tile)%tslb(1) = farray(col,row)
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noahmp52_struc(nest)%noahmp52(tile)%tslb(2) = farray(col,row)
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noahmp52_struc(nest)%noahmp52(tile)%tslb(3) = farray(col,row)
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noahmp52_struc(nest)%noahmp52(tile)%tslb(4) = farray(col,row)
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noahmp52_struc(nest)%noahmp52(tile)%wa = farray(col,row)
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             noahmp52_struc(nest)%noahmp52(tile)%sfcheadrt = farray(col,row)
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to NoahMP52 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    else
       call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
            msg="Unknown missing value option", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
  end subroutine LIS_FarrayCopyToNoahMP_5_2

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#define METHOD "LIS_FarrayI4CopyFromLisFarrayI4"

  subroutine LIS_FarrayI4CopyFromLisFarrayI4(farrayLIS,farray,nest,fillVal,rc)
! !ARGUMENTS:
    integer(ESMF_KIND_I4),intent(in),pointer    :: farrayLIS(:)
    integer(ESMF_KIND_I4),intent(inout),pointer :: farray(:,:)
    integer,intent(in)                          :: nest
    real(ESMF_KIND_R4),intent(in),optional      :: fillVal
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
    integer,allocatable             :: tcount(:,:)
    real(ESMF_KIND_R4)              :: actual_fillVal
! !DESCRIPTION:
!  This routine copies from an LIS 1D array to a 2D array
!EOP
    rc = ESMF_SUCCESS
    if (present(fillVal)) then
       actual_fillVal = fillVal
    else
       actual_fillVal = MISSINGVALUE
    endif

    allocate(tcount(lbound(farray,1):ubound(farray,1), &
         lbound(farray,2):ubound(farray,2)))
    farray(:,:) = 0
    tcount(:,:) = 0
    do tile=1,LIS_rc%ntiles(nest)
       col = LIS_domain(nest)%tile(tile)%col
       row = LIS_domain(nest)%tile(tile)%row
       farray(col,row) = farray(col,row) + farrayLIS(tile)
       tcount(col,row) = tcount(col,row) + 1
    enddo
    do row=1,LIS_rc%lnr(nest)
       do col=1,LIS_rc%lnc(nest)
          if(LIS_domain(nest)%gindex(col,row).ne.-1) then
             farray(col,row) = farray(col,row) / &
                  real(tcount(col,row), kind=kind(farray))
          else
             farray(col,row) = actual_fillVal
          end if
       enddo
    enddo
    deallocate(tcount)
  end subroutine LIS_FarrayI4CopyFromLisFarrayI4

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_FarrayI8CopyFromLisFarrayI8"

  subroutine LIS_FarrayI8CopyFromLisFarrayI8(farrayLIS,farray,nest,fillVal,rc)
! !ARGUMENTS:
    integer(ESMF_KIND_I8),intent(in),pointer    :: farrayLIS(:)
    integer(ESMF_KIND_I8),intent(inout),pointer :: farray(:,:)
    integer,intent(in)                          :: nest
    real(ESMF_KIND_R4),intent(in),optional      :: fillVal
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
    integer,allocatable             :: tcount(:,:)
    real(ESMF_KIND_R4)              :: actual_fillVal
! !DESCRIPTION:
!  This routine copies from an LIS 1D array to a 2D array
!EOP
    rc = ESMF_SUCCESS
    if (present(fillVal)) then
       actual_fillVal = fillVal
    else
       actual_fillVal = MISSINGVALUE
    endif

    allocate(tcount(lbound(farray,1):ubound(farray,1),&
         lbound(farray,2):ubound(farray,2)))
    farray(:,:) = 0
    tcount(:,:) = 0
    do tile=1,LIS_rc%ntiles(nest)
       col = LIS_domain(nest)%tile(tile)%col
       row = LIS_domain(nest)%tile(tile)%row
       farray(col,row) = farray(col,row) + farrayLIS(tile)
       tcount(col,row) = tcount(col,row) + 1
    enddo
    do row=1,LIS_rc%lnr(nest)
       do col=1,LIS_rc%lnc(nest)
          if(LIS_domain(nest)%gindex(col,row).ne.-1) then
             farray(col,row) = farray(col,row) / &
                  real(tcount(col,row), kind=kind(farray))
          else
             farray(col,row) = actual_fillVal
          end if
       enddo
    enddo
    deallocate(tcount)

  end subroutine LIS_FarrayI8CopyFromLisFarrayI8

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_FarrayR8CopyFromLisFarrayR4"

  subroutine LIS_FarrayR8CopyFromLisFarrayR4(farrayLIS,farray,nest,fillVal,rc)
! !ARGUMENTS:
    real(ESMF_KIND_R4),intent(in),pointer       :: farrayLIS(:)
    real(ESMF_KIND_R8),intent(inout),pointer    :: farray(:,:)
    integer,intent(in)                          :: nest
    real(ESMF_KIND_R4),intent(in),optional      :: fillVal
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
    integer,allocatable             :: tcount(:,:)
    real(ESMF_KIND_R4)              :: actual_fillVal
! !DESCRIPTION:
!  This routine copies from an LIS 1D array to a 2D array
!EOP
    rc = ESMF_SUCCESS
    if (present(fillVal)) then
       actual_fillVal = fillVal
    else
       actual_fillVal = MISSINGVALUE
    endif

    allocate(tcount(lbound(farray,1):ubound(farray,1), &
         lbound(farray,2):ubound(farray,2)))
    farray(:,:) = 0
    tcount(:,:) = 0
    do tile=1,LIS_rc%ntiles(nest)
       col = LIS_domain(nest)%tile(tile)%col
       row = LIS_domain(nest)%tile(tile)%row
       farray(col,row) = farray(col,row) + farrayLIS(tile)
       tcount(col,row) = tcount(col,row) + 1
    enddo
    do row=1,LIS_rc%lnr(nest)
       do col=1,LIS_rc%lnc(nest)
          if(LIS_domain(nest)%gindex(col,row).ne.-1) then
             farray(col,row) = farray(col,row) / &
                  real(tcount(col,row), kind=kind(farray))
          else
             farray(col,row) = actual_fillVal
          end if
       enddo
    enddo
    deallocate(tcount)

  end subroutine LIS_FarrayR8CopyFromLisFarrayR4

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_FarrayR4CopyFromLisFarrayR4"

  subroutine LIS_FarrayR4CopyFromLisFarrayR4(farrayLIS,farray,nest,fillVal,rc)
! !ARGUMENTS:
    real(ESMF_KIND_R4),intent(in),pointer       :: farrayLIS(:)
    real(ESMF_KIND_R4),intent(inout),pointer    :: farray(:,:)
    integer,intent(in)                          :: nest
    real(ESMF_KIND_R4),intent(in),optional      :: fillVal
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
    integer,allocatable             :: tcount(:,:)
    real(ESMF_KIND_R4)              :: actual_fillVal
! !DESCRIPTION:
!  This routine copies from an LIS 1D array to a 2D array
!EOP
    rc = ESMF_SUCCESS
    if (present(fillVal)) then
       actual_fillVal = fillVal
    else
       actual_fillVal = MISSINGVALUE
    endif

    allocate(tcount(lbound(farray,1):ubound(farray,1), &
         lbound(farray,2):ubound(farray,2)))
    farray(:,:) = 0
    tcount(:,:) = 0
    do tile=1,LIS_rc%ntiles(nest)
       col = LIS_domain(nest)%tile(tile)%col
       row = LIS_domain(nest)%tile(tile)%row
       farray(col,row) = farray(col,row) + farrayLIS(tile)
       tcount(col,row) = tcount(col,row) + 1
    enddo
    do row=1,LIS_rc%lnr(nest)
       do col=1,LIS_rc%lnc(nest)
          if(LIS_domain(nest)%gindex(col,row).ne.-1) then
             farray(col,row) = farray(col,row) / &
                  real(tcount(col,row), kind=kind(farray))
          else
             farray(col,row) = actual_fillVal
          end if
       enddo
    enddo
    deallocate(tcount)

  end subroutine LIS_FarrayR4CopyFromLisFarrayR4

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_FarrayR8CopyFromLisFarrayR8"

  subroutine LIS_FarrayR8CopyFromLisFarrayR8(farrayLIS,farray,nest,fillVal,rc)
! !ARGUMENTS:
    real(ESMF_KIND_R8),intent(in),pointer       :: farrayLIS(:)
    real(ESMF_KIND_R8),intent(inout),pointer    :: farray(:,:)
    integer,intent(in)                          :: nest
    real(ESMF_KIND_R4),intent(in),optional      :: fillVal
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row
    integer,allocatable             :: tcount(:,:)
    real(ESMF_KIND_R4)              :: actual_fillVal
! !DESCRIPTION:
!  This routine copies from an LIS 1D array to a 2D array
!EOP
    rc = ESMF_SUCCESS
    if (present(fillVal)) then
       actual_fillVal = fillVal
    else
       actual_fillVal = MISSINGVALUE
    endif

    allocate(tcount(lbound(farray,1):ubound(farray,1), &
         lbound(farray,2):ubound(farray,2)))
    farray(:,:) = 0
    tcount(:,:) = 0
    do tile=1,LIS_rc%ntiles(nest)
       col = LIS_domain(nest)%tile(tile)%col
       row = LIS_domain(nest)%tile(tile)%row
       farray(col,row) = farray(col,row) + farrayLIS(tile)
       tcount(col,row) = tcount(col,row) + 1
    enddo
    do row=1,LIS_rc%lnr(nest)
       do col=1,LIS_rc%lnc(nest)
          if(LIS_domain(nest)%gindex(col,row).ne.-1) then
             farray(col,row) = farray(col,row) / &
                  real(tcount(col,row), kind=kind(farray))
          else
             farray(col,row) = actual_fillVal
          end if
       enddo
    enddo
    deallocate(tcount)
  end subroutine LIS_FarrayR8CopyFromLisFarrayR8

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_EnsFarrayI4CopyToLisFarrayI4"

  subroutine LIS_EnsFarrayI4CopyToLisFarrayI4(farray,farrayLIS,nest,rc)
! !ARGUMENTS:
    integer(ESMF_KIND_I4),intent(in),pointer    :: farray(:,:,:)
    integer(ESMF_KIND_I4),intent(inout),pointer :: farrayLIS(:)
    integer,intent(in)                          :: nest
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    do tile=1,LIS_rc%ntiles(nest)
      col = LIS_domain(nest)%tile(tile)%col
      row = LIS_domain(nest)%tile(tile)%row
      ens = LIS_domain(nest)%tile(tile)%ensem
      farrayLIS(tile) = farray(col,row,ens)
    enddo
  end subroutine LIS_EnsFarrayI4CopyToLisFarrayI4

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_EnsFarrayI8CopyToLisFarrayI8"

  subroutine LIS_EnsFarrayI8CopyToLisFarrayI8(farray,farrayLIS,nest,rc)
! !ARGUMENTS:
    integer(ESMF_KIND_I8),intent(in),pointer    :: farray(:,:,:)
    integer(ESMF_KIND_I8),intent(inout),pointer :: farrayLIS(:)
    integer,intent(in)                          :: nest
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    do tile=1,LIS_rc%ntiles(nest)
      col = LIS_domain(nest)%tile(tile)%col
      row = LIS_domain(nest)%tile(tile)%row
      ens = LIS_domain(nest)%tile(tile)%ensem
      farrayLIS(tile) = farray(col,row,ens)
    enddo
  end subroutine LIS_EnsFarrayI8CopyToLisFarrayI8

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_EnsFarrayR8CopyToLisFarrayR4"

  subroutine LIS_EnsFarrayR8CopyToLisFarrayR4(farray,farrayLIS,nest,rc)
! !ARGUMENTS:
    real(ESMF_KIND_R8),intent(in),pointer    :: farray(:,:,:)
    real(ESMF_KIND_R4),intent(inout),pointer :: farrayLIS(:)
    integer,intent(in)                       :: nest
    integer,intent(out)                      :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    do tile=1,LIS_rc%ntiles(nest)
      col = LIS_domain(nest)%tile(tile)%col
      row = LIS_domain(nest)%tile(tile)%row
      ens = LIS_domain(nest)%tile(tile)%ensem
      farrayLIS(tile) = farray(col,row,ens)
    enddo
  end subroutine LIS_EnsFarrayR8CopyToLisFarrayR4

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_EnsFarrayR4CopyToLisFarrayR4"

  subroutine LIS_EnsFarrayR4CopyToLisFarrayR4(farray,farrayLIS,nest,rc)
! !ARGUMENTS:
    real(ESMF_KIND_R4),intent(in),pointer    :: farray(:,:,:)
    real(ESMF_KIND_R4),intent(inout),pointer :: farrayLIS(:)
    integer,intent(in)                       :: nest
    integer,intent(out)                      :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    do tile=1,LIS_rc%ntiles(nest)
      col = LIS_domain(nest)%tile(tile)%col
      row = LIS_domain(nest)%tile(tile)%row
      ens = LIS_domain(nest)%tile(tile)%ensem
      farrayLIS(tile) = farray(col,row,ens)
    enddo
  end subroutine LIS_EnsFarrayR4CopyToLisFarrayR4

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_EnsFarrayR8CopyToLisFarrayR8"

  subroutine LIS_EnsFarrayR8CopyToLisFarrayR8(farray,farrayLIS,nest,rc)
! !ARGUMENTS:
    real(ESMF_KIND_R8),intent(in),pointer    :: farray(:,:,:)
    real(ESMF_KIND_R8),intent(inout),pointer :: farrayLIS(:)
    integer,intent(in)                       :: nest
    integer,intent(out)                      :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    do tile=1,LIS_rc%ntiles(nest)
      col = LIS_domain(nest)%tile(tile)%col
      row = LIS_domain(nest)%tile(tile)%row
      ens = LIS_domain(nest)%tile(tile)%ensem
      farrayLIS(tile) = farray(col,row,ens)
    enddo
  end subroutine LIS_EnsFarrayR8CopyToLisFarrayR8

  !----------------------------------------------------------------------------

#undef METHOD

#ifdef SM_NOAH_3_3
#define METHOD "LIS_EnsFarrayCopyToNoah_3_3"

  subroutine LIS_EnsFarrayCopyToNoah_3_3(farray,stdName,nest,missing,rc)
! !ARGUMENTS:
    real(ESMF_KIND_FIELD),intent(in),pointer    :: farray(:,:,:)
    character(*),intent(in)                     :: stdName
    integer,intent(in)                          :: nest
    type(missingval_flag),intent(in)            :: missing
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    if (missing .eq. MISSINGVAL_SKPCPY) then
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%sh2o(1) = farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%sh2o(2) = farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%sh2o(3) = farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%sh2o(4) = farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%smc(1) = farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%smc(2) = farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%smc(3) = farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%smc(4) = farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%stc(1) = farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%stc(2) = farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%stc(3) = farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%stc(4) = farray(col,row,ens)
             endif
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noah33_struc(nest)%noah(tile)%sfhead1rt = farray(col,row,ens)
             endif
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to noah33 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    elseif ((missing .eq. MISSINGVAL_IGNORE) .or. &
         (missing .eq. MISSINGVAL_FAIL)) then
       if ((missing .eq. MISSINGVAL_FAIL) .and. &
            any(farray .eq. real(MISSINGVALUE,ESMF_KIND_FIELD))) then
          call ESMF_LogSetError(ESMF_RC_VAL_OUTOFRANGE, &
               msg="Invalid import data "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       endif
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noah33_struc(nest)%noah(tile)%sh2o(1) = farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noah33_struc(nest)%noah(tile)%sh2o(2) = farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noah33_struc(nest)%noah(tile)%sh2o(3) = farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noah33_struc(nest)%noah(tile)%sh2o(4) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noah33_struc(nest)%noah(tile)%smc(1) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noah33_struc(nest)%noah(tile)%smc(2) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noah33_struc(nest)%noah(tile)%smc(3) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noah33_struc(nest)%noah(tile)%smc(4) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noah33_struc(nest)%noah(tile)%stc(1) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noah33_struc(nest)%noah(tile)%stc(2) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noah33_struc(nest)%noah(tile)%stc(3) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noah33_struc(nest)%noah(tile)%stc(4) = farray(col,row,ens)
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noah33_struc(nest)%noah(tile)%sfhead1rt = farray(col,row,ens)
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to noah33 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    else
       call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
            msg="Unknown missing value option", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif

  end subroutine

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#ifdef SM_NOAHMP_3_6
#define METHOD "LIS_EnsFarrayCopyToNoahMP_3_6"

  subroutine LIS_EnsFarrayCopyToNoahMP_3_6(farray,stdName,nest,missing,rc)
! !ARGUMENTS:
    real(ESMF_KIND_FIELD),intent(in),pointer    :: farray(:,:,:)
    character(*),intent(in)                     :: stdName
    integer,intent(in)                          :: nest
    type(missingval_flag),intent(in)            :: missing
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    if (missing .eq. MISSINGVAL_SKPCPY) then
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sh2o(1) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sh2o(2) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sh2o(3) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sh2o(4) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%smc(1) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%smc(2) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%smc(3) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%smc(4) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                     NOAHMP36_struc(nest)%nsnow+1) = farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                     NOAHMP36_struc(nest)%nsnow+2) = farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                     NOAHMP36_struc(nest)%nsnow+3) = farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                     NOAHMP36_struc(nest)%nsnow+4) = farray(col,row,ens)
             endif
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%wa = &
                     farray(col,row,ens)
             endif
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                NoahMP36_struc(nest)%noahmp36(tile)%sfcheadrt = &
                     farray(col,row,ens)
             endif
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to NoahMP36 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    elseif ((missing .eq. MISSINGVAL_IGNORE) .or. &
         (missing .eq. MISSINGVAL_FAIL)) then
       if ((missing .eq. MISSINGVAL_FAIL) .and. &
            any(farray .eq. real(MISSINGVALUE,ESMF_KIND_FIELD))) then
          call ESMF_LogSetError(ESMF_RC_VAL_OUTOFRANGE, &
               msg="Invalid import data "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       endif
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             NoahMP36_struc(nest)%noahmp36(tile)%sh2o(1) = farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             NoahMP36_struc(nest)%noahmp36(tile)%sh2o(2) = farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             NoahMP36_struc(nest)%noahmp36(tile)%sh2o(3) = farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             NoahMP36_struc(nest)%noahmp36(tile)%sh2o(4) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             NoahMP36_struc(nest)%noahmp36(tile)%smc(1) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             NoahMP36_struc(nest)%noahmp36(tile)%smc(2) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             NoahMP36_struc(nest)%noahmp36(tile)%smc(3) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             NoahMP36_struc(nest)%noahmp36(tile)%smc(4) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                  NOAHMP36_struc(nest)%nsnow+1) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                  NOAHMP36_struc(nest)%nsnow+2) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                  NOAHMP36_struc(nest)%nsnow+3) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             NoahMP36_struc(nest)%noahmp36(tile)%sstc( &
                  NOAHMP36_struc(nest)%nsnow+4) = farray(col,row,ens)
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             NoahMP36_struc(nest)%noahmp36(tile)%wa = farray(col,row,ens)
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             NoahMP36_struc(nest)%noahmp36(tile)%sfcheadrt = &
                  farray(col,row,ens)
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to NoahMP36 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    else
       call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
            msg="Unknown missing value option", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
  end subroutine LIS_EnsFarrayCopyToNoahMP_3_6

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#ifdef SM_NOAHMP_4_0_1
#define METHOD "LIS_EnsFarrayCopyToNoahMP_4_0_1"

  subroutine LIS_EnsFarrayCopyToNoahMP_4_0_1(farray,stdName,nest,missing,rc)
! !ARGUMENTS:
    real(ESMF_KIND_FIELD),intent(in),pointer    :: farray(:,:,:)
    character(*),intent(in)                     :: stdName
    integer,intent(in)                          :: nest
    type(missingval_flag),intent(in)            :: missing
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    if (missing .eq. MISSINGVAL_SKPCPY) then
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%sh2o(1) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%sh2o(2) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%sh2o(3) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%sh2o(4) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%smc(1) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%smc(2) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%smc(3) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%smc(4) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%tslb(1) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%tslb(2) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%tslb(3) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%tslb(4) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%wa = &
                     farray(col,row,ens)
             endif
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp401_struc(nest)%noahmp401(tile)%sfcheadrt = &
                     farray(col,row,ens)
             endif
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to Noahmp401 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    elseif ((missing .eq. MISSINGVAL_IGNORE) .or. &
         (missing .eq. MISSINGVAL_FAIL)) then
       if ((missing .eq. MISSINGVAL_FAIL) .and. &
            any(farray .eq. real(MISSINGVALUE,ESMF_KIND_FIELD))) then
          call ESMF_LogSetError(ESMF_RC_VAL_OUTOFRANGE, &
               msg="Invalid import data "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       endif
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp401_struc(nest)%noahmp401(tile)%sh2o(1) = &
                  farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp401_struc(nest)%noahmp401(tile)%sh2o(2) = &
                  farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp401_struc(nest)%noahmp401(tile)%sh2o(3) = &
                  farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp401_struc(nest)%noahmp401(tile)%sh2o(4) = &
                  farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp401_struc(nest)%noahmp401(tile)%smc(1) = &
                  farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp401_struc(nest)%noahmp401(tile)%smc(2) = &
                  farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp401_struc(nest)%noahmp401(tile)%smc(3) = &
                  farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp401_struc(nest)%noahmp401(tile)%smc(4) = &
                  farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp401_struc(nest)%noahmp401(tile)%tslb(1) = &
                  farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp401_struc(nest)%noahmp401(tile)%tslb(2) = &
                  farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp401_struc(nest)%noahmp401(tile)%tslb(3) = &
                  farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp401_struc(nest)%noahmp401(tile)%tslb(4) = &
                  farray(col,row,ens)
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp401_struc(nest)%noahmp401(tile)%wa = farray(col,row,ens)
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp401_struc(nest)%noahmp401(tile)%sfcheadrt = &
                  farray(col,row,ens)
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to Noahmp401 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    else
       call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
            msg="Unknown missing value option", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
  end subroutine LIS_EnsFarrayCopyToNoahMP_4_0_1

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#ifdef SM_NOAHMP_5_0
#define METHOD "LIS_EnsFarrayCopyToNoahMP_5_0"

  subroutine LIS_EnsFarrayCopyToNoahMP_5_0(farray,stdName,nest,missing,rc)
! !ARGUMENTS:
    real(ESMF_KIND_FIELD),intent(in),pointer    :: farray(:,:,:)
    character(*),intent(in)                     :: stdName
    integer,intent(in)                          :: nest
    type(missingval_flag),intent(in)            :: missing
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    if (missing .eq. MISSINGVAL_SKPCPY) then
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%sh2o(1) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%sh2o(2) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%sh2o(3) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%sh2o(4) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%smc(1) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%smc(2) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%smc(3) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%smc(4) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%tslb(1) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%tslb(2) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%tslb(3) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%tslb(4) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%wa = farray(col,row,ens)
             endif
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                Noahmp50_struc(nest)%noahmp50(tile)%sfcheadrt = &
                     farray(col,row,ens)
             endif
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to Noahmp50 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    elseif ((missing .eq. MISSINGVAL_IGNORE) .or. &
         (missing .eq. MISSINGVAL_FAIL)) then
       if ((missing .eq. MISSINGVAL_FAIL) .and. &
            any(farray .eq. real(MISSINGVALUE,ESMF_KIND_FIELD))) then
          call ESMF_LogSetError(ESMF_RC_VAL_OUTOFRANGE, &
               msg="Invalid import data "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       endif
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp50_struc(nest)%noahmp50(tile)%sh2o(1) = farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp50_struc(nest)%noahmp50(tile)%sh2o(2) = farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp50_struc(nest)%noahmp50(tile)%sh2o(3) = farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp50_struc(nest)%noahmp50(tile)%sh2o(4) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp50_struc(nest)%noahmp50(tile)%smc(1) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp50_struc(nest)%noahmp50(tile)%smc(2) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp50_struc(nest)%noahmp50(tile)%smc(3) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp50_struc(nest)%noahmp50(tile)%smc(4) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp50_struc(nest)%noahmp50(tile)%tslb(1) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp50_struc(nest)%noahmp50(tile)%tslb(2) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp50_struc(nest)%noahmp50(tile)%tslb(3) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp50_struc(nest)%noahmp50(tile)%tslb(4) = farray(col,row,ens)
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp50_struc(nest)%noahmp50(tile)%wa = farray(col,row,ens)
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             Noahmp50_struc(nest)%noahmp50(tile)%sfcheadrt = &
                  farray(col,row,ens)
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to Noahmp50 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    else
       call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
            msg="Unknown missing value option", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
  end subroutine LIS_EnsFarrayCopyToNoahMP_5_0

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#ifdef SM_NOAHMP_5_2
#define METHOD "LIS_EnsFarrayCopyToNoahMP_5_2"

  subroutine LIS_EnsFarrayCopyToNoahMP_5_2(farray,stdName,nest,missing,rc)
! !ARGUMENTS:
    real(ESMF_KIND_FIELD),intent(in),pointer    :: farray(:,:,:)
    character(*),intent(in)                     :: stdName
    integer,intent(in)                          :: nest
    type(missingval_flag),intent(in)            :: missing
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
! !DESCRIPTION:
!  This routine copies from a 2D array to an LIS 1D array
!EOP
    rc = ESMF_SUCCESS
    if (missing .eq. MISSINGVAL_SKPCPY) then
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%sh2o(1) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%sh2o(2) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%sh2o(3) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%sh2o(4) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%smc(1) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%smc(2) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%smc(3) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%smc(4) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%tslb(1) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%tslb(2) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%tslb(3) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%tslb(4) = &
                     farray(col,row,ens)
             endif
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%wa = farray(col,row,ens)
             endif
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             if (farray(col,row,ens) .ne. &
                  real(MISSINGVALUE,ESMF_KIND_FIELD)) then
                noahmp52_struc(nest)%noahmp52(tile)%sfcheadrt = &
                     farray(col,row,ens)
             endif
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to NoahMP52 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    elseif ((missing .eq. MISSINGVAL_IGNORE) .or. &
         (missing .eq. MISSINGVAL_FAIL)) then
       if ((missing .eq. MISSINGVAL_FAIL) .and. &
            any(farray .eq. real(MISSINGVALUE,ESMF_KIND_FIELD))) then
          call ESMF_LogSetError(ESMF_RC_VAL_OUTOFRANGE, &
               msg="Invalid import data "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       endif
       select case (trim(stdName))
       case ('liquid_fraction_of_soil_moisture_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noahmp52_struc(nest)%noahmp52(tile)%sh2o(1) = farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noahmp52_struc(nest)%noahmp52(tile)%sh2o(2) = farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noahmp52_struc(nest)%noahmp52(tile)%sh2o(3) = farray(col,row,ens)
          enddo
       case ('liquid_fraction_of_soil_moisture_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noahmp52_struc(nest)%noahmp52(tile)%sh2o(4) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noahmp52_struc(nest)%noahmp52(tile)%smc(1) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noahmp52_struc(nest)%noahmp52(tile)%smc(2) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noahmp52_struc(nest)%noahmp52(tile)%smc(3) = farray(col,row,ens)
          enddo
       case ('soil_moisture_fraction_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noahmp52_struc(nest)%noahmp52(tile)%smc(4) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_1')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noahmp52_struc(nest)%noahmp52(tile)%tslb(1) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_2')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noahmp52_struc(nest)%noahmp52(tile)%tslb(2) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_3')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noahmp52_struc(nest)%noahmp52(tile)%tslb(3) = farray(col,row,ens)
          enddo
       case ('soil_temperature_layer_4')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noahmp52_struc(nest)%noahmp52(tile)%tslb(4) = farray(col,row,ens)
          enddo
       case ('ground_water_storage')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noahmp52_struc(nest)%noahmp52(tile)%wa = farray(col,row,ens)
          enddo
#ifdef WRF_HYDRO
       case ('surface_water_depth')
          do tile=1,LIS_rc%ntiles(nest)
             col = LIS_domain(nest)%tile(tile)%col
             row = LIS_domain(nest)%tile(tile)%row
             ens = LIS_domain(nest)%tile(tile)%ensem
             noahmp52_struc(nest)%noahmp52(tile)%sfcheadrt = &
                  farray(col,row,ens)
          enddo
#endif
       case default
          call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
               msg="Cannot directly hookup to NoahMP52 "//trim(stdName), &
               line=__LINE__, file=FILENAME, rcToReturn=rc)
          return
       end select
    else
       call ESMF_LogSetError(ESMF_RC_ARG_BAD, &
            msg="Unknown missing value option", &
            line=__LINE__, file=FILENAME, rcToReturn=rc)
       return
    endif
  end subroutine LIS_EnsFarrayCopyToNoahMP_5_2

  !----------------------------------------------------------------------------

#undef METHOD
#endif

#define METHOD "LIS_EnsFarrayI4CopyFromLisFarrayI4"

  subroutine LIS_EnsFarrayI4CopyFromLisFarrayI4(farrayLIS,farray,nest, &
       fillVal,rc)
! !ARGUMENTS:
    integer(ESMF_KIND_I4),intent(in),pointer    :: farrayLIS(:)
    integer(ESMF_KIND_I4),intent(inout),pointer :: farray(:,:,:)
    integer,intent(in)                          :: nest
    real(ESMF_KIND_R4),intent(in),optional      :: fillVal
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
    real(ESMF_KIND_R4)              :: actual_fillVal
! !DESCRIPTION:
!  This routine copies from an LIS 1D array to a 2D array
!EOP
    rc = ESMF_SUCCESS
    if (present(fillVal)) then
       actual_fillVal = fillVal
    else
       actual_fillVal = MISSINGVALUE
    endif

    do tile=1,LIS_rc%ntiles(nest)
       col = LIS_domain(nest)%tile(tile)%col
       row = LIS_domain(nest)%tile(tile)%row
       ens = LIS_domain(nest)%tile(tile)%ensem
       farray(col,row,ens) = farrayLIS(tile)
    enddo
    do row=1,LIS_rc%lnr(nest)
       do col=1,LIS_rc%lnc(nest)
          if(LIS_domain(nest)%gindex(col,row).eq.-1) then
             farray(col,row,:) = actual_fillVal
          end if
       enddo
    enddo
  end subroutine LIS_EnsFarrayI4CopyFromLisFarrayI4

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_EnsFarrayI8CopyFromLisFarrayI8"

  subroutine LIS_EnsFarrayI8CopyFromLisFarrayI8(farrayLIS,farray,nest, &
       fillVal,rc)
! !ARGUMENTS:
    integer(ESMF_KIND_I8),intent(in),pointer    :: farrayLIS(:)
    integer(ESMF_KIND_I8),intent(inout),pointer :: farray(:,:,:)
    integer,intent(in)                          :: nest
    real(ESMF_KIND_R4),intent(in),optional      :: fillVal
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
    real(ESMF_KIND_R4)              :: actual_fillVal
! !DESCRIPTION:
!  This routine copies from an LIS 1D array to a 2D array
!EOP
    rc = ESMF_SUCCESS
    if (present(fillVal)) then
       actual_fillVal = fillVal
    else
       actual_fillVal = MISSINGVALUE
    endif

    do tile=1,LIS_rc%ntiles(nest)
       col = LIS_domain(nest)%tile(tile)%col
       row = LIS_domain(nest)%tile(tile)%row
       ens = LIS_domain(nest)%tile(tile)%ensem
       farray(col,row,ens) = farrayLIS(tile)
    enddo
    do row=1,LIS_rc%lnr(nest)
       do col=1,LIS_rc%lnc(nest)
          if(LIS_domain(nest)%gindex(col,row).eq.-1) then
             farray(col,row,:) = actual_fillVal
          end if
       enddo
    enddo
  end subroutine LIS_EnsFarrayI8CopyFromLisFarrayI8

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_EnsFarrayR8CopyFromLisFarrayR4"

  subroutine LIS_EnsFarrayR8CopyFromLisFarrayR4(farrayLIS,farray,nest, &
       fillVal,rc)
! !ARGUMENTS:
    real(ESMF_KIND_R4),intent(in),pointer       :: farrayLIS(:)
    real(ESMF_KIND_R8),intent(inout),pointer    :: farray(:,:,:)
    integer,intent(in)                          :: nest
    real(ESMF_KIND_R4),intent(in),optional      :: fillVal
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
    real(ESMF_KIND_R4)              :: actual_fillVal
! !DESCRIPTION:
!  This routine copies from an LIS 1D array to a 2D array
!EOP
    rc = ESMF_SUCCESS
    if (present(fillVal)) then
       actual_fillVal = fillVal
    else
       actual_fillVal = MISSINGVALUE
    endif

    do tile=1,LIS_rc%ntiles(nest)
       col = LIS_domain(nest)%tile(tile)%col
       row = LIS_domain(nest)%tile(tile)%row
       ens = LIS_domain(nest)%tile(tile)%ensem
       farray(col,row,ens) = farrayLIS(tile)
    enddo
    do row=1,LIS_rc%lnr(nest)
       do col=1,LIS_rc%lnc(nest)
          if(LIS_domain(nest)%gindex(col,row).eq.-1) then
             farray(col,row,:) = actual_fillVal
          end if
       enddo
    enddo
  end subroutine LIS_EnsFarrayR8CopyFromLisFarrayR4

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_EnsFarrayR4CopyFromLisFarrayR4"

  subroutine LIS_EnsFarrayR4CopyFromLisFarrayR4(farrayLIS,farray,nest, &
       fillVal,rc)
! !ARGUMENTS:
    real(ESMF_KIND_R4),intent(in),pointer       :: farrayLIS(:)
    real(ESMF_KIND_R4),intent(inout),pointer    :: farray(:,:,:)
    integer,intent(in)                          :: nest
    real(ESMF_KIND_R4),intent(in),optional      :: fillVal
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
    real(ESMF_KIND_R4)              :: actual_fillVal
! !DESCRIPTION:
!  This routine copies from an LIS 1D array to a 2D array
!EOP
    rc = ESMF_SUCCESS
    if (present(fillVal)) then
       actual_fillVal = fillVal
    else
       actual_fillVal = MISSINGVALUE
    endif

    do tile=1,LIS_rc%ntiles(nest)
       col = LIS_domain(nest)%tile(tile)%col
       row = LIS_domain(nest)%tile(tile)%row
       ens = LIS_domain(nest)%tile(tile)%ensem
       farray(col,row,ens) = farrayLIS(tile)
    enddo
    do row=1,LIS_rc%lnr(nest)
       do col=1,LIS_rc%lnc(nest)
          if(LIS_domain(nest)%gindex(col,row).eq.-1) then
             farray(col,row,:) = actual_fillVal
          end if
       enddo
    enddo
  end subroutine LIS_EnsFarrayR4CopyFromLisFarrayR4

  !----------------------------------------------------------------------------

#undef METHOD
#define METHOD "LIS_EnsFarrayR8CopyFromLisFarrayR8"

  subroutine LIS_EnsFarrayR8CopyFromLisFarrayR8(farrayLIS,farray,nest, &
       fillVal,rc)
! !ARGUMENTS:
    real(ESMF_KIND_R8),intent(in),pointer       :: farrayLIS(:)
    real(ESMF_KIND_R8),intent(inout),pointer    :: farray(:,:,:)
    integer,intent(in)                          :: nest
    real(ESMF_KIND_R4),intent(in),optional      :: fillVal
    integer,intent(out)                         :: rc
! !LOCAL VARIABLES:
    integer                         :: tile, col, row, ens
    real(ESMF_KIND_R4)              :: actual_fillVal
! !DESCRIPTION:
!  This routine copies from an LIS 1D array to a 2D array
!EOP
    rc = ESMF_SUCCESS
    if (present(fillVal)) then
       actual_fillVal = fillVal
    else
       actual_fillVal = MISSINGVALUE
    endif

    do tile=1,LIS_rc%ntiles(nest)
       col = LIS_domain(nest)%tile(tile)%col
       row = LIS_domain(nest)%tile(tile)%row
       ens = LIS_domain(nest)%tile(tile)%ensem
       farray(col,row,ens) = farrayLIS(tile)
    enddo
    do row=1,LIS_rc%lnr(nest)
       do col=1,LIS_rc%lnc(nest)
          if(LIS_domain(nest)%gindex(col,row).eq.-1) then
             farray(col,row,:) = actual_fillVal
          end if
       enddo
    enddo
  end subroutine LIS_EnsFarrayR8CopyFromLisFarrayR8

end module LIS_NUOPC_DataCopy
