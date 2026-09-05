! [YC DEV03 BEGIN] Standalone SCRIP Grid loading
program test_ESMFGrid_from_SCRIP
  use iso_fortran_env, only : int64
  use ESMF

  implicit none

  include 'mpif.h'

  type(ESMF_VM) :: vm
  type(ESMF_Grid) :: grid
  type(ESMF_Field) :: center_field
  integer :: rc
  integer :: local_pet
  integer :: pet_count
  integer :: center_lbound(2)
  integer :: center_ubound(2)
  integer :: corner_lbound(2)
  integer :: corner_ubound(2)
  integer(int64) :: local_center_count
  integer(int64) :: global_center_count
  integer :: mpi_rc
  real(ESMF_KIND_R8), pointer :: center_values(:,:)
  real(ESMF_KIND_R8), pointer :: center_lon(:,:)
  real(ESMF_KIND_R8), pointer :: center_lat(:,:)
  real(ESMF_KIND_R8), pointer :: corner_lon(:,:)
  real(ESMF_KIND_R8), pointer :: corner_lat(:,:)
  character(len=4096) :: grid_filename

  call ESMF_Initialize(logkindflag=ESMF_LOGKIND_MULTI, rc=rc)
  call require_success(rc, "ESMF_Initialize")

  call ESMF_VMGetCurrent(vm, rc=rc)
  call require_success(rc, "ESMF_VMGetCurrent")
  call ESMF_VMGet(vm, localPet=local_pet, petCount=pet_count, rc=rc)
  call require_success(rc, "ESMF_VMGet")

  call get_command_argument(1, grid_filename)
  if (len_trim(grid_filename) == 0) then
    if (local_pet == 0) write(*,'(a)') "Usage: test_ESMFGrid_from_SCRIP SCRIP_FILE"
    call ESMF_Finalize(endflag=ESMF_END_ABORT)
  end if

  if (local_pet == 0) then
    write(*,'(a)') "Loading SCRIP Grid: "//trim(grid_filename)
    write(*,'(a,i0)') "MPI PET count: ", pet_count
  end if

  call ESMF_VMLogMemInfo("Before ESMF_GridCreate from SCRIP")
  grid = ESMF_GridCreate( &
       filename=trim(grid_filename), &
       fileformat=ESMF_FILEFORMAT_SCRIP, &
       isSphere=.true., &
       addCornerStagger=.true., &
       rc=rc)
  call require_success(rc, "ESMF_GridCreate")
  call ESMF_VMLogMemInfo("After ESMF_GridCreate from SCRIP")

  call ESMF_GridGet( &
       grid, &
       localDE=0, &
       staggerloc=ESMF_STAGGERLOC_CENTER, &
       exclusiveLBound=center_lbound, &
       exclusiveUBound=center_ubound, &
       rc=rc)
  call require_success(rc, "ESMF_GridGet center bounds")

  call ESMF_GridGetCoord( &
       grid, &
       coordDim=1, &
       staggerloc=ESMF_STAGGERLOC_CENTER, &
       localDE=0, &
       farrayPtr=center_lon, &
       rc=rc)
  call require_success(rc, "ESMF_GridGetCoord center longitude")

  call ESMF_GridGetCoord( &
       grid, &
       coordDim=2, &
       staggerloc=ESMF_STAGGERLOC_CENTER, &
       localDE=0, &
       farrayPtr=center_lat, &
       rc=rc)
  call require_success(rc, "ESMF_GridGetCoord center latitude")

  call ESMF_GridGetCoord( &
       grid, &
       coordDim=1, &
       staggerloc=ESMF_STAGGERLOC_CORNER, &
       localDE=0, &
       farrayPtr=corner_lon, &
       exclusiveLBound=corner_lbound, &
       exclusiveUBound=corner_ubound, &
       rc=rc)
  call require_success(rc, "ESMF_GridGetCoord corner longitude")

  call ESMF_GridGetCoord( &
       grid, &
       coordDim=2, &
       staggerloc=ESMF_STAGGERLOC_CORNER, &
       localDE=0, &
       farrayPtr=corner_lat, &
       rc=rc)
  call require_success(rc, "ESMF_GridGetCoord corner latitude")

  center_field = ESMF_FieldCreate( &
       grid, &
       ESMF_TYPEKIND_R8, &
       staggerloc=ESMF_STAGGERLOC_CENTER, &
       rc=rc)
  call require_success(rc, "ESMF_FieldCreate")
  call ESMF_VMLogMemInfo("After center ESMF_FieldCreate")

  call ESMF_FieldGet(center_field, localDE=0, farrayPtr=center_values, rc=rc)
  call require_success(rc, "ESMF_FieldGet")

  local_center_count = int(size(center_values, 1), int64) * &
                       int(size(center_values, 2), int64)
  call MPI_Allreduce( &
       local_center_count, global_center_count, 1, MPI_INTEGER8, MPI_SUM, &
       MPI_COMM_WORLD, mpi_rc)
  if (mpi_rc /= 0) then
    write(*,'(a,i0,a,i0)') "PET ", local_pet, " failed: MPI_Allreduce rc=", mpi_rc
    call ESMF_Finalize(endflag=ESMF_END_ABORT)
  end if
  write(*,'(a,i0,a,2(i0,1x),a,2(i0,1x),a,i0)') &
       "PET ", local_pet, &
       " center bounds ", center_lbound, &
       " to ", center_ubound, &
       " local cells ", local_center_count

  if (local_pet == 0) then
    write(*,'(a,i0)') "Global center-cell count: ", global_center_count
    write(*,'(a,2(es24.16,1x))') "PET 0 first center lon/lat: ", &
         center_lon(center_lbound(1),center_lbound(2)), &
         center_lat(center_lbound(1),center_lbound(2))
    write(*,'(a,2(i0,1x))') "PET 0 corner lower bounds: ", corner_lbound
    write(*,'(a,2(i0,1x))') "PET 0 corner upper bounds: ", corner_ubound
    write(*,'(a,2(es24.16,1x))') "PET 0 first corner lon/lat: ", &
         corner_lon(corner_lbound(1),corner_lbound(2)), &
         corner_lat(corner_lbound(1),corner_lbound(2))
  end if

  call ESMF_FieldDestroy(center_field, rc=rc)
  call require_success(rc, "ESMF_FieldDestroy")
  call ESMF_GridDestroy(grid, rc=rc)
  call require_success(rc, "ESMF_GridDestroy")

  if (local_pet == 0) write(*,'(a)') "PASS: SCRIP Grid loaded with center and corner staggers."
  call ESMF_Finalize(rc=rc)

contains

  subroutine require_success(status, operation)
    integer, intent(in) :: status
    character(len=*), intent(in) :: operation

    if (status /= ESMF_SUCCESS) then
      write(*,'(a,i0,2a,i0)') "PET ", local_pet, " failed: ", trim(operation), status
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
    end if
  end subroutine require_success

end program test_ESMFGrid_from_SCRIP
! [YC DEV03 END]
