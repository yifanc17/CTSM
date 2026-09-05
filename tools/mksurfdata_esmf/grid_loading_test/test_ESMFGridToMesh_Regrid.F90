! [YC DEV03 BEGIN] Standalone conservative Grid-to-Mesh validation
program test_ESMFGridToMesh_Regrid
  use iso_fortran_env, only : int64
  use ESMF

  implicit none

  include 'mpif.h'

  real(ESMF_KIND_R8), parameter :: coverage_tolerance = 1.0e-8_ESMF_KIND_R8
  real(ESMF_KIND_R8), parameter :: comparison_tolerance = 1.0e-12_ESMF_KIND_R8

  type(ESMF_VM) :: vm
  type(ESMF_Grid) :: source_grid
  type(ESMF_Mesh) :: destination_mesh
  type(ESMF_Field) :: source_field
  type(ESMF_Field) :: destination_field
  type(ESMF_Field) :: destination_fraction_field
  type(ESMF_RouteHandle) :: route_handle
  real(ESMF_KIND_R8), pointer :: source_values(:,:)
  real(ESMF_KIND_R8), pointer :: destination_values(:)
  real(ESMF_KIND_R8), pointer :: destination_fractions(:)
  integer :: rc
  integer :: mpi_rc
  integer :: local_pet
  integer :: pet_count
  integer(int64) :: local_source_count
  integer(int64) :: global_source_count
  integer(int64) :: local_destination_count
  integer(int64) :: global_destination_count
  integer(int64) :: local_mapped_count
  integer(int64) :: global_mapped_count
  integer(int64) :: local_full_coverage_count
  integer(int64) :: global_full_coverage_count
  real(ESMF_KIND_R8) :: local_min_fraction
  real(ESMF_KIND_R8) :: global_min_fraction
  real(ESMF_KIND_R8) :: local_max_fraction
  real(ESMF_KIND_R8) :: global_max_fraction
  real(ESMF_KIND_R8) :: local_max_comparison_error
  real(ESMF_KIND_R8) :: global_max_comparison_error
  character(len=4096) :: source_filename
  character(len=4096) :: destination_filename
  character(len=64) :: coverage_option
  logical :: require_full_coverage

  call ESMF_Initialize(logkindflag=ESMF_LOGKIND_MULTI, rc=rc)
  call require_success(rc, "ESMF_Initialize")

  call ESMF_VMGetCurrent(vm, rc=rc)
  call require_success(rc, "ESMF_VMGetCurrent")
  call ESMF_VMGet(vm, localPet=local_pet, petCount=pet_count, rc=rc)
  call require_success(rc, "ESMF_VMGet")

  call get_command_argument(1, source_filename)
  call get_command_argument(2, destination_filename)
  call get_command_argument(3, coverage_option)
  require_full_coverage = trim(coverage_option) == "--require-full-coverage"

  if (len_trim(source_filename) == 0 .or. len_trim(destination_filename) == 0) then
    if (local_pet == 0) then
      write(*,'(a)') "Usage: test_ESMFGridToMesh_Regrid SCRIP_FILE ESMFMESH_FILE [--require-full-coverage]"
    end if
    call ESMF_Finalize(endflag=ESMF_END_ABORT)
  end if

  if (len_trim(coverage_option) > 0 .and. .not. require_full_coverage) then
    if (local_pet == 0) write(*,'(2a)') "Unknown option: ", trim(coverage_option)
    call ESMF_Finalize(endflag=ESMF_END_ABORT)
  end if

  if (local_pet == 0) then
    write(*,'(2a)') "Source SCRIP Grid: ", trim(source_filename)
    write(*,'(2a)') "Destination ESMF Mesh: ", trim(destination_filename)
    write(*,'(a,i0)') "MPI PET count: ", pet_count
    write(*,'(a,l1)') "Require full destination coverage: ", require_full_coverage
  end if

  call ESMF_VMLogMemInfo("Before source ESMF_GridCreate")
  source_grid = ESMF_GridCreate( &
       filename=trim(source_filename), &
       fileformat=ESMF_FILEFORMAT_SCRIP, &
       isSphere=.true., &
       addCornerStagger=.true., &
       rc=rc)
  call require_success(rc, "source ESMF_GridCreate")
  call ESMF_VMLogMemInfo("After source ESMF_GridCreate")

  call ESMF_VMLogMemInfo("Before destination ESMF_MeshCreate")
  destination_mesh = ESMF_MeshCreate( &
       filename=trim(destination_filename), &
       fileformat=ESMF_FILEFORMAT_ESMFMESH, &
       rc=rc)
  call require_success(rc, "destination ESMF_MeshCreate")
  call ESMF_VMLogMemInfo("After destination ESMF_MeshCreate")

  source_field = ESMF_FieldCreate( &
       source_grid, &
       ESMF_TYPEKIND_R8, &
       staggerloc=ESMF_STAGGERLOC_CENTER, &
       name="source_constant_one", &
       rc=rc)
  call require_success(rc, "source ESMF_FieldCreate")

  destination_field = ESMF_FieldCreate( &
       destination_mesh, &
       ESMF_TYPEKIND_R8, &
       meshloc=ESMF_MESHLOC_ELEMENT, &
       name="destination_constant_one", &
       rc=rc)
  call require_success(rc, "destination ESMF_FieldCreate")

  destination_fraction_field = ESMF_FieldCreate( &
       destination_mesh, &
       ESMF_TYPEKIND_R8, &
       meshloc=ESMF_MESHLOC_ELEMENT, &
       name="destination_fraction", &
       rc=rc)
  call require_success(rc, "destination fraction ESMF_FieldCreate")

  call ESMF_FieldGet(source_field, localDE=0, farrayPtr=source_values, rc=rc)
  call require_success(rc, "source ESMF_FieldGet")
  source_values = 1.0_ESMF_KIND_R8

  call ESMF_FieldGet(destination_field, localDE=0, farrayPtr=destination_values, rc=rc)
  call require_success(rc, "destination ESMF_FieldGet")
  destination_values = 0.0_ESMF_KIND_R8

  call ESMF_FieldGet( &
       destination_fraction_field, &
       localDE=0, &
       farrayPtr=destination_fractions, &
       rc=rc)
  call require_success(rc, "destination fraction ESMF_FieldGet")
  destination_fractions = 0.0_ESMF_KIND_R8

  local_source_count = int(size(source_values, 1), int64) * &
                       int(size(source_values, 2), int64)
  local_destination_count = int(size(destination_values), int64)

  call ESMF_VMLogMemInfo("Before ESMF_FieldRegridStore")
  call ESMF_FieldRegridStore( &
       source_field, &
       destination_field, &
       routehandle=route_handle, &
       regridmethod=ESMF_REGRIDMETHOD_CONSERVE, &
       normtype=ESMF_NORMTYPE_DSTAREA, &
       ignoreDegenerate=.true., &
       unmappedaction=ESMF_UNMAPPEDACTION_IGNORE, &
       dstFracField=destination_fraction_field, &
       rc=rc)
  call require_success(rc, "ESMF_FieldRegridStore")
  call ESMF_VMLogMemInfo("After ESMF_FieldRegridStore")

  call ESMF_FieldRegrid( &
       source_field, &
       destination_field, &
       routehandle=route_handle, &
       termorderflag=ESMF_TERMORDER_SRCSEQ, &
       zeroregion=ESMF_REGION_TOTAL, &
       rc=rc)
  call require_success(rc, "ESMF_FieldRegrid")

  call ESMF_FieldGet(destination_field, localDE=0, farrayPtr=destination_values, rc=rc)
  call require_success(rc, "destination ESMF_FieldGet after regrid")
  call ESMF_FieldGet( &
       destination_fraction_field, &
       localDE=0, &
       farrayPtr=destination_fractions, &
       rc=rc)
  call require_success(rc, "destination fraction ESMF_FieldGet after regrid")

  local_mapped_count = count(destination_fractions > coverage_tolerance, kind=int64)
  local_full_coverage_count = count( &
       destination_fractions >= 1.0_ESMF_KIND_R8 - coverage_tolerance, &
       kind=int64)
  local_min_fraction = minval(destination_fractions)
  local_max_fraction = maxval(destination_fractions)
  local_max_comparison_error = maxval(abs(destination_values - destination_fractions))

  call reduce_sum_int64(local_source_count, global_source_count)
  call reduce_sum_int64(local_destination_count, global_destination_count)
  call reduce_sum_int64(local_mapped_count, global_mapped_count)
  call reduce_sum_int64(local_full_coverage_count, global_full_coverage_count)
  call reduce_min_real8(local_min_fraction, global_min_fraction)
  call reduce_max_real8(local_max_fraction, global_max_fraction)
  call reduce_max_real8(local_max_comparison_error, global_max_comparison_error)

  if (local_pet == 0) then
    write(*,'(a,i0)') "Global source center-cell count: ", global_source_count
    write(*,'(a,i0)') "Global destination element count: ", global_destination_count
    write(*,'(a,i0)') "Mapped destination elements: ", global_mapped_count
    write(*,'(a,i0)') "Fully covered destination elements: ", global_full_coverage_count
    write(*,'(a,es24.16)') "Minimum destination fraction: ", global_min_fraction
    write(*,'(a,es24.16)') "Maximum destination fraction: ", global_max_fraction
    write(*,'(a,es24.16)') "Maximum abs(value - destination fraction): ", &
         global_max_comparison_error
  end if

  if (global_mapped_count == 0_int64) then
    call fail_test("No destination elements were mapped")
  end if
  if (global_min_fraction < -coverage_tolerance .or. &
      global_max_fraction > 1.0_ESMF_KIND_R8 + coverage_tolerance) then
    call fail_test("Destination fractions are outside the expected [0, 1] range")
  end if
  if (global_max_comparison_error > comparison_tolerance) then
    call fail_test("A constant-one field does not match the DSTAREA destination fraction")
  end if
  if (require_full_coverage .and. &
      global_full_coverage_count /= global_destination_count) then
    call fail_test("The source Grid does not fully cover every destination element")
  end if

  call ESMF_RouteHandleDestroy(route_handle, rc=rc)
  call require_success(rc, "ESMF_RouteHandleDestroy")
  call ESMF_FieldDestroy(source_field, rc=rc)
  call require_success(rc, "source ESMF_FieldDestroy")
  call ESMF_FieldDestroy(destination_field, rc=rc)
  call require_success(rc, "destination ESMF_FieldDestroy")
  call ESMF_FieldDestroy(destination_fraction_field, rc=rc)
  call require_success(rc, "destination fraction ESMF_FieldDestroy")
  call ESMF_GridDestroy(source_grid, rc=rc)
  call require_success(rc, "ESMF_GridDestroy")
  call ESMF_MeshDestroy(destination_mesh, rc=rc)
  call require_success(rc, "ESMF_MeshDestroy")

  if (local_pet == 0) then
    write(*,'(a)') "PASS: conservative SCRIP Grid-to-ESMF Mesh regridding is functional."
  end if
  call ESMF_Finalize(rc=rc)

contains

  subroutine reduce_sum_int64(local_value, global_value)
    integer(int64), intent(in) :: local_value
    integer(int64), intent(out) :: global_value

    call MPI_Allreduce( &
         local_value, global_value, 1, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpi_rc)
    call require_mpi_success("MPI_Allreduce integer sum")
  end subroutine reduce_sum_int64

  subroutine reduce_min_real8(local_value, global_value)
    real(ESMF_KIND_R8), intent(in) :: local_value
    real(ESMF_KIND_R8), intent(out) :: global_value

    call MPI_Allreduce( &
         local_value, global_value, 1, MPI_DOUBLE_PRECISION, MPI_MIN, &
         MPI_COMM_WORLD, mpi_rc)
    call require_mpi_success("MPI_Allreduce real minimum")
  end subroutine reduce_min_real8

  subroutine reduce_max_real8(local_value, global_value)
    real(ESMF_KIND_R8), intent(in) :: local_value
    real(ESMF_KIND_R8), intent(out) :: global_value

    call MPI_Allreduce( &
         local_value, global_value, 1, MPI_DOUBLE_PRECISION, MPI_MAX, &
         MPI_COMM_WORLD, mpi_rc)
    call require_mpi_success("MPI_Allreduce real maximum")
  end subroutine reduce_max_real8

  subroutine require_mpi_success(operation)
    character(len=*), intent(in) :: operation

    if (mpi_rc /= MPI_SUCCESS) then
      write(*,'(a,i0,2a,i0)') "PET ", local_pet, " failed: ", trim(operation), mpi_rc
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
    end if
  end subroutine require_mpi_success

  subroutine require_success(status, operation)
    integer, intent(in) :: status
    character(len=*), intent(in) :: operation

    if (status /= ESMF_SUCCESS) then
      write(*,'(a,i0,2a,i0)') "PET ", local_pet, " failed: ", trim(operation), status
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
    end if
  end subroutine require_success

  subroutine fail_test(message)
    character(len=*), intent(in) :: message

    if (local_pet == 0) write(*,'(2a)') "FAIL: ", trim(message)
    call ESMF_Finalize(endflag=ESMF_END_ABORT)
  end subroutine fail_test

end program test_ESMFGridToMesh_Regrid
! [YC DEV03 END]
