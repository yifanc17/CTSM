! [YC DEV03 BEGIN] Real percentage validation; optional DEV04 lifecycle test
program test_ESMFGridToMesh_PCTUrban
  use iso_fortran_env, only : int64
  use ieee_arithmetic, only : ieee_is_finite
  use ESMF
  use pio

  implicit none

  include 'mpif.h'

  real(ESMF_KIND_R8), parameter :: coordinate_tolerance = 1.0e-10_ESMF_KIND_R8
  real(ESMF_KIND_R8), parameter :: coverage_tolerance = 1.0e-8_ESMF_KIND_R8
  real(ESMF_KIND_R8), parameter :: value_tolerance = 1.0e-8_ESMF_KIND_R8
  real(ESMF_KIND_R8), parameter :: conservation_tolerance = 1.0e-8_ESMF_KIND_R8
  type(ESMF_VM) :: vm
  type(ESMF_Grid) :: source_grid
  type(ESMF_Mesh) :: destination_mesh
  type(ESMF_Mesh) :: post_regrid_mesh
  type(ESMF_DistGrid) :: source_distgrid
  type(ESMF_Field) :: source_field
  type(ESMF_Field) :: source_area_field
  type(ESMF_Field) :: destination_field
  type(ESMF_Field) :: destination_fraction_field
  type(ESMF_Field) :: destination_area_field
  type(ESMF_RouteHandle) :: route_handle
  type(iosystem_desc_t) :: pio_system
  type(file_desc_t) :: data_file
  type(io_desc_t) :: data_decomposition
  type(var_desc_t) :: pct_urban_variable
  type(var_desc_t) :: landmask_variable
  type(var_desc_t) :: longitude_variable
  type(var_desc_t) :: latitude_variable
  real(ESMF_KIND_R8), pointer :: source_values(:,:)
  real(ESMF_KIND_R8), pointer :: source_longitudes(:,:)
  real(ESMF_KIND_R8), pointer :: source_latitudes(:,:)
  real(ESMF_KIND_R8), pointer :: source_areas(:,:)
  real(ESMF_KIND_R8), pointer :: destination_values(:)
  real(ESMF_KIND_R8), pointer :: destination_fractions(:)
  real(ESMF_KIND_R8), pointer :: destination_areas(:)
  real(ESMF_KIND_R8), allocatable :: pct_urban(:)
  real(ESMF_KIND_R8), allocatable :: landmask(:)
  real(ESMF_KIND_R8), allocatable :: file_longitudes(:)
  real(ESMF_KIND_R8), allocatable :: file_latitudes(:)
  real(ESMF_KIND_R4), allocatable :: read_buffer_real4(:)
  integer, allocatable :: source_sequence_indices(:)
  integer :: rc
  integer :: pio_rc
  integer :: mpi_rc
  integer :: mpi_communicator
  integer :: local_pet
  integer :: pet_count
  integer :: argument_count
  integer :: tasks_per_node
  integer :: pio_task_count
  integer :: local_source_count
  integer :: longitude_count
  integer :: latitude_count
  integer :: longitude_dimension
  integer :: latitude_dimension
  integer :: pct_urban_type
  integer :: landmask_type
  integer :: longitude_type
  integer :: latitude_type
  integer :: pct_urban_dimension_count
  integer :: landmask_dimension_count
  integer :: pct_urban_dimension_ids(2)
  integer :: landmask_dimension_ids(2)
  character(len=128) :: pct_urban_dimension_names(2)
  character(len=128) :: landmask_dimension_names(2)
  integer :: center_i
  integer :: center_j
  integer :: sequence_position
  integer :: longitude_index
  integer :: latitude_index
  integer(int64) :: local_active_count
  integer(int64) :: global_active_count
  integer(int64) :: global_source_count
  integer(int64) :: local_nonfinite_landmask_count
  integer(int64) :: global_nonfinite_landmask_count
  integer(int64) :: local_nonfinite_pct_count
  integer(int64) :: global_nonfinite_pct_count
  integer(int64) :: local_nonfinite_destination_count
  integer(int64) :: global_nonfinite_destination_count
  integer(int64) :: local_destination_count
  integer(int64) :: global_destination_count
  integer(int64) :: local_mapped_count
  integer(int64) :: global_mapped_count
  integer(int64) :: local_full_coverage_count
  integer(int64) :: global_full_coverage_count
  real(ESMF_KIND_R8) :: local_coordinate_error
  real(ESMF_KIND_R8) :: global_coordinate_error
  real(ESMF_KIND_R8) :: local_source_minimum
  real(ESMF_KIND_R8) :: global_source_minimum
  real(ESMF_KIND_R8) :: local_source_maximum
  real(ESMF_KIND_R8) :: global_source_maximum
  real(ESMF_KIND_R8) :: local_destination_minimum
  real(ESMF_KIND_R8) :: global_destination_minimum
  real(ESMF_KIND_R8) :: local_destination_maximum
  real(ESMF_KIND_R8) :: global_destination_maximum
  real(ESMF_KIND_R8) :: local_minimum_fraction
  real(ESMF_KIND_R8) :: global_minimum_fraction
  real(ESMF_KIND_R8) :: local_maximum_fraction
  real(ESMF_KIND_R8) :: global_maximum_fraction
  real(ESMF_KIND_R8) :: local_source_integral
  real(ESMF_KIND_R8) :: global_source_integral
  real(ESMF_KIND_R8) :: local_destination_integral
  real(ESMF_KIND_R8) :: global_destination_integral
  real(ESMF_KIND_R8) :: relative_conservation_error
  character(len=4096) :: source_filename
  character(len=4096) :: data_filename
  character(len=4096) :: destination_filename
  character(len=4096) :: post_regrid_data_filename
  character(len=4096) :: post_regrid_mesh_filename
  logical :: run_lifecycle_test

  call ESMF_Initialize(logkindflag=ESMF_LOGKIND_MULTI, vm=vm, rc=rc)
  call require_esmf_success(rc, "ESMF_Initialize")

  call ESMF_VMGet( &
       vm, &
       mpiCommunicator=mpi_communicator, &
       localPet=local_pet, &
       petCount=pet_count, &
       ssiLocalPetCount=tasks_per_node, &
       rc=rc)
  call require_esmf_success(rc, "ESMF_VMGet")

  argument_count = command_argument_count()
  run_lifecycle_test = argument_count == 5
  call get_command_argument(1, source_filename)
  call get_command_argument(2, data_filename)
  call get_command_argument(3, destination_filename)
  call get_command_argument(4, post_regrid_data_filename)
  call get_command_argument(5, post_regrid_mesh_filename)
  if ((argument_count /= 3 .and. .not. run_lifecycle_test) .or. &
      len_trim(source_filename) == 0 .or. &
      len_trim(data_filename) == 0 .or. &
      len_trim(destination_filename) == 0 .or. &
      (run_lifecycle_test .and. &
       (len_trim(post_regrid_data_filename) == 0 .or. &
        len_trim(post_regrid_mesh_filename) == 0))) then
    if (local_pet == 0) then
      write(*,'(a)') &
           "Usage: test_ESMFGridToMesh_PCTUrban SCRIP_FILE URBAN_DATA_FILE " // &
           "DESTINATION_ESMFMESH_FILE [POST_REGRID_DATA_FILE POST_REGRID_ESMFMESH_FILE]"
    end if
    call ESMF_Finalize(endflag=ESMF_END_ABORT)
  end if

  if (local_pet == 0) then
    write(*,'(2a)') "Source SCRIP Grid: ", trim(source_filename)
    write(*,'(2a)') "Urban data file: ", trim(data_filename)
    write(*,'(2a)') "Destination ESMF Mesh: ", trim(destination_filename)
    if (run_lifecycle_test) then
      write(*,'(2a)') "Post-regrid data file: ", &
           trim(post_regrid_data_filename)
      write(*,'(2a)') "Post-regrid ESMF Mesh: ", &
           trim(post_regrid_mesh_filename)
    end if
    write(*,'(a,i0)') "MPI PET count: ", pet_count
  end if

  call ESMF_VMLogMemInfo("Before source ESMF_GridCreate")
  source_grid = ESMF_GridCreate( &
       filename=trim(source_filename), &
       fileformat=ESMF_FILEFORMAT_SCRIP, &
       isSphere=.true., &
       addCornerStagger=.true., &
       rc=rc)
  call require_esmf_success(rc, "source ESMF_GridCreate")
  call ESMF_VMLogMemInfo("After source ESMF_GridCreate")

  destination_mesh = ESMF_MeshCreate( &
       filename=trim(destination_filename), &
       fileformat=ESMF_FILEFORMAT_ESMFMESH, &
       rc=rc)
  call require_esmf_success(rc, "destination ESMF_MeshCreate")

  call ESMF_GridGet(source_grid, distgrid=source_distgrid, rc=rc)
  call require_esmf_success(rc, "ESMF_GridGet DistGrid")
  call ESMF_DistGridGet( &
       source_distgrid, &
       localDE=0, &
       elementCount=local_source_count, &
       rc=rc)
  call require_esmf_success(rc, "ESMF_DistGridGet element count")
  call reduce_sum_int64(int(local_source_count, int64), global_source_count)

  allocate(source_sequence_indices(local_source_count))
  call ESMF_DistGridGet( &
       source_distgrid, &
       localDE=0, &
       seqIndexList=source_sequence_indices, &
       rc=rc)
  call require_esmf_success(rc, "ESMF_DistGridGet sequence indices")

  call ESMF_GridGetCoord( &
       source_grid, &
       coordDim=1, &
       staggerloc=ESMF_STAGGERLOC_CENTER, &
       localDE=0, &
       farrayPtr=source_longitudes, &
       rc=rc)
  call require_esmf_success(rc, "ESMF_GridGetCoord center longitude")
  call ESMF_GridGetCoord( &
       source_grid, &
       coordDim=2, &
       staggerloc=ESMF_STAGGERLOC_CENTER, &
       localDE=0, &
       farrayPtr=source_latitudes, &
       rc=rc)
  call require_esmf_success(rc, "ESMF_GridGetCoord center latitude")
  if (size(source_longitudes) /= local_source_count) then
    call fail_test("Grid center size does not match its DistGrid element count")
  end if

  tasks_per_node = max(1, tasks_per_node)
  pio_task_count = max(1, pet_count / tasks_per_node)
  call pio_init( &
       local_pet, &
       mpi_communicator, &
       pio_task_count, &
       0, &
       tasks_per_node, &
       PIO_REARR_SUBSET, &
       pio_system)

  pio_rc = pio_openfile( &
       pio_system, &
       data_file, &
       PIO_IOTYPE_NETCDF4P, &
       trim(data_filename), &
       PIO_NOWRITE)
  call require_pio_success(pio_rc, "pio_openfile")

  pio_rc = pio_inq_dimid(data_file, "lon", longitude_dimension)
  call require_pio_success(pio_rc, "pio_inq_dimid lon")
  pio_rc = pio_inq_dimid(data_file, "lat", latitude_dimension)
  call require_pio_success(pio_rc, "pio_inq_dimid lat")
  pio_rc = pio_inq_dimlen(data_file, longitude_dimension, longitude_count)
  call require_pio_success(pio_rc, "pio_inq_dimlen lon")
  pio_rc = pio_inq_dimlen(data_file, latitude_dimension, latitude_count)
  call require_pio_success(pio_rc, "pio_inq_dimlen lat")

  if (int(longitude_count, int64) * int(latitude_count, int64) /= &
      global_source_count) then
    call fail_test("Urban data dimensions do not match the global Grid cell count")
  end if

  pio_rc = pio_inq_varid(data_file, "PCT_URBAN", pct_urban_variable)
  call require_pio_success(pio_rc, "pio_inq_varid PCT_URBAN")
  pio_rc = pio_inq_varid(data_file, "LANDMASK", landmask_variable)
  call require_pio_success(pio_rc, "pio_inq_varid LANDMASK")
  pio_rc = pio_inq_varid(data_file, "lon", longitude_variable)
  call require_pio_success(pio_rc, "pio_inq_varid lon")
  pio_rc = pio_inq_varid(data_file, "lat", latitude_variable)
  call require_pio_success(pio_rc, "pio_inq_varid lat")

  pio_rc = pio_inq_vartype(data_file, pct_urban_variable, pct_urban_type)
  call require_pio_success(pio_rc, "pio_inq_vartype PCT_URBAN")
  pio_rc = pio_inq_vartype(data_file, landmask_variable, landmask_type)
  call require_pio_success(pio_rc, "pio_inq_vartype LANDMASK")
  pio_rc = pio_inq_vartype(data_file, longitude_variable, longitude_type)
  call require_pio_success(pio_rc, "pio_inq_vartype lon")
  pio_rc = pio_inq_vartype(data_file, latitude_variable, latitude_type)
  call require_pio_success(pio_rc, "pio_inq_vartype lat")

  pio_rc = pio_inq_varndims( &
       data_file, pct_urban_variable, pct_urban_dimension_count)
  call require_pio_success(pio_rc, "pio_inq_varndims PCT_URBAN")
  pio_rc = pio_inq_varndims( &
       data_file, landmask_variable, landmask_dimension_count)
  call require_pio_success(pio_rc, "pio_inq_varndims LANDMASK")
  if (pct_urban_dimension_count /= 2 .or. landmask_dimension_count /= 2) then
    call fail_test("PCT_URBAN and LANDMASK must both have lon and lat dimensions")
  end if
  pio_rc = pio_inq_vardimid( &
       data_file, pct_urban_variable, pct_urban_dimension_ids)
  call require_pio_success(pio_rc, "pio_inq_vardimid PCT_URBAN")
  pio_rc = pio_inq_vardimid( &
       data_file, landmask_variable, landmask_dimension_ids)
  call require_pio_success(pio_rc, "pio_inq_vardimid LANDMASK")
  do center_i = 1, 2
    pio_rc = pio_inq_dimname( &
         data_file, pct_urban_dimension_ids(center_i), &
         pct_urban_dimension_names(center_i))
    call require_pio_success(pio_rc, "pio_inq_dimname PCT_URBAN")
    pio_rc = pio_inq_dimname( &
         data_file, landmask_dimension_ids(center_i), &
         landmask_dimension_names(center_i))
    call require_pio_success(pio_rc, "pio_inq_dimname LANDMASK")
  end do
  if (trim(pct_urban_dimension_names(1)) /= "lon" .or. &
      trim(pct_urban_dimension_names(2)) /= "lat" .or. &
      trim(landmask_dimension_names(1)) /= "lon" .or. &
      trim(landmask_dimension_names(2)) /= "lat") then
    call fail_test("PIO does not expose PCT_URBAN and LANDMASK in lon-lat order")
  end if

  if (pct_urban_type /= PIO_REAL .or. landmask_type /= PIO_REAL) then
    call fail_test("PCT_URBAN and LANDMASK must both be 32-bit floating-point variables")
  end if
  if (longitude_type /= PIO_DOUBLE .or. latitude_type /= PIO_DOUBLE) then
    call fail_test("lon and lat must both be 64-bit floating-point variables")
  end if

  call pio_initdecomp( &
       pio_system, &
       PIO_REAL, &
       (/longitude_count, latitude_count/), &
       source_sequence_indices, &
       data_decomposition)

  allocate(read_buffer_real4(local_source_count))
  allocate(pct_urban(local_source_count))
  allocate(landmask(local_source_count))

  call pio_read_darray( &
       data_file, &
       pct_urban_variable, &
       data_decomposition, &
       read_buffer_real4, &
       pio_rc)
  call require_pio_success(pio_rc, "pio_read_darray PCT_URBAN")
  pct_urban = real(read_buffer_real4, ESMF_KIND_R8)

  call pio_read_darray( &
       data_file, &
       landmask_variable, &
       data_decomposition, &
       read_buffer_real4, &
       pio_rc)
  call require_pio_success(pio_rc, "pio_read_darray LANDMASK")
  landmask = real(read_buffer_real4, ESMF_KIND_R8)
  deallocate(read_buffer_real4)

  allocate(file_longitudes(longitude_count))
  allocate(file_latitudes(latitude_count))
  pio_rc = pio_get_var(data_file, longitude_variable, file_longitudes)
  call require_pio_success(pio_rc, "pio_get_var lon")
  pio_rc = pio_get_var(data_file, latitude_variable, file_latitudes)
  call require_pio_success(pio_rc, "pio_get_var lat")
  call MPI_Bcast( &
       file_longitudes, longitude_count, MPI_DOUBLE_PRECISION, 0, &
       mpi_communicator, mpi_rc)
  call require_mpi_success("MPI_Bcast lon")
  call MPI_Bcast( &
       file_latitudes, latitude_count, MPI_DOUBLE_PRECISION, 0, &
       mpi_communicator, mpi_rc)
  call require_mpi_success("MPI_Bcast lat")

  call pio_freedecomp(data_file, data_decomposition)
  call pio_closefile(data_file)
  if (.not. run_lifecycle_test) then
    call pio_finalize(pio_system, pio_rc)
    call require_pio_success(pio_rc, "pio_finalize")
  end if

  local_coordinate_error = 0.0_ESMF_KIND_R8
  sequence_position = 0
  do center_j = lbound(source_longitudes, 2), ubound(source_longitudes, 2)
    do center_i = lbound(source_longitudes, 1), ubound(source_longitudes, 1)
      sequence_position = sequence_position + 1
      longitude_index = modulo( &
           source_sequence_indices(sequence_position) - 1, longitude_count) + 1
      latitude_index = &
           (source_sequence_indices(sequence_position) - 1) / longitude_count + 1
      local_coordinate_error = max( &
           local_coordinate_error, &
           abs(source_longitudes(center_i, center_j) - &
               file_longitudes(longitude_index)), &
           abs(source_latitudes(center_i, center_j) - &
               file_latitudes(latitude_index)))
    end do
  end do
  call reduce_max_real8(local_coordinate_error, global_coordinate_error)
  if (global_coordinate_error > coordinate_tolerance) then
    call fail_test("Urban data coordinates do not match the SCRIP Grid sequence indices")
  end if

  local_nonfinite_landmask_count = count(.not. ieee_is_finite(landmask), kind=int64)
  call reduce_sum_int64( &
       local_nonfinite_landmask_count, global_nonfinite_landmask_count)
  if (global_nonfinite_landmask_count /= 0_int64) then
    call fail_test("LANDMASK contains non-finite values")
  end if
  if (minval(landmask) < -value_tolerance .or. &
      maxval(landmask) > 1.0_ESMF_KIND_R8 + value_tolerance) then
    call fail_test("LANDMASK contains values outside [0, 1]")
  end if

  local_active_count = count(landmask > 0.0_ESMF_KIND_R8, kind=int64)
  call reduce_sum_int64(local_active_count, global_active_count)
  if (global_active_count == 0_int64) then
    call fail_test("LANDMASK contains no active cells")
  end if

  local_nonfinite_pct_count = count( &
       landmask > 0.0_ESMF_KIND_R8 .and. .not. ieee_is_finite(pct_urban), &
       kind=int64)
  call reduce_sum_int64(local_nonfinite_pct_count, global_nonfinite_pct_count)
  if (global_nonfinite_pct_count /= 0_int64) then
    call fail_test("PCT_URBAN contains non-finite values on active LANDMASK cells")
  end if

  local_source_minimum = minval( &
       pct_urban, mask=landmask > 0.0_ESMF_KIND_R8)
  local_source_maximum = maxval( &
       pct_urban, mask=landmask > 0.0_ESMF_KIND_R8)
  call reduce_min_real8(local_source_minimum, global_source_minimum)
  call reduce_max_real8(local_source_maximum, global_source_maximum)
  if (global_source_minimum < -value_tolerance .or. &
      global_source_maximum > 100.0_ESMF_KIND_R8 + value_tolerance) then
    call fail_test("Active PCT_URBAN values are outside [0, 100]")
  end if

  where (landmask <= 0.0_ESMF_KIND_R8)
    pct_urban = 0.0_ESMF_KIND_R8
  end where

  source_field = ESMF_FieldCreate( &
       source_grid, &
       ESMF_TYPEKIND_R8, &
       staggerloc=ESMF_STAGGERLOC_CENTER, &
       name="source_pct_urban", &
       rc=rc)
  call require_esmf_success(rc, "source ESMF_FieldCreate")
  call ESMF_FieldGet(source_field, localDE=0, farrayPtr=source_values, rc=rc)
  call require_esmf_success(rc, "source ESMF_FieldGet")
  source_values = reshape(pct_urban, shape(source_values))

  source_area_field = ESMF_FieldCreate( &
       source_grid, &
       ESMF_TYPEKIND_R8, &
       staggerloc=ESMF_STAGGERLOC_CENTER, &
       name="source_area", &
       rc=rc)
  call require_esmf_success(rc, "source area ESMF_FieldCreate")
  call ESMF_FieldRegridGetArea(source_area_field, rc=rc)
  call require_esmf_success(rc, "ESMF_FieldRegridGetArea source")
  call ESMF_FieldGet( &
       source_area_field, localDE=0, farrayPtr=source_areas, rc=rc)
  call require_esmf_success(rc, "source area ESMF_FieldGet")
  local_source_integral = sum(source_values * source_areas)
  call reduce_sum_real8(local_source_integral, global_source_integral)
  call ESMF_FieldDestroy(source_area_field, rc=rc)
  call require_esmf_success(rc, "source area ESMF_FieldDestroy")

  deallocate(pct_urban)
  deallocate(landmask)
  deallocate(file_longitudes)
  deallocate(file_latitudes)
  deallocate(source_sequence_indices)

  destination_field = ESMF_FieldCreate( &
       destination_mesh, &
       ESMF_TYPEKIND_R8, &
       meshloc=ESMF_MESHLOC_ELEMENT, &
       name="destination_pct_urban", &
       rc=rc)
  call require_esmf_success(rc, "destination ESMF_FieldCreate")
  destination_fraction_field = ESMF_FieldCreate( &
       destination_mesh, &
       ESMF_TYPEKIND_R8, &
       meshloc=ESMF_MESHLOC_ELEMENT, &
       name="destination_fraction", &
       rc=rc)
  call require_esmf_success(rc, "destination fraction ESMF_FieldCreate")
  call ESMF_FieldGet( &
       destination_field, localDE=0, farrayPtr=destination_values, rc=rc)
  call require_esmf_success(rc, "destination ESMF_FieldGet")
  destination_values = 0.0_ESMF_KIND_R8
  call ESMF_FieldGet( &
       destination_fraction_field, &
       localDE=0, &
       farrayPtr=destination_fractions, &
       rc=rc)
  call require_esmf_success(rc, "destination fraction ESMF_FieldGet")
  destination_fractions = 0.0_ESMF_KIND_R8

  call ESMF_VMLogMemInfo("Before real PCT_URBAN ESMF_FieldRegridStore")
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
  call require_esmf_success(rc, "ESMF_FieldRegridStore")
  call ESMF_VMLogMemInfo("After real PCT_URBAN ESMF_FieldRegridStore")

  call ESMF_FieldRegrid( &
       source_field, &
       destination_field, &
       routehandle=route_handle, &
       termorderflag=ESMF_TERMORDER_SRCSEQ, &
       zeroregion=ESMF_REGION_TOTAL, &
       rc=rc)
  call require_esmf_success(rc, "ESMF_FieldRegrid")

  call ESMF_FieldGet( &
       destination_field, localDE=0, farrayPtr=destination_values, rc=rc)
  call require_esmf_success(rc, "destination ESMF_FieldGet after regrid")
  call ESMF_FieldGet( &
       destination_fraction_field, &
       localDE=0, &
       farrayPtr=destination_fractions, &
       rc=rc)
  call require_esmf_success(rc, "destination fraction ESMF_FieldGet after regrid")

  local_nonfinite_destination_count = &
       count(.not. ieee_is_finite(destination_values), kind=int64) + &
       count(.not. ieee_is_finite(destination_fractions), kind=int64)
  call reduce_sum_int64( &
       local_nonfinite_destination_count, global_nonfinite_destination_count)
  if (global_nonfinite_destination_count /= 0_int64) then
    call fail_test("Regridded values or destination fractions are non-finite")
  end if

  local_destination_count = int(size(destination_values), int64)
  local_mapped_count = count(destination_fractions > coverage_tolerance, kind=int64)
  local_full_coverage_count = count( &
       destination_fractions >= 1.0_ESMF_KIND_R8 - coverage_tolerance, &
       kind=int64)
  local_minimum_fraction = minval(destination_fractions)
  local_maximum_fraction = maxval(destination_fractions)
  local_destination_minimum = minval(destination_values)
  local_destination_maximum = maxval(destination_values)

  call reduce_sum_int64(local_destination_count, global_destination_count)
  call reduce_sum_int64(local_mapped_count, global_mapped_count)
  call reduce_sum_int64( &
       local_full_coverage_count, global_full_coverage_count)
  call reduce_min_real8(local_minimum_fraction, global_minimum_fraction)
  call reduce_max_real8(local_maximum_fraction, global_maximum_fraction)
  call reduce_min_real8(local_destination_minimum, global_destination_minimum)
  call reduce_max_real8(local_destination_maximum, global_destination_maximum)

  destination_area_field = ESMF_FieldCreate( &
       destination_mesh, &
       ESMF_TYPEKIND_R8, &
       meshloc=ESMF_MESHLOC_ELEMENT, &
       name="destination_area", &
       rc=rc)
  call require_esmf_success(rc, "destination area ESMF_FieldCreate")
  call ESMF_FieldRegridGetArea(destination_area_field, rc=rc)
  call require_esmf_success(rc, "ESMF_FieldRegridGetArea destination")
  call ESMF_FieldGet( &
       destination_area_field, localDE=0, farrayPtr=destination_areas, rc=rc)
  call require_esmf_success(rc, "destination area ESMF_FieldGet")
  local_destination_integral = sum(destination_values * destination_areas)
  call reduce_sum_real8( &
       local_destination_integral, global_destination_integral)

  if (abs(global_source_integral) > tiny(global_source_integral)) then
    relative_conservation_error = abs( &
         global_destination_integral - global_source_integral) / &
         abs(global_source_integral)
  else
    relative_conservation_error = &
         abs(global_destination_integral - global_source_integral)
  end if

  if (local_pet == 0) then
    write(*,'(a,i0)') "Active source LANDMASK cells: ", global_active_count
    write(*,'(a,es24.16)') "Maximum coordinate alignment error: ", &
         global_coordinate_error
    write(*,'(a,2(es24.16,1x))') "Active source PCT_URBAN min/max: ", &
         global_source_minimum, global_source_maximum
    write(*,'(a,i0)') "Global destination element count: ", &
         global_destination_count
    write(*,'(a,i0)') "Mapped destination elements: ", global_mapped_count
    write(*,'(a,i0)') "Fully covered destination elements: ", &
         global_full_coverage_count
    write(*,'(a,2(es24.16,1x))') "Destination fraction min/max: ", &
         global_minimum_fraction, global_maximum_fraction
    write(*,'(a,2(es24.16,1x))') "Destination PCT_URBAN min/max: ", &
         global_destination_minimum, global_destination_maximum
    write(*,'(a,es24.16)') "Source area-weighted PCT_URBAN integral: ", &
         global_source_integral
    write(*,'(a,es24.16)') "Destination area-weighted PCT_URBAN integral: ", &
         global_destination_integral
    write(*,'(a,es24.16)') "Relative conservation error: ", &
         relative_conservation_error
  end if

  if (global_mapped_count /= global_destination_count .or. &
      global_full_coverage_count /= global_destination_count) then
    call fail_test("The source Grid does not fully cover every destination element")
  end if
  if (global_minimum_fraction < -coverage_tolerance .or. &
      global_maximum_fraction > 1.0_ESMF_KIND_R8 + coverage_tolerance) then
    call fail_test("Destination fractions are outside [0, 1]")
  end if
  if (global_destination_minimum < -value_tolerance .or. &
      global_destination_maximum > 100.0_ESMF_KIND_R8 + value_tolerance) then
    call fail_test("Destination PCT_URBAN values are outside [0, 100]")
  end if
  if (relative_conservation_error > conservation_tolerance) then
    call fail_test("PCT_URBAN area integral is not conserved")
  end if

  call ESMF_VMLogMemInfo("Before PCT_URBAN lifecycle cleanup")
  call ESMF_FieldDestroy(source_field, noGarbage=.true., rc=rc)
  call require_esmf_success(rc, "source ESMF_FieldDestroy")
  call ESMF_FieldDestroy(destination_field, noGarbage=.true., rc=rc)
  call require_esmf_success(rc, "destination ESMF_FieldDestroy")
  call ESMF_FieldDestroy( &
       destination_fraction_field, noGarbage=.true., rc=rc)
  call require_esmf_success(rc, "destination fraction ESMF_FieldDestroy")
  call ESMF_FieldDestroy(destination_area_field, noGarbage=.true., rc=rc)
  call require_esmf_success(rc, "destination area ESMF_FieldDestroy")
  call ESMF_RouteHandleDestroy(route_handle, noGarbage=.true., rc=rc)
  call require_esmf_success(rc, "ESMF_RouteHandleDestroy")
  call ESMF_GridDestroy(source_grid, rc=rc)
  call require_esmf_success(rc, "ESMF_GridDestroy")
  call ESMF_VMLogMemInfo("After PCT_URBAN lifecycle cleanup")

  if (run_lifecycle_test) then
    if (local_pet == 0) then
      write(*,'(a)') "Loading the post-regrid data file and ESMF Mesh."
    end if
    pio_rc = pio_openfile( &
         pio_system, &
         data_file, &
         PIO_IOTYPE_PNETCDF, &
         trim(post_regrid_data_filename), &
         PIO_NOWRITE)
    call require_pio_success(pio_rc, "post-regrid pio_openfile")
    call ESMF_VMLogMemInfo("Before post-regrid ESMF_MeshCreate")
    post_regrid_mesh = ESMF_MeshCreate( &
         filename=trim(post_regrid_mesh_filename), &
         fileformat=ESMF_FILEFORMAT_ESMFMESH, &
         rc=rc)
    call require_esmf_success(rc, "post-regrid ESMF_MeshCreate")
    call ESMF_VMLogMemInfo("After post-regrid ESMF_MeshCreate")
    call ESMF_MeshDestroy(post_regrid_mesh, noGarbage=.true., rc=rc)
    call require_esmf_success(rc, "post-regrid ESMF_MeshDestroy")
    call pio_closefile(data_file)
    call pio_finalize(pio_system, pio_rc)
    call require_pio_success(pio_rc, "post-regrid pio_finalize")
  end if

  call ESMF_MeshDestroy(destination_mesh, rc=rc)
  call require_esmf_success(rc, "ESMF_MeshDestroy")

  if (local_pet == 0) then
    if (run_lifecycle_test) then
      write(*,'(a)') &
           "PASS: post-regrid ESMF Mesh loading is functional."
    else
      write(*,'(a)') &
           "PASS: real PCT_URBAN PIO read and conservative Grid-to-Mesh regridding are functional."
    end if
  end if
  call ESMF_Finalize(rc=rc)

contains

  subroutine reduce_sum_int64(local_value, global_value)
    integer(int64), intent(in) :: local_value
    integer(int64), intent(out) :: global_value

    call MPI_Allreduce( &
         local_value, global_value, 1, MPI_INTEGER8, MPI_SUM, &
         mpi_communicator, mpi_rc)
    call require_mpi_success("MPI_Allreduce integer sum")
  end subroutine reduce_sum_int64

  subroutine reduce_sum_real8(local_value, global_value)
    real(ESMF_KIND_R8), intent(in) :: local_value
    real(ESMF_KIND_R8), intent(out) :: global_value

    call MPI_Allreduce( &
         local_value, global_value, 1, MPI_DOUBLE_PRECISION, MPI_SUM, &
         mpi_communicator, mpi_rc)
    call require_mpi_success("MPI_Allreduce real sum")
  end subroutine reduce_sum_real8

  subroutine reduce_min_real8(local_value, global_value)
    real(ESMF_KIND_R8), intent(in) :: local_value
    real(ESMF_KIND_R8), intent(out) :: global_value

    call MPI_Allreduce( &
         local_value, global_value, 1, MPI_DOUBLE_PRECISION, MPI_MIN, &
         mpi_communicator, mpi_rc)
    call require_mpi_success("MPI_Allreduce real minimum")
  end subroutine reduce_min_real8

  subroutine reduce_max_real8(local_value, global_value)
    real(ESMF_KIND_R8), intent(in) :: local_value
    real(ESMF_KIND_R8), intent(out) :: global_value

    call MPI_Allreduce( &
         local_value, global_value, 1, MPI_DOUBLE_PRECISION, MPI_MAX, &
         mpi_communicator, mpi_rc)
    call require_mpi_success("MPI_Allreduce real maximum")
  end subroutine reduce_max_real8

  subroutine require_esmf_success(status, operation)
    integer, intent(in) :: status
    character(len=*), intent(in) :: operation

    if (status /= ESMF_SUCCESS) then
      write(*,'(a,i0,2a,i0)') &
           "PET ", local_pet, " failed: ", trim(operation), status
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
    end if
  end subroutine require_esmf_success

  subroutine require_pio_success(status, operation)
    integer, intent(in) :: status
    character(len=*), intent(in) :: operation

    if (status /= PIO_NOERR) then
      write(*,'(a,i0,2a,i0)') &
           "PET ", local_pet, " failed: ", trim(operation), status
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
    end if
  end subroutine require_pio_success

  subroutine require_mpi_success(operation)
    character(len=*), intent(in) :: operation

    if (mpi_rc /= MPI_SUCCESS) then
      write(*,'(a,i0,2a,i0)') &
           "PET ", local_pet, " failed: ", trim(operation), mpi_rc
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
    end if
  end subroutine require_mpi_success

  subroutine fail_test(message)
    character(len=*), intent(in) :: message

    if (local_pet == 0) write(*,'(2a)') "FAIL: ", trim(message)
    call ESMF_Finalize(endflag=ESMF_END_ABORT)
  end subroutine fail_test

end program test_ESMFGridToMesh_PCTUrban
! [YC DEV03 END]
