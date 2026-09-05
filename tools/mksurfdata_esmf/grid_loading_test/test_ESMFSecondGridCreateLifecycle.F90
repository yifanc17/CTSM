! [YC DEV04 BEGIN] Standalone second-Grid lifecycle investigation
program test_ESMFSecondGridCreateLifecycle
  use iso_fortran_env, only : int64
  use ESMF
  use pio

  implicit none

  include 'mpif.h'

  type(ESMF_VM) :: vm
  type(ESMF_Grid) :: first_source_grid
  type(ESMF_Grid) :: second_source_grid
  type(ESMF_Mesh) :: destination_mesh
  type(ESMF_Mesh) :: urban_topo_mesh
  type(ESMF_Mesh) :: topostats_mesh
  type(ESMF_RouteHandle) :: route_handle
  type(iosystem_desc_t) :: pio_system
  type(file_desc_t) :: first_urban_data_file
  type(file_desc_t) :: second_urban_data_file
  integer :: rc
  integer :: pio_rc
  integer :: mpi_rc
  integer :: mpi_communicator
  integer :: local_pet
  integer :: pet_count
  integer :: tasks_per_node
  integer :: pio_task_count
  integer(int64) :: first_global_cell_count
  integer(int64) :: second_global_cell_count
  character(len=4096) :: scrip_filename
  character(len=4096) :: urban_data_filename
  character(len=4096) :: destination_mesh_filename
  character(len=4096) :: urban_topo_data_filename
  character(len=4096) :: urban_topo_mesh_filename
  character(len=4096) :: topostats_data_filename
  character(len=4096) :: topostats_mesh_filename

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

  if (command_argument_count() /= 7) then
    if (local_pet == 0) then
      write(*,'(a)') &
           "Usage: test_ESMFSecondGridCreateLifecycle SCRIP_FILE URBAN_DATA_FILE " // &
           "DESTINATION_ESMFMESH_FILE URBAN_TOPO_DATA_FILE URBAN_TOPO_ESMFMESH_FILE " // &
           "TOPOSTATS_DATA_FILE TOPOSTATS_UGRID_FILE"
    end if
    call ESMF_Finalize(endflag=ESMF_END_ABORT)
  end if

  call get_command_argument(1, scrip_filename)
  call get_command_argument(2, urban_data_filename)
  call get_command_argument(3, destination_mesh_filename)
  call get_command_argument(4, urban_topo_data_filename)
  call get_command_argument(5, urban_topo_mesh_filename)
  call get_command_argument(6, topostats_data_filename)
  call get_command_argument(7, topostats_mesh_filename)

  if (local_pet == 0) then
    write(*,'(2a)') "Source SCRIP Grid: ", trim(scrip_filename)
    write(*,'(2a)') "Urban data file: ", trim(urban_data_filename)
    write(*,'(2a)') "Destination ESMF Mesh: ", trim(destination_mesh_filename)
    write(*,'(2a)') "Urban topo data file: ", trim(urban_topo_data_filename)
    write(*,'(2a)') "Urban topo ESMF Mesh: ", trim(urban_topo_mesh_filename)
    write(*,'(2a)') "Topostats data file: ", trim(topostats_data_filename)
    write(*,'(2a)') "Topostats UGRID Mesh: ", trim(topostats_mesh_filename)
    write(*,'(a,i0)') "MPI PET count: ", pet_count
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

  call load_destination_mesh(destination_mesh_filename, destination_mesh)

  if (local_pet == 0) write(*,'(a)') "Stage 1: first urban SCRIP Grid lifecycle."
  call open_and_inspect_urban_file("first urban data open", urban_data_filename, &
       first_urban_data_file)
  call load_scrip_grid("first urban source Grid", scrip_filename, first_source_grid, &
       first_global_cell_count)
  call create_grid_to_mesh_route("first urban Grid-to-Mesh route", first_source_grid, &
       destination_mesh, route_handle)
  call ESMF_RouteHandleDestroy(route_handle, noGarbage=.true., rc=rc)
  call require_esmf_success(rc, "first urban ESMF_RouteHandleDestroy")
  call pio_closefile(first_urban_data_file)
  call ESMF_GridDestroy(first_source_grid, rc=rc)
  call require_esmf_success(rc, "first urban ESMF_GridDestroy")
  call ESMF_VMLogMemInfo("After first urban Grid lifecycle cleanup")

  if (local_pet == 0) write(*,'(a)') "Stage 2: urban topo ESMF Mesh lifecycle."
  call open_generic_data_file("urban topo data open", urban_topo_data_filename, &
       PIO_IOTYPE_PNETCDF)
  urban_topo_mesh = ESMF_MeshCreate( &
       filename=trim(urban_topo_mesh_filename), &
       fileformat=ESMF_FILEFORMAT_ESMFMESH, &
       rc=rc)
  call require_esmf_success(rc, "urban topo ESMF_MeshCreate")
  call ESMF_VMLogMemInfo("After urban topo ESMF_MeshCreate")
  call ESMF_MeshDestroy(urban_topo_mesh, noGarbage=.true., rc=rc)
  call require_esmf_success(rc, "urban topo ESMF_MeshDestroy")

  if (local_pet == 0) write(*,'(a)') "Stage 3: topostats UGRID Mesh lifecycle."
  call open_generic_data_file("topostats data open", topostats_data_filename, &
       PIO_IOTYPE_NETCDF)
  topostats_mesh = ESMF_MeshCreate( &
       filename=trim(topostats_mesh_filename), &
       fileformat=ESMF_FILEFORMAT_UGRID, &
       rc=rc)
  call require_esmf_success(rc, "topostats UGRID ESMF_MeshCreate")
  call ESMF_VMLogMemInfo("After topostats UGRID ESMF_MeshCreate")
  call create_mesh_to_mesh_route("topostats UGRID-to-output route", topostats_mesh, &
       destination_mesh, route_handle)
  call ESMF_RouteHandleDestroy(route_handle, noGarbage=.true., rc=rc)
  call require_esmf_success(rc, "topostats ESMF_RouteHandleDestroy")
  call ESMF_MeshDestroy(topostats_mesh, noGarbage=.true., rc=rc)
  call require_esmf_success(rc, "topostats UGRID ESMF_MeshDestroy")
  call ESMF_VMLogMemInfo("After topostats lifecycle cleanup")

  if (local_pet == 0) write(*,'(a)') "Stage 4: second urban SCRIP Grid lifecycle."
  call open_and_inspect_urban_file("second urban data open", urban_data_filename, &
       second_urban_data_file)
  call load_scrip_grid("second continuous-UCP source Grid", scrip_filename, &
       second_source_grid, second_global_cell_count)
  if (second_global_cell_count /= first_global_cell_count) then
    call fail_test("Second SCRIP Grid global cell count differs from the first load")
  end if
  call create_grid_to_mesh_route("second continuous-UCP Grid-to-Mesh route", &
       second_source_grid, destination_mesh, route_handle)
  call ESMF_RouteHandleDestroy(route_handle, noGarbage=.true., rc=rc)
  call require_esmf_success(rc, "second urban ESMF_RouteHandleDestroy")
  call pio_closefile(second_urban_data_file)
  call ESMF_GridDestroy(second_source_grid, rc=rc)
  call require_esmf_success(rc, "second urban ESMF_GridDestroy")
  call ESMF_VMLogMemInfo("After second urban Grid lifecycle cleanup")

  call ESMF_MeshDestroy(destination_mesh, rc=rc)
  call require_esmf_success(rc, "destination ESMF_MeshDestroy")
  call pio_finalize(pio_system, pio_rc)
  call require_pio_success(pio_rc, "pio_finalize")

  if (local_pet == 0) then
    write(*,'(a,i0)') "Global source center-cell count: ", first_global_cell_count
    write(*,'(a)') "PASS: second SCRIP GridCreate lifecycle is functional."
  end if

  call ESMF_Finalize(rc=rc)

contains

  subroutine load_destination_mesh(filename, mesh)
    character(len=*), intent(in) :: filename
    type(ESMF_Mesh), intent(out) :: mesh

    call ESMF_VMLogMemInfo("Before destination ESMF_MeshCreate")
    mesh = ESMF_MeshCreate( &
         filename=trim(filename), &
         fileformat=ESMF_FILEFORMAT_ESMFMESH, &
         rc=rc)
    call require_esmf_success(rc, "destination ESMF_MeshCreate")
    call ESMF_VMLogMemInfo("After destination ESMF_MeshCreate")
  end subroutine load_destination_mesh

  subroutine load_scrip_grid(operation, filename, grid, global_cell_count)
    character(len=*), intent(in) :: operation
    character(len=*), intent(in) :: filename
    type(ESMF_Grid), intent(out) :: grid
    integer(int64), intent(out) :: global_cell_count

    type(ESMF_DistGrid) :: distgrid
    integer :: local_cell_count

    call ESMF_VMLogMemInfo("Before "//trim(operation))
    grid = ESMF_GridCreate( &
         filename=trim(filename), &
         fileformat=ESMF_FILEFORMAT_SCRIP, &
         isSphere=.true., &
         addCornerStagger=.true., &
         rc=rc)
    call require_esmf_success(rc, trim(operation))
    call ESMF_GridGet(grid, distgrid=distgrid, rc=rc)
    call require_esmf_success(rc, trim(operation)//" ESMF_GridGet")
    call ESMF_DistGridGet(distgrid, localDE=0, elementCount=local_cell_count, rc=rc)
    call require_esmf_success(rc, trim(operation)//" ESMF_DistGridGet")
    call reduce_sum_int64(int(local_cell_count, int64), global_cell_count)
    call ESMF_VMLogMemInfo("After "//trim(operation))
  end subroutine load_scrip_grid

  subroutine open_and_inspect_urban_file(operation, filename, data_file)
    character(len=*), intent(in) :: operation
    character(len=*), intent(in) :: filename
    type(file_desc_t), intent(inout) :: data_file

    type(var_desc_t) :: pct_urban_variable
    type(var_desc_t) :: landmask_variable
    integer :: longitude_dimension
    integer :: latitude_dimension
    integer :: longitude_count
    integer :: latitude_count

    call ESMF_VMLogMemInfo("Before "//trim(operation))
    pio_rc = pio_openfile( &
         pio_system, &
         data_file, &
         PIO_IOTYPE_NETCDF4P, &
         trim(filename), &
         PIO_NOWRITE)
    call require_pio_success(pio_rc, trim(operation)//" pio_openfile")
    pio_rc = pio_inq_dimid(data_file, "lon", longitude_dimension)
    call require_pio_success(pio_rc, trim(operation)//" pio_inq_dimid lon")
    pio_rc = pio_inq_dimid(data_file, "lat", latitude_dimension)
    call require_pio_success(pio_rc, trim(operation)//" pio_inq_dimid lat")
    pio_rc = pio_inq_dimlen(data_file, longitude_dimension, longitude_count)
    call require_pio_success(pio_rc, trim(operation)//" pio_inq_dimlen lon")
    pio_rc = pio_inq_dimlen(data_file, latitude_dimension, latitude_count)
    call require_pio_success(pio_rc, trim(operation)//" pio_inq_dimlen lat")
    pio_rc = pio_inq_varid(data_file, "PCT_URBAN", pct_urban_variable)
    call require_pio_success(pio_rc, trim(operation)//" pio_inq_varid PCT_URBAN")
    pio_rc = pio_inq_varid(data_file, "LANDMASK", landmask_variable)
    call require_pio_success(pio_rc, trim(operation)//" pio_inq_varid LANDMASK")
    call ESMF_VMLogMemInfo("After "//trim(operation))
  end subroutine open_and_inspect_urban_file

  subroutine open_generic_data_file(operation, filename, iotype)
    character(len=*), intent(in) :: operation
    character(len=*), intent(in) :: filename
    integer, intent(in) :: iotype

    type(file_desc_t) :: data_file

    call ESMF_VMLogMemInfo("Before "//trim(operation))
    pio_rc = pio_openfile(pio_system, data_file, iotype, trim(filename), PIO_NOWRITE)
    call require_pio_success(pio_rc, trim(operation)//" pio_openfile")
    call pio_closefile(data_file)
    call ESMF_VMLogMemInfo("After "//trim(operation))
  end subroutine open_generic_data_file

  subroutine create_grid_to_mesh_route(operation, source_grid, target_mesh, route)
    character(len=*), intent(in) :: operation
    type(ESMF_Grid), intent(in) :: source_grid
    type(ESMF_Mesh), intent(in) :: target_mesh
    type(ESMF_RouteHandle), intent(inout) :: route

    type(ESMF_Field) :: source_field
    type(ESMF_Field) :: target_field
    type(ESMF_Field) :: target_fraction_field

    source_field = ESMF_FieldCreate( &
         source_grid, &
         ESMF_TYPEKIND_R8, &
         staggerloc=ESMF_STAGGERLOC_CENTER, &
         rc=rc)
    call require_esmf_success(rc, trim(operation)//" source ESMF_FieldCreate")
    target_field = ESMF_FieldCreate( &
         target_mesh, &
         ESMF_TYPEKIND_R8, &
         meshloc=ESMF_MESHLOC_ELEMENT, &
         rc=rc)
    call require_esmf_success(rc, trim(operation)//" target ESMF_FieldCreate")
    target_fraction_field = ESMF_FieldCreate( &
         target_mesh, &
         ESMF_TYPEKIND_R8, &
         meshloc=ESMF_MESHLOC_ELEMENT, &
         rc=rc)
    call require_esmf_success(rc, trim(operation)//" fraction ESMF_FieldCreate")
    call ESMF_VMLogMemInfo("Before "//trim(operation))
    call ESMF_FieldRegridStore( &
         source_field, &
         target_field, &
         routehandle=route, &
         regridmethod=ESMF_REGRIDMETHOD_CONSERVE, &
         normtype=ESMF_NORMTYPE_DSTAREA, &
         ignoreDegenerate=.true., &
         unmappedaction=ESMF_UNMAPPEDACTION_IGNORE, &
         dstFracField=target_fraction_field, &
         rc=rc)
    call require_esmf_success(rc, trim(operation)//" ESMF_FieldRegridStore")
    call ESMF_VMLogMemInfo("After "//trim(operation))
    call ESMF_FieldDestroy(source_field, noGarbage=.true., rc=rc)
    call require_esmf_success(rc, trim(operation)//" source ESMF_FieldDestroy")
    call ESMF_FieldDestroy(target_field, noGarbage=.true., rc=rc)
    call require_esmf_success(rc, trim(operation)//" target ESMF_FieldDestroy")
    call ESMF_FieldDestroy(target_fraction_field, noGarbage=.true., rc=rc)
    call require_esmf_success(rc, trim(operation)//" fraction ESMF_FieldDestroy")
  end subroutine create_grid_to_mesh_route

  subroutine create_mesh_to_mesh_route(operation, source_mesh, target_mesh, route)
    character(len=*), intent(in) :: operation
    type(ESMF_Mesh), intent(in) :: source_mesh
    type(ESMF_Mesh), intent(in) :: target_mesh
    type(ESMF_RouteHandle), intent(inout) :: route

    type(ESMF_Field) :: source_field
    type(ESMF_Field) :: target_field
    integer :: source_term_processing_value

    source_term_processing_value = 0
    source_field = ESMF_FieldCreate( &
         source_mesh, &
         ESMF_TYPEKIND_R4, &
         meshloc=ESMF_MESHLOC_ELEMENT, &
         rc=rc)
    call require_esmf_success(rc, trim(operation)//" source ESMF_FieldCreate")
    target_field = ESMF_FieldCreate( &
         target_mesh, &
         ESMF_TYPEKIND_R4, &
         meshloc=ESMF_MESHLOC_ELEMENT, &
         rc=rc)
    call require_esmf_success(rc, trim(operation)//" target ESMF_FieldCreate")
    call ESMF_VMLogMemInfo("Before "//trim(operation))
    call ESMF_FieldRegridStore( &
         source_field, &
         target_field, &
         routehandle=route, &
         regridmethod=ESMF_REGRIDMETHOD_CONSERVE, &
         srcTermProcessing=source_term_processing_value, &
         ignoreDegenerate=.true., &
         unmappedaction=ESMF_UNMAPPEDACTION_IGNORE, &
         rc=rc)
    call require_esmf_success(rc, trim(operation)//" ESMF_FieldRegridStore")
    call ESMF_VMLogMemInfo("After "//trim(operation))
    call ESMF_FieldDestroy(source_field, noGarbage=.true., rc=rc)
    call require_esmf_success(rc, trim(operation)//" source ESMF_FieldDestroy")
    call ESMF_FieldDestroy(target_field, noGarbage=.true., rc=rc)
    call require_esmf_success(rc, trim(operation)//" target ESMF_FieldDestroy")
  end subroutine create_mesh_to_mesh_route

  subroutine reduce_sum_int64(local_value, global_value)
    integer(int64), intent(in) :: local_value
    integer(int64), intent(out) :: global_value

    call MPI_Allreduce( &
         local_value, global_value, 1, MPI_INTEGER8, MPI_SUM, &
         mpi_communicator, mpi_rc)
    call require_mpi_success("MPI_Allreduce integer sum")
  end subroutine reduce_sum_int64

  subroutine require_esmf_success(status, operation)
    integer, intent(in) :: status
    character(len=*), intent(in) :: operation

    if (status /= ESMF_SUCCESS) then
      write(*,'(a,i0,2a,1x,i0)') &
           "PET ", local_pet, " failed: ", trim(operation), status
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
    end if
  end subroutine require_esmf_success

  subroutine require_pio_success(status, operation)
    integer, intent(in) :: status
    character(len=*), intent(in) :: operation

    if (status /= PIO_NOERR) then
      write(*,'(a,i0,2a,1x,i0)') &
           "PET ", local_pet, " failed: ", trim(operation), status
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
    end if
  end subroutine require_pio_success

  subroutine require_mpi_success(operation)
    character(len=*), intent(in) :: operation

    if (mpi_rc /= MPI_SUCCESS) then
      write(*,'(a,i0,2a,1x,i0)') &
           "PET ", local_pet, " failed: ", trim(operation), mpi_rc
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
    end if
  end subroutine require_mpi_success

  subroutine fail_test(message)
    character(len=*), intent(in) :: message

    if (local_pet == 0) write(*,'(2a)') "FAIL: ", trim(message)
    call ESMF_Finalize(endflag=ESMF_END_ABORT)
  end subroutine fail_test

end program test_ESMFSecondGridCreateLifecycle
! [YC DEV04 END]
