! [YC DEV06 BEGIN] Exercise production output opening and CDF5 round trips
program test_PIOOutputBackend
  use ESMF
  use pio
  use netcdf, only : nf90_open, nf90_inquire, nf90_close, nf90_nowrite, nf90_format_cdf5
  use mkpioMod, only : mkpio_wopen, pio_iosystem, pio_iotype, pio_ioformat
  use mkvarctl, only : root_task, ndiag, mpicom
  implicit none
  include 'mpif.h'

  type(ESMF_VM) :: vm
  type(ESMF_Grid) :: grid
  type(ESMF_Mesh) :: mesh
  type(ESMF_Field) :: source, destination
  type(ESMF_RouteHandle) :: route
  type(file_desc_t) :: file
  type(var_desc_t) :: vars(4)
  type(var_desc_t) :: scalar_companions(2)
  type(io_desc_t) :: scalar_desc, integer_desc, radiation_desc, thermal_desc
  real(ESMF_KIND_R8) :: scalar(2,3), radiation(2,3,2), thermal(2,3,10)
  real(ESMF_KIND_R8) :: scalar_read(2,3), radiation_read(2,3,2), thermal_read(2,3,10)
  real(ESMF_KIND_R8) :: scalar_stage(2,3)
  real(ESMF_KIND_R8), pointer :: source_values(:,:)
  real(ESMF_KIND_R8), allocatable :: weights(:,:)
  integer :: integer_values(2,3), integer_read(2,3)
  integer :: rank, pets, rc, status, backend, dimids(4), ncell, i, j, k, ncid, format
  integer :: stride, old_error_method
  character(len=1024) :: filename, scrip_file, mesh_file, stride_text, backend_option
  logical :: large_context

  call ESMF_Initialize(vm=vm, rc=rc)
  call check(rc, 'ESMF initialization')
  call ESMF_VMGet(vm, localPet=rank, petCount=pets, mpiCommunicator=mpicom, rc=rc)
  call check(rc, 'VM query')
  root_task = rank == 0
  ndiag = 6
  stride = 1
  call get_environment_variable('PIO_TEST_STRIDE', stride_text, status=status)
  if (status == 0) then
     read(stride_text,*,iostat=status) stride
     call check(status, 'parse I/O stride')
  end if
  call require(stride > 0 .and. stride <= pets, 'valid I/O stride')
  call pio_init(rank, mpicom, max(1,pets/stride), 0, stride, PIO_REARR_SUBSET, pio_iosystem)
  pio_iotype = PIO_IOTYPE_PNETCDF
  pio_ioformat = PIO_64BIT_DATA
  call require(pio_iotype_available(PIO_IOTYPE_NETCDF), 'serial NetCDF available')
  backend_option = 'both'
  call get_environment_variable('PIO_TEST_BACKEND', length=i, status=status)
  if (status == 0) call get_environment_variable('PIO_TEST_BACKEND', backend_option)
  call require(any(trim(backend_option) == ['both   ','netcdf ','pnetcdf']), 'valid test backend')
  if (root_task) write(*,'(a,i0,a,i0)') 'MPI ranks: ',pets,'; I/O stride: ',stride
  call require_file_absent('unavailable_backend.nc')
  call mkpio_wopen('unavailable_backend.nc', .false., file, rc, iotype=-999)
  call require(rc /= ESMF_SUCCESS, 'unavailable backend returns failure')
  call require_file_absent('unavailable_backend.nc')
  call require_file_absent('missing_output_parent')
  call pio_seterrorhandling(pio_iosystem, PIO_BCAST_ERROR, old_error_method)
  call mkpio_wopen('missing_output_parent/output.nc', .false., file, rc, iotype=PIO_IOTYPE_NETCDF)
  call require(rc /= ESMF_SUCCESS, 'file creation error propagates')
  call pio_seterrorhandling(pio_iosystem, old_error_method)
  if (root_task) write(*,'(a)') 'PASS: expected backend/open errors returned without creating output'
  ncell = 2*pets

  large_context = command_argument_count() == 2
  call require(command_argument_count() == 0 .or. large_context, 'supply both SCRIP and destination Mesh, or neither')
  if (large_context) then
     call get_command_argument(1, scrip_file)
     call get_command_argument(2, mesh_file)
     grid = ESMF_GridCreate(filename=trim(scrip_file), fileformat=ESMF_FILEFORMAT_SCRIP, &
          isSphere=.true., addCornerStagger=.true., rc=rc)
     call check(rc, 'source Grid')
     mesh = ESMF_MeshCreate(filename=trim(mesh_file), fileformat=ESMF_FILEFORMAT_ESMFMESH, rc=rc)
     call check(rc, 'destination Mesh')
     source = ESMF_FieldCreate(grid, ESMF_TYPEKIND_R8, staggerloc=ESMF_STAGGERLOC_CENTER, rc=rc)
     call check(rc, 'source Field')
     destination = ESMF_FieldCreate(mesh, ESMF_TYPEKIND_R8, meshloc=ESMF_MESHLOC_ELEMENT, rc=rc)
     call check(rc, 'destination Field')
     call ESMF_FieldGet(source, localDE=0, farrayPtr=source_values, rc=rc)
     call check(rc, 'source values')
     source_values = 1.0_ESMF_KIND_R8
     allocate(weights(size(source_values),5), stat=status)
     call check(status, 'representative urban buffers')
     weights = 1.0_ESMF_KIND_R8
     call ESMF_FieldRegridStore(source, destination, routehandle=route, &
          regridmethod=ESMF_REGRIDMETHOD_CONSERVE, normtype=ESMF_NORMTYPE_FRACAREA, &
          ignoreDegenerate=.true., unmappedaction=ESMF_UNMAPPEDACTION_IGNORE, rc=rc)
     call check(rc, 'conservative route')
     call ESMF_FieldRegrid(source, destination, routehandle=route, rc=rc)
     call check(rc, 'apply route')
     call ESMF_VMLogMemInfo('DEV06 output test with Grid, route and five source buffers live')
  end if

  do j=1,3
     do i=1,2
        scalar(i,j) = 2*rank+i+10*j
        integer_values(i,j) = j
        do k=1,2
           radiation(i,j,k) = scalar(i,j)+100*k
        end do
        do k=1,10
           thermal(i,j,k) = scalar(i,j)+1000*k
        end do
     end do
  end do
  call init_decomp(PIO_DOUBLE, [ncell,3], scalar_desc)
  call init_decomp(PIO_INT, [ncell,3], integer_desc)
  call init_decomp(PIO_DOUBLE, [ncell,3,2], radiation_desc)
  call init_decomp(PIO_DOUBLE, [ncell,3,10], thermal_desc)

  do backend=1,2
     if (backend == 1 .and. trim(backend_option) == 'netcdf') cycle
     if (backend == 2 .and. trim(backend_option) == 'pnetcdf') cycle
     write(filename,'(a,i0,a)') 'output_backend_',backend,'.nc'
     call require_file_absent(trim(filename))
     if (backend == 1) then
        call mkpio_wopen(trim(filename), .false., file, rc)
     else
        call mkpio_wopen(trim(filename), .false., file, rc, iotype=PIO_IOTYPE_NETCDF)
     end if
     call check(rc, 'production output create')
     call require(pio_iotype == PIO_IOTYPE_PNETCDF, 'output override leaves input backend unchanged')
     call check(pio_def_dim(file, 'cell', ncell, dimids(1)), 'cell dimension')
     call check(pio_def_dim(file, 'numurbl', 3, dimids(2)), 'density dimension')
     call check(pio_def_dim(file, 'numrad', 2, dimids(3)), 'radiation dimension')
     call check(pio_def_dim(file, 'nlevurb', 10, dimids(4)), 'thermal dimension')
     call check(pio_def_var(file, 'scalar', PIO_DOUBLE, dimids(1:2), vars(1)), 'scalar variable')
     call check(pio_def_var(file, 'scalar_b', PIO_DOUBLE, dimids(1:2), scalar_companions(1)), 'second scalar')
     call check(pio_def_var(file, 'scalar_c', PIO_DOUBLE, dimids(1:2), scalar_companions(2)), 'third scalar')
     call check(pio_def_var(file, 'integer', PIO_INT, dimids(1:2), vars(2)), 'integer variable')
     call check(pio_def_var(file, 'radiation', PIO_DOUBLE, dimids(1:3), vars(3)), 'radiation variable')
     call check(pio_def_var(file, 'thermal', PIO_DOUBLE, dimids([1,2,4]), vars(4)), 'thermal variable')
     call check(pio_enddef(file), 'end definition')
     scalar_stage = scalar
     call pio_write_darray(file, vars(1), scalar_desc, scalar_stage, rc)
     call check(rc, 'scalar write')
     do j=1,2
        scalar_stage = scalar+0.25_ESMF_KIND_R8*j
        call pio_write_darray(file, scalar_companions(j), scalar_desc, scalar_stage, rc)
        call check(rc, 'shared-decomposition scalar write')
     end do
     scalar_stage = -123.0_ESMF_KIND_R8
     call pio_syncfile(file)
     if (root_task) write(*,'(a,i0)') 'PASS: three-scalar shared-decomposition flush, backend ',backend
     call pio_write_darray(file, vars(2), integer_desc, integer_values, rc)
     call check(rc, 'integer write')
     call pio_write_darray(file, vars(3), radiation_desc, radiation, rc)
     call check(rc, 'radiation write')
     call pio_write_darray(file, vars(4), thermal_desc, thermal, rc)
     call check(rc, 'thermal write')
     call pio_syncfile(file)
     call pio_closefile(file)

     if (root_task) then
        call check(nf90_open(trim(filename), nf90_nowrite, ncid), 'independent NetCDF open')
        call check(nf90_inquire(ncid, formatnum=format), 'format inquiry')
        call require(format == nf90_format_cdf5, 'output is CDF5')
        call check(nf90_close(ncid), 'independent NetCDF close')
     end if
     call MPI_Barrier(mpicom, rc)
     if (backend == 1) then
        call mkpio_wopen(trim(filename), .false., file, rc)
     else
        call mkpio_wopen(trim(filename), .false., file, rc, iotype=PIO_IOTYPE_NETCDF)
     end if
     call check(rc, 'production output reopen')
     call check(pio_inq_varid(file, 'scalar', vars(1)), 'scalar inquiry')
     call check(pio_inq_varid(file, 'scalar_b', scalar_companions(1)), 'second scalar inquiry')
     call check(pio_inq_varid(file, 'scalar_c', scalar_companions(2)), 'third scalar inquiry')
     call check(pio_inq_varid(file, 'integer', vars(2)), 'integer inquiry')
     call check(pio_inq_varid(file, 'radiation', vars(3)), 'radiation inquiry')
     call check(pio_inq_varid(file, 'thermal', vars(4)), 'thermal inquiry')
     call pio_read_darray(file, vars(1), scalar_desc, scalar_read, rc)
     call check(rc, 'scalar readback')
     call pio_read_darray(file, vars(2), integer_desc, integer_read, rc)
     call check(rc, 'integer readback')
     call pio_read_darray(file, vars(3), radiation_desc, radiation_read, rc)
     call check(rc, 'radiation readback')
     call pio_read_darray(file, vars(4), thermal_desc, thermal_read, rc)
     call check(rc, 'thermal readback')
     call require(all(scalar == scalar_read), 'scalar values')
     do j=1,2
        call pio_read_darray(file, scalar_companions(j), scalar_desc, scalar_read, rc)
        call check(rc, 'shared-decomposition scalar readback')
        call require(all(scalar_read == scalar+0.25_ESMF_KIND_R8*j), 'distinct staged scalar values')
     end do
     call require(all(integer_values == integer_read), 'integer values')
     call require(all(radiation == radiation_read), 'radiation values')
     call require(all(thermal == thermal_read), 'thermal values')
     call pio_closefile(file)
     if (root_task) write(*,'(a,i0)') 'PASS: CDF5 close/reopen and exact values, backend ',backend
  end do
  call pio_freedecomp(pio_iosystem, scalar_desc)
  call pio_freedecomp(pio_iosystem, integer_desc)
  call pio_freedecomp(pio_iosystem, radiation_desc)
  call pio_freedecomp(pio_iosystem, thermal_desc)
  call pio_finalize(pio_iosystem, rc)
  call check(rc, 'PIO finalize')
  if (large_context) then
     call require(all(weights == 1.0_ESMF_KIND_R8), 'live source buffers remain intact')
     deallocate(weights)
     call ESMF_FieldRegridRelease(route, rc=rc)
     call check(rc, 'release route')
     call ESMF_FieldDestroy(source, rc=rc)
     call check(rc, 'destroy source Field')
     call ESMF_FieldDestroy(destination, rc=rc)
     call check(rc, 'destroy destination Field')
     call ESMF_GridDestroy(grid, rc=rc)
     call check(rc, 'destroy Grid')
     call ESMF_MeshDestroy(mesh, rc=rc)
     call check(rc, 'destroy Mesh')
  end if
  if (root_task) write(*,'(a)') 'PASS: production output-backend round trip'
  call ESMF_Finalize(rc=rc)

contains

  subroutine check(code, operation)
    integer, intent(in) :: code
    character(len=*), intent(in) :: operation
    if (code == 0) return
    write(*,*) 'FAIL: ',trim(operation),'; status=',code
    call MPI_Abort(mpicom, 1, status)
  end subroutine

  subroutine require(condition, operation)
    logical, intent(in) :: condition
    character(len=*), intent(in) :: operation
    if (.not. condition) call check(1, operation)
  end subroutine

  subroutine require_file_absent(path)
    character(len=*), intent(in) :: path
    logical :: exists
    integer :: mpi_status
    ! [YC DEV06 BEGIN] Share one pre-creation existence check across ranks
    exists = .false.
    if (root_task) inquire(file=path, exist=exists)
    call MPI_Bcast(exists, 1, MPI_LOGICAL, 0, mpicom, mpi_status)
    call check(mpi_status, 'broadcast output existence')
    call require(.not. exists, 'use a fresh run directory; preserve previous output')
    ! [YC DEV06 END]
  end subroutine

  subroutine init_decomp(datatype, dims, descriptor)
    integer, intent(in) :: datatype, dims(:)
    type(io_desc_t), intent(out) :: descriptor
    integer(PIO_OFFSET_KIND), allocatable :: indices(:)
    integer :: n, blocks
    blocks = product(dims(2:))
    allocate(indices(2*blocks))
    do n=0,blocks-1
       indices(2*n+1:2*n+2) = [2*rank+1,2*rank+2]+n*ncell
    end do
    call pio_initdecomp(pio_iosystem, datatype, dims, indices, descriptor)
    deallocate(indices)
  end subroutine
end program test_PIOOutputBackend
! [YC DEV06 END]
