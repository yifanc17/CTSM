! [YC DEV05 BEGIN] Real thermal streaming with production PIO/regrid/output helpers
program test_PIOThermalPipeline
  use ESMF
  use pio
  use netcdf
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use shr_kind_mod, only : r8 => shr_kind_r8, i8 => shr_kind_i8
  use mkpioMod, only : pio_iosystem, pio_iotype, pio_ioformat, mkpio_open_rawdata, &
       mkpio_wopen, mkpio_iodesc_rawdata_grid, mkpio_get_rawdata_grid_cached, mkpio_iodesc_output
  use mkesmfMod, only : create_routehandle_grid_to_mesh_r8, regrid_rawdata
  use mkvarctl, only : mpicom, root_task, ndiag, outnc_1d
  use mkutilsMod, only : mask_continuous_field
  implicit none
  include 'mpif.h'
  integer, parameter :: nlev=10, nclass=3, nvars=6
  character(len=10), parameter :: names(nvars) = [character(len=10) :: &
       'TK_ROOF', 'TK_WALL', 'CV_ROOF', 'CV_WALL', 'CV_IMPROAD', 'TK_IMPROAD']
  integer, parameter :: facets(nvars) = [1,2,1,2,3,3]
  character(len=*), parameter :: output_path='thermal_pipeline.nc'
  type(ESMF_VM) :: vm
  type(ESMF_Grid) :: grid
  type(ESMF_Mesh) :: mesh
  type(ESMF_DistGrid) :: distgrid
  type(ESMF_RouteHandle) :: route
  type(file_desc_t) :: input_file, output_file
  type(io_desc_t) :: input_desc, output_desc
  type(var_desc_t) :: input_var, output_vars(nvars)
  integer :: rc, rank, pets, stride, ns, nd, global_nd, nx, ny, datatype, spatial_dims(2), dimids(4)
  integer :: v, k, j, facet, nc, format, memory_unit, node_comm
  integer(i8) :: global_ns, local_ns, local_positive, global_positive
  real(r8) :: started, local_max, source_max
  real(r8), allocatable :: landmask(:), pct(:), roof(:), road(:), wall(:), numerator(:)
  real(r8), allocatable :: denominator(:,:), mapped(:), fractions(:), data(:,:,:), expected(:,:,:,:)
  character(len=1024) :: scrip_path, input_path, mesh_path, argument
  character(len=128) :: stage
  logical :: exists

  call ESMF_Initialize(vm=vm, rc=rc)
  call check(rc, 'initialize ESMF')
  call ESMF_VMGet(vm, localPet=rank, petCount=pets, mpiCommunicator=mpicom, rc=rc)
  call check(rc, 'VM')
  root_task = rank == 0
  ndiag = 6
  started = MPI_Wtime()
  call MPI_Comm_split_type(mpicom, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, node_comm, rc)
  call check(rc, 'node memory communicator')
  call require(command_argument_count() == 5, 'usage: test_PIOThermalPipeline SCRIP INPUT MESH OUTPUT_NLON OUTPUT_NLAT')
  call get_command_argument(1, scrip_path)
  call get_command_argument(2, input_path)
  call get_command_argument(3, mesh_path)
  call get_command_argument(4, argument)
  read(argument,*,iostat=rc) nx
  call check(rc, 'output longitude count')
  call get_command_argument(5, argument)
  read(argument,*,iostat=rc) ny
  call check(rc, 'output latitude count')
  call require(nx > 0 .and. ny > 0, 'positive output dimensions')
  exists = .false.
  if (root_task) inquire(file=output_path, exist=exists)
  call MPI_Bcast(exists, 1, MPI_LOGICAL, 0, mpicom, rc)
  call check(rc, 'broadcast output existence')
  call require(.not. exists, 'use a fresh run directory; existing output must remain untouched')
  if (root_task) then
     open(newunit=memory_unit, file='thermal_memory.log', status='new', action='write', iostat=rc)
     call check(rc, 'open memory log')
     write(memory_unit,'(a)') 'elapsed_s max_rank_RSS_KiB sum_rank_RSS_KiB max_rank_HWM_KiB max_node_RSS_KiB stage'
     write(*,'(a,a)') 'Source SCRIP Grid: ', trim(scrip_path)
     write(*,'(a,a)') 'Urban input: ', trim(input_path)
     write(*,'(a,a)') 'Destination Mesh: ', trim(mesh_path)
  end if
  stride = min(8,pets)
  call pio_init(rank, mpicom, max(1,pets/stride), 0, stride, PIO_REARR_SUBSET, pio_iosystem)
  pio_iotype = PIO_IOTYPE_PNETCDF
  pio_ioformat = PIO_64BIT_DATA
  outnc_1d = .false.
  if (root_task) write(*,'(a,i0,a,i0)') 'MPI ranks: ',pets,'; PIO tasks: ',max(1,pets/stride)
  call checkpoint('before source Grid')
  grid = ESMF_GridCreate(filename=trim(scrip_path), fileformat=ESMF_FILEFORMAT_SCRIP, &
       isSphere=.true., addCornerStagger=.true., rc=rc)
  call check(rc, 'load source Grid')
  call checkpoint('after source Grid')
  mesh = ESMF_MeshCreate(filename=trim(mesh_path), fileformat=ESMF_FILEFORMAT_ESMFMESH, rc=rc)
  call check(rc, 'load destination Mesh')
  call ESMF_GridGet(grid, distgrid=distgrid, rc=rc)
  call check(rc, 'source DistGrid')
  call ESMF_DistGridGet(distgrid, localDE=0, elementCount=ns, rc=rc)
  call check(rc, 'source local count')
  call require(ns > 0, 'at least one source cell per rank')
  local_ns = int(ns,i8)
  call MPI_Allreduce(local_ns, global_ns, 1, MPI_INTEGER8, MPI_SUM, mpicom, rc)
  call check(rc, 'source global count')
  call ESMF_MeshGet(mesh, numOwnedElements=nd, rc=rc)
  call check(rc, 'destination local count')
  call MPI_Allreduce(nd, global_nd, 1, MPI_INTEGER, MPI_SUM, mpicom, rc)
  call check(rc, 'destination global count')
  call require(int(global_nd,i8) == int(nx,i8)*ny, 'destination dimensions must match Mesh element count')
  if (root_task) write(*,'(a,i0,a,i0)') 'Global source cells: ',global_ns,'; destination cells: ',global_nd

  call mkpio_open_rawdata(trim(input_path), input_file, rc, iotype=PIO_IOTYPE_PNETCDF)
  call check(rc, 'open CDF5 input')
  call mkpio_iodesc_rawdata_grid(grid, 'LANDMASK', input_file, input_var, datatype, input_desc, rc, &
       expected_nlev=1, spatial_dimlens=spatial_dims)
  call check(rc, 'common source decomposition')
  call check_coordinates()
  allocate(landmask(ns), pct(ns), roof(ns), road(ns), wall(ns))
  call read_common('LANDMASK', landmask)
  call require(all(ieee_is_finite(landmask)), 'finite LANDMASK')
  call read_common('PCT_URBAN', pct)
  call read_common('WTLUNIT_ROOF', roof)
  call read_common('WTROAD_PERV', road)
  call read_common('CANYON_HWR', wall)
  call pio_freedecomp(input_file, input_desc)
  call require(all(pct >= 0._r8 .and. pct <= 100._r8), 'PCT_URBAN within 0..100')
  call require(all(roof >= 0._r8 .and. roof <= 1._r8), 'roof fraction within 0..1')
  call require(all(road >= 0._r8 .and. road <= 1._r8), 'pervious road fraction within 0..1')
  call require(all(wall >= 0._r8), 'nonnegative canyon ratio')
  wall = 2._r8*wall*(1._r8-roof)
  call checkpoint('five common source fields live')

  allocate(denominator(nd,3), mapped(nd), fractions(nd), data(nd,nclass,nlev), expected(nd,nclass,nlev,nvars))
  call create_routehandle_grid_to_mesh_r8(grid, mesh, .true., route, fractions, rc)
  call check(rc, 'create conservative route')
  call require(all(ieee_is_finite(fractions)), 'finite destination coverage')
  call require(all(abs(fractions-1._r8) < 1.e-8_r8), 'full destination coverage')
  call checkpoint('conservative route and common fields live')
  allocate(numerator(ns))
  do facet=1,3
     numerator = 1._r8
     call weight_numerator(facet)
     call regrid_rawdata(grid, mesh, route, numerator, denominator(:,facet), rc)
     call check(rc, 'regrid cached thermal denominator')
     call require(all(ieee_is_finite(denominator(:,facet))), 'finite denominator')
     call require(all(denominator(:,facet) >= 0._r8), 'nonnegative denominator')
     local_positive = int(count(denominator(:,facet) > 0._r8),i8)
     call MPI_Allreduce(local_positive, global_positive, 1, MPI_INTEGER8, MPI_SUM, mpicom, rc)
     call check(rc, 'count destinations with thermal facet')
     call require(global_positive > 0, 'at least one mapped destination for each thermal facet')
     if (root_task) write(*,'(a,i0,a,i0)') 'Facet ',facet,' positive destination weights: ',global_positive
  end do
  deallocate(numerator)
  call checkpoint('thermal denominators cached')

  call mkpio_wopen(output_path, .false., output_file, rc, iotype=PIO_IOTYPE_NETCDF)
  call check(rc, 'create serial CDF5 output')
  call check(pio_def_dim(output_file, 'lon', nx, dimids(1)), 'define output lon')
  call check(pio_def_dim(output_file, 'lat', ny, dimids(2)), 'define output lat')
  call check(pio_def_dim(output_file, 'numurbl', nclass, dimids(3)), 'define density classes')
  call check(pio_def_dim(output_file, 'nlevurb', nlev, dimids(4)), 'define thermal levels')
  call check(pio_put_att(output_file, PIO_GLOBAL, 'urban_input', trim(input_path)), 'input provenance')
  call check(pio_put_att(output_file, PIO_GLOBAL, 'source_grid', trim(scrip_path)), 'Grid provenance')
  call check(pio_put_att(output_file, PIO_GLOBAL, 'destination_mesh', trim(mesh_path)), 'Mesh provenance')
  do v=1,nvars
     call check(pio_def_var(output_file, trim(names(v)), PIO_DOUBLE, dimids, output_vars(v)), 'define '//trim(names(v)))
  end do
  call check(pio_enddef(output_file), 'end output definition')

  do v=1,nvars
     facet = facets(v)
     call checkpoint('starting '//trim(names(v)))
     allocate(numerator(ns))
     call mkpio_iodesc_rawdata_grid(grid, trim(names(v)), input_file, input_var, datatype, input_desc, rc, &
          expected_nlev=nlev, spatial_dimlens=spatial_dims, level=1)
     call check(rc, 'thermal decomposition '//trim(names(v)))
     call checkpoint('spatial decomposition '//trim(names(v)))
     data = 0._r8
     do k=1,nlev
        write(stage,'(a,a,i0)') trim(names(v)), ' level ',k
        call mkpio_get_rawdata_grid_cached(input_file, trim(names(v)), input_desc, datatype, spatial_dims, &
             numerator, rc, level=k)
        call check(rc, 'read '//trim(stage))
        select case(facet)
        case(1)
           call mask_continuous_field(numerator, trim(stage), rc, pct > 0._r8 .and. roof > 0._r8)
        case(2)
           call mask_continuous_field(numerator, trim(stage), rc, pct > 0._r8 .and. wall > 0._r8)
        case(3)
           call mask_continuous_field(numerator, trim(stage), rc, &
                pct > 0._r8 .and. roof < 1._r8 .and. road < 1._r8)
        end select
        call check(rc, 'mask thermal input: '//trim(stage))
        call require(all(numerator >= 0._r8), 'negative thermal input: '//trim(stage))
        local_max = maxval(numerator)
        call MPI_Allreduce(local_max, source_max, 1, MPI_DOUBLE_PRECISION, MPI_MAX, mpicom, rc)
        call check(rc, 'source thermal maximum')
        call checkpoint('read '//trim(stage))
        call weight_numerator(facet)
        call regrid_rawdata(grid, mesh, route, numerator, mapped, rc)
        call check(rc, 'regrid '//trim(stage))
        call require(all(ieee_is_finite(mapped)), 'finite mapped numerator: '//trim(stage))
        do j=1,nclass
           where (denominator(:,facet) > 0._r8) data(:,j,k) = mapped/denominator(:,facet)
        end do
        call require(all(ieee_is_finite(data(:,:,k))), 'finite thermal output: '//trim(stage))
        call require(all(data(:,:,k) >= 0._r8 .and. data(:,:,k) <= source_max+1.e-9_r8*max(1._r8,source_max)), &
             'thermal output within source bounds: '//trim(stage))
        call checkpoint('regridded '//trim(stage))
     end do
     call pio_freedecomp(input_file, input_desc)
     deallocate(numerator)
     expected(:,:,:,v) = data
     call checkpoint('source work buffers freed before writing '//trim(names(v)))
     call mkpio_iodesc_output(output_file, mesh, trim(names(v)), output_desc, rc)
     call check(rc, 'production output decomposition')
     call pio_write_darray(output_file, output_vars(v), output_desc, data, rc)
     call check(rc, 'write '//trim(names(v)))
     call pio_freedecomp(output_file, output_desc)
     call checkpoint('wrote and freed output decomposition '//trim(names(v)))
  end do
  call pio_syncfile(output_file)
  call pio_closefile(output_file)
  call checkpoint('output synced and closed; global context still live')
  if (root_task) then
     call check(nf90_open(output_path, NF90_NOWRITE, nc), 'independent output open')
     call check(nf90_inquire(nc, formatnum=format), 'independent format inquiry')
     call require(format == NF90_FORMAT_CDF5, 'output format is CDF5')
     call check(nf90_close(nc), 'independent output close')
  end if
  call mkpio_open_rawdata(output_path, output_file, rc, iotype=PIO_IOTYPE_NETCDF)
  call check(rc, 'reopen output for readback')
  do v=1,nvars
     call check(pio_inq_varid(output_file, trim(names(v)), output_vars(v)), 'readback variable')
     call mkpio_iodesc_output(output_file, mesh, trim(names(v)), output_desc, rc)
     call check(rc, 'readback decomposition')
     call pio_read_darray(output_file, output_vars(v), output_desc, data, rc)
     call check(rc, 'readback '//trim(names(v)))
     call require(all(data == expected(:,:,:,v)), 'exact CDF5 values: '//trim(names(v)))
     call pio_freedecomp(output_file, output_desc)
     if (root_task) write(*,'(a,a)') 'PASS: exact ten-level, three-class readback for ',trim(names(v))
  end do
  call pio_closefile(output_file)
  call checkpoint('all output readback complete; global context still live')
  call pio_closefile(input_file)
  deallocate(landmask, pct, roof, road, wall, denominator, mapped, fractions, data, expected)
  call ESMF_RouteHandleDestroy(route, nogarbage=.true., rc=rc)
  call check(rc, 'destroy route')
  call ESMF_GridDestroy(grid, rc=rc)
  call check(rc, 'destroy source Grid')
  call ESMF_MeshDestroy(mesh, rc=rc)
  call check(rc, 'destroy destination Mesh')
  call pio_finalize(pio_iosystem, rc)
  call check(rc, 'finalize PIO')
  call checkpoint('resources released')
  call MPI_Comm_free(node_comm, rc)
  call check(rc, 'free node communicator')
  if (root_task) then
     close(memory_unit)
     write(*,'(a)') 'PASS: thermal streaming, conservative regridding and CDF5 write/readback lifecycle'
  end if
  call ESMF_Finalize(rc=rc)

contains
  subroutine read_common(name, values)
    character(*), intent(in) :: name
    real(r8), intent(out) :: values(:)
    call mkpio_get_rawdata_grid_cached(input_file, name, input_desc, datatype, spatial_dims, values, rc)
    call check(rc, 'read common '//name)
    select case(name)
    case('LANDMASK')
       call mask_continuous_field(values, name, rc)
    case('PCT_URBAN')
       call mask_continuous_field(values, name, rc, landmask > 0._r8)
    case default
       call mask_continuous_field(values, name, rc, pct > 0._r8)
    end select
    call check(rc, 'mask common '//name)
    call checkpoint('read common '//name)
  end subroutine read_common

  subroutine weight_numerator(facet)
    integer, intent(in) :: facet
    select case(facet)
    case(1)
       numerator = numerator*pct*roof
    case(2)
       numerator = numerator*pct*wall
    case(3)
       numerator = numerator*pct*(1._r8-roof)*(1._r8-road)
    end select
    call require(all(ieee_is_finite(numerator)), 'finite weighted numerator')
  end subroutine weight_numerator

  subroutine check_coordinates()
    real(r8), allocatable :: lon(:), lat(:)
    real(r8), pointer :: grid_lon(:,:), grid_lat(:,:)
    integer, allocatable :: indices(:)
    integer :: i, j, n, ilon, ilat
    real(r8) :: error, global_error
    allocate(lon(spatial_dims(1)), lat(spatial_dims(2)), indices(ns))
    call check(pio_inq_varid(input_file, 'lon', input_var), 'longitude variable')
    call check(pio_get_var(input_file, input_var, lon), 'longitude coordinates')
    call check(pio_inq_varid(input_file, 'lat', input_var), 'latitude variable')
    call check(pio_get_var(input_file, input_var, lat), 'latitude coordinates')
    call MPI_Bcast(lon, size(lon), MPI_DOUBLE_PRECISION, 0, mpicom, rc)
    call check(rc, 'broadcast longitude coordinates')
    call MPI_Bcast(lat, size(lat), MPI_DOUBLE_PRECISION, 0, mpicom, rc)
    call check(rc, 'broadcast latitude coordinates')
    call require(all(ieee_is_finite(lon)) .and. all(ieee_is_finite(lat)), 'finite file coordinates')
    call ESMF_DistGridGet(distgrid, localDE=0, seqIndexList=indices, rc=rc)
    call check(rc, 'coordinate sequence indices')
    call ESMF_GridGetCoord(grid, coordDim=1, staggerloc=ESMF_STAGGERLOC_CENTER, farrayPtr=grid_lon, rc=rc)
    call check(rc, 'Grid longitudes')
    call ESMF_GridGetCoord(grid, coordDim=2, staggerloc=ESMF_STAGGERLOC_CENTER, farrayPtr=grid_lat, rc=rc)
    call check(rc, 'Grid latitudes')
    call require(all(ieee_is_finite(grid_lon)) .and. all(ieee_is_finite(grid_lat)), 'finite Grid coordinates')
    n = 0
    error = 0._r8
    do j=lbound(grid_lon,2),ubound(grid_lon,2)
       do i=lbound(grid_lon,1),ubound(grid_lon,1)
          n = n+1
          ilon = modulo(indices(n)-1,spatial_dims(1))+1
          ilat = (indices(n)-1)/spatial_dims(1)+1
          error = max(error, abs(modulo(grid_lon(i,j)-lon(ilon)+180._r8,360._r8)-180._r8), &
               abs(grid_lat(i,j)-lat(ilat)))
       end do
    end do
    call MPI_Allreduce(error, global_error, 1, MPI_DOUBLE_PRECISION, MPI_MAX, mpicom, rc)
    call check(rc, 'global coordinate alignment')
    call require(global_error < 1.e-6_r8, 'input coordinates must match SCRIP ordering')
    if (root_task) write(*,'(a,es22.14)') 'Maximum coordinate alignment error: ',global_error
  end subroutine check_coordinates

  subroutine checkpoint(label)
    character(*), intent(in) :: label
    integer :: unit, status
    integer(i8) :: memory(2), peak(2), total_rss, node_rss, max_node_rss
    character(len=256) :: line
    memory = -1_i8
    open(newunit=unit, file='/proc/self/status', status='old', action='read', iostat=status)
    call check(status, 'open rank memory status')
    do
       read(unit,'(a)',iostat=status) line
       if (status < 0) exit
       call check(status, 'read rank memory status')
       if (index(line,'VmRSS:') == 1) read(line(7:),*) memory(1)
       if (index(line,'VmHWM:') == 1) read(line(7:),*) memory(2)
    end do
    close(unit)
    call require(all(memory >= 0), 'rank RSS/high-water statistics available')
    call MPI_Reduce(memory, peak, 2, MPI_INTEGER8, MPI_MAX, 0, mpicom, rc)
    call check(rc, 'maximum rank memory')
    call MPI_Reduce(memory(1), total_rss, 1, MPI_INTEGER8, MPI_SUM, 0, mpicom, rc)
    call check(rc, 'sum rank RSS')
    call MPI_Allreduce(memory(1), node_rss, 1, MPI_INTEGER8, MPI_SUM, node_comm, rc)
    call check(rc, 'node rank RSS sum')
    call MPI_Reduce(node_rss, max_node_rss, 1, MPI_INTEGER8, MPI_MAX, 0, mpicom, rc)
    call check(rc, 'maximum node rank RSS sum')
    call ESMF_VMLogMemInfo(trim(label))
    if (root_task) then
       write(memory_unit,'(f12.3,4(1x,i18),1x,a)') MPI_Wtime()-started,peak(1),total_rss,peak(2),max_node_rss,label
       flush(memory_unit)
       write(*,'(a,f12.3,1x,a)') 'STAGE ',MPI_Wtime()-started,label
       flush(6)
    end if
  end subroutine checkpoint

  subroutine check(status, label)
    integer, intent(in) :: status
    character(*), intent(in) :: label
    integer :: abort_rc
    if (status == 0) return
    write(*,*) 'FAIL: rank ',rank,' ',trim(label),' status ',status
    call MPI_Abort(mpicom, 1, abort_rc)
  end subroutine check

  subroutine require(condition, label)
    logical, intent(in) :: condition
    character(*), intent(in) :: label
    call check(merge(0,1,condition), label)
  end subroutine require
end program test_PIOThermalPipeline
! [YC DEV05 END]
