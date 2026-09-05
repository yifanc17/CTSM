! [YC DEV05 BEGIN] Fixed-level reads must preserve cell and thermal-level ordering
program test_PIOThermalLevels
  use ESMF
  use pio
  use netcdf
  use mkpioMod, only : pio_iosystem, mkpio_get_rawdata, mkpio_iodesc_rawdata_grid, &
       mkpio_get_rawdata_grid_cached
  use mkvarctl, only : mpicom, root_task, ndiag
  use mkesmfMod, only : create_routehandle_grid_to_mesh_r8, regrid_rawdata
  implicit none
  include 'mpif.h'
  type(ESMF_VM) :: vm
  type(ESMF_Grid) :: grid
  type(ESMF_DistGrid) :: distgrid
  type(ESMF_Mesh) :: mesh
  type(ESMF_RouteHandle) :: route
  type(file_desc_t) :: file
  type(var_desc_t) :: var
  type(io_desc_t) :: desc
  integer, parameter :: nx=8, ny=4, nz=10
  integer :: rc, rank, pets, backend, datatype, dims(2), count, k, v, n, dest_count, facet
  integer, allocatable :: indices(:)
  real(ESMF_KIND_R8), allocatable :: reference(:,:), level(:)
  real(ESMF_KIND_R8), allocatable :: weights(:), denominator(:), old_result(:,:), result(:), fraction(:)
  character(len=8), parameter :: names(2) = ['thermal4','thermal8']
  character(len=7), parameter :: scalar_names(2) = ['scalar4','scalar8']

  call ESMF_Initialize(vm=vm, rc=rc)
  call check(rc, 'initialize ESMF')
  call ESMF_VMGet(vm, localPet=rank, petCount=pets, mpiCommunicator=mpicom, rc=rc)
  call check(rc, 'VM')
  root_task = rank == 0
  ndiag = 6
  call pio_init(rank, mpicom, 1, 0, pets, PIO_REARR_SUBSET, pio_iosystem)
  if (root_task) call fixture()
  call MPI_Barrier(mpicom, rc)
  call check(rc, 'fixture barrier')
  grid = ESMF_GridCreateNoPeriDim(maxIndex=[nx,ny], coordSys=ESMF_COORDSYS_SPH_DEG, &
       indexflag=ESMF_INDEX_GLOBAL, rc=rc)
  call check(rc, 'source Grid')
  call ESMF_GridGet(grid, distgrid=distgrid, rc=rc)
  call check(rc, 'source DistGrid')
  call ESMF_DistGridGet(distgrid, localDE=0, elementCount=count, rc=rc)
  call check(rc, 'local count')
  allocate(indices(count), reference(nz,count), level(count))
  call ESMF_DistGridGet(distgrid, localDE=0, seqIndexList=indices, rc=rc)
  call check(rc, 'cell ordering')
  call coordinates(ESMF_STAGGERLOC_CENTER, 0.5_ESMF_KIND_R8)
  call coordinates(ESMF_STAGGERLOC_CORNER, 1.0_ESMF_KIND_R8)
  mesh = ESMF_MeshCreate(filename='thermal_mesh.nc', fileformat=ESMF_FILEFORMAT_ESMFMESH, rc=rc)
  call check(rc, 'destination Mesh')
  call ESMF_MeshGet(mesh, numOwnedElements=dest_count, rc=rc)
  call check(rc, 'destination count')
  allocate(weights(count), denominator(dest_count), old_result(nz,dest_count), &
       result(dest_count), fraction(dest_count))
  call create_routehandle_grid_to_mesh_r8(grid, mesh, .true., route, fraction, rc)
  call check(rc, 'shared conservative route')
  call require(all(fraction > 0.99_ESMF_KIND_R8), 'destination coverage')

  do n=1,2
     backend = PIO_IOTYPE_PNETCDF
     if (n == 2) backend = PIO_IOTYPE_NETCDF
     call check(pio_openfile(pio_iosystem, file, backend, 'thermal_fixture.nc', PIO_NOWRITE), 'open fixture')
     do v=1,2
        call mkpio_get_rawdata(file, names(v), grid, reference, rc=rc)
        call check(rc, 'all-level reference read')
        call mkpio_iodesc_rawdata_grid(grid, names(v), file, var, datatype, desc, rc, &
             expected_nlev=nz, spatial_dimlens=dims, level=1)
        call check(rc, 'spatial-only thermal decomposition')
        do k=nz,1,-1
           call mkpio_get_rawdata_grid_cached(file, names(v), desc, datatype, dims, level, rc, level=k)
           call check(rc, 'fixed-level read')
           call require(all(level == real(indices+100*k,ESMF_KIND_R8)), 'known cell/level values')
           call require(all(level == reference(k,:)), 'all-level equivalence')
        end do
        call mkpio_get_rawdata_grid_cached(file, names(v), desc, datatype, dims, level, rc, level=0)
        call require(rc /= ESMF_SUCCESS, 'reject level zero')
        call mkpio_get_rawdata_grid_cached(file, names(v), desc, datatype, dims, level, rc, level=nz+1)
        call require(rc /= ESMF_SUCCESS, 'reject level overflow')
        call mkpio_get_rawdata_grid_cached(file, 'wrongdim', desc, datatype, dims, level, rc, level=1)
        call require(rc /= ESMF_SUCCESS, 'reject nonthermal third dimension')
        call mkpio_get_rawdata_grid_cached(file, names(v), desc, datatype, dims+[1,0], level, rc, level=1)
        call require(rc /= ESMF_SUCCESS, 'reject mismatched spatial dimensions')
        call mkpio_get_rawdata_grid_cached(file, names(v), desc, PIO_INT, dims, level, rc, level=1)
        call require(rc /= ESMF_SUCCESS, 'reject cached type mismatch')
        call mkpio_get_rawdata_grid_cached(file, scalar_names(v), desc, datatype, dims, level, rc, level=1)
        call require(rc /= ESMF_SUCCESS, 'reject rank-2 thermal read')
        call mkpio_get_rawdata_grid_cached(file, scalar_names(v), desc, datatype, dims, level, rc)
        call check(rc, 'unchanged cached scalar read')
        call require(all(level == real(indices+100,ESMF_KIND_R8)), 'cached scalar values')
        call pio_freedecomp(file, desc)
        call mkpio_iodesc_rawdata_grid(grid, names(v), file, var, datatype, desc, rc, expected_nlev=nz-1, level=1)
        call require(rc /= ESMF_SUCCESS, 'reject unexpected thermal level count')
        call mkpio_get_rawdata(file, names(v), grid, reference, rc=rc)
        call check(rc, 'all-level read after framed reads')
        call require(all(reference(nz,:) == real(indices+100*nz,ESMF_KIND_R8)), 'frame state restored')
        call mkpio_iodesc_rawdata_grid(grid, names(v), file, var, datatype, desc, rc, &
             expected_nlev=nz, spatial_dimlens=dims, level=1)
        call check(rc, 'regrid spatial decomposition')
        do facet=1,3
           weights = 0.25_ESMF_KIND_R8 + 0.01_ESMF_KIND_R8*indices
           if (facet == 2) weights = weights*(0.2_ESMF_KIND_R8+0.01_ESMF_KIND_R8*mod(indices,7))
           if (facet == 3) weights = weights*(0.4_ESMF_KIND_R8+0.03_ESMF_KIND_R8*mod(indices,5))
           where (indices <= nx) weights = 0.0_ESMF_KIND_R8
           call regrid_rawdata(grid, mesh, route, weights, denominator, rc)
           call check(rc, 'cached facet denominator')
           call mkpio_get_rawdata(file, names(v), grid, reference, rc=rc)
           call check(rc, 'reference thermal read')
           do k=1,nz
              reference(k,:) = reference(k,:)*weights
           end do
           call regrid_rawdata(grid, mesh, route, reference, old_result, 1, nz, rc)
           call check(rc, 'all-level weighted regrid')
           do k=1,nz
              call mkpio_get_rawdata_grid_cached(file, names(v), desc, datatype, dims, level, rc, level=k)
              call check(rc, 'streaming thermal read')
              level = level*weights
              call regrid_rawdata(grid, mesh, route, level, result, rc)
              call check(rc, 'streaming weighted regrid')
              where (denominator > 0.0_ESMF_KIND_R8)
                 result = result/denominator
                 old_result(k,:) = old_result(k,:)/denominator
              elsewhere
                 result = 0.0_ESMF_KIND_R8
                 old_result(k,:) = 0.0_ESMF_KIND_R8
              end where
              call require(all(abs(result-old_result(k,:)) < 1.0e-10_ESMF_KIND_R8), 'weighted regrid equivalence')
              call require(all(result >= 0.0_ESMF_KIND_R8 .and. result <= 1032.0_ESMF_KIND_R8), 'output bounds')
           end do
        end do
        call pio_freedecomp(file, desc)
     end do
     call pio_closefile(file)
     if (root_task) write(*,'(a,i0)') 'PASS: fixed levels and weighted regrid equivalence, both input types; backend ',backend
  end do
  call pio_finalize(pio_iosystem, rc)
  call check(rc, 'finalize PIO')
  call ESMF_FieldRegridRelease(route, rc=rc)
  call check(rc, 'release route')
  call ESMF_MeshDestroy(mesh, rc=rc)
  call check(rc, 'destroy Mesh')
  call ESMF_GridDestroy(grid, rc=rc)
  call check(rc, 'destroy Grid')
  call ESMF_Finalize(rc=rc)

contains
  subroutine fixture()
    integer :: nc, dimids(3), vardims(3), vars(3), scalar_vars(2), i, j, z, wrong
    real(ESMF_KIND_R8) :: values(nx,ny,nz)
    call check(nf90_create('thermal_fixture.nc', ior(NF90_NOCLOBBER,NF90_64BIT_DATA), nc), 'create fixture')
    call check(nf90_def_dim(nc, 'lon', nx, dimids(1)), 'lon')
    call check(nf90_def_dim(nc, 'lat', ny, dimids(2)), 'lat')
    call check(nf90_def_dim(nc, 'nlevurb', nz, dimids(3)), 'fixed nlevurb')
    call check(nf90_def_dim(nc, 'wrong', nz, wrong), 'wrong dimension')
    call check(nf90_def_var(nc, names(1), NF90_FLOAT, dimids, vars(1)), 'float thermal')
    call check(nf90_def_var(nc, names(2), NF90_DOUBLE, dimids, vars(2)), 'double thermal')
    call check(nf90_def_var(nc, scalar_names(1), NF90_FLOAT, dimids(1:2), scalar_vars(1)), 'float scalar')
    call check(nf90_def_var(nc, scalar_names(2), NF90_DOUBLE, dimids(1:2), scalar_vars(2)), 'double scalar')
    vardims = [dimids(1),dimids(2),wrong]
    call check(nf90_def_var(nc, 'wrongdim', NF90_FLOAT, vardims, vars(3)), 'wrong variable')
    call check(nf90_enddef(nc), 'end fixture definition')
    do z=1,nz
       do j=1,ny
          do i=1,nx
             values(i,j,z) = i+nx*(j-1)+100*z
          end do
       end do
    end do
    do i=1,3
       call check(nf90_put_var(nc, vars(i), values), 'fixture values')
    end do
    do i=1,2
       call check(nf90_put_var(nc, scalar_vars(i), values(:,:,1)), 'scalar fixture values')
    end do
    call check(nf90_close(nc), 'close fixture')
    call mesh_fixture()
  end subroutine fixture

  subroutine coordinates(stagger, offset)
    type(ESMF_StaggerLoc), intent(in) :: stagger
    real(ESMF_KIND_R8), intent(in) :: offset
    real(ESMF_KIND_R8), pointer :: coord(:,:)
    integer :: d, i, j
    call ESMF_GridAddCoord(grid, staggerloc=stagger, rc=rc)
    call check(rc, 'add coordinates')
    do d=1,2
       call ESMF_GridGetCoord(grid, coordDim=d, staggerloc=stagger, farrayPtr=coord, rc=rc)
       call check(rc, 'coordinate pointer')
       do j=lbound(coord,2),ubound(coord,2)
          do i=lbound(coord,1),ubound(coord,1)
             coord(i,j) = real(merge(i,j,d == 1),ESMF_KIND_R8)-offset
          end do
       end do
    end do
  end subroutine coordinates

  subroutine mesh_fixture()
    integer, parameter :: mx=nx/2, nodes=(mx+1)*(ny+1), cells=mx*ny
    integer :: nc, dimids(4), vars(4), i, j, cell, node, conn(4,cells)
    real(ESMF_KIND_R8) :: xy(2,nodes), centers(2,cells)
    do j=0,ny
       do i=0,mx
          xy(:,1+i+(mx+1)*j) = real([2*i,j],ESMF_KIND_R8)
       end do
    end do
    do j=1,ny
       do i=1,mx
          cell = i+mx*(j-1)
          node = i+(mx+1)*(j-1)
          conn(:,cell) = [node,node+1,node+mx+2,node+mx+1]
          centers(:,cell) = [real(2*i-1,ESMF_KIND_R8),real(j,ESMF_KIND_R8)-0.5_ESMF_KIND_R8]
       end do
    end do
    call check(nf90_create('thermal_mesh.nc', NF90_NOCLOBBER, nc), 'create mesh fixture')
    call check(nf90_def_dim(nc, 'nodeCount', nodes, dimids(1)), 'nodes')
    call check(nf90_def_dim(nc, 'elementCount', cells, dimids(2)), 'elements')
    call check(nf90_def_dim(nc, 'maxNodePElement', 4, dimids(3)), 'corners')
    call check(nf90_def_dim(nc, 'coordDim', 2, dimids(4)), 'coordinates')
    call check(nf90_def_var(nc, 'nodeCoords', NF90_DOUBLE, dimids([4,1]), vars(1)), 'nodeCoords')
    call check(nf90_put_att(nc, vars(1), 'units', 'degrees'), 'coordinate units')
    call check(nf90_def_var(nc, 'elementConn', NF90_INT, dimids([3,2]), vars(2)), 'elementConn')
    call check(nf90_put_att(nc, vars(2), 'start_index', 1), 'connection indexing')
    call check(nf90_def_var(nc, 'numElementConn', NF90_INT, dimids(2:2), vars(3)), 'numElementConn')
    call check(nf90_def_var(nc, 'centerCoords', NF90_DOUBLE, dimids([4,2]), vars(4)), 'centerCoords')
    call check(nf90_put_att(nc, vars(4), 'units', 'degrees'), 'center units')
    call check(nf90_enddef(nc), 'end mesh definition')
    call check(nf90_put_var(nc, vars(1), xy), 'mesh nodes')
    call check(nf90_put_var(nc, vars(2), conn), 'mesh connections')
    call check(nf90_put_var(nc, vars(3), spread(4,1,cells)), 'mesh corner counts')
    call check(nf90_put_var(nc, vars(4), centers), 'mesh centers')
    call check(nf90_close(nc), 'close mesh')
  end subroutine mesh_fixture

  subroutine check(status, label)
    integer, intent(in) :: status
    character(*), intent(in) :: label
    integer :: abort_rc
    if (status == 0) return
    write(*,*) 'FAIL: ',trim(label),' rank/status ',rank,status
    call MPI_Abort(mpicom, 1, abort_rc)
  end subroutine check

  subroutine require(condition, label)
    logical, intent(in) :: condition
    character(*), intent(in) :: label
    call check(merge(0,1,condition), label)
  end subroutine require
end program test_PIOThermalLevels
! [YC DEV05 END]
