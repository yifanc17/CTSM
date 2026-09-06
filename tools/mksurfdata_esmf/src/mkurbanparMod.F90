module mkurbanparMod

  !-----------------------------------------------------------------------
  ! Make Urban Parameter data
  !-----------------------------------------------------------------------

  use ESMF
  use pio
  use shr_kind_mod     , only : r8 => shr_kind_r8, r4 => shr_kind_r4, cs => shr_kind_cs
  use shr_sys_mod      , only : shr_sys_abort
  use mkpioMod         , only : mkpio_get_rawdata, pio_iotype, pio_iosystem
  use mkpioMod         , only : mkpio_iodesc_output, mkpio_get_rawdata
  use mkesmfMod        , only : regrid_rawdata, create_routehandle_r8
  ! [YC DEV03 BEGIN] Grid input and regridding interfaces
  use mkpioMod         , only : mkpio_open_rawdata, mkpio_iodesc_rawdata_grid
  use mkpioMod         , only : mkpio_get_rawdata_grid_cached, mkpio_check_pio_status
  use mkesmfMod        , only : create_routehandle_grid_to_mesh_r8
  ! [YC DEV03 END]
  use mkutilsMod       , only : chkerr
  ! [YC DEV02 BEGIN] Shared inactive-cell masking
  use mkutilsMod       , only : mask_continuous_field
  ! [YC DEV02 END]
  use mkvarctl         , only : root_task, ndiag, ispval, outnc_double
  use mkutilsMod       , only : normalize_classes_by_gcell
  use mkdiagnosticsMod , only : output_diagnostics_index, output_diagnostics_continuous
  use mkindexmapMod    , only : dim_slice_type, lookup_2d_netcdf
  use mkvarpar         , only : numrad, numsolar, re
  ! [YC DEV01 BEGIN] Continuous-mode configuration
  use mkinputMod       , only : use_continuous_ucp, mksrf_furban_cont_ucp_mesh
  ! [YC DEV01 END]

  implicit none
  private

  public :: mkurbanInit
  public :: mkurban
  public :: mkurbanpar
  public :: update_max_array_urban
  public :: normalize_urbn_by_tot
  public :: mkurban_topo                   ! Get elevation to reduce urban for high elevation areas
  public :: mkurban_pct_diagnostics        ! print diagnostics related to pct urban

  ! Note: normalize_urbn_by_tot could be private, but because there
  ! are associated test routines in a separate module, it needs to be public

  ! public data members
  integer, public :: numurbl           ! number of urban classes
  integer, public :: nlevurb = ispval  ! number of urban layers
  integer, public :: nregions

  real(r8), parameter :: MIN_DENS = 0.1_r8 ! minimum urban density (% of grid cell) - below this value, urban % is set to 0

  ! private data members:
  ! flag to indicate nodata for index variables in output file:
  integer         , parameter :: index_nodata = 0
  real(r8)        , allocatable :: frac_o_mkurban_nonorm(:)
  type(ESMF_RouteHandle) :: routehandle_mkurban_nonorm
  ! [YC DEV04 BEGIN] Shared urban source Grid
  type(ESMF_Grid) :: continuous_urban_grid
  logical :: continuous_urban_grid_created = .false.
  character(len=4096) :: continuous_urban_grid_filename = ' '
  ! [YC DEV04 END]
  character(len=*), parameter :: modname = 'mkurbanparMod'

  private :: index_nodata
  private :: modname

  character(len=*) , parameter :: u_FILE_u = &
		 __FILE__

!===============================================================
contains
!===============================================================
  subroutine mkurbanInit(datafname)
	 !
	 ! Initialize variables needed for urban
	 !
	 ! input variables
	 character(len=*), intent(in) :: datafname  ! input data file name (same as file used in mkurban)
	 !
	 ! local variables:
	 type(file_desc_t) :: pioid
	 integer           :: dimid
	 integer           :: rcode
	 character(len=*), parameter :: subname = 'mkurbanInit'
	 !-----------------------------------------------------------------------
   
   ! [YC DEV01 BEGIN] Continuous urban dimensions
   if (use_continuous_ucp) then
     ! manually set numurbl, nlevurb, nregions
     numurbl = 3
     nlevurb = 10
     nregions = 1
   else	
	 rcode = pio_openfile(pio_iosystem, pioid, pio_iotype, trim(datafname), pio_nowrite)
     ! Set numurbl, nlevurb and nregions
     rcode = pio_inq_dimid(pioid, 'density_class', dimid)
     rcode = pio_inq_dimlen(pioid, dimid, numurbl)
     rcode = pio_inq_dimid(pioid, 'nlevurb', dimid)
     rcode = pio_inq_dimlen(pioid, dimid, nlevurb)
     rcode = pio_inq_dimid(pioid, 'region', dimid)
     rcode = pio_inq_dimlen(pioid, dimid, nregions)
     call pio_closefile(pioid)
   end if
   ! [YC DEV01 END]
  end subroutine mkurbanInit
  

  !===============================================================
  subroutine mkurban(file_mesh_i, file_data_i, mesh_o, pcturb_o, &
							urban_classes_o, region_o, rc)
	 !
	 ! make total percent urban, breakdown into urban classes, and region ID on the output grid
	 !
	 ! urban_classes_o(n, i) gives the percent of the urban area in grid cell n that is in class #i.
	 ! This is normalized so that sum(urban_classes_o(n,:)) = 100 for all n, even for grid
	 ! cells where pcturb_o(n) = 0 (in the case where pcturb_o(n) = 0, we come up with an
	 ! arbitrary assignment of urban into the different classes).
	 !
	 ! See comments under the normalize_urbn_by_tot subroutine for how urban_classes_o is
	 ! determined when the total % urban is 0, according to the input data.
	 !
	 ! TODO (WJS 6-12-14): I think this could be rewritten slightly to take advantage of the
	 ! new mkpctPftTypeMod (which should then be renamed to something more general; or maybe
	 ! better, in terms of maintaining helpful abstractions, there could be a new type to
	 ! handle urban, and both that and pct_pft_type could be build on a single set of shared
	 ! code - either as a single base class or through a "has-a" mechanism). This would allow
	 ! us to combine pcturb_o and urban_classes_o into a single derived type variable. I think
	 ! this would also replace the use of normalize_classes_by_gcell, and maybe some other
	 ! urban-specific code.
	 !
	 ! uses
	 use mkinputMod, only: mksrf_fdynuse
	 !
	 ! input/output variables
	 character(len=*) , intent(in)    :: file_mesh_i          ! input mesh file name
	 character(len=*) , intent(in)    :: file_data_i          ! input data file name
	 type(ESMF_Mesh)  , intent(in)    :: mesh_o               ! model mesh
	 real(r8)         , intent(inout) :: pcturb_o(:)            ! output grid: total % urban
	 real(r8)         , intent(inout) :: urban_classes_o(:,:) ! output grid: breakdown of total urban into each class
	 integer          , intent(inout) :: region_o(:)          ! output grid: region ID
	 integer          , intent(out)   :: rc

	 ! local variables:
	 type(ESMF_Mesh)        :: mesh_i
	 ! [YC DEV03 BEGIN] Grid geometry handles
	 type(ESMF_Grid)        :: grid_i
	 type(ESMF_DistGrid)    :: distgrid_i
	 ! [YC DEV03 END]
	 type(file_desc_t)      :: pioid
	 integer , allocatable  :: mask_i(:)
	 real(r8), allocatable  :: frac_i(:)
	 real(r8), allocatable  :: data_i(:,:)
	 real(r8), allocatable  :: data_o(:,:)
	 real(r8), allocatable  :: urban_classes_gcell_o(:,:) ! % putput urban in each density class (% of total grid cell area)
	 integer , allocatable  :: region_i(:)                ! input grid: region ID
	 integer                :: ni,no                      ! indices
	 integer                :: ns_i, ns_o                 ! array sizes
	 integer                :: n,k,l                      ! indices
	 integer                :: max_regions                ! maximum region index
	 integer                :: max_index(1)
	 integer                :: rcode, ier                 ! error status
	 character(len=*), parameter :: subname = 'mkurban'
	 !-----------------------------------------------------------------------

	 rc = ESMF_SUCCESS

	 if (root_task) then
		 write(ndiag,*)
		 write(ndiag,'(1x,80a1)') ('=',k=1,80)
		 write(ndiag,*)
		 write(ndiag,'(a)') 'Attempting to make %urban .....'
		 write(ndiag,'(a)') ' Input file is '//trim(file_data_i)
	 end if

	 ! Open input data file
	 call ESMF_VMLogMemInfo("Before pio_openfile for "//trim(file_data_i))
	 ! [YC DEV05 BEGIN] Select continuous input backend
	 if (use_continuous_ucp) then
		 call mkpio_open_rawdata(trim(file_data_i), pioid, rc, iotype=PIO_IOTYPE_PNETCDF)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
	 else
		 rcode = pio_openfile(pio_iosystem, pioid, pio_iotype, trim(file_data_i), pio_nowrite)
	 end if
	 ! [YC DEV05 END]
	 call ESMF_VMLogMemInfo("After pio_openfile "//trim(file_data_i))

	 ! [YC DEV04 BEGIN] Create or reuse the continuous source Grid
	 if (use_continuous_ucp) then
		 call ESMF_VMLogMemInfo("Before create grid_i in "//trim(subname))
		 if (continuous_urban_grid_created) then
			 if (trim(file_mesh_i) /= trim(continuous_urban_grid_filename)) then
				 call shr_sys_abort('continuous urban Grid already created with a different SCRIP file')
			 end if
		 else
			 continuous_urban_grid = ESMF_GridCreate(filename=trim(file_mesh_i), &
				  fileformat=ESMF_FILEFORMAT_SCRIP, isSphere=.true., &
				  addCornerStagger=.true., rc=rc)
			 if (ChkErr(rc,__LINE__,u_FILE_u)) return
			 continuous_urban_grid_created = .true.
			 continuous_urban_grid_filename = trim(file_mesh_i)
		 end if
		 grid_i = continuous_urban_grid
		 call ESMF_GridGet(grid_i, distgrid=distgrid_i, rc=rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call ESMF_DistGridGet(distgrid_i, localDE=0, elementCount=ns_i, rc=rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call ESMF_VMLogMemInfo("After create grid_i in "//trim(subname))
	 else
		 ! Read in input mesh
		 call ESMF_VMLogMemInfo("Before create mesh_i in "//trim(subname))
		 mesh_i = ESMF_MeshCreate(filename=trim(file_mesh_i), fileformat=ESMF_FILEFORMAT_ESMFMESH, rc=rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call ESMF_VMLogMemInfo("After create mesh_i in "//trim(subname))

		 ! Determine ns_i
		 call ESMF_MeshGet(mesh_i, numOwnedElements=ns_i, rc=rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
	 end if
	 ! [YC DEV04 END]

	 ! Determine ns_o
	 call ESMF_MeshGet(mesh_o, numOwnedElements=ns_o, rc=rc)
	 if (ChkErr(rc,__LINE__,u_FILE_u)) return

	 ! Get the landmask from the input data file and reset the mesh mask based on that
	 allocate(frac_i(ns_i), stat=ier)
	 if (ier/=0) call shr_sys_abort()
	 ! [YC DEV01 BEGIN] Read the urban land mask
	 if (use_continuous_ucp) then
		 call mkpio_get_rawdata(pioid, 'LANDMASK', grid_i, frac_i, rc=rc)
		 if (chkerr(rc,__LINE__,u_FILE_u)) return
	 else
		 allocate(mask_i(ns_i), stat=ier)
		 if (ier/=0) call shr_sys_abort()
		 call mkpio_get_rawdata(pioid, 'LANDMASK', mesh_i, frac_i, rc=rc)
		 if (chkerr(rc,__LINE__,u_FILE_u)) return
		 do ni = 1,ns_i
			 if (frac_i(ni) > 0._r8) then
				 mask_i(ni) = 1
			 else
				 mask_i(ni) = 0
			 end if
		 end do
		 call ESMF_MeshSet(mesh_i, elementMask=mask_i, rc=rc)
		 if (chkerr(rc,__LINE__,u_FILE_u)) return
	 end if
	 ! [YC DEV01 END]

	 ! Create a route handle between the input and output mesh
	 if (.not. ESMF_RouteHandleIsCreated(routehandle_mkurban_nonorm)) then
		 allocate(frac_o_mkurban_nonorm(ns_o))
		 ! [YC DEV03 BEGIN] Select Grid-to-Mesh fraction route
		 if (use_continuous_ucp) then
			 call create_routehandle_grid_to_mesh_r8(grid_i=grid_i, mesh_o=mesh_o, &
				  norm_by_fracs=.false., routehandle=routehandle_mkurban_nonorm, &
				  frac_o=frac_o_mkurban_nonorm, rc=rc)
		 else
			 call create_routehandle_r8(mesh_i=mesh_i, mesh_o=mesh_o, norm_by_fracs=.false., &
				  routehandle=routehandle_mkurban_nonorm, frac_o=frac_o_mkurban_nonorm, rc=rc)
		 end if
		 ! [YC DEV03 END]
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call ESMF_VMLogMemInfo("After create routehandle in "//trim(subname))
	 end if

	 ! Read in input data
	 ! - levels are the outermost dimension in pio reads
	 ! - levels are the innermost dimension for esmf fields
	 ! Input data is read into (ns_i,numurbl) array and then transferred to data_i(numurbl,ns_i)
   ! [YC DEV01 BEGIN] Read a single continuous urban-percentage field
   if (.not. use_continuous_ucp) then
    allocate(data_i(numurbl,ns_i),stat=ier)
    if (ier/=0) call shr_sys_abort()
    allocate(data_o(numurbl,ns_o),stat=ier)
    if (ier/=0) call shr_sys_abort()
    call mkpio_get_rawdata(pioid, 'PCT_URBAN', mesh_i, data_i, rc=rc)
   else
    ! Continuous PCT_URBAN has no density-class dimension.
    allocate(data_i(ns_i,1),stat=ier)
    if (ier/=0) call shr_sys_abort()
    allocate(data_o(ns_o,1),stat=ier)
    if (ier/=0) call shr_sys_abort()
    call mkpio_get_rawdata(pioid, 'PCT_URBAN', grid_i, data_i(:,1), rc=rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) return
    where (frac_i <= 0._r8) data_i(:,1) = 0._r8
   end if
   ! [YC DEV01 END]
	 if (chkerr(rc,__LINE__,u_FILE_u)) return
	 call ESMF_VMLogMemInfo("After mkpio_getrawdata in "//trim(subname))

	 ! Regrid input data to model resolution
	 !
	 ! Use a nonorm mapper because we're mapping a field expressed as % of the grid cell area
   ! [YC DEV01 BEGIN] Regrid continuous urban percentage
   if (.not. use_continuous_ucp) then
	  call regrid_rawdata(mesh_i, mesh_o, routehandle_mkurban_nonorm, data_i, data_o, 1, numurbl, rc)
   else
    ! PCT_URBAN now is 1d not 2d
    call regrid_rawdata(grid_i, mesh_o, routehandle_mkurban_nonorm, data_i(:,1), data_o(:,1), rc)
   end if
   ! [YC DEV01 END]
   if (ChkErr(rc,__LINE__,u_FILE_u)) return
   call ESMF_VMLogMemInfo("After regrid_data for in "//trim(subname))

	 ! Now Determine total % urban
	 ! urbn_classes_gcell_o is % urban  of total grid cell area for each density class
   ! [YC DEV01 BEGIN] Assign total urban cover to density class 3
   
   allocate(urban_classes_gcell_o(ns_o, numurbl), stat=ier)
   if (ier/=0) call shr_sys_abort()
   if (.not. use_continuous_ucp) then
    do l = 1,numurbl
      do no = 1,ns_o
        urban_classes_gcell_o(no,l) = data_o(l,no)
      end do
    end do
    do no = 1, ns_o
      pcturb_o(no) = sum(urban_classes_gcell_o(no,:))
    end do
   else
    pcturb_o = data_o(:,1)
    ! still needs to assign to urban_classes_gcell_o in case there is FillVal
    urban_classes_gcell_o(:,:)          = 0.0_r8
    urban_classes_gcell_o(:, numurbl)   = pcturb_o(:)
   end if
  ! Check for conservation
  do no = 1, ns_o
    if ((pcturb_o(no)) > 100.000001_r8) then
      write (6,'(a,d13.5,a,i8)') trim(subname)//' error: percent urban = ',pcturb_o(no), &
          ' greater than 100.000001 for no = ',no
      call shr_sys_abort()
    end if
  enddo 

   ! [YC DEV01 END]
  
	! Determine urban_classes_o
	! Make percent urban on output grid, given percent urban on input grid
	! Determine pcturb_o on ouput grid:

  call normalize_urbn_by_tot(urban_classes_gcell_o, pcturb_o, urban_classes_o)
  call ESMF_LogWrite("After normalize_urbn", ESMF_LOGMSG_INFO)

  ! Handle special cases
  ! Note that, for all these adjustments of total urban %, we do not change the breakdown
  ! into the different urban classes. In particular: when pcturb_o is set to 0 for a point,
  ! the breakdown into the different urban classes is maintained as it was before.
  ! Set points to 0% if they fall below a given threshold
  do no = 1, ns_o
    if (pcturb_o(no) < MIN_DENS) then
    pcturb_o(no) = 0._r8
    end if
  end do

	 ! Print diagnostics
	 ! TODO: call to mkurban_pct_diagnostics has to be rewritten
	 ! First, recompute urban_classes_gcell_o, based on any changes we have made to pcturb_o
	 ! call normalize_classes_by_gcell(urban_classes_o, pcturb_o, urban_classes_gcell_o)
	 ! do k = 1, numurbl
	 !    call mkurban_pct_diagnostics(ldomain, tdomain, tgridmap, &
	 !         urban_classes_gcell_i(:,k), urban_classes_gcell_o(:,k), &
	 !         ndiag, dens_class=k, frac_dst=frac_dst)
	 ! end do

	 if (root_task) then
		 write (ndiag,'(a)') 'Successfully made %urban'
	 end if

   ! [YC DEV01 BEGIN] Bypass categorical region lookup
   if (use_continuous_ucp) then
    if (root_task) write(ndiag,*) 'YC: continuous mode -> skipping urban region detection'
   else
    ! ------------------------------------------------------
    ! Read in region field
    ! ------------------------------------------------------

    if (root_task) then
      write(ndiag,*)
      write(ndiag,'(1x,80a1)') ('=',k=1,80)
      write(ndiag,*)
      write(ndiag,'(a)') 'Attempting to make urban region .....'
      write(ndiag,'(a)') ' Input file is '//trim(file_data_i)
    end if

    ! Read in region_i
    allocate(region_i(ns_i), stat=ier)
    if (ier/=0) call shr_sys_abort()
    call mkpio_get_rawdata(pioid, 'REGION_ID', mesh_i, region_i, rc=rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) return
    call ESMF_LogWrite("After reading in region_id in "//trim(subname), ESMF_LOGMSG_INFO)
    max_regions = nregions
    if (root_task) then
      write(ndiag,'(a,i8)')" max urban regions = ",max_regions
    end if

    ! Create a multi-dimensional array (data_i) where each ungridded dimension corresponds to a 2d field
    ! where there is a 1 for every gridcell that has region_i equal to a given region
    if (allocated(data_i)) deallocate(data_i)
    allocate(data_i(max_regions, ns_i), stat=ier)
    if (ier/=0) call shr_sys_abort('error allocating data_i(max_regions, ns_i)')
    data_i(:,:) = 0._r8
    do l = 1,max_regions
      do ni = 1,ns_i
        if (region_i(ni) == l) then
          data_i(l,ni) = 1._r8 * frac_i(ni)
        end if
      end do
    end do
    deallocate(frac_i)

    ! Regrid data_i to data_o
    if (allocated(data_o)) deallocate(data_o)
    allocate(data_o(max_regions, ns_o), stat=ier)
    if (ier/=0) call shr_sys_abort('error allocating data_i(max_regions, ns_o)')
    ! This regridding could be done either with or without fracarea normalization,
    ! because we just use it to find a dominant value. We use nonorm because we already
    ! have a nonorm mapper for the sake of PCTURB and this way we don't need to make a
    ! separate mapper with fracarea normalization.
    call regrid_rawdata(mesh_i, mesh_o, routehandle_mkurban_nonorm, data_i, data_o, 1, nregions, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    ! Now find dominant region in each output gridcell - this is identical to the maximum index
    region_o(:) = 0
    do no = 1,ns_o
      max_index = maxloc(data_o(:,no))
      if (data_o(max_index(1),no) > 0._r8) then
        region_o(no) = max_index(1)
      end if
    end do

    if (root_task) then
      write (ndiag,'(a)') 'Successfully made urban region'
      write (ndiag,*)
    end if

    ! Output diagnostics
    call output_diagnostics_index(mesh_i, mesh_o, mask_i, frac_o_mkurban_nonorm, &
        1, max_regions, region_i, region_o, 'urban region', ndiag, rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) call shr_sys_abort()

   end if
    if (allocated(frac_i)) deallocate(frac_i)
	! [YC DEV01 END]
    ! Close the file
    call pio_closefile(pioid)

    ! Deallocate dynamic memory & other clean up
    ! TODO: determine what to deallocate
    ! deallocate (urban_classes_gcell_i, urban_classes_gcell_o, region_i)
    if (mksrf_fdynuse == ' ') then  ! ...else we will reuse it
      deallocate(frac_o_mkurban_nonorm)
      call ESMF_VMLogMemInfo("Before destroy operation in "//trim(subname))
      call ESMF_RouteHandleDestroy(routehandle_mkurban_nonorm, nogarbage = .true., rc=rc)
      if (chkerr(rc,__LINE__,u_FILE_u)) call shr_sys_abort()
    end if
    ! [YC DEV04 BEGIN] Preserve the Grid for UCP generation
    if (use_continuous_ucp) then
      call ESMF_VMLogMemInfo("Preserving continuous urban grid for mkurbanpar")
    else
      call ESMF_MeshDestroy(mesh_i, nogarbage = .true., rc=rc)
      if (chkerr(rc,__LINE__,u_FILE_u)) call shr_sys_abort()
    end if
    ! [YC DEV04 END]
    call ESMF_VMLogMemInfo("after destroy operation in "//trim(subname))
  
  end subroutine mkurban

  !===============================================================
  subroutine normalize_urbn_by_tot(classes_pct_gcell, sums, classes_pct_tot)
	 !
	 ! Normalizes urban class areas to produce % cover of each class, as % of total urban area
	 !
	 ! Specifically: Given (1) an array specifying the % cover of each urban class, as a % of
	 ! the total grid cell area ('classes_pct_gcell'), and (2) a vector giving the total urban
	 ! area in each grid cell, expressed as % of the grid cell area: Returns an array
	 ! ('classes_pct_tot') of the same dimensionality as classes_pct_gcell, where the values
	 ! now give % cover of each class as a % of the total urban area.
	 !
	 ! Assumes that sums(n) = sum(classes_pct_gcell(n,:))
	 !
	 ! When sums(n) = 0, the creation of classes_pct_tot(n,:) is ambiguous. Here we use the
	 ! rule that all area is assigned to the medium-density class, defined by parameter MD.
	 !
	 ! The returned array satisfies sum(classes_pct_tot(n,:))==100 for all n (within rounding error)

	 ! input/output variables
	 real(r8), intent(in)   :: classes_pct_gcell(:,:) ! % cover of classes as % of grid cell
	 real(r8), intent(in)   :: sums(:)                ! totals, as % of grid cell
	 real(r8), intent(inout):: classes_pct_tot(:,:)   ! % cover of classes as % of total

	 ! local variables:
	 integer  :: n         ! index
	 integer  :: n_max     ! number of points
	 integer  :: nclasses  ! number of classes
	 real(r8) :: suma      ! sum for error check

	 ! index of medium-density class, which is where we assign urban areas when the total
	 ! urban area is 0
	 integer, parameter :: MD = 3

	 ! relative error tolerance for error check
	 real(r8), parameter :: relerr = 1.e-10_r8

	 character(len=*), parameter :: subname = 'normalize_urbn_by_tot'
	 !-----------------------------------------------------------------------

	 ! Error-check inputs
	 n_max = size(sums)
	 if (size(classes_pct_tot, 1)   /= n_max .or. &
		  size(classes_pct_gcell, 1) /= n_max) then
		 write(6,*) subname//' ERROR: array size mismatch'
		 write(6,*) 'size(sums)                 = ', n_max
		 write(6,*) 'size(classes_pct_tot, 1)   = ', size(classes_pct_tot, 1)
		 write(6,*) 'size(classes_pct_gcell, 1) = ', size(classes_pct_gcell, 1)
		 call shr_sys_abort()
	 end if
	 if (size(classes_pct_tot, 2) /= size(classes_pct_gcell, 2)) then
		 write(6,*) subname//' ERROR: array size mismatch'
		 write(6,*) 'size(classes_pct_tot, 2)   = ', size(classes_pct_tot, 2)
		 write(6,*) 'size(classes_pct_gcell, 2) = ', size(classes_pct_gcell, 2)
		 call shr_sys_abort()
	 end if
	 nclasses = size(classes_pct_gcell, 2)
	 if (MD > nclasses) then
		 write(6,*) subname//' ERROR: MD exceeds nclasses'
		 write(6,*) 'MD       = ', MD
		 write(6,*) 'nclasses = ', nclasses
		 call shr_sys_abort()
	 end if

	 ! Do the work
	 do n = 1, n_max
		 if (sums(n) > 0._r8) then
			 classes_pct_tot(n,:) = classes_pct_gcell(n,:)/sums(n) * 100._r8
		 else
			 ! Creation of classes_pct_tot is ambiguous. Apply the rule that all area is
			 ! assigned to the medium-density class.
			 classes_pct_tot(n,:)  =   0._r8
			 classes_pct_tot(n,MD) = 100._r8
		 end if
	 end do

	 ! Error-check output: Make sure sum(classes_pct_tot(n,:)) = 100 for all n

	 do n = 1, n_max
		 suma = sum(classes_pct_tot(n,:))
		 if (abs(suma/100._r8 - 1._r8) > relerr) then
			 write(6,*) subname//' ERROR: sum does not equal 100 at point ', n
			 write(6,*) 'suma = ', suma
			 call shr_sys_abort()
		 end if
	 end do

  end subroutine normalize_urbn_by_tot

  !===============================================================
  ! [YC DEV06 BEGIN] Return UCP status to the caller
  subroutine mkurbanpar(datfname_i, pioid_o, mesh_o, &
		 region_o, urban_classes_gcell_o, urban_skip_abort_on_invalid_data_check, rc)
  ! [YC DEV06 END]
	 !
	 ! Make Urban Parameter data using the information from region_o input
	 !
	 ! Note that, in a grid cell with region_o==r, parameter values are filled from region r
	 ! for ALL density classes. Thus, the parameter variables have a numurbl dimension along
	 ! with their other dimensions.
	 !
	 ! Note that we will have a 'nodata' value (given by the fill_val value associated with
	 ! each parameter) wherever (1) we have a nodata value for region_o, or (2) the parameter
	 ! has nodata for the given region/density combination in the input lookup table.
	 !
	 ! input/output variables
	 character(len=*)  , intent(in)    :: datfname_i                 ! input data file name
	 type(file_desc_t) , intent(inout) :: pioid_o                    ! output file pio id
	 type(ESMF_Mesh)   , intent(in)    :: mesh_o                     ! model mesh
	 integer           , intent(in)    :: region_o(:)                ! output grid: region ID (length: ns_o)
	 real(r8)          , intent(in)    :: urban_classes_gcell_o(:,:) ! output grid: percent urban in each density class
																						  ! (% of total grid cell area) (dimensions: ns_o, numurbl)
	 logical           , intent(in)    :: urban_skip_abort_on_invalid_data_check
	 ! [YC DEV06 BEGIN] UCP return status
	 integer           , intent(out)   :: rc                          ! error status
	 ! [YC DEV06 END]

	 ! local variables
	 ! Type to store information about each urban parameter
	 type param
		 character(len=32) :: name          ! name in input & output files
		 real(r8)          :: fill_val      ! value to put where we have no data in output
		 logical           :: check_invalid ! should we check whether there are any invalid data in the output?
	 end type param
	 integer , allocatable :: idata_scalar_o(:,:)  ! output array for parameters with no extra dimensions
	 real(r8), allocatable :: data_scalar_o(:,:)   ! output array for parameters with no extra dimensions
	 real(r8), allocatable :: data_rad_o(:,:,:,:)  ! output array for parameters dimensioned by numrad & numsolar
	 real(r8), allocatable :: data_levurb_o(:,:,:) ! output array for parameters dimensioned by nlevurb
	 ! [YC DEV05 BEGIN] UCP batch buffers
	 real(r8), allocatable :: data_2d_batch_o(:,:,:)
	 character(len=32), allocatable :: batch_varnames(:)
	 ! [YC DEV05 END]
	 integer , allocatable :: unity_dens_o(:,:)    ! artificial density indices
	 integer               :: nlevurb_i            ! input  grid: number of urban vertical levels
	 integer               :: numsolar_i           ! input  grid: number of solar type (DIR/DIF)
	 integer               :: numrad_i             ! input  grid: number of solar bands (VIS/NIR)
	 integer               :: m,n,no,ns_o,p,k      ! indices
	 type(file_desc_t)     :: pioid_i
	 type(var_desc_t)      :: pio_varid
	 type(io_desc_t)       :: pio_iodesc
	 integer               :: pio_vartype
	 integer               :: dimid
	 integer               :: ier, rcode           ! error status
	 character(len=cs)     :: varname              ! variable name
	 integer               :: xtype                ! external type
   ! [YC DEV04 BEGIN] Shared source fields and cached denominators
   type(ESMF_Grid) :: grid_i
   type(ESMF_DistGrid) :: distgrid_i
   type(ESMF_RouteHandle) :: routehandle_continuous
   real(r8), allocatable :: landmask_i(:)
   real(r8), allocatable :: wtlunit_roof_i(:)
   real(r8), allocatable :: wtroad_perv_i(:)
   real(r8), allocatable :: canyon_hwr_i(:)
   real(r8), allocatable :: pct_urban_i(:)
   real(r8), allocatable :: lambda_w_i(:)
   real(r8), allocatable, target :: weight_frac_o(:)
   real(r8), allocatable, target :: weight_roof_o(:)
   real(r8), allocatable, target :: weight_improad_o(:)
   real(r8), allocatable, target :: weight_perroad_o(:)
   real(r8), allocatable, target :: weight_wall_o(:)
   integer :: ns_i
   type(var_desc_t) :: pio_varid_grid_2d
   type(io_desc_t) :: pio_iodesc_grid_2d
   integer :: pio_vartype_grid_2d
   integer :: pio_dimlens_grid_2d(2)
   logical :: pio_iodesc_grid_2d_created
   ! [YC DEV04 END]
   ! [YC DEV06 BEGIN] Cached scalar output descriptors and flush state
   type(io_desc_t) :: pio_iodesc_scalar_real
   type(io_desc_t) :: pio_iodesc_scalar_int
   logical :: pio_iodesc_scalar_real_created
   logical :: pio_iodesc_scalar_int_created
   integer, parameter :: continuous_scalar_sync_group_size = 3
   integer :: continuous_scalar_writes_pending
   ! [YC DEV06 END]
		

	 ! information on extra dimensions for lookup tables greater than 2-d:
	 type(dim_slice_type), allocatable :: extra_dims(:)

	 ! value to put where we have no data in output variables, for real-valued parameters
	 real(r8), parameter :: fill_val_real = 0._r8

	 ! To add a new urban parameter, simply add an element to one of the below lists
	 ! (params_scalar, params_rad or params_levurb)

	 ! Urban parameters with no extra dimensions
	 type(param), parameter :: params_scalar(13) = &
			(/ param('CANYON_HWR'      , fill_val_real, .true.), &  ! 1
				param('EM_IMPROAD'      , fill_val_real, .true.), &  ! 2
				param('EM_PERROAD'      , fill_val_real, .true.), &  ! 3
				param('EM_ROOF'         , fill_val_real, .true.), &  ! 4
				param('EM_WALL'         , fill_val_real, .true.), &  ! 5
				param('HT_ROOF'         , fill_val_real, .true.), &  ! 6
				param('THICK_ROOF'      , fill_val_real, .true.), &  ! 7
				param('THICK_WALL'      , fill_val_real, .true.), &  ! 8
				param('T_BUILDING_MIN'  , fill_val_real, .true.), &  ! 9
				param('WIND_HGT_CANYON' , fill_val_real, .true.), &  ! 10
				param('WTLUNIT_ROOF'    , fill_val_real, .true.), &  ! 11
				param('WTROAD_PERV'     , fill_val_real, .true.), &  ! 12

				! Note that NLEV_IMPROAD is written as an integer, meaning that type conversion occurs
				! by truncation. Thus we expect the values in the NLEV_IMPROAD lookup table to be exact;
				! e.g., if a value were 1.99999 rather than 2.0000, it would be written as 1 instead of 2
				! Also note: we use fill_val=-1 rather than 0, because 0 appears in the lookup table
				param('NLEV_IMPROAD'    , -1            , .true.) /)  ! 13

	 ! Urban parameters dimensioned by numrad & numsolar
	 type(param), parameter :: params_rad(4) = &
			(/ param('ALB_IMPROAD' , fill_val_real, .true.), &  ! 1
				param('ALB_PERROAD' , fill_val_real, .true.), &  ! 2
				param('ALB_ROOF'    , fill_val_real, .true.), &  ! 3
				param('ALB_WALL'    , fill_val_real, .true.) /)  ! 4

	 ! suffix for variables dimensioned by numsolar, for each value of numsolar:
	 character(len=8), parameter :: solar_suffix(numsolar) = (/'_DIR', '_DIF'/)

	 ! Urban parameters dimensioned by nlevurb
	 type(param), parameter :: params_levurb(6) = &
			(/ param('TK_ROOF', fill_val_real, .true.), &    ! 1
				param('TK_WALL', fill_val_real, .true.), &    ! 2
				param('CV_ROOF', fill_val_real, .true.), &    ! 3
				param('CV_WALL', fill_val_real, .true.), &    ! 4

				! Impervious road thermal conductivity and heat capacity have varying levels of
				! data. Thus, we expect to find some missing values in the lookup table -- we
				! do not want to treat that as an error -- thus, we set check_invalid=.false.
				param('CV_IMPROAD', fill_val_real, .false.), & ! 5
				param('TK_IMPROAD', fill_val_real, .false.) /) ! 6

	 character(len=*), parameter :: subname = 'mkurbanpar'
	 !-----------------------------------------------------------------------

	 ! [YC DEV06 BEGIN] Initialize PIO lifecycle state
	 rc = ESMF_SUCCESS
	 pio_iodesc_grid_2d_created = .false.
	 pio_iodesc_scalar_real_created = .false.
	 pio_iodesc_scalar_int_created = .false.
	 continuous_scalar_writes_pending = 0
	 ! [YC DEV06 END]

	 if (root_task) then
		 write (ndiag,'(a)') 'Attempting to make Urban Parameters .....'
	 end if

	 ! Determine & error-check array sizes
	 ns_o = size(region_o)
	 if (size(urban_classes_gcell_o, 1) /= ns_o) then
		 write(6,*) modname//':'//subname//' ERROR: array size mismatch'
		 write(6,*) 'size(region_o) = ', size(region_o)
		 write(6,*) 'size(urban_classes_gcell_o, 1) = ', size(urban_classes_gcell_o, 1)
		 call shr_sys_abort()
	 end if
	 if (size(urban_classes_gcell_o, 2) /= numurbl) then
		 write(6,*) modname//':'//subname//' ERROR: array size mismatch'
		 write(6,*) 'size(urban_classes_gcell_o, 2) = ', size(urban_classes_gcell_o, 2)
		 write(6,*) 'numurbl = ', numurbl
	 end if

	 ! Read dimensions from input file
	 if (root_task) then
		 write (ndiag,'(a)') 'Opening input urban parameter file: '//trim(datfname_i)
	 end if
	 ! [YC DEV02 BEGIN] Continuous UCP input dimensions
	 if (use_continuous_ucp) then
		! [YC DEV05 BEGIN] Open CDF5 input with PnetCDF
		call mkpio_open_rawdata(trim(datfname_i), pioid_i, rc, iotype=PIO_IOTYPE_PNETCDF)
		if (ChkErr(rc,__LINE__,u_FILE_u)) return
		! [YC DEV05 END]
		nlevurb_i = nlevurb
		numsolar_i = numsolar
		numrad_i = numrad
	 else
		! [YC DEV06 BEGIN] Propagate input metadata errors
		rcode = pio_openfile(pio_iosystem, pioid_i, pio_iotype, trim(datfname_i), pio_nowrite)
		! Propagate PIO errors immediately.
		call mkpio_check_pio_status(rcode, "opening urban parameter file "//trim(datfname_i), rc)
		if (ChkErr(rc,__LINE__,u_FILE_u)) return
		rcode = pio_inq_dimid(pioid_i, 'nlevurb', dimid)
		call mkpio_check_pio_status(rcode, "inquiring nlevurb dimension", rc)
		if (ChkErr(rc,__LINE__,u_FILE_u)) return
		rcode = pio_inq_dimlen(pioid_i, dimid, nlevurb_i)
		call mkpio_check_pio_status(rcode, "inquiring nlevurb length", rc)
		if (ChkErr(rc,__LINE__,u_FILE_u)) return
		rcode = pio_inq_dimid(pioid_i, 'numsolar', dimid)
		call mkpio_check_pio_status(rcode, "inquiring numsolar dimension", rc)
		if (ChkErr(rc,__LINE__,u_FILE_u)) return
		rcode = pio_inq_dimlen(pioid_i, dimid, numsolar_i)
		call mkpio_check_pio_status(rcode, "inquiring numsolar length", rc)
		if (ChkErr(rc,__LINE__,u_FILE_u)) return
		rcode = pio_inq_dimid(pioid_i, 'numrad', dimid)
		call mkpio_check_pio_status(rcode, "inquiring numrad dimension", rc)
		if (ChkErr(rc,__LINE__,u_FILE_u)) return
		rcode = pio_inq_dimlen(pioid_i, dimid, numrad_i)
		call mkpio_check_pio_status(rcode, "inquiring numrad length", rc)
		if (ChkErr(rc,__LINE__,u_FILE_u)) return
		! [YC DEV06 END]
	 end if
	 ! [YC DEV02 END]

	 if (nlevurb_i /= nlevurb) then
		 write(6,*)'MKURBANPAR: parameter nlevurb= ',nlevurb, &
				'does not equal input dataset nlevurb= ',nlevurb_i
		 call shr_sys_abort()
	 endif
	 if (numsolar_i /= numsolar) then
		 write(6,*)'MKURBANPAR: parameter numsolar= ',numsolar, &
				'does not equal input dataset numsolar= ',numsolar_i
		 call shr_sys_abort()
	 endif
	 if (numrad_i /= numrad) then
		 write(6,*)'MKURBANPAR: parameter numrad= ',numrad, &
				'does not equal input dataset numrad= ',numrad_i
		 call shr_sys_abort()
	 endif

	 ! [YC DEV04 BEGIN] Reuse Grid, common fields, route and denominators
	 if (use_continuous_ucp) then
		 call ESMF_VMLogMemInfo("Before reuse continuous urban grid in "//trim(subname))
		 if (continuous_urban_grid_created) then
			 if (trim(mksrf_furban_cont_ucp_mesh) /= trim(continuous_urban_grid_filename)) then
				 call shr_sys_abort('continuous UCP SCRIP file differs from cached urban Grid file')
			 end if
		 else
			 continuous_urban_grid = ESMF_GridCreate(filename=trim(mksrf_furban_cont_ucp_mesh), &
				  fileformat=ESMF_FILEFORMAT_SCRIP, isSphere=.true., &
				  addCornerStagger=.true., rc=rc)
			 if (ChkErr(rc,__LINE__,u_FILE_u)) return
			 continuous_urban_grid_created = .true.
			 continuous_urban_grid_filename = trim(mksrf_furban_cont_ucp_mesh)
		 end if
		 grid_i = continuous_urban_grid
		 call ESMF_GridGet(grid_i, distgrid=distgrid_i, rc=rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call ESMF_DistGridGet(distgrid_i, localDE=0, elementCount=ns_i, rc=rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call ESMF_VMLogMemInfo("After reuse continuous urban grid in "//trim(subname))

		 ! Reuse one source decomposition for all continuous 2-D reads.
		 call mkpio_iodesc_rawdata_grid(grid_i, 'LANDMASK', pioid_i, pio_varid_grid_2d, &
			  pio_vartype_grid_2d, pio_iodesc_grid_2d, rc, expected_nlev=1, &
			  spatial_dimlens=pio_dimlens_grid_2d)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 pio_iodesc_grid_2d_created = .true.

		 allocate(landmask_i(ns_i), wtlunit_roof_i(ns_i), wtroad_perv_i(ns_i), &
			  canyon_hwr_i(ns_i), pct_urban_i(ns_i), lambda_w_i(ns_i), stat=ier)
		 if (ier /= 0) call shr_sys_abort('mkurbanpar continuous input allocation error')
		 call mkpio_get_rawdata_grid_cached(pioid_i, 'LANDMASK', pio_iodesc_grid_2d, &
			  pio_vartype_grid_2d, pio_dimlens_grid_2d, landmask_i, rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call mkpio_get_rawdata_grid_cached(pioid_i, 'WTLUNIT_ROOF', pio_iodesc_grid_2d, &
			  pio_vartype_grid_2d, pio_dimlens_grid_2d, wtlunit_roof_i, rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call mkpio_get_rawdata_grid_cached(pioid_i, 'WTROAD_PERV', pio_iodesc_grid_2d, &
			  pio_vartype_grid_2d, pio_dimlens_grid_2d, wtroad_perv_i, rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call mkpio_get_rawdata_grid_cached(pioid_i, 'CANYON_HWR', pio_iodesc_grid_2d, &
			  pio_vartype_grid_2d, pio_dimlens_grid_2d, canyon_hwr_i, rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call mkpio_get_rawdata_grid_cached(pioid_i, 'PCT_URBAN', pio_iodesc_grid_2d, &
			  pio_vartype_grid_2d, pio_dimlens_grid_2d, pct_urban_i, rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return

		 ! [YC DEV02 BEGIN] Remove nonurban NaNs before constructing facet weights
		 call mask_continuous_field(landmask_i, 'LANDMASK', rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call mask_continuous_field(pct_urban_i, 'PCT_URBAN', rc, landmask_i > 0._r8)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call mask_continuous_field(wtlunit_roof_i, 'WTLUNIT_ROOF', rc, pct_urban_i > 0._r8)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call mask_continuous_field(wtroad_perv_i, 'WTROAD_PERV', rc, pct_urban_i > 0._r8)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call mask_continuous_field(canyon_hwr_i, 'CANYON_HWR', rc, pct_urban_i > 0._r8)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 ! [YC DEV02 END]
		 lambda_w_i = 2._r8 * canyon_hwr_i * (1._r8 - wtlunit_roof_i)

		 call create_routehandle_grid_to_mesh_r8(grid_i=grid_i, mesh_o=mesh_o, &
			  norm_by_fracs=.true., routehandle=routehandle_continuous, rc=rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call ESMF_VMLogMemInfo("After create continuous urban routehandle in "//trim(subname))

		 call cache_continuous_ucp_denominators(rc=rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call ESMF_VMLogMemInfo("After cache continuous UCP denominators in "//trim(subname))
	 end if
	 ! [YC DEV04 END]

	 ! Create an array that will hold the density indices
	 ! In a given grid cell, we output parameter values for all density classes, for the
	 ! region of that grid cell. In order to do this while still using the lookup_2d
	 ! routine, we create a dummy unity_dens_o array that contains the density values
	 ! passed to the lookup routine.

	 allocate(unity_dens_o(ns_o, numurbl))
	 do k = 1, numurbl
		 unity_dens_o(:,k) = k
	 end do

	 ! ------------------------------------------------
	 ! Handle urban parameters with no extra dimensions
	 ! ------------------------------------------------

	 allocate(data_scalar_o(ns_o, numurbl), stat=ier)
	 data_scalar_o(:,:) = 0._r8
	 if (ier /= 0) call shr_sys_abort('mkurbanpar allocation error')

	 ! [YC DEV05 BEGIN] Dispatch scalar batches
	 if (use_continuous_ucp) then
		 do p = 1, size(params_scalar)
			 if (trim(params_scalar(p)%name) == 'WIND_HGT_CANYON') cycle
			 if (trim(params_scalar(p)%name) == 'HT_ROOF') then
				 call process_continuous_scalar_batch((/6, 10/), rc=rc)
			 else
				 call process_continuous_scalar_batch((/p/), rc=rc)
			 end if
			 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 end do
	 else
		 do p = 1, size(params_scalar)
			 call lookup_and_check_err(pioid_i, params_scalar(p)%name, params_scalar(p)%fill_val, &
					params_scalar(p)%check_invalid, urban_skip_abort_on_invalid_data_check, &
					data_scalar_o, n_extra_dims = 0)
			 call write_scalar_ucp(params_scalar(p), rc=rc)
			 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 end do
		 end if
		 ! [YC DEV05 END]
		 ! [YC DEV06 BEGIN] Flush scalar output before freeing descriptors
		 if (use_continuous_ucp) then
			 call flush_continuous_scalar_ucps()
			 if (pio_iodesc_scalar_real_created) then
				 call pio_freedecomp(pioid_o, pio_iodesc_scalar_real)
				 pio_iodesc_scalar_real_created = .false.
			 end if
			 if (pio_iodesc_scalar_int_created) then
				 call pio_freedecomp(pioid_o, pio_iodesc_scalar_int)
				 pio_iodesc_scalar_int_created = .false.
			 end if
		 end if
		 ! [YC DEV06 END]
		 ! [YC DEV04 BEGIN] Release the no-longer-needed canyon field
		 if (use_continuous_ucp .and. allocated(canyon_hwr_i)) deallocate(canyon_hwr_i)
	 ! [YC DEV04 END]

	 deallocate(data_scalar_o)

	 ! ------------------------------------------------
	 ! Handle urban parameters dimensioned by numrad & numsolar
	 ! ------------------------------------------------

	 allocate(data_rad_o(ns_o, numurbl, numrad, numsolar), stat=ier)
	 if (ier /= 0) call shr_sys_abort('mkurbanpar allocation error for data_rad_o')

	 allocate(extra_dims(2))
	 extra_dims(1)%name = 'numrad'
	 extra_dims(2)%name = 'numsolar'

	 ! [YC DEV02 BEGIN] Populate radiative output dimensions
	 ! [YC DEV05 BEGIN] Batch radiative source fields
	 if (use_continuous_ucp) then
		 allocate(data_2d_batch_o(ns_o, numurbl, size(params_rad)), &
			  batch_varnames(size(params_rad)), stat=ier)
		 if (ier /= 0) call shr_sys_abort('mkurbanpar radiative batch allocation error')
		 do p = 1, size(params_rad)
			 batch_varnames(p) = params_rad(p)%name
		 end do
		 call read_agg_continuous_ucps_2d_batch(batch_varnames, data_2d_batch_o, rc=rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
	 end if
	 ! [YC DEV05 END]

	 do p = 1, size(params_rad)
	 if (use_continuous_ucp) then
      ! Replicate across numrad and numsolar (values are constant across these dims)
      if (numrad > 0 .and. numsolar > 0) then
        do m = 1, numsolar
          do n = 1, numrad
            ! data_rad_o is (ns_o, numurbl, numrad, numsolar)
            data_rad_o(:,:,n,m) = data_2d_batch_o(:,:,p)
          end do
        end do
      end if

  else
	! Get variable output (data_rad_o)
	do m = 1,numsolar
		extra_dims(2)%val = m
		do n = 1,numrad
			extra_dims(1)%val = n
			call lookup_and_check_err(pioid_i, params_rad(p)%name, params_rad(p)%fill_val, &
				params_rad(p)%check_invalid, urban_skip_abort_on_invalid_data_check, &
				data_rad_o(:,:,n,m), n_extra_dims=2, extra_dims=extra_dims)
		end do
	end do
   end if

		 ! Special handling of numsolar: rather than outputting variables with a numsolar
		 ! dimension, we output separate variables for each value of numsolar
		 do m = 1,numsolar
			 if (len_trim(params_rad(p)%name) + len_trim(solar_suffix(m)) > len(varname)) then
				 write(6,*) 'variable name exceeds length of varname'
				 write(6,*) trim(params_rad(p)%name)//trim(solar_suffix(m))
				 call shr_sys_abort()
			 end if

			 ! Determine variable name
			 varname = trim(params_rad(p)%name)//trim(solar_suffix(m))

			 ! get io descriptor for variable output, write out variable and free memory for io descriptor
			 ! [YC DEV06 BEGIN] Check radiative output status
			 call mkpio_iodesc_output(pioid_o, mesh_o, varname, pio_iodesc, rc)
			 if (ChkErr(rc,__LINE__,u_FILE_u)) return
			 rcode = pio_inq_varid(pioid_o, varname, pio_varid)
			 ! Propagate PIO errors immediately.
			 call mkpio_check_pio_status(rcode, "inquiring output variable "//trim(varname), rc)
			 if (ChkErr(rc,__LINE__,u_FILE_u)) return
			 call pio_write_darray(pioid_o, pio_varid, pio_iodesc, data_rad_o(:,:,:,m), rcode)
			 call mkpio_check_pio_status(rcode, "writing output variable "//trim(varname), rc)
			 if (ChkErr(rc,__LINE__,u_FILE_u)) return
			 call pio_freedecomp(pioid_o, pio_iodesc)
			 ! [YC DEV06 END]
		 end do
	 end do
	 if (allocated(data_2d_batch_o)) deallocate(data_2d_batch_o)
	 if (allocated(batch_varnames)) deallocate(batch_varnames)
	 ! [YC DEV04 BEGIN] Release the cached scalar input decomposition
	 ! Reuse the source decomposition through all continuous 2-D reads.
	 if (use_continuous_ucp .and. pio_iodesc_grid_2d_created) then
		 call pio_freedecomp(pioid_i, pio_iodesc_grid_2d)
		 pio_iodesc_grid_2d_created = .false.
	 end if
	 ! [YC DEV04 END]
	 ! [YC DEV02 END]

	 deallocate(data_rad_o)
	 deallocate(extra_dims)

	 ! ------------------------------------------------
	 ! Handle urban parameters dimensioned by nlevurb
	 ! ------------------------------------------------

	 allocate(data_levurb_o(ns_o, numurbl, nlevurb), stat=ier)
	 if (ier /= 0) call shr_sys_abort('mkurbanpar allocation error for data_levurb_o')

	 allocate(extra_dims(1))
	 extra_dims(1)%name = 'nlevurb'

	 do p = 1, size(params_levurb)
   ! [YC DEV02 BEGIN] Select continuous thermal aggregation
	 	if (use_continuous_ucp) then
        call read_agg_continuous_ucps_levurb_one(params_levurb(p)%name, data_levurb_o, rc=rc)
        if (ChkErr(rc,__LINE__,u_FILE_u)) return
	  else
		 do n = 1,nlevurb
			 extra_dims(1)%val = n
			 call lookup_and_check_err(pioid_i, params_levurb(p)%name, params_levurb(p)%fill_val, &
					params_levurb(p)%check_invalid, &
					urban_skip_abort_on_invalid_data_check, data_levurb_o(:,:,n), &
					n_extra_dims=1, extra_dims=extra_dims)
		 end do
    end if
   ! [YC DEV02 END]

		 ! [YC DEV06 BEGIN] Write thermal output and check PIO status
		 ! get io descriptor for variable output, write out variable and free memory for io descriptor
		 call mkpio_iodesc_output(pioid_o, mesh_o, params_levurb(p)%name, pio_iodesc, rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 rcode = pio_inq_varid(pioid_o, params_levurb(p)%name, pio_varid)
		 ! Propagate PIO errors immediately.
		 call mkpio_check_pio_status(rcode, "inquiring output variable "// &
			  trim(params_levurb(p)%name), rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call pio_write_darray(pioid_o, pio_varid, pio_iodesc, data_levurb_o(:,:,:), rcode)
		 call mkpio_check_pio_status(rcode, "writing output variable "// &
			  trim(params_levurb(p)%name), rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call pio_freedecomp(pioid_o, pio_iodesc)
		 ! [YC DEV06 END]
	 end do

	 deallocate(data_levurb_o)
	 deallocate(extra_dims)

	 ! Close input data file
	 call pio_closefile(pioid_i)

	 ! [YC DEV04 BEGIN] Release shared urban resources
	 if (use_continuous_ucp) then
		 call ESMF_RouteHandleDestroy(routehandle_continuous, nogarbage=.true., rc=rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) call shr_sys_abort()
		 call ESMF_GridDestroy(continuous_urban_grid, rc=rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) call shr_sys_abort()
		 continuous_urban_grid_created = .false.
		 continuous_urban_grid_filename = ' '
		 if (allocated(landmask_i)) deallocate(landmask_i)
		 if (allocated(wtlunit_roof_i)) deallocate(wtlunit_roof_i)
		 if (allocated(wtroad_perv_i)) deallocate(wtroad_perv_i)
		 if (allocated(canyon_hwr_i)) deallocate(canyon_hwr_i)
		 if (allocated(pct_urban_i)) deallocate(pct_urban_i)
		 if (allocated(lambda_w_i)) deallocate(lambda_w_i)
		 if (allocated(weight_frac_o)) deallocate(weight_frac_o)
		 if (allocated(weight_roof_o)) deallocate(weight_roof_o)
		 if (allocated(weight_improad_o)) deallocate(weight_improad_o)
		 if (allocated(weight_perroad_o)) deallocate(weight_perroad_o)
		 if (allocated(weight_wall_o)) deallocate(weight_wall_o)
	 end if
	 ! [YC DEV04 END]

	 if (root_task) then
		 write (ndiag,'(a)') 'Successfully made Urban Parameters'
		 write (ndiag,'(a)')
	 end if

	 deallocate(unity_dens_o)

  contains

	 !------------------------------------------------------------------------------
	 subroutine lookup_and_check_err(pioid, varname, fill_val, check_invalid, &
			urban_skip_abort_on_invalid_data_check, data, n_extra_dims, extra_dims)

		! Wrapper to lookup_2d_netcdf: Loops over each density class, calling lookup_2d_netcdf
		! with that density class and filling the appropriate slice of the data array. Also
		! checks for any errors, aborting if there were any.
		!
		! Note that the lookup_2d_netcdf routine is designed to work with a single value of
		! each of the indices. However, we want to fill parameter values for ALL density
		! classes. This is why we loop over density class in this routine.
		!
		! Note: inherits a number of variables from the parent routine
		!
		! input/output variables
		type(file_desc_t) , intent(inout) :: pioid
		character(len=*)  , intent(in)    :: varname       ! name of lookup table
		real(r8)          , intent(in)    :: fill_val      ! value to put where we have no data in output variables
		logical           , intent(in)    :: check_invalid ! should we check whether there are any invalid data in the output?
		logical           , intent(in)    :: urban_skip_abort_on_invalid_data_check
		real(r8)          , intent(inout) :: data(:,:)     ! output from lookup_2d_netcdf
		integer           , intent(in)    :: n_extra_dims  ! number of extra dimensions in the lookup table

		! slice to use if lookup table variable has more than 2 dimensions:
		type(dim_slice_type), intent(in), optional :: extra_dims(:)

		! Local variables:
		integer :: k,n   ! indices
		integer :: ierr  ! error return code
		!-----------------------------------------------------------------------

		do k = 1, numurbl
			! In the following, note that unity_dens_o(:,k) has been constructed so that
			! unity_dens_o(:,k)==k everywhere. Thus, we fill data(:,k) with the parameter
			! values corresponding to density class k.
			! Also note: We use invalid_okay=.true. because we fill all density classes,
			! some of which may have invalid entries. Because doing so disables some error
			! checking, we do our own error checking after the call.

			call lookup_2d_netcdf(pioid = pioid, &
										 tablename = varname, &
										 lookup_has_invalid = .true., &
										 dimname1 = 'density_class', &
										 dimname2 = 'region', &
										 n_extra_dims = n_extra_dims, &
										 index1 = unity_dens_o(:,k), &
										 index2 = region_o, &
										 fill_val = fill_val, &
										 data = data(:,k), &
										 ierr = ierr, &
										 extra_dims= extra_dims, &
										 nodata = index_nodata, &
										 invalid_okay = .true.)
			if (ierr /= 0) then
				write(6,*) modname//':'//subname//' ERROR in lookup_2d_netcdf for ', &
					  trim(varname), ' class', k, ': err=', ierr
				call shr_sys_abort()
			end if

			if (check_invalid) then
				! Make sure we have valid parameter values wherever we have non-zero urban cover
				do n = 1, ns_o
					! This check assumes that fill_val doesn't appear in any of the valid entries
					! of the lookup table
					if (urban_classes_gcell_o(n,k) > 0. .and. data(n,k) == fill_val) then
						write(6,*) modname//':'//subname//' ERROR: fill value found in output where urban cover > 0'
						write(6,*) 'var: ', trim(varname)
						write(6,*) 'class: ', k
						write(6,*) 'n: ', n
						write(6,*) 'region: ', region_o(n)
						write(6,*) 'urban_classes_gcell_o(n,k): ', urban_classes_gcell_o(n,k)
						if (.not. urban_skip_abort_on_invalid_data_check) then
							! NOTE(bja, 2015-01) added to work around a ?bug? noted in
							! /glade/campaign/cesm/cesmdata/inputdata/lnd/clm2/surfdata_map/README_c141219
							call shr_sys_abort()
						end if
					end if
				end do
			end if
		end do
	 end subroutine lookup_and_check_err

	 ! [YC DEV05 BEGIN] Aggregate and stage a scalar batch
	 subroutine process_continuous_scalar_batch(param_indices, rc)
		 integer, intent(in)  :: param_indices(:)
		 integer, intent(out) :: rc

		 integer :: batch_pos, param_idx
		 integer :: ier
		 character(len=32), allocatable :: scalar_varnames(:)
		 real(r8), allocatable :: scalar_batch_o(:,:,:)

		 rc = ESMF_SUCCESS
		 allocate(scalar_batch_o(ns_o, numurbl, size(param_indices)), &
			 scalar_varnames(size(param_indices)), stat=ier)
		 if (ier /= 0) call shr_sys_abort('process_continuous_scalar_batch allocation error')

		 do batch_pos = 1, size(param_indices)
			 param_idx = param_indices(batch_pos)
			 scalar_varnames(batch_pos) = params_scalar(param_idx)%name
		 end do

		 call read_agg_continuous_ucps_2d_batch(scalar_varnames, scalar_batch_o, rc=rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return

		 do batch_pos = 1, size(param_indices)
			 param_idx = param_indices(batch_pos)
			 data_scalar_o = scalar_batch_o(:,:,batch_pos)
			 if (root_task) write(ndiag,'(a,a)') 'Writing continuous scalar UCP: ', &
				 trim(params_scalar(param_idx)%name)
			 call write_scalar_ucp(params_scalar(param_idx), rc=rc)
			 if (ChkErr(rc,__LINE__,u_FILE_u)) return
			 if (root_task) write(ndiag,'(a,a)') 'Successfully wrote continuous scalar UCP: ', &
				 trim(params_scalar(param_idx)%name)
		 end do

		 deallocate(scalar_batch_o, scalar_varnames)
	 end subroutine process_continuous_scalar_batch
	 ! [YC DEV05 END]

	 ! [YC DEV06 BEGIN] Write scalar UCPs and flush bounded groups
	 subroutine write_scalar_ucp(param_info, rc)
		 type(param), intent(in) :: param_info
		 integer    , intent(out) :: rc

		 integer, allocatable :: idata_o(:,:)
		 type(var_desc_t) :: pio_varid_local
		 type(io_desc_t)  :: pio_iodesc_local
		 integer :: pio_vartype_local
		 integer :: rcode_local

		 rc = ESMF_SUCCESS
		 ! Propagate PIO errors immediately.
		 rcode_local = pio_inq_varid(pioid_o, param_info%name, pio_varid_local)
		 call mkpio_check_pio_status(rcode_local, "inquiring output variable "// &
			 trim(param_info%name), rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 rcode_local = pio_inq_vartype(pioid_o, pio_varid_local, pio_vartype_local)
		 call mkpio_check_pio_status(rcode_local, "inquiring output type for "// &
			 trim(param_info%name), rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return

		 if (.not. use_continuous_ucp) then
			 call mkpio_iodesc_output(pioid_o, mesh_o, param_info%name, pio_iodesc_local, rc)
			 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 end if

		 if (pio_vartype_local == PIO_INT) then
			 if (use_continuous_ucp .and. .not. pio_iodesc_scalar_int_created) then
				 ! Reuse the integer scalar output decomposition.
				 call mkpio_iodesc_output(pioid_o, mesh_o, param_info%name, &
					  pio_iodesc_scalar_int, rc)
				 if (ChkErr(rc,__LINE__,u_FILE_u)) return
				 pio_iodesc_scalar_int_created = .true.
			 end if
			 allocate(idata_o(ns_o, numurbl))
			 idata_o(:,:) = int(data_scalar_o)
			 if (use_continuous_ucp) then
				 call pio_write_darray(pioid_o, pio_varid_local, pio_iodesc_scalar_int, &
					  idata_o(:,:), rcode_local)
			 else
				 call pio_write_darray(pioid_o, pio_varid_local, pio_iodesc_local, &
					  idata_o(:,:), rcode_local)
			 end if
			 deallocate(idata_o)
		 else if (pio_vartype_local == PIO_REAL .or. pio_vartype_local == PIO_DOUBLE) then
			 if (use_continuous_ucp .and. .not. pio_iodesc_scalar_real_created) then
				 ! Reuse the real scalar output decomposition.
				 call mkpio_iodesc_output(pioid_o, mesh_o, param_info%name, &
					  pio_iodesc_scalar_real, rc)
				 if (ChkErr(rc,__LINE__,u_FILE_u)) return
				 pio_iodesc_scalar_real_created = .true.
			 end if
			 if (use_continuous_ucp) then
				 call pio_write_darray(pioid_o, pio_varid_local, pio_iodesc_scalar_real, &
					  data_scalar_o(:,:), rcode_local)
			 else
				 call pio_write_darray(pioid_o, pio_varid_local, pio_iodesc_local, &
					  data_scalar_o(:,:), rcode_local)
			 end if
		 else
			 call ESMF_LogWrite("Unsupported scalar output type for "//trim(param_info%name), &
				 ESMF_LOGMSG_ERROR)
			 rc = ESMF_FAILURE
			 return
		 end if

		 call mkpio_check_pio_status(rcode_local, "writing output variable "// &
			 trim(param_info%name), rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return

		 if (use_continuous_ucp) then
			 continuous_scalar_writes_pending = continuous_scalar_writes_pending + 1
			 ! Bound buffered writes while retaining scalar decompositions.
			 if (continuous_scalar_writes_pending >= continuous_scalar_sync_group_size) then
				 call flush_continuous_scalar_ucps()
			 end if
		 end if

		 if (.not. use_continuous_ucp) call pio_freedecomp(pioid_o, pio_iodesc_local)
	 end subroutine write_scalar_ucp

	 subroutine flush_continuous_scalar_ucps()
		 if (continuous_scalar_writes_pending == 0) return

		 if (root_task) then
			 write(ndiag,'(a,i0)') 'Flushing continuous scalar UCP group: ', &
				  continuous_scalar_writes_pending
			 flush(ndiag)
		 end if

		 call pio_syncfile(pioid_o)

		 if (root_task) then
			 write(ndiag,'(a,i0)') 'Successfully flushed continuous scalar UCP group: ', &
				  continuous_scalar_writes_pending
			 flush(ndiag)
		 end if
		 continuous_scalar_writes_pending = 0
	 end subroutine flush_continuous_scalar_ucps
	 ! [YC DEV06 END]

	 ! [YC DEV04 BEGIN] Cache the five facet denominators
	 subroutine cache_continuous_ucp_denominators(rc)
		 integer, intent(out) :: rc
		 real(r8), allocatable :: weight_i(:)
		 integer :: ier
		 character(len=*), parameter :: cache_subname = 'cache_continuous_ucp_denominators'

		 rc = ESMF_SUCCESS

		 allocate(weight_i(ns_i), weight_frac_o(ns_o), weight_roof_o(ns_o), &
			  weight_improad_o(ns_o), weight_perroad_o(ns_o), weight_wall_o(ns_o), stat=ier)
		 if (ier /= 0) call shr_sys_abort(cache_subname//' allocation error')

		 weight_i = pct_urban_i
		 call regrid_rawdata(grid_i, mesh_o, routehandle_continuous, weight_i, weight_frac_o, rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return

		 weight_i = pct_urban_i * wtlunit_roof_i
		 call regrid_rawdata(grid_i, mesh_o, routehandle_continuous, weight_i, weight_roof_o, rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return

		 weight_i = pct_urban_i * (1._r8-wtlunit_roof_i) * (1._r8-wtroad_perv_i)
		 call regrid_rawdata(grid_i, mesh_o, routehandle_continuous, weight_i, weight_improad_o, rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return

		 weight_i = pct_urban_i * wtroad_perv_i
		 call regrid_rawdata(grid_i, mesh_o, routehandle_continuous, weight_i, weight_perroad_o, rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return

		 weight_i = pct_urban_i * lambda_w_i
		 call regrid_rawdata(grid_i, mesh_o, routehandle_continuous, weight_i, weight_wall_o, rc)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return

		 deallocate(weight_i)
	 end subroutine cache_continuous_ucp_denominators
	 ! [YC DEV04 END]

	 ! [YC DEV05 BEGIN] Aggregate a batch of spatial UCPs
	 subroutine read_agg_continuous_ucps_2d_batch(var_src, data2d_o, rc)
		 character(len=*), intent(in)  :: var_src(:)
		 real(r8)        , intent(out) :: data2d_o(:,:,:)
		 integer         , intent(out) :: rc

		 integer :: i, j, k, nactive, active_idx
		 integer :: ht_roof_idx, wind_hgt_idx
		 integer :: ier
		 real(r8), allocatable :: param2d_i(:)
		 real(r8), allocatable :: numer_i(:,:)
		 real(r8), allocatable :: numer_o(:,:)
		 integer , allocatable :: active_to_var(:)
		 real(r8), pointer :: weight_o(:) => null()
		 character(len=*), parameter :: batch_subname = 'read_agg_continuous_ucps_2d_batch'

		 rc = ESMF_SUCCESS
		 data2d_o = 0._r8
		 ht_roof_idx = 0
		 wind_hgt_idx = 0
		 nactive = 0

		 do i = 1, size(var_src)
			 select case (trim(var_src(i)))
			 case ('HT_ROOF')
				 ht_roof_idx = i
				 ! Aggregate HT_ROOF before deriving WIND_HGT_CANYON.
				 nactive = nactive + 1
			 case ('WIND_HGT_CANYON')
				 wind_hgt_idx = i
			 case default
				 nactive = nactive + 1
			 end select
		 end do
		 if (wind_hgt_idx > 0 .and. ht_roof_idx == 0) then
			 call shr_sys_abort(batch_subname//' requires HT_ROOF to derive WIND_HGT_CANYON')
		 end if

		 if (root_task) then
			 write(ndiag,*)
			 write(ndiag,'(1x,80a1)') ('=',k=1,80)
			 write(ndiag,*)
			 write(ndiag,'(a,i0)') 'Attempting to make batched continuous 2D UCPs: ', size(var_src)
		 end if

		 if (nactive > 0) then
			 allocate(param2d_i(ns_i), numer_i(nactive, ns_i), numer_o(nactive, ns_o), &
				  active_to_var(nactive), stat=ier)
			 if (ier /= 0) call shr_sys_abort(batch_subname//' allocation error')

			 active_idx = 0
			 do i = 1, size(var_src)
				 if (trim(var_src(i)) == 'WIND_HGT_CANYON') cycle
				 active_idx = active_idx + 1
				 active_to_var(active_idx) = i

				 select case (trim(var_src(i)))
				 case ('CANYON_HWR')
					 param2d_i = canyon_hwr_i
				 case ('WTLUNIT_ROOF')
					 param2d_i = wtlunit_roof_i
				 case ('WTROAD_PERV')
					 param2d_i = wtroad_perv_i
				 case default
					 call mkpio_get_rawdata_grid_cached(pioid_i, trim(var_src(i)), &
						  pio_iodesc_grid_2d, pio_vartype_grid_2d, pio_dimlens_grid_2d, &
						  param2d_i, rc)
					 if (ChkErr(rc,__LINE__,u_FILE_u)) return
				 end select
				 call mask_ucp_input(param2d_i, trim(var_src(i)), rc)
				 if (ChkErr(rc,__LINE__,u_FILE_u)) return

				 select case (ucp_facet(trim(var_src(i))))
				 case ('FRAC')
					 numer_i(active_idx,:) = param2d_i * pct_urban_i
				 case ('ROOF')
					 numer_i(active_idx,:) = param2d_i * pct_urban_i * wtlunit_roof_i
				 case ('IMPROAD')
					 numer_i(active_idx,:) = param2d_i * pct_urban_i * &
						  (1._r8-wtlunit_roof_i) * (1._r8-wtroad_perv_i)
				 case ('PERROAD')
					 numer_i(active_idx,:) = param2d_i * pct_urban_i * wtroad_perv_i
				 case ('WALL')
					 numer_i(active_idx,:) = param2d_i * pct_urban_i * lambda_w_i
				 end select
			 end do

			 call regrid_rawdata(grid_i, mesh_o, routehandle_continuous, numer_i, numer_o, 1, nactive, rc)
			 if (ChkErr(rc,__LINE__,u_FILE_u)) return

			 do active_idx = 1, nactive
				 i = active_to_var(active_idx)
				 call point_to_continuous_ucp_denominator(trim(var_src(i)), weight_o)
				 do j = 1, numurbl
					 data2d_o(:,j,i) = 0._r8
					 where (weight_o(:) > 0._r8)
						 data2d_o(:,j,i) = numer_o(active_idx,:) / weight_o(:)
					 end where
				 end do
			 end do

			 deallocate(param2d_i, numer_i, numer_o, active_to_var)
		 end if

		 if (wind_hgt_idx > 0) then
			 data2d_o(:,:,wind_hgt_idx) = 0.5_r8 * data2d_o(:,:,ht_roof_idx)
		 end if

		 if (root_task) then
			 write(ndiag,'(a,i0)') 'Successfully made batched continuous 2D UCPs: ', size(var_src)
			 write(ndiag,'(a)')
		 end if

	 end subroutine read_agg_continuous_ucps_2d_batch
	 ! [YC DEV05 END]

	 ! [YC DEV02 BEGIN] Select the physical weighting facet
	 function ucp_facet(var_src) result(facet)
		 character(len=*), intent(in) :: var_src
		 character(len=8) :: facet

		 if    (index(var_src,'WT')      > 0) then; facet = 'FRAC'
		 elseif (index(var_src,'ROOF')   > 0 .or. index(var_src,'HWR') > 0 .or. &
			  index(var_src,'HGT') > 0) then; facet = 'ROOF'
		 elseif (index(var_src,'IMPROAD')> 0) then; facet = 'IMPROAD'
		 elseif (index(var_src,'WALL')   > 0) then; facet = 'WALL'
		 elseif (index(var_src,'PERROAD')> 0) then; facet = 'PERROAD'
		 else                                     ; facet = 'FRAC'
		 end if
	 end function ucp_facet
	 ! [YC DEV02 END]

	 ! [YC DEV02 BEGIN] Exclude absent facets before numerator multiplication
	 subroutine mask_ucp_input(data, var_src, rc)
		 real(r8), intent(inout) :: data(:)
		 character(*), intent(in) :: var_src
		 integer, intent(out) :: rc

		 select case (ucp_facet(var_src))
		 case ('FRAC')
			 call mask_continuous_field(data, var_src, rc, pct_urban_i > 0._r8)
		 case ('ROOF')
			 call mask_continuous_field(data, var_src, rc, pct_urban_i > 0._r8 .and. wtlunit_roof_i > 0._r8)
		 case ('IMPROAD')
			 call mask_continuous_field(data, var_src, rc, pct_urban_i > 0._r8 .and. &
				 wtlunit_roof_i < 1._r8 .and. wtroad_perv_i < 1._r8)
		 case ('PERROAD')
			 call mask_continuous_field(data, var_src, rc, pct_urban_i > 0._r8 .and. wtroad_perv_i > 0._r8)
		 case ('WALL')
			 call mask_continuous_field(data, var_src, rc, pct_urban_i > 0._r8 .and. lambda_w_i > 0._r8)
		 end select
		 ! Abort before rank-local failure can enter collective PIO cleanup.
		 if (rc /= ESMF_SUCCESS) call shr_sys_abort('Invalid contributing continuous UCP: '//trim(var_src))
	 end subroutine mask_ucp_input
	 ! [YC DEV02 END]

	 ! [YC DEV04 BEGIN] Select a cached facet denominator
	 subroutine point_to_continuous_ucp_denominator(var_src, weight_o)
		 character(len=*), intent(in) :: var_src
		 real(r8), pointer, intent(out) :: weight_o(:)

		 select case (ucp_facet(var_src))
		 case ('FRAC')
			 weight_o => weight_frac_o
		 case ('ROOF')
			 weight_o => weight_roof_o
		 case ('IMPROAD')
			 weight_o => weight_improad_o
		 case ('PERROAD')
			 weight_o => weight_perroad_o
		 case ('WALL')
			 weight_o => weight_wall_o
		 end select
	 end subroutine point_to_continuous_ucp_denominator
	 ! [YC DEV04 END]

	 ! [YC DEV05 BEGIN] Stream thermal levels through one spatial input decomposition
	 subroutine read_agg_continuous_ucps_levurb_one(var_src, data3d_o, rc)
		 character(len=*), intent(in)  :: var_src
		 real(r8)        , intent(out) :: data3d_o(:,:,:)
		 integer         , intent(out) :: rc

		 integer :: j, k
		 integer :: ier
		 real(r8), allocatable :: numer_i(:)
		 real(r8), allocatable :: numer_o(:)
		 type(io_desc_t) :: level_iodesc
		 type(var_desc_t) :: level_varid
		 integer :: level_vartype, level_dimlens(2)
		 real(r8), pointer :: weight_o(:) => null()
		 character(len=*), parameter :: batch_subname = 'read_agg_continuous_ucps_levurb_one'

		 rc = ESMF_SUCCESS
		 data3d_o = 0._r8

		 if (root_task) then
			 write(ndiag,*)
			 write(ndiag,'(1x,80a1)') ('=',k=1,80)
			 write(ndiag,*)
			 write(ndiag,'(a,a)') 'Attempting to make continuous thermal UCP: ', trim(var_src)
		 end if

		 allocate(numer_i(ns_i), numer_o(ns_o), stat=ier)
		 if (ier /= 0) call shr_sys_abort(batch_subname//' allocation error')

		 call mkpio_iodesc_rawdata_grid(grid_i, trim(var_src), pioid_i, level_varid, &
			 level_vartype, level_iodesc, rc, expected_nlev=nlevurb, &
			 spatial_dimlens=level_dimlens, level=1)
		 if (ChkErr(rc,__LINE__,u_FILE_u)) return
		 call point_to_continuous_ucp_denominator(trim(var_src), weight_o)

		 do k = 1, nlevurb
			 call mkpio_get_rawdata_grid_cached(pioid_i, trim(var_src), level_iodesc, &
				 level_vartype, level_dimlens, numer_i, rc, level=k)
			 if (ChkErr(rc,__LINE__,u_FILE_u)) exit
			 call mask_ucp_input(numer_i, var_src, rc)
			 if (ChkErr(rc,__LINE__,u_FILE_u)) exit

			 select case (ucp_facet(trim(var_src)))
			 case ('FRAC')
				 numer_i = numer_i * pct_urban_i
			 case ('ROOF')
				 numer_i = numer_i * pct_urban_i * wtlunit_roof_i
			 case ('IMPROAD')
				 numer_i = numer_i * pct_urban_i * &
					  (1._r8-wtlunit_roof_i) * (1._r8-wtroad_perv_i)
			 case ('PERROAD')
				 numer_i = numer_i * pct_urban_i * wtroad_perv_i
			 case ('WALL')
				 numer_i = numer_i * pct_urban_i * lambda_w_i
			 end select
			 call regrid_rawdata(grid_i, mesh_o, routehandle_continuous, numer_i, numer_o, rc)
			 if (ChkErr(rc,__LINE__,u_FILE_u)) exit
			 do j = 1, numurbl
				 data3d_o(:,j,k) = 0._r8
				 where (weight_o(:) > 0._r8)
					 data3d_o(:,j,k) = numer_o(:) / weight_o(:)
				 end where
			 end do
			 if (root_task) write(ndiag,'(a,a,a,i0,a,i0)') &
				 'Regridded thermal UCP ', trim(var_src), ' level ', k, '/', nlevurb
		 end do

		 call pio_freedecomp(pioid_i, level_iodesc)
		 deallocate(numer_i, numer_o)
		 if (rc /= ESMF_SUCCESS) return

		 if (root_task) then
			 write(ndiag,'(a,a)') 'Successfully made continuous thermal UCP: ', trim(var_src)
			 write(ndiag,'(a)')
		 end if

	 end subroutine read_agg_continuous_ucps_levurb_one
	 ! [YC DEV05 END]

	 ! [YC DEV02 BEGIN] Retained pre-batch aggregator; no active callers
	 subroutine read_agg_continuous_ucps(var_src, data2d_o, data3d_o, param2d_i_in, rc)
    !
    ! Read and regrid one continuous urban canopy parameter using the Grid and route
    ! initialized by the parent mkurbanpar routine.
    ! NOTE: currently thermal parameters are aggregated as facet-level area-weighted averages.
    ! This could introduce additional uncertainties and weaken the building material-thermal property linkage, 
    ! but it is an inevitable consequence moving from categorical input to high-resolution spatially continuous
    ! urban canopy parameters. For now we treat this method as interim until a better approach is implemented.
    !
    ! input variables
    character(len=*)   , intent(in)     :: var_src          ! variable name in input file
    ! output variables
    real(r8), optional , intent(out)    :: data2d_o(:,:)    ! (ns_o, numurbl), each numurbl is assigned the same value
	  real(r8), optional , intent(out)    :: data3d_o(:,:,:)  ! (ns_o, numurbl, nlevurb), each numurbl is assigned the same value
    real(r8), optional , intent(in)     :: param2d_i_in(:)  ! pre-read 2D input parameter on grid_i
    integer            , intent(out)    :: rc               ! error status
    ! local variables    
    integer                             :: k,c
    integer                             :: ier,rcode        ! error status
    integer                             :: nd,varid,nlev
    character(len=:), allocatable       :: facet            ! 'FRAC'|'ROOF'|'IMPROAD'|'PERROAD'|'WALL' 
    real(r8), allocatable               :: param2d_i(:)     ! 2D input parameter needs to be aggregated (ns_i) 
    real(r8), allocatable               :: weight_i(:)      ! weights (denominator) before aggregation (ns_i)
    real(r8), pointer                   :: weight_o(:) => null() ! cached weights (denominator) after aggregation(ns_o)
    real(r8), allocatable               :: numer_i(:)       ! numerator before aggregation (ns_i)
    real(r8), allocatable               :: numer_o(:)       ! numerator after aggregation (ns_o)
    real(r8), allocatable               :: param_lev_i(:,:), numer_lev_i(:,:), numer_lev_o(:,:) ! for 3D input
    real(r8), allocatable               :: level_o(:)       ! for 3D output
    character(len=*), parameter         :: subname = 'mkcontucp'
    !-----------------------------------------------------------------------
    rc = ESMF_SUCCESS

    if (root_task) then
      write(ndiag,*)
      write(ndiag,'(1x,80a1)') ('=',k=1,80)
      write(ndiag,*)
      write(ndiag,'(a)') 'Attempting to make continuous UCPs', var_src
    end if

    if (present(param2d_i_in)) then
      nd = 2
    else
      ! Check on input var dims
      rcode=pio_inq_varid(pioid_i, trim(var_src), varid)
      if (rcode /= PIO_NOERR) then
        call ESMF_LogWrite(subname//" failed to find "//trim(var_src), ESMF_LOGMSG_ERROR)
        rc = ESMF_FAILURE
        return
      end if
      rcode=pio_inq_varndims(pioid_i, varid, nd)
      if (rcode /= PIO_NOERR) then
        call ESMF_LogWrite(subname//" failed to inspect "//trim(var_src), ESMF_LOGMSG_ERROR)
        rc = ESMF_FAILURE
        return
      end if
    end if
    if (nd <= 2) then
      allocate(param2d_i(ns_i), stat=ier)
      if (ier/=0) call shr_sys_abort()
      if (present(param2d_i_in)) then
        param2d_i = param2d_i_in
      else
        call mkpio_get_rawdata(pioid_i, trim(var_src), grid_i, param2d_i, rc=rc)
        if (ChkErr(rc,__LINE__,u_FILE_u)) return
      end if
      call mask_ucp_input(param2d_i, var_src, rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
    else
      nlev = nlevurb
      allocate(param_lev_i(nlev, ns_i), stat=ier)
      if (ier/=0) call shr_sys_abort()
      call mkpio_get_rawdata(pioid_i, trim(var_src), grid_i, param_lev_i, rc=rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
      do k = 1,nlev
        call mask_ucp_input(param_lev_i(k,:), var_src, rc)
        if (ChkErr(rc,__LINE__,u_FILE_u)) return
      end do
    end if

    !==============================================
    ! Inner aggregation routine for each parameter
    !==============================================
    ! Decide weights on input mesh per facet
    if    (index(var_src,'WT')      > 0) then; facet = 'FRAC'
    elseif (index(var_src,'ROOF')   > 0 .or. index(var_src,'HWR') > 0 .or. index(var_src,'HGT') > 0) then; facet = 'ROOF'
    elseif (index(var_src,'IMPROAD')> 0) then; facet = 'IMPROAD'
    elseif (index(var_src,'WALL')   > 0) then; facet = 'WALL'
    elseif (index(var_src,'PERROAD')> 0) then; facet = 'PERROAD'
    else                                     ; facet = 'FRAC'
    end if

    allocate(weight_i(ns_i))
    select case (facet)
      case ('FRAC')
        weight_i = pct_urban_i
        weight_o => weight_frac_o
      case ('ROOF')
        weight_i = pct_urban_i * wtlunit_roof_i
        weight_o => weight_roof_o
      case ('IMPROAD')
        weight_i = pct_urban_i * (1._r8-wtlunit_roof_i) * (1._r8-wtroad_perv_i)
        weight_o => weight_improad_o
      case ('PERROAD')
        weight_i = pct_urban_i * wtroad_perv_i
        weight_o => weight_perroad_o
      case ('WALL')
        weight_i = pct_urban_i * lambda_w_i
        weight_o => weight_wall_o
    end select

    ! Calculate numerator
    if (nd <= 2) then ! 2D input
      allocate(numer_i(ns_i))
      numer_i=param2d_i * weight_i
      
      allocate(numer_o(ns_o))
      call regrid_rawdata(grid_i, mesh_o, routehandle_continuous, numer_i, numer_o, rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return

      ! Replicate for each density classes
      do k =1, numurbl
        data2d_o(:,k) = 0.0_r8
        where (weight_o(:) > 0.0_r8)
          data2d_o(:,k) = numer_o(:) / weight_o(:)
        end where
      end do
    else ! 3D input (nlevurb)
      allocate(numer_lev_i(nlev, ns_i), stat=ier); if (ier/=0) call shr_sys_abort()
      do concurrent (k=1:nlev)
        numer_lev_i(k,:)=param_lev_i(k,:)*weight_i(:)
      end do

      allocate(numer_lev_o(nlev, ns_o), stat=ier); if (ier/=0) call shr_sys_abort()
      call regrid_rawdata(grid_i, mesh_o, routehandle_continuous, numer_lev_i, numer_lev_o, 1, nlev, rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return

      allocate(level_o(ns_o), stat=ier); if (ier/=0) call shr_sys_abort()
	    do k = 1, nlev
        level_o = 0.0_r8
        where (weight_o > 0.0_r8)
          level_o = numer_lev_o(k,:) / weight_o(:)
        end where
        do c = 1, numurbl
          data3d_o(:, c, k) = level_o(:)
        end do
      end do
      deallocate(level_o)
    end if

    if (allocated(param2d_i))      deallocate(param2d_i)
    if (allocated(param_lev_i))    deallocate(param_lev_i)
    if (allocated(weight_i))       deallocate(weight_i)
    if (allocated(numer_i))        deallocate(numer_i)
    if (allocated(numer_o))        deallocate(numer_o)
    if (allocated(numer_lev_i))    deallocate(numer_lev_i)
    if (allocated(numer_lev_o))    deallocate(numer_lev_o)

    if (root_task) then
      write (ndiag,'(a)') 'Successfully made UCPs', var_src
      write (ndiag,'(a)')
    end if

   end subroutine read_agg_continuous_ucps
   ! [YC DEV02 END]
  end subroutine mkurbanpar

  !===============================================================
  subroutine mkurban_pct_diagnostics(area_i, area_o, mask_i, frac_o, urbn_i, urbn_o, dens_class)
	 !
	 ! print diagnostics related to pct urban
	 ! Compare global areas on input and output grids
	 !
	 ! This is intended to be called after mkurban_pct, but is split out into a separate
	 ! routine so that modifications to urbn_o can be made in between the two calls (e.g.,
	 ! setting urbn_o to 0 wherever it is less than a certain threshold; the rules for doing
	 ! this can't always be applied inline in mkurban_pct).
	 !
	 ! input/output variables
	 real(r8)          , intent(in) :: area_i(:)
	 real(r8)          , intent(in) :: area_o(:)
	 integer           , intent(in) :: mask_i(:)
	 real(r8)          , intent(in) :: frac_o(:)
	 real(r8)          , intent(in) :: urbn_i(:)  ! input grid: percent urban
	 real(r8)          , intent(in) :: urbn_o(:)  ! output grid: percent urban
	 integer , intent(in), optional :: dens_class ! density class

	 ! local variables:
	 real(r8) :: gurbn_i ! input  grid: global urbn
	 real(r8) :: garea_i ! input  grid: global area
	 real(r8) :: gurbn_o ! output grid: global urbn
	 real(r8) :: garea_o ! output grid: global area
	 integer  :: ni,no,k ! indices
	 character(len=*), parameter :: subname = 'mkurban_pct_diagnostics'
	 !-----------------------------------------------------------------------

	 ! Input grid
	 gurbn_i = 0._r8
	 garea_i = 0._r8
	 do ni = 1, size(area_i)
		 garea_i = garea_i + area_i(ni)*re**2
		 gurbn_i = gurbn_i + urbn_i(ni)*(area_i(ni)/100._r8)* mask_i(ni)*re**2
	 end do

	 ! Output grid
	 gurbn_o = 0._r8
	 garea_o = 0._r8
	 do no = 1, size(area_o)
		 garea_o = garea_o + area_o(no)*re**2
		 gurbn_o = gurbn_o + urbn_o(no)* (area_o(no)/100._r8)*frac_o(no)*re**2
	 end do

	 ! Diagnostic output
	 write (ndiag,*)
	 write (ndiag,'(1x,70a1)') ('=',k=1,70)
	 if (present(dens_class)) then
		 write (ndiag,'(1x,a,i0)') 'Urban Output -- class ', dens_class
	 else
		 write (ndiag,'(1x,a)') 'Urban Output'
	 end if
	 write (ndiag,'(1x,70a1)') ('=',k=1,70)
	 write (ndiag,*)
	 write (ndiag,'(1x,70a1)') ('.',k=1,70)
	 write (ndiag,2001)
2001 format (1x,'surface type   input grid area  output grid area'/&
				 1x,'                 10**6 km**2      10**6 km**2   ')
	 write (ndiag,'(1x,70a1)') ('.',k=1,70)
	 write (ndiag,*)
	 write (ndiag,2003) gurbn_i*1.e-06,gurbn_o*1.e-06
	 write (ndiag,2004) garea_i*1.e-06,garea_o*1.e-06
2002 format (1x,'urban       ',f14.3,f17.3)
2003 format (1x,'urban       ',f14.3,f22.8)
2004 format (1x,'all surface ',f14.3,f17.3)

  end subroutine mkurban_pct_diagnostics

  !===============================================================
	subroutine mkurban_topo(file_mesh_i, file_data_i, mesh_o, varname, elev_o, rc)
	 !
	 ! Make elevation data
	 !
	 ! input/output variables
	 character(len=*) , intent(in)    :: file_mesh_i ! input mesh file name
	 character(len=*) , intent(in)    :: file_data_i ! input data file name
	 type(ESMF_Mesh)  , intent(in)    :: mesh_o      ! model mesh
	 character(len=*) , intent(in)    :: varname     ! topo variable name
	 real(r8)         , intent(inout) :: elev_o(:)   ! output elevation data
	 integer          , intent(out)   :: rc

	 ! local variables:
	 type(ESMF_RouteHandle)      :: routehandle
	 type(ESMF_Mesh)             :: mesh_i
	 type(file_desc_t)           :: pioid
	 real(r8), allocatable       :: frac_o(:)
	 real(r8), allocatable       :: data_i(:,:)
	 real(r8), allocatable       :: data_o(:,:)
	 real(r8), allocatable       :: elev_i(:)  ! canyon_height to width ratio in
	 integer                     :: ns_i,ns_o  ! bounds
	 integer                     :: ni, no     ! indices
	 integer                     :: k,l,n,m    ! indices
	 character(len=CS)           :: name       ! name of attribute
	 character(len=CS)           :: unit       ! units of attribute
	 integer                     :: ier,rcode        ! error status
	 character(len=*), parameter :: subname = 'mkelev'
	 !-----------------------------------------------------------------------

	 rc = ESMF_SUCCESS

	 if (root_task) then
		 write(ndiag,*)
		 write(ndiag,'(1x,80a1)') ('=',k=1,80)
		 write(ndiag,*)
		 write(ndiag,'(a)') 'Attempting to make urban topo elevation .....'
		 write(ndiag,'(a)') ' Input file is '//trim(file_data_i)
	 end if

	 ! Open input data file
	 call ESMF_VMLogMemInfo("Before pio_openfile for "//trim(file_data_i))
	 rcode = pio_openfile(pio_iosystem, pioid, pio_iotype, trim(file_data_i), pio_nowrite)
	 call ESMF_VMLogMemInfo("After pio_openfile "//trim(file_data_i))

	 ! Read in input mesh
	 call ESMF_VMLogMemInfo("Before create mesh_i in "//trim(subname))
	 mesh_i = ESMF_MeshCreate(filename=trim(file_mesh_i), fileformat=ESMF_FILEFORMAT_ESMFMESH, rc=rc)
	 if (ChkErr(rc,__LINE__,u_FILE_u)) return
	 call ESMF_VMLogMemInfo("After create mesh_i in "//trim(subname))

	 ! Determine ns_i
	 call ESMF_MeshGet(mesh_i, numOwnedElements=ns_i, rc=rc)
	 if (ChkErr(rc,__LINE__,u_FILE_u)) return

	 ! Determine ns_o
	 call ESMF_MeshGet(mesh_o, numOwnedElements=ns_o, rc=rc)
	 if (ChkErr(rc,__LINE__,u_FILE_u)) return

	 ! Read topo elev dataset with unit mask everywhere
	 allocate(elev_i(ns_i), stat=ier)
	 if (ier/=0) call shr_sys_abort()
	 call mkpio_get_rawdata(pioid, trim(varname), mesh_i, elev_i, rc=rc)
	 if (chkerr(rc,__LINE__,u_FILE_u)) return
	 call pio_closefile(pioid)

	 ! Create a route handle between the input and output mesh
	 allocate(frac_o(ns_o), stat=ier)
	 if (ier/=0) call shr_sys_abort()
	 call create_routehandle_r8(mesh_i=mesh_i, mesh_o=mesh_o, norm_by_fracs=.true., &
			routehandle=routehandle, frac_o=frac_o, rc=rc)
	 if (ChkErr(rc,__LINE__,u_FILE_u)) return
	 call ESMF_VMLogMemInfo("After create routehandle in "//trim(subname))

	 ! Regrid input data to model resolution - determine elev_o on output grid
	 elev_o(:) = 0.
	 if (ier/=0) call shr_sys_abort()
	 call regrid_rawdata(mesh_i, mesh_o, routehandle, elev_i, elev_o, rc)
	 if (ChkErr(rc,__LINE__,u_FILE_u)) return

	 call output_diagnostics_continuous(mesh_i, mesh_o, elev_i, elev_o, &
		 "Urban elev variable", "m", ndiag=ndiag, rc=rc, nomask=.true.)

	 ! Deallocate dynamic memory
	 deallocate (elev_i)
	 deallocate (frac_o)
	 call ESMF_RouteHandleDestroy(routehandle, nogarbage = .true., rc=rc)
	 if (chkerr(rc,__LINE__,u_FILE_u)) call shr_sys_abort()

	 if (root_task) then
		 write (ndiag,'(a)') 'Successfully made elevation'
		 write (ndiag,'(a)')
	 end if

  end subroutine mkurban_topo

  !===============================================================
  subroutine update_max_array_urban(pct_urbmax_arr,pct_urban_arr)
	 !
	 ! !DESCRIPTION:
	 ! Update the maximum percent cover of each urban class for landuse.timeseries file
	 !
	 ! !ARGUMENTS:
	 real(r8)         , intent(inout):: pct_urbmax_arr(:,:)           ! max percent cover of each urban class
	 real(r8)         , intent(in):: pct_urban_arr(:,:)           ! percent cover of each urban class that is used to update the old pct_urbmax_arr
	 !
	 ! !LOCAL VARIABLES:
	 integer :: n,k,ns              ! indices

	 character(len=*), parameter :: subname = 'update_max_array_urban'
	 !-----------------------------------------------------------------------
	 ns = size(pct_urban_arr,1)
	 do n = 1, ns
		 do k =1, numurbl
			 if (pct_urban_arr(n,k) > pct_urbmax_arr(n,k)) then
				 pct_urbmax_arr(n,k) = pct_urban_arr(n,k)
			 end if
		 end do
	 end do

  end subroutine update_max_array_urban

end module mkurbanparMod
