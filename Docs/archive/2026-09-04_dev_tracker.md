# Continuous urban input support in `mksurfdata_esmf`

## Project goal

Enable `mksurfdata_esmf` to ingest a high-resolution, spatially continuous urban dataset directly, regrid its urban fraction and urban canopy parameters (UCPs) to the model mesh, and write them through the existing CTSM surface-dataset workflow.

Current status: **prototype / production Grid path implemented, end-to-end application test still pending**. The legacy categorical urban path remains the default. The continuous path is opt-in and now loads the supplied SCRIP file directly as a distributed `ESMF_Grid`, reads the current uncompressed CDF5 urban data through Grid-aware PIO decompositions using PnetCDF, and conservatively regrids `PCT_URBAN` and UCP aggregation fields to the existing output ESMF Mesh. The revised `mkpioMod.F90`, `mkesmfMod.F90`, `mkurbanparMod.F90`, and `mksurfdata.F90` caller compile together with the production Intel/ESMF toolchain. Standalone tests already demonstrated full coverage and conservation for the 803,042,888-cell global 1 km source; the current production work is focused on reducing transient memory spikes and removing continuous-mode writes that are not meaningful for the new data model.

## Review basis

- Code directory reviewed: `/glade/work/yifanc17/code/CTSM_mksurfdata_dev/tools/mksurfdata_esmf/`
- Current branch: `mksurfdata_esmf_cont_ucps`
- Baseline: `master` at `cf41209fd` (`ctsm5.3.073`)
- Development commits: `c2d1a4513` and `776b29182`
- Review includes the current uncommitted edits in the working tree.
- Explicit `YC` / `[YC DEV]` markers occur in `gen_mksurfdata_namelist.xml`, `src/mkinputMod.F90`, `src/mkesmfMod.F90`, `src/mkpioMod.F90`, and `src/mkurbanparMod.F90` within the requested code directory.
- `src/mksurfdata.F90` now has a small continuous-mode guard around `URBAN_REGION_ID` output. The standard categorical workflow still writes that field, while continuous mode skips it because no categorical region IDs are generated.

The raw `mkurbanparMod.F90` diff is unusually large because the branch also changes indentation across much of the file. Against `master`, it reports 1,200 additions and 822 deletions; ignoring whitespace reduces the functional comparison to 384 additions and 6 deletions.

### Current uncommitted delta from `776b29182`

- `gen_mksurfdata_namelist.xml`: replaces the committed 3 arc-minute dummy-data and unstructured-mesh paths with 1 km USurf data and SCRIP paths.
- `src/mkinputMod.F90`: removes one explanatory comment at the canonical-name redirection; behavior is unchanged.
- `src/mkesmfMod.F90`: adds an opt-in conservative Grid-to-Mesh route constructor and `regrid_rawdata` overloads for scalar and multi-level double-precision Grid fields.
- `src/mkpioMod.F90`: adds opt-in PIO support for real-valued fields distributed by an `ESMF_Grid`, plus an input-file opener that can select the required input I/O type without changing the legacy global I/O type. The current CDF5 continuous input uses `PIO_IOTYPE_PNETCDF`.
- `src/mksurfdata.F90`: skips writing `URBAN_REGION_ID` when `use_continuous_ucp` is enabled because continuous mode no longer creates categorical urban regions.
- `src/mkurbanparMod.F90`: connects continuous `PCT_URBAN` and UCP processing to the structured SCRIP Grid, uses PnetCDF for the current uncompressed CDF5 input, applies `LANDMASK` explicitly, reuses one Grid-to-Mesh route across all UCP variables, caches denominator fields, batches scalar/radiative UCPs in controlled chunks, processes thermal UCPs one variable at a time across all `nlevurb` levels, includes `HGT` in roof-facet matching, and preserves the legacy Mesh branch.

### Recent unlogged implementation updates: 2026-08-21

These updates record the current working-tree state after the first full 1 km production attempts with the continuous UCP path:

- The default continuous urban input path now targets the uncompressed CDF5 file `/glade/derecho/scratch/yifanc17/USurf_dummy_1km_input_uncompressed_cdf5.nc`. This reduces the cost of repeatedly reading large high-resolution variables compared with the compressed NetCDF-4 file used earlier in development.
- Continuous urban raw-data opens now use `PIO_IOTYPE_PNETCDF` for the CDF5 input in both the `%urban` and UCP paths. The earlier NetCDF4P path remains relevant only for compressed NetCDF-4 inputs.
- The source geometry still comes from the user-supplied SCRIP Grid file. The old generated `ESMFmesh_USurf_1km.nc` is not used by the current continuous source path.
- The continuous source `ESMF_Grid` is created once in `%urban` and preserved for the subsequent UCP phase when the same SCRIP file is requested. This avoids the second global 1 km SCRIP `GridCreate` lifecycle that previously failed in production.
- `mkurbanpar` reads the common high-resolution fields once: `LANDMASK`, `WTLUNIT_ROOF`, `WTROAD_PERV`, `CANYON_HWR`, and `PCT_URBAN`. It derives `lambda_w = 2 * CANYON_HWR * (1 - WTLUNIT_ROOF)` once for wall weighting.
- Denominator fields are cached once per UCP phase for the five weighting facets: fraction, roof, impervious road, pervious road, and wall. UCP aggregation then reuses these cached output-grid denominators instead of regridding a denominator for every parameter.
- `WIND_HGT_CANYON` is no longer read from the source file during UCP processing. It is derived as `0.5 * HT_ROOF` after `HT_ROOF` is aggregated.
- Already-read common source fields are reused instead of being re-read as ordinary scalar UCPs: `CANYON_HWR`, `WTLUNIT_ROOF`, and `WTROAD_PERV`.
- Scalar UCPs are no longer regridded as one 13-variable batch. They are processed in smaller chunks to reduce transient ESMF/PIO memory spikes:
  - `CANYON_HWR`, `EM_IMPROAD`, `EM_PERROAD`, `EM_ROOF`
  - `EM_WALL`, `HT_ROOF`, `THICK_ROOF`, `WIND_HGT_CANYON`
  - `THICK_WALL`, `T_BUILDING_MIN`, `WTLUNIT_ROOF`, `WTROAD_PERV`
  - `NLEV_IMPROAD`
- Radiative UCPs remain a single four-variable 2-D batch. Each aggregated 2-D albedo is replicated across the existing `numrad` and direct/diffuse output dimensions.
- Thermal UCPs are no longer grouped by facet. Each thermal variable is regridded one variable at a time while carrying all `nlevurb` levels in that call. This keeps level batching while avoiding the larger memory spike from grouping two thermal variables per facet.
- The current continuous-UCP regrid count is 24 global 1 km calls: five cached denominators, twelve scalar active-variable calls, one radiative chunk, and six thermal variable calls. `WIND_HGT_CANYON` is derived from `HT_ROOF` rather than regridded independently.
- `canyon_hwr_i` is deallocated after scalar UCP processing because `lambda_w_i` is already available and the raw canyon-height-to-width array is not needed for radiative or thermal UCPs.
- `mksurfdata.F90` now skips `URBAN_REGION_ID` output in continuous mode. Continuous mode intentionally skips categorical urban-region detection, so writing the sentinel-initialized region array is both scientifically meaningless and an unnecessary PIO write/sync point.

Recent production diagnostics motivating these changes:

- Job `7200688` reached continuous thermal UCP processing and failed around the transition from `THICK_ROOF` toward `THICK_WALL` with PIO/MPI write errors while using the compressed-style path. This motivated the CDF5/PnetCDF input path and memory review.
- Job `7201816` completed the scalar and radiative batches but failed before the thermal batch completed. Scheduler accounting showed approximately 1.53 TiB aggregate memory on an eight-node, 1.6 TiB request, consistent with a transient thermal-batch memory spike.
- Job `7202283` stopped after the 13-variable scalar batch completed. Scheduler accounting again showed approximately 1.54 TiB aggregate memory, motivating smaller scalar chunks.
- Job `7203064` stopped before entering UCP processing, immediately after `%urban` and before `mkurbanpar`. The log showed the code was writing `URBAN_REGION_ID` in continuous mode, while scheduler accounting was lower at approximately 1.22 TiB. This motivated skipping `URBAN_REGION_ID` for `use_continuous_ucp`.
- Job `7204007` reduced scalar processing to one active UCP per regrid call and still failed immediately after `Writing continuous scalar UCP: CANYON_HWR`. The one-variable regrid had completed, and the stack remained in `PIOc_write_darray` / `PIOc_sync`, indicating the failure was in the scalar output path rather than regridding. The scalar writer was therefore restored to use the existing contiguous `data_scalar_o(ns_o,numurbl)` staging array before calling PIO, avoiding writes from a 3-D array slice passed through an assumed-shape dummy argument.


## End-to-end design

1. The user enables `use_continuous_ucp` and supplies a continuous urban NetCDF file plus its structured SCRIP Grid file.
2. `mkinputMod` reads and broadcasts the new namelist values, validates that both paths are nonblank, and redirects `mksrf_furban` and `mksrf_furban_mesh` to the continuous inputs.
3. Existing calls in `mksurfdata.F90` continue to invoke `mkurbanInit`, `mkurban`, and `mkurbanpar` with the canonical urban names.
4. In continuous mode, `mkurban` creates an `ESMF_Grid` from the SCRIP file, reads and explicitly masks a single spatial `PCT_URBAN` field, regrids it without fractional-area normalization, and assigns all urban cover to density class 3. The categorical path continues to use its source Mesh.
5. `mkurbanpar` bypasses the categorical region/density lookup tables. It reuses the cached continuous source Grid when available, creates one fraction-normalized route for the complete UCP phase, reads the common weighting fields once, caches facet denominators, and reuses that context while the chunked UCP routines aggregate parameters and copy results into all three output density classes.
6. The existing output-writing code writes the regridded urban fraction and UCP arrays to the surface dataset.

## File-by-file changes

### `gen_mksurfdata_namelist.xml`

- Adds the `mksrf_furban_cont_ucp` dataset entry with `data_filename` and `mesh_filename` children.
- The current working-tree values are hard-coded, user-specific absolute paths for a 1 km USurf dummy dataset and SCRIP file.
- The committed version instead points to the 3 arc-minute dummy urban dataset and the standard 3 arc-minute ESMF unstructured mesh.
- These XML values supply the continuous input paths to the namelist-generation machinery; they do not add the logical switch themselves.

Relevant location: `gen_mksurfdata_namelist.xml:108-116`.

### `src/mkinputMod.F90`

- Adds three public inputs:
  - `use_continuous_ucp`, default `.false.`
  - `mksrf_furban_cont_ucp`
  - `mksrf_furban_cont_ucp_mesh`
- Adds all three to the `clmexp` namelist.
- Broadcasts all three from the root MPI task.
- When continuous mode is enabled:
  - aborts if either continuous input path is blank;
  - assigns the continuous data path to `mksrf_furban`;
  - assigns the continuous mesh path to `mksrf_furban_mesh`.
- Reports both continuous input paths in the diagnostic namelist output.

Relevant locations: `src/mkinputMod.F90:84-88`, `:173-177`, `:295-299`, `:381-394`, and `:458-463`.

### `src/mkpioMod.F90`: structured-Grid input support

- Extends the existing `mkpio_get_rawdata` generic with `ESMF_Grid` overloads for one-dimensional and level-by-cell double-precision working arrays. Existing `ESMF_Mesh` overloads and callers are unchanged.
- `mkpio_iodesc_rawdata_grid` obtains the distributed Grid's ESMF sequence indices and uses them as the PIO computational decomposition, matching the ordering validated by the standalone real-`PCT_URBAN` test.
- The Grid path requires static rank-2 `(lon,lat)` or rank-3 `(lon,lat,level)` variables, verifies the PIO dimension names and level count, checks that the global data size equals the Grid size, and rejects sequence indices outside the data domain.
- Rank-3 decomposition indices use `PIO_OFFSET_KIND`. This is required because ten levels over 803,042,888 source cells produce global degrees of freedom up to 8,030,428,880, beyond signed 32-bit range.
- `mkpio_open_rawdata` preserves `pio_iotype` as its default but accepts an explicit input I/O type. The current continuous-urban caller requests `PIO_IOTYPE_PNETCDF` for the uncompressed CDF5 1 km file without changing other input paths. Earlier compressed NetCDF-4 tests used `PIO_IOTYPE_NETCDF4P`.
- New PIO inquiry, open, and distributed-read operations propagate failures through the existing ESMF return-code convention. All additions are bracketed with `[YC dev]` markers.

The module compiles independently with the production Intel MPI Fortran compiler and the same ESMF 8.8.1, PIO 2.6.6, and NetCDF include/module paths as the existing build. The continuous branches in `mkurbanparMod.F90` now use these Grid overloads and explicitly request `PIO_IOTYPE_PNETCDF` for the current uncompressed CDF5 input file.

### `src/mkesmfMod.F90`: conservative Grid-to-Mesh support

- Adds `create_routehandle_grid_to_mesh_r8`, which mirrors the existing double-precision Mesh-to-Mesh route setup while creating its source field at the `ESMF_Grid` center stagger and retaining the existing destination Mesh field, conservative method, normalization selection, destination-fraction output, and route-handle lifecycle.
- Extends the existing `regrid_rawdata` generic with double-precision Grid-to-Mesh overloads for scalar fields and fields with one ungridded level dimension. The Mesh overload names and implementations are unchanged.
- The scalar overload reshapes the PIO/DistGrid-ordered one-dimensional source data into the local two-dimensional Grid center field before applying the stored route.
- The multi-level overload maps the two Grid dimensions to ESMF Field dimensions two and three, leaving levels as the first ungridded dimension. This preserves the existing `(level,local_cell)` working-array order and permits the same stored spatial route to be reused across levels.
- The Grid route does not install a separate ESMF source mask. `mkurbanparMod.F90` therefore uses `LANDMASK` to replace masked `PCT_URBAN`, UCP, and common weighting values with zero before regridding, matching the successful standalone real-`PCT_URBAN` test.
- All additions are bracketed with `[YC dev]` markers; the existing Mesh-to-Mesh route and regridding flow was not refactored.

The module compiles independently with the production toolchain. All 14 existing source modules that import `mkesmfMod` also compile against its new module interface. A one-PET runtime test used one stored Grid-to-Mesh route to regrid both a scalar constant field and a two-level field with values one and two; both levels matched the destination fraction at `1e-12` tolerance.

### `src/mkurbanparMod.F90`: initialization and urban fraction

- Imports the new switch and input paths from `mkinputMod`.
- In continuous mode, `mkurbanInit` no longer queries categorical dimensions from the input file. It hard-codes:
  - `numurbl = 3`
  - `nlevurb = 10`
  - `nregions = 1`
- `mkurban` changes its `PCT_URBAN` handling in continuous mode:
  - opens the current uncompressed CDF5 input with `PIO_IOTYPE_PNETCDF`;
  - loads the supplied SCRIP geometry with `ESMF_GridCreate` rather than interpreting it as an ESMFMESH file;
  - obtains the local source size from the Grid's `DistGrid`;
  - allocates a single spatial input/output field;
  - reads `LANDMASK` and `PCT_URBAN` through the Grid-aware PIO overload and sets `PCT_URBAN` to zero outside the active mask;
  - creates and applies the new non-normalized Grid-to-Mesh route;
  - uses that result as total `pcturb_o`;
  - sets density classes 1 and 2 to zero and places the full urban fraction in class 3 before the existing normalization step.
- Continuous mode skips `REGION_ID` ingestion, dominant-region regridding, and region diagnostics.
- Cleanup preserves the continuous source Grid for reuse by `mkurbanpar` when the same SCRIP file is requested, and destroys the source Mesh in legacy mode.
- Adds guarded cleanup for `frac_i`, needed because the continuous branch skips the legacy deallocation site.

Relevant locations: `src/mkurbanparMod.F90:65-97`, `:101-291`, and `:430-449`.

### `src/mkurbanparMod.F90`: direct UCP ingestion

- In continuous mode, input dimension checks use the model constants rather than querying `nlevurb`, `numsolar`, and `numrad` from categorical lookup-table dimensions.
- Opens the compressed urban file once with parallel NetCDF-4, creates the source Grid once, reads `LANDMASK` and the four common aggregation fields once, and creates one reusable UCP route before entering the parameter loops.
- Replaces `lookup_2d_netcdf` calls with direct reads and spatial aggregation for all existing UCP groups:
  - 13 scalar parameters;
  - 4 albedo parameters;
  - 6 parameters dimensioned by `nlevurb`.
- Scalar results are written through the existing real/integer output path. `NLEV_IMPROAD` is still converted to integer by truncation at write time.
- Each 2-D albedo input is replicated across all `numrad` and `numsolar` slots; the existing output code then writes the `_DIR` and `_DIF` variables.
- Each 3-D thermal input is aggregated level by level and copied to every density class.
- Corrects the albedo output error message to report `params_rad(p)%name` rather than the unrelated scalar parameter name.
- Adds `HGT` to the roof-facet name matching in the current uncommitted working-tree version.

Relevant locations: `src/mkurbanparMod.F90:685-756`, `:775-918`, and `:1031-1184`.

### `read_agg_continuous_ucps`

This internal routine performs the core continuous-UCP processing for one variable per call using the Grid, open PIO file, common weights, and stored route owned by its parent `mkurbanpar` invocation.

It:

1. Queries the requested variable rank from the already open continuous NetCDF file.
2. Reads a rank-2 spatial variable or rank-3 level-by-space variable through the Grid-aware PIO overload.
3. Sets the variable to zero where the shared `LANDMASK` is inactive.
4. Uses the common fields read once by `mkurbanpar`: `PCT_URBAN`, `WTLUNIT_ROOF`, `WTROAD_PERV`, and `CANYON_HWR`. The parent computes wall-area density as:

   `lambda_w = 2 * CANYON_HWR * (1 - WTLUNIT_ROOF)`

5. Selects an aggregation weight from the variable name:

| Name match | Facet | Input weight |
|---|---|---|
| contains `WT` | fraction | `PCT_URBAN` |
| contains `ROOF`, `HWR`, or `HGT` | roof | `PCT_URBAN * WTLUNIT_ROOF` |
| contains `IMPROAD` | impervious road | `PCT_URBAN * (1 - WTLUNIT_ROOF) * (1 - WTROAD_PERV)` |
| contains `PERROAD` | pervious road | `PCT_URBAN * WTROAD_PERV` |
| contains `WALL` | wall | `PCT_URBAN * lambda_w` |
| otherwise | fraction | `PCT_URBAN` |

6. Regrids the weighted numerator and the weight separately with the parent's stored fraction-normalized Grid-to-Mesh route, then computes:

   `UCP_output = regrid(UCP_input * weight) / regrid(weight)`

   Output is set to zero where the regridded weight is zero.
7. Replicates each aggregate across all output urban density classes.
8. Deallocates only its parameter-specific input, numerator, weight, and output work arrays. The parent closes the PIO file and destroys the shared route and Grid after all 23 parameters are complete.

The source explicitly describes facet-level area weighting of thermal parameters as an interim approximation because it weakens the link between building material and thermal properties.

Relevant location: `src/mkurbanparMod.F90:1031-1184`.

### `src/mksurfdata.F90`

The existing orchestration still calls:

- `mkurbanInit(mksrf_furban)` at `src/mksurfdata.F90:334-335`;
- `mkurban(...)` at `:589-590`;
- `mkurbanpar(...)` after the continuous-mode urban-fraction phase.

The continuous-mode branch now skips `URBAN_REGION_ID` output. In the categorical workflow, `mkurban` populates `urban_region` from `REGION_ID` and the file write remains unchanged. In continuous mode, `mkurban` intentionally skips categorical region detection, so `urban_region` remains at its sentinel initialization and is not written. The log should report `mksurfdata skipping urban region id for continuous UCP` before entering continuous urban-parameter generation.

### Tracked checkpoint files

The branch also adds three files under `src/.ipynb_checkpoints/`:

- `mktopostatsMod-checkpoint.F90`
- `mkurbanparMod-checkpoint.F90`
- `mkurbanparMod_cont_ucp-checkpoint.F90`

They are editor/notebook checkpoints, differ from the current production sources, and are not referenced by `src/CMakeLists.txt`. They do not contribute to the built feature and should be treated as repository artifacts rather than maintained implementations.

## Continuous input contract inferred from the code

The input data file must be spatially aligned with the supplied SCRIP Grid and contain at least:

- Mask/fraction fields: `LANDMASK`, `PCT_URBAN`
- Weight fields: `WTLUNIT_ROOF`, `WTROAD_PERV`, `CANYON_HWR`
- Scalar UCPs: `CANYON_HWR`, `EM_IMPROAD`, `EM_PERROAD`, `EM_ROOF`, `EM_WALL`, `HT_ROOF`, `THICK_ROOF`, `THICK_WALL`, `T_BUILDING_MIN`, `WIND_HGT_CANYON`, `WTLUNIT_ROOF`, `WTROAD_PERV`, `NLEV_IMPROAD`
- Spatial albedos: `ALB_IMPROAD`, `ALB_PERROAD`, `ALB_ROOF`, `ALB_WALL`
- Ten-level thermal fields: `TK_ROOF`, `TK_WALL`, `CV_ROOF`, `CV_WALL`, `CV_IMPROAD`, `TK_IMPROAD`

The Grid-aware PIO path requires PIO to expose `lon` and `lat` as the first two spatial dimensions; thermal variables add `nlevurb` as the third dimension. Continuous mode does not require categorical `density_class`, `region`, or `REGION_ID` inputs.

## Backward compatibility

- The new switch defaults to `.false.`.
- With the switch off, the original categorical `PCT_URBAN`, region lookup, density-class lookup tables, and invalid-data checks remain in use.
- The existing `mksurfdata.F90` call sequence and output interfaces are unchanged.
- The default categorical run preserved in `surfdata_0.9x1.25_hist_2015_78pfts_c251022_default.log` reached both `Successfully made %urban` and `Successfully made Urban Parameters`.

## Related support work and generated artifacts

The code directory now includes a scalable mesh-preparation path for global rectilinear inputs:

- `create_ESMFmesh_from_rectilinear.py` writes the established ESMF unstructured-mesh schema directly from one-dimensional `lat` and `lon` coordinates. It derives midpoint cell edges, closes the longitude cycle, caps latitude edges at the poles, preserves longitude-fast element ordering, and writes nodes and elements in bounded latitude-row chunks.
- The writer creates uncompressed, chunked NetCDF-4 output with `origGridDims`, `nodeCoords`, `elementConn`, `numElementConn`, and `elementMask`. NetCDF-4 avoids the up-front allocation cost of the fixed-size CDF5 layout and grows the file as chunks are written. Processing chunks default to 256 latitude rows; HDF5 storage chunks target approximately 8 MiB and are aligned with the processing chunks.
- `centerCoords` is omitted by default because the continuous workflow uses conservative regridding. ESMF documents it as optional and uses it for non-conservative interpolation of element-centered fields. `--include-center-coordinates` retains an explicit compatibility path for other consumers.
- Coordinate pairs are assembled and written as contiguous two-column blocks rather than as separate strided longitude and latitude writes. The source mask receives a 256 MiB HDF5 chunk cache when its input variable is chunked. Intermediate syncs were removed, and progress messages now report elapsed time and ETA without forcing a filesystem flush.
- Source mask values must be finite and within `[0, 1]`. The writer converts them to the ESMF element-mask convention used by `mkurban`: a source value greater than zero becomes an unmasked element (`1`), while zero becomes a masked element (`0`). This supports both binary masks and fractional coastal land masks without changing coordinate topology.
- The writer uses one-based 32-bit node connectivity, validates the 32-bit ESMF identifier limits, refuses to overwrite an existing output, checks available filesystem space, and marks successful completion in the file metadata.
- `create_ESMFmesh_USurf_1km.sh` is the Derecho batch entry point. It uses one serial process, a 64 GiB memory request, the 12-hour main queue, 256-row processing chunks, the coordinate-matched `landMask` source file, and a new output path so the incomplete earlier artifact is preserved.
- `check_ESMFmesh.py` performs a full read-only validation of the generated mesh. It checks schema, data types, completion metadata, every node coordinate, exact periodic rectilinear connectivity, connection counts, element masks, optional center coordinates, and alignment with the source data coordinates and mask. It also maps the flattened connectivity size onto a requested MPI rank layout to diagnose signed 32-bit ESMF reader limits.

This direct writer preserves the production `ESMF_MeshCreate(..., ESMF_FILEFORMAT_ESMFMESH)` workflow while avoiding global corner deduplication in `ESMF_Scrip2Unstruct`.

### Standalone ESMF Grid development tests

`grid_loading_test/` isolates the proposed SCRIP-Grid ingestion route and incrementally adds the real PIO urban-data path:

- `test_ESMFGrid_from_SCRIP.F90` creates a distributed `ESMF_Grid` directly from a SCRIP file, requests center and corner staggers, creates a center `ESMF_Field`, and reports local and global cell counts and representative coordinates.
- `test_ESMFGridToMesh_Regrid.F90` extends the test to the actual source/destination geometry combination needed by `mksurfdata_esmf`: a SCRIP `ESMF_Grid` source and an existing `ESMFMESH` model destination. It constructs an in-memory conservative route handle with `ESMF_NORMTYPE_DSTAREA`, regrids a constant-one source field, and compares the result with ESMF's destination-fraction field. It fails if nothing maps, fractions leave their expected range, the constant-field identity fails, or the optional global-coverage requirement is not met.
- `test_ESMFGridToMesh_PCTUrban.F90` opens the real continuous urban NetCDF file with parallel NetCDF-4 PIO, maps `PCT_URBAN` and `LANDMASK` onto the distributed Grid using its ESMF sequence indices, verifies data/geometry coordinate alignment, applies the land mask, and conservatively regrids the actual urban percentage to the destination Mesh. It requires complete destination coverage, output values within `[0, 100]`, and conservation of the ESMF-area-weighted global integral.
- `Makefile.ESMFGridTest` builds the standalone executables against the same Derecho ESMF 8.8.1 installation used by the current `mksurfdata_esmf` build and links the real-data and lifecycle executables with the matching PIO Fortran library.
- `test_ESMFGridToMesh_USurf_1km.sh` launches the constant-field geometry test. The successful full-scale run used 64 PETs on eight nodes, with eight MPI ranks and 200 GiB requested per node. By default it targets the standard `fv0.9x1.25_141008_polemod_ESMFmesh.nc` destination and requires every destination element to have full source coverage.
- `test_ESMFGridToMesh_PCTUrban_USurf_1km.sh` uses the same 64-PET resource layout for the real `PCT_URBAN` test. It defaults to the coordinate-matched global 1 km SCRIP and compressed urban files and the standard 0.9 by 1.25 degree output Mesh. `SCRIP_FILE`, `URBAN_DATA_FILE`, and `DESTINATION_MESH` can be overridden at submission time, so the test can exercise other input and output resolutions without creating or depending on a fixed mapping file.
- `test_ESMFGridLifecycle_USurf_1km.sh` enables the optional five-argument lifecycle mode in the real `PCT_URBAN` executable. After the full 1 km PIO read and conservative regrid, it uses the production cleanup order, keeps PIO initialized, opens the standard urban-topography data file with PnetCDF, and attempts to reload its 10-minute ESMF Mesh. This isolates the MPI/OFI failure seen immediately after the production `PCT_URBAN` phase without rerunning unrelated surface-data stages.
- `test_ESMFSecondGridCreateLifecycle.F90` isolates the later production failure where `mkurbanpar` attempts to create the same global 1 km SCRIP `ESMF_Grid` a second time for continuous UCP processing. The test creates a first SCRIP Grid and Grid-to-Mesh route for the `%urban` phase, opens the real urban NetCDF4P file, destroys the first Grid and route, loads the standard urban-topography ESMF Mesh, loads the large topostats UGRID Mesh and creates a UGRID-to-output route, then reopens the urban NetCDF4P file and attempts the second SCRIP Grid and route lifecycle. `test_ESMFSecondGridCreateLifecycle_USurf_1km.sh` runs this sequence on the same 64-PET, eight-node, 200-GiB-per-node Derecho layout.

The constant-field test answers the architectural geometry question: ESMF 8.8.1 can construct conservative interpolation weights dynamically from the distributed 1 km SCRIP Grid to an arbitrary output Mesh. The real-data test then exercises the missing interface boundary between PIO's distributed NetCDF read and the ESMF Grid decomposition. Production integration can retain the model output as an `ESMF_Mesh` while changing only the high-resolution source geometry from Mesh to Grid and reusing each expensive route rather than generating a fixed mapping file.

Two older ignored shell scripts in the code directory are also related to this prototype but are not version-controlled feature code:

- `ESMF_Scrip2Unstruct_USurf.sh` runs `ESMF_Scrip2Unstruct` to convert a USurf SCRIP grid into an ESMF unstructured mesh.
- `mksurfdata_esmf_contucp_test.sh` submits a Derecho test of the generated continuous-mode namelist.

The directory also contains ignored/untracked scheduler output, ESMF PET logs and traces, a core file, build products, generated namelists, and generated NetCDF surface files. These are run artifacts, not additional source changes.

A related change exists outside the requested code directory in `python/ctsm/toolchain/gen_mksurfdata_namelist.py`. It adds `--use-continuous-ucp` and writes the new logical and paths into generated namelists. This coupling is required for the current command-line workflow even though it lies outside `CODE_DIR`; future work should either include that file in project scope or relocate the interface so all maintained changes stay within the agreed code directory.

## Current validation evidence

- Legacy categorical mode: the preserved 2025-10-22 default log completes urban fraction and urban parameter creation.
- Continuous mode: the preserved 2025-10-22 run reaches `Attempting to make %urban` and then aborts with `error in calling mkurban`; it never logs `Successfully made UCPs`.
- The test job wrapper prints `Successfully ran resolution` even after the MPI abort, so that message is not reliable evidence of success.
- These development steps built the standalone Grid loader, constant-field Grid-to-Mesh, real-`PCT_URBAN`, and production `mksurfdata_esmf` executables. The first full production run reached and completed the new continuous `PCT_URBAN` path; a successful end-to-end run remains pending because the subsequent urban-topography mesh load encountered the MPI/OFI failure documented below.
- The XML still contains user- and machine-specific absolute paths. The full-scale standalone tests used the configured global 1 km SCRIP and compressed urban files successfully, but those paths are not portable.
- The original production attempt created a 40 GiB incomplete CDF5 artifact but spent its six-hour allocation entirely before the first row-progress checkpoint. Its missing completion metadata confirms it is not a usable production mesh.
- A deterministic 8-longitude by 6-latitude NetCDF-4 fixture was verified for dimensions, longitude-fast element ordering, periodic seam connectivity, mask ordering, data types, completion metadata, and conservative-use omission of `centerCoords`.
- ESMF 8.8.1, matching the current `mksurfdata` executable, successfully read the optimized NetCDF-4 fixture as `ESMFMESH` and built a conservative self-regridding route without `centerCoords`.
- A 40,076-longitude by 256-latitude benchmark generated 10,259,456 elements and a 367 MiB mesh in 2.05 seconds, with 440,088 KiB maximum resident memory. This measures the optimized write path on Derecho scratch, not a guaranteed production runtime.
- The standalone 1 km `landMask` was scanned and confirmed to contain finite fractional coastal values within `[0, 1]`; the production wrapper converts its positive fractions to unmasked ESMF elements using the same condition as `mkurban`.
- The optimized global mesh was generated successfully with 40,076 longitudes, 20,038 latitudes, 803,042,888 elements, 803,082,964 nodes, and `generationComplete=1`.
- `check_ESMFmesh.py` completed an exhaustive comparison of the production mesh against the combined 1 km urban input in 113.45 seconds with 1,389,720 KiB maximum resident memory. All coordinates, masks, connection counts, and 3,212,171,552 connectivity entries passed; the global node-ID range is exactly `[1, 803082964]`.
- The 16-rank `mksurfdata_esmf` run reaches `mkurban`, where ESMF 8.8.1 reports `node ids must be >= 1` on PETs 10 through 15. Those are exactly the equal element partitions whose four-entry flattened connectivity crosses `INT32_MAX` at element 536,870,911. The file values are structurally valid; this exact boundary match strongly indicates a signed 32-bit indexing limit in the parallel ESMFMESH read path.
- The standalone SCRIP loader successfully loaded the full 40,076 by 20,038 source on 16 PETs in 1 minute 16.794 seconds. It reported 803,042,888 global center cells, accessible center and corner coordinates, and a successful center-field allocation. This bypasses the failing global ESMFMESH connectivity reader because the source topology remains a structured Grid.
- The Grid-to-Mesh test compiles against ESMF 8.8.1 and completed a one-PET conservative smoke test from a 32-cell synthetic global SCRIP Grid to the 55,296-element 0.9 by 1.25 degree destination Mesh. All 55,296 destination elements were mapped and fully covered; destination fractions ranged from `0.99999999999996403` to `1.0000000000000262`, and the maximum absolute difference between the regridded constant-one field and destination fraction was zero.
- A 16-PET, four-node full-scale constant-field attempt exhausted the available 400 GiB allocation while constructing the route. Increasing the layout to 64 PETs on eight nodes with 200 GiB per node succeeded.
- The full 803,042,888-cell Grid-to-Mesh test passed on 64 PETs in 11 minutes 23.088 seconds. All 55,296 destination elements were mapped and fully covered; fractions ranged from `0.99999999999991240` to `1.0000000000000617`, and the maximum constant-field identity error was `8.8262730457699945e-14`. Scheduler accounting reported approximately 1.19 TiB peak aggregate memory, showing that route construction is functional but memory intensive.
- The real-`PCT_URBAN` executable passed an end-to-end 8-by-4 global smoke case against the same 55,296-element destination. It read 31 active `LANDMASK` cells through PIO, verified exact coordinate alignment, preserved a `[0, 95]` urban-percentage range, fully covered the destination, and conserved the area-weighted integral with `3.2046591649035464e-15` relative error.
- The earlier compressed 1 km urban file required `PIO_IOTYPE_NETCDF4P`; the current uncompressed CDF5 production input uses `PIO_IOTYPE_PNETCDF`.
- The full global 1 km real-`PCT_URBAN` test passed in PBS job `7063629.desched1` on 64 PETs. It read 182,164,938 active land-mask cells, found zero coordinate-alignment error, and accepted source values spanning `[0, 100]`. All 55,296 destination elements were mapped and fully covered; destination fractions ranged from `0.99999999999991240` to `1.0000000000000617`, and destination `PCT_URBAN` ranged from zero to `47.337062528798064` percent. The ESMF-area-weighted integral changed from `5.2393476032861379` to `5.2393476032861352`, a relative conservation error of `5.0856241289071362e-16`.
- Scheduler accounting for job `7063629.desched1` reports `Exit_status=0`, 57 minutes 19 seconds wall time, and 1,284,337,932 KiB peak aggregate memory, approximately 1.20 TiB. The test's explicit `PASS` and the zero scheduler exit status jointly confirm successful completion.
- Production job `7064231.desched1` completed the continuous `PCT_URBAN` phase but failed before reading `TOPO_ICE`, inside `ESMF_MeshCreate` for the standard 10-minute urban-topography mesh. Rank 16 reported `PMPI_Alltoallv` and `OFI tagged recv failed: Bad address`; the same mesh had loaded successfully for glacier-region processing earlier in the run. The repeated `cxil_map: write error` text is associated with CXI memory mapping rather than surfdata NetCDF output. Scheduler accounting reported 1,220.97 GiB aggregate memory, comparable to the successful standalone real-`PCT_URBAN` job, so the new lifecycle test targets ESMF cleanup and MPI/libfabric registration state rather than mesh-file validity or a simple aggregate-memory overrun.
- The focused lifecycle test passed in PBS job `7067329.desched1` on the same 64-PET, eight-node, 200-GiB-per-node layout. It reproduced the real global 1 km PIO read and conservative regrid, destroyed the source Fields, RouteHandle, and Grid, kept PIO initialized, opened the standard topography data file, and successfully loaded the same 10-minute ESMF Mesh that failed in production. It retained the `5.0856241289071362e-16` relative conservation error, printed the explicit lifecycle `PASS`, completed in 57 minutes 23.737 seconds, and used 1,226.44 GiB aggregate memory. Its scheduler output contains no `cxil_map`, `MPICH ERROR`, or `Bad address` messages. This rules out a deterministic failure caused solely by the new Grid cleanup followed by the urban-topography PIO/Mesh sequence; the production failure now points to either cumulative state from earlier surface-data stages or a transient MPI/CXI fabric event.
- Production job `7110048.desched1` completed `%urban`, urban topo elevation, and topography statistics, then failed during `mkurbanpar` continuous-UCP startup. The mksurfdata log stops after opening the input urban parameter file, while address translation maps the stack to `ESMF_GridCreateFrmScrip` at `src/mkurbanparMod.F90:720`. Rank 0 died with signal 9 and the surviving ranks reported `PMPI_Barrier` failure with `PTLTE_NOT_FOUND`, indicating a peer-rank loss during the second global SCRIP Grid lifecycle rather than a NetCDF output-write error. The new `test_ESMFSecondGridCreateLifecycle` executable was added and built to isolate this exact sequence before changing production code.

## Known gaps and development risks

1. **No successful continuous end-to-end test is preserved.** The implementation should be considered unvalidated until a run completes and its urban outputs are compared against the source and/or a controlled baseline.
2. **Parallel ESMF Mesh-reader limit bypassed in source; production runtime confirmation pending.** The production mesh is structurally valid, but its 3,212,171,552 flattened connectivity entries exceed signed 32-bit range, and ESMF 8.8.1 fails on the matching upper PET partitions during `ESMF_MeshCreate`. Continuous mode now bypasses that reader by loading the same SCRIP geometry directly as an `ESMF_Grid` in both `mkurban` and `mkurbanpar`. The new path compiles and its component operations passed the full-scale standalone tests, but it has not yet completed a production `mksurfdata_esmf` run.
3. **Hard-coded dimensions.** Continuous mode fixes `numurbl=3`, `nlevurb=10`, and `nregions=1` rather than deriving or validating them from the input/output contract.
4. **Urban region semantics changed for continuous mode.** Continuous mode now skips writing `URBAN_REGION_ID` because no categorical region field is generated. This avoids writing sentinel values, but the long-term output contract should decide whether continuous-mode surfdata should omit this variable, write a benign constant, or define a new metadata convention.
5. **Synthetic density classes.** Total urban cover is assigned entirely to density class 3, while every UCP aggregate is duplicated across all three classes. This preserves existing output dimensions but does not represent three distinct continuous classes.
6. **Collapsed radiation dimensions.** Each 2-D albedo is repeated across both radiation bands and both direct/diffuse categories. The input cannot currently retain spectral or direct/diffuse differences.
7. **Interim thermal aggregation.** Layer properties are averaged independently by facet area, potentially producing combinations that do not correspond to a real building material stack.
8. **Memory/runtime tradeoff remains.** The current implementation reuses phase-level Grid-to-Mesh routes and cached denominators, but global 1 km regridding still has a real tradeoff between fewer calls and larger transient memory spikes. The current conservative setting uses 16 continuous-UCP regrid calls to keep batch sizes below the observed memory-failure range.
9. **Weak I/O status checking remains in legacy callers.** The new continuous Grid path checks file opening, Grid creation, variable inquiry, decomposition, and distributed-read results, but several unchanged legacy PIO calls still assign return codes without checking them.
10. **Site-specific configuration.** XML and helper scripts contain absolute user and Derecho paths, so the workflow is not portable or ready for upstream use.
11. **Dynamic land-use behavior is unverified.** The canonical-name redirection and cached urban route handle interact with the existing transient urban-file loop, but no continuous-mode transient test is preserved.

## Suggested next acceptance milestone

A minimal next milestone is complete when:

- the continuous data file and its structured SCRIP Grid are configurable without hard-coded personal paths;
- the production application loads the structured SCRIP Grid source independently of the existing output Mesh without generating a fixed mapping file;
- the two phase-level Grid-to-Mesh routes fit within the documented PBS resource request, and the UCP route is demonstrably reused for every parameter;
- input dimensions and required variables are validated explicitly;
- a small deterministic fixture exercises `PCT_URBAN`, one scalar, one albedo, and one multi-level thermal UCP;
- the continuous run exits successfully without MPI/PIO/ESMF errors;
- output urban fraction is conserved within a documented tolerance;
- facet-weighted expected values match hand-computed results;
- density-class, radiation-dimension, and `URBAN_REGION_ID` semantics are decided and tested;
- legacy categorical tests still pass.
