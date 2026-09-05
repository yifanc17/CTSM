# Continuous urban datasets for `mksurfdata_esmf`

## Community overview

The continuous urban input feature extends `mksurfdata_esmf` so CESM and CTSM users can build surface datasets directly from high-resolution, spatially continuous urban data.

The existing urban workflow represents urban properties through region and density-class lookup tables. The new workflow adds an opt-in path for gridded urban fraction and urban canopy parameters (UCPs), allowing spatial detail from products such as urban morphology, radiative properties, and thermal properties to be aggregated directly to a CESM land grid.

This feature is being developed as an extension of the established `mksurfdata_esmf` workflow:

- the categorical workflow remains the default;
- the continuous workflow is enabled explicitly;
- the standard CTSM surface-dataset schema is retained;
- ESMF and PIO continue to provide parallel regridding and I/O.

Development status: **active development and community evaluation**.

## Why this feature matters

High-resolution urban products increasingly describe cities as continuous spatial fields rather than a small set of regional lookup categories. Direct ingestion enables the CESM community to:

- preserve spatial variation in urban form and materials during surface-data generation;
- use externally developed urban datasets without first translating every grid cell into a region/density lookup category;
- apply facet-aware aggregation when moving from fine urban grids to coarser model grids;
- create global, regional, and city-scale surface datasets through one consistent toolchain;
- evaluate new urban datasets while retaining the standard CTSM output interface.

## Who should use it

The feature is intended for:

- dataset developers preparing spatially continuous urban products;
- CTSM and CESM users generating surface datasets for urban experiments;
- urban model developers evaluating morphology, radiative, and thermal parameters;
- contributors extending `mksurfdata_esmf` regridding and validation capabilities.

Users who rely on the established categorical urban dataset can continue using the default workflow without enabling the new option.

## User workflow

### 1. Prepare the urban data file

Provide a NetCDF file containing the urban fraction, land mask, aggregation weights, and UCPs. Spatial variables must correspond to the supplied input mesh and use the established CTSM variable names.

The current feature groups inputs as follows:

| Group | Required variables | Expected shape |
|---|---|---|
| Urban extent | `LANDMASK`, `PCT_URBAN` | spatial |
| Aggregation weights | `WTLUNIT_ROOF`, `WTROAD_PERV`, `CANYON_HWR` | spatial |
| Scalar morphology and properties | `CANYON_HWR`, `EM_IMPROAD`, `EM_PERROAD`, `EM_ROOF`, `EM_WALL`, `HT_ROOF`, `THICK_ROOF`, `THICK_WALL`, `T_BUILDING_MIN`, `WIND_HGT_CANYON`, `WTLUNIT_ROOF`, `WTROAD_PERV`, `NLEV_IMPROAD` | spatial |
| Albedo | `ALB_IMPROAD`, `ALB_PERROAD`, `ALB_ROOF`, `ALB_WALL` | spatial |
| Layered thermal properties | `TK_ROOF`, `TK_WALL`, `CV_ROOF`, `CV_WALL`, `CV_IMPROAD`, `TK_IMPROAD` | `nlevurb` × spatial |

The current CTSM-compatible configuration uses 10 urban thermal levels.

### 2. Prepare the input mesh

Provide an ESMF unstructured mesh describing the spatial elements in the urban data file. The mesh-generation input only needs the matching one-dimensional latitude and longitude coordinates plus a spatial mask or land fraction within `[0, 1]`; it does not need to contain the urban morphology, radiative, or thermal variables. Positive mask fractions become active ESMF elements and zero values become masked elements, matching the continuous urban workflow. The full continuous urban file remains the data input to `mksurfdata_esmf`.

For large global rectilinear datasets, `create_ESMFmesh_from_rectilinear.py` builds the ESMF mesh directly. It writes uncompressed NetCDF-4 storage incrementally in bounded row chunks, so mesh preparation does not require holding global connectivity and coordinate arrays in memory or allocating the complete output before writing begins. The default output contains the fields needed by the conservative regridding workflow. Optional element-center coordinates can be added with `--include-center-coordinates` for non-conservative consumers.

Preview the dimensions and storage requirement without creating a file:

```bash
./create_ESMFmesh_from_rectilinear.py \
  --input-data /path/to/continuous_urban_data.nc \
  --output-mesh /path/to/new_continuous_urban_mesh.nc \
  --mask LANDMASK \
  --dry-run
```

Validate a generated mesh against its matching urban data before registration:

```bash
./check_ESMFmesh.py \
  --mesh /path/to/continuous_urban_mesh.nc \
  --input-data /path/to/continuous_urban_data.nc \
  --mask LANDMASK \
  --mpi-ranks 16
```

The validation reads every coordinate, connectivity entry, connection count, and mask value. It confirms exact periodic rectilinear topology and reports whether the mesh size crosses signed 32-bit connectivity-index boundaries for the intended MPI layout.

On Derecho, submit the production writer with:

```bash
qsub -v INPUT_DATA=/path/to/continuous_urban_data.nc,\
OUTPUT_MESH=/path/to/new_continuous_urban_mesh.nc,\
MASK_NAME=LANDMASK \
create_ESMFmesh_USurf_1km.sh
```

The Derecho wrapper defaults to 256 latitude rows per processing chunk and requests one CPU with 64 GiB memory. `CHUNK_ROWS` can be supplied through `qsub -v` when a different memory/I/O balance is desired. The output retains the standard ESMF unstructured-mesh interface consumed by `mksurfdata_esmf`.

For the global 1 km grid, the production preview reports 803,042,888 elements, 803,082,964 nodes, and approximately 27.67 GiB of mesh data. A representative 10.26-million-element benchmark produced a 367 MiB mesh in 2.05 seconds with approximately 430 MiB peak memory on Derecho scratch; production timing will depend on filesystem load.

The urban data and mesh are treated as a pair:

```text
continuous urban NetCDF + matching ESMF mesh
                         |
                         v
                mksurfdata_esmf
                         |
                         v
               CTSM surface dataset
```

### 3. Register the dataset

Add the continuous urban dataset and mesh to the `mksrf_furban_cont_ucp` entry in `gen_mksurfdata_namelist.xml`, or set the equivalent values in the generated namelist.

Use portable input-data paths when preparing a configuration for community use:

```xml
<mksrf_furban_cont_ucp>
  <entry>
    <data_filename>/path/to/continuous_urban_data.nc</data_filename>
    <mesh_filename>/path/to/continuous_urban_esmf_mesh.nc</mesh_filename>
  </entry>
</mksrf_furban_cont_ucp>
```

### 4. Enable continuous mode

The namelist interface consists of one logical switch and two paths:

```fortran
use_continuous_ucp = .true.
mksrf_furban_cont_ucp = '/path/to/continuous_urban_data.nc'
mksrf_furban_cont_ucp_mesh = '/path/to/continuous_urban_esmf_mesh.nc'
```

When using the command-line namelist generator, enable the feature with:

```bash
./gen_mksurfdata_namelist \
  --res <resolution> \
  --start-year <year> \
  --end-year <year> \
  --use-continuous-ucp
```

The generated namelist should contain the logical switch and both continuous-input paths.

### 5. Build and run `mksurfdata_esmf`

Use the standard tool workflow:

```bash
./gen_mksurfdata_build
./gen_mksurfdata_jobscript_single \
  --number-of-nodes <nodes> \
  --tasks-per-node <tasks> \
  --namelist-file <generated-namelist>
qsub <generated-jobscript>
```

Site-specific launch commands may differ, but the continuous feature does not require a separate executable.

### 6. Evaluate the generated surface dataset

Community evaluation should cover:

- urban fraction on the target grid;
- spatial patterns of morphology and surface properties;
- roof, wall, impervious-road, and pervious-road aggregates;
- vertical profiles of conductivity and heat capacity;
- expected CTSM dimensions, variables, metadata, and data types;
- reproducibility across processor layouts and target resolutions.

## How continuous aggregation works

The feature uses a facet-weighted mean for each UCP. For an input parameter `x` and its facet weight `w`, the target-grid value is:

```text
x_target = regrid(x_source × w_source) / regrid(w_source)
```

The weight represents the physical urban surface associated with the parameter:

| Parameter family | Aggregation weight |
|---|---|
| Urban-fraction quantities | `PCT_URBAN` |
| Roof and height quantities | `PCT_URBAN × WTLUNIT_ROOF` |
| Impervious-road quantities | `PCT_URBAN × (1 - WTLUNIT_ROOF) × (1 - WTROAD_PERV)` |
| Pervious-road quantities | `PCT_URBAN × WTROAD_PERV` |
| Wall quantities | `PCT_URBAN × 2 × CANYON_HWR × (1 - WTLUNIT_ROOF)` |

This design gives each fine-grid value influence in proportion to the urban facet it describes rather than treating every source cell equally.

## Output behavior

The continuous path writes through the existing CTSM surface-dataset interface.

- `PCT_URBAN` is regridded directly from the continuous input.
- Scalar UCPs are aggregated to the target mesh.
- Albedo fields are populated through the existing radiation and solar output dimensions.
- Thermal conductivity and heat-capacity fields are aggregated for each urban layer.
- Existing CTSM variable names and output dimensions are retained.
- The present compatibility mapping uses the established three urban density classes: urban cover is represented through class 3, and aggregated UCP values are populated across the class dimension.

This compatibility layer allows downstream CTSM code to consume a familiar surface-dataset structure while the upstream urban information originates from continuous fields.

## Feature architecture

| Component | Community-facing responsibility |
|---|---|
| `gen_mksurfdata_namelist.xml` | Registers the continuous urban data and mesh pair. |
| Namelist generator | Exposes `--use-continuous-ucp` and writes the new namelist values. |
| `create_ESMFmesh_from_rectilinear.py` | Creates an incrementally written NetCDF-4 ESMF mesh from matching rectilinear coordinates and a mask or land fraction. |
| `check_ESMFmesh.py` | Exhaustively validates mesh topology and source-data alignment and reports MPI reader index compatibility. |
| `src/mkinputMod.F90` | Reads, distributes, reports, and activates the continuous inputs. |
| `src/mkurbanparMod.F90::mkurbanInit` | Establishes CTSM urban dimensions for the continuous workflow. |
| `src/mkurbanparMod.F90::mkurban` | Regrids continuous urban fraction to the target mesh. |
| `src/mkurbanparMod.F90::mkurbanpar` | Routes scalar, albedo, and layered UCPs through direct aggregation. |
| `read_agg_continuous_ucps` | Applies facet weighting and ESMF regridding for each UCP. |
| `src/mksurfdata.F90` | Reuses the established orchestration and output-writing sequence. |

## Development workstreams

This table is the community-facing development tracker. Update the status and completion signal as work progresses.

### 2026-08-22 correctness and PIO lifecycle milestone

The first stabilization pass now:

- aggregates `HT_ROOF` as an active source variable before deriving `WIND_HGT_CANYON = 0.5 × HT_ROOF`;
- reuses one validated source-grid PIO decomposition across all continuous two-dimensional input reads;
- reuses scalar output decompositions by NetCDF type through the complete scalar-UCP phase;
- propagates PIO inquiry, read, and write failures through `mkurbanpar` to the main program immediately;
- releases temporary output-dimension metadata when an output decomposition is created.

The first global test completed all 13 scalar write calls but encountered the CXI/PIO failure during the consolidated scalar sync. The follow-up implementation retains the cached decompositions while flushing scalar writes in bounded groups of three. Each group now reports explicit start and completion markers, allowing the next global run to identify whether the failure depends on buffered-write accumulation. The Derecho Intel/MPICH executable builds successfully with this diagnostic stabilization.

| Workstream | Community outcome | Status | Completion signal |
|---|---|---|---|
| Opt-in feature interface | Users can select categorical or continuous urban inputs explicitly. | Available | Switch and input paths appear in generated namelists and run logs. |
| Continuous urban fraction | Fine-grid `PCT_URBAN` is transferred directly to the target grid. | Available | Target-grid urban fraction is written through the standard output path. |
| Facet-weighted UCP aggregation | Urban properties are weighted by roof, wall, or road surface area. | Available | Scalar and layered UCPs use documented weighting formulas. |
| CTSM output compatibility | Continuous inputs produce the established surface-dataset variables and dimensions. | Available | Existing CTSM readers consume the generated variables without a new file format. |
| Scalable input-mesh preparation | Global rectilinear urban grids can be written directly as standard ESMF meshes. | Available for evaluation | The global mesh is generated, passes ESMF validation, and is registered with its matching urban dataset. |
| Portable dataset registration | Community datasets can be selected without personal filesystem paths. | Planned | Dataset entries use shared input-data locations and documented identifiers. |
| Reference sample dataset | Contributors can exercise the workflow with a compact, redistributable fixture. | Planned | Fixture includes urban fraction and representative scalar, albedo, and layered UCPs. |
| Automated science checks | Aggregation behavior is evaluated against deterministic expected values. | Planned | Tests cover urban fraction and each facet-weight family. |
| Resolution matrix | The feature is exercised across city, regional, and global target grids. | Planned | Documented runs cover representative structured and unstructured meshes. |
| Performance scaling | High-resolution datasets are processed efficiently with MPI and reusable regridding resources. | Planned | Timing and memory results are documented across processor counts. |
| Community documentation | Users have a maintained recipe, data contract, and interpretation guide. | In progress | User documentation accompanies the implementation and example data. |
| Upstream readiness | Implementation, tests, data, and documentation are ready for CTSM review. | Planned | Contributor checklist and community acceptance criteria are complete. |

## Development workflow for contributors

### A. Define one user-visible increment

Each development increment should state:

- the user or dataset-developer need;
- the affected input variables or parameter family;
- the expected target-grid behavior;
- the test resolution and reference data;
- the acceptance measure visible in the output surface dataset.

Prefer increments that can be evaluated independently, such as one new input contract check, one aggregation family, or one performance improvement.

### B. Update the implementation and interface together

Changes to continuous inputs should keep these layers synchronized:

1. dataset registration and namelist generation;
2. input declarations and MPI distribution;
3. urban-fraction or UCP processing;
4. output interpretation;
5. user documentation and tests.

### C. Use a representative validation ladder

Move each increment through increasingly realistic cases:

1. **Unit-scale fixture** — a few source and target cells with hand-computed values.
2. **Single-city case** — spatial patterns are easy to inspect visually and statistically.
3. **Regional case** — mixed urban and non-urban areas exercise masks and coverage.
4. **Global case** — parallel performance and production-scale data handling are measured.
5. **CESM integration case** — the generated surface dataset is consumed by the intended CTSM configuration.

### D. Record community-relevant results

For each milestone, record:

- input dataset version and provenance;
- input mesh and target mesh identifiers;
- source and target resolutions;
- processor count and runtime;
- urban-fraction conservation metric;
- summary statistics for each UCP family;
- output filename and reproducible command;
- associated branch, commit, issue, or pull request.

### E. Keep both workflows covered

Every contribution should exercise:

- continuous mode for the new behavior;
- categorical mode for compatibility;
- namelist generation for both feature settings;
- the standard CTSM output schema.

## Community acceptance criteria

The feature is ready for broad CESM use when:

- a versioned community urban dataset and matching ESMF mesh are available;
- the NetCDF variable, dimension, unit, mask, and missing-value conventions are documented;
- namelists can select continuous inputs through portable configuration;
- urban fraction meets a documented conservation tolerance;
- each facet-weight family matches deterministic reference calculations;
- scalar, albedo, and 10-level thermal outputs have documented interpretation;
- results are reproducible across supported MPI layouts;
- runtime and memory guidance is available for city, regional, and global use;
- categorical and continuous workflows are covered by automated tests;
- user and contributor documentation is included with the CTSM contribution.

## How to maintain this tracker

Update this document whenever a user-visible capability changes.

- Change workstream status only when its completion signal is met.
- Add links or identifiers for the implementing commit, issue, and test evidence.
- Describe behavior in terms of inputs, transformations, and outputs.
- Keep dataset-specific science decisions alongside the relevant data version.
- Keep detailed implementation notes in `project_features.md`; keep this document focused on the CESM user and contributor experience.

## Related documentation

- `project_features.md` — implementation inventory, source-level behavior, and internal development notes.
- CTSM `tools/mksurfdata_esmf/README.md` — standard build and execution workflow.
- `gen_mksurfdata_namelist --help` — command-line options for generating a run namelist.
