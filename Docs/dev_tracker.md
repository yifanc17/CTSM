The September 2025 Mesh-based implementation successfully generated 0.9° × 1.25° surfdata from 0.05° continuous urban input.
The later global 1 km Grid implementation remains under validation; DEV01–06 identify functional responsibilities across both generations.

## Development registry

Reviewed 2026-09-04; labels identify responsibilities, not individual patches or exact implementation dates.
Source paths below are relative to `tools/mksurfdata_esmf/`, unless explicitly stated.

| ID | Responsibility | Origin | Current entry points |
|---|---|---|---|
| DEV01 | Continuous urban fraction and activation | September 2025 | `mkinputMod`; `mkurbanInit`; `mkurban`; XML registration; namelist generator |
| DEV02 | Continuous UCP aggregation and output semantics | September 2025; later derived-field changes | `mkurbanpar`; `ucp_facet`; scalar, radiative, thermal output branches |
| DEV03 | Global high-resolution source geometry and reading | August 2026 | Mesh helpers; Grid readers in `mkpioMod`; Grid-to-Mesh overloads in `mkesmfMod` |
| DEV04 | Shared urban resources and cached aggregation | August 2026 | Shared Grid; UCP setup/cleanup; denominator cache; cached source decomposition |
| DEV05 | Input throughput and bounded batching | August 2026 | CDF5/PnetCDF selection; scalar/radiative batches; thermal variable batches |
| DEV06 | PIO output lifecycle and error propagation | August 2026 | Scalar writer/flush; output decompositions; PIO status helper; caller checks |

### DEV01 — Continuous urban fraction and activation

| Component | Current behavior |
|---|---|
| Interface | `use_continuous_ucp` defaults false; continuous data and geometry paths enable the alternative workflow |
| Initialization | Continuous mode sets `numurbl=3`, `nlevurb=10`, `nregions=1` |
| Input selection | `mkinputMod` broadcasts inputs and redirects canonical urban paths |
| Percentage | Read one spatial `PCT_URBAN`; zero values where `LANDMASK<=0`; conservatively map with DSTAREA normalization |
| Density classes | Assign total urban cover to class 3, then use existing class normalization |
| Regions | Skip categorical region detection and continuous-mode `URBAN_REGION_ID` writing |
| Compatibility | Retain categorical behavior when the switch is false |

The September 25 release added single-field percentage handling and categorical-region bypass.
DEV03 later supplied Grid-based reading/regridding; DEV01 still owns percentage semantics.
The output schema still defines `URBAN_REGION_ID`; skipping its write does not remove that variable.

The CLI implementation lives outside CODE_DIR:
[`python/ctsm/toolchain/gen_mksurfdata_namelist.py`](../python/ctsm/toolchain/gen_mksurfdata_namelist.py).
Its DEV01 comments identify the existing interface coupling.

### DEV02 — Continuous UCP aggregation and output semantics

The initial implementation replaced categorical lookups with spatial aggregation.
The September 25 release extended the implementation to scalar, radiative, and layered thermal inputs.

```text
UCP_target = regrid(UCP_source × facet_weight) / regrid(facet_weight)
```

Current formulas below describe existing behavior, not newly validated scientific choices.

| Facet | Current source weight |
|---|---|
| Fraction | `PCT_URBAN` |
| Roof | `PCT_URBAN * WTLUNIT_ROOF` |
| Impervious road | `PCT_URBAN * (1-WTLUNIT_ROOF) * (1-WTROAD_PERV)` |
| Pervious road | `PCT_URBAN * WTROAD_PERV` |
| Wall | `PCT_URBAN * 2*CANYON_HWR * (1-WTLUNIT_ROOF)` |

| Output family | Current treatment |
|---|---|
| Scalars | 13 outputs; replicate each spatial aggregate across three density classes |
| Albedos | Four spatial inputs; replicate across radiation bands and direct/diffuse outputs |
| Thermal | Six inputs with ten levels; aggregate each level, replicate across density classes |
| Wind height | Derive `WIND_HGT_CANYON = 0.5 * HT_ROOF` after height aggregation |
| Road layers | Convert aggregated `NLEV_IMPROAD` to integer by truncation |
| Zero denominator | Write zero where the aggregated facet weight is zero |

The wind-height derivation is a later revision, not a September 2025 release claim.
`read_agg_continuous_ucps` remains in the source without active callers.
Current execution uses `read_agg_continuous_ucps_2d_batch` and `read_agg_continuous_ucps_levurb_one`.
The retained helper documents an earlier implementation; this annotation cleanup does not remove it.

### DEV03 — Global high-resolution source geometry and reading

| Revision | Purpose | Status |
|---|---|---|
| SCRIP-to-Mesh conversion | Preserve original `ESMF_MeshCreate` workflow | Historical approach |
| Direct chunked mesh generator | Avoid global corner deduplication and large writer allocations | Preserved preparation utility |
| Exhaustive mesh validator | Check coordinates, topology, masks and reader-index boundaries | Preserved diagnostic utility |
| SCRIP Grid loading | Bypass global ESMFMESH connectivity-reader limits | Current continuous source path |
| Grid-aware PIO | Map ESMF sequence indices to spatial and multilevel data | Current input implementation |
| Grid-to-Mesh regridding | Build conservative routes dynamically for the requested output Mesh | Current geometry implementation |

The global source contains 803,042,888 cells and 3,212,171,552 quadrilateral connectivity entries.
The generated mesh passed structural checks, but ESMF 8.8.1 rejected upper partitions with invalid node IDs.
The matching signed-32-bit boundary supports a reader-index limitation; it does not establish a malformed file.

Current source geometry comes from a user-supplied structured SCRIP file.
The historical `mksrf_furban_cont_ucp_mesh` namelist name now carries that SCRIP path.
The destination remains an ESMF Mesh; no fixed-resolution mapping file is required.
Production `ESMFmesh_USurf_1km.nc` is not an input to this continuous Grid path.

Grid readers require static spatial dimensions `lon,lat` in Fortran/PIO order.
Thermal input adds a fixed `nlevurb` dimension; the current 3-D decomposition uses `PIO_OFFSET_KIND`.
The implementation assumes local DE 0 and rejects time-varying Grid inputs.
The route uses explicit zeroed data rather than an ESMF source mask.

### DEV04 — Shared urban resources and cached aggregation

| Resource | Lifetime and reuse |
|---|---|
| Urban Grid | Create during percentage processing; preserve through UCP processing; check matching SCRIP filename |
| UCP route | Construct once for all UCP numerators and denominators |
| Common fields | Read mask, urban percentage, roof fraction, pervious-road fraction and canyon ratio once per UCP phase |
| Wall weight | Derive `lambda_w` once from canyon ratio and roof fraction |
| Denominators | Regrid five facet weights once; retain their small destination arrays |
| Source decomposition | Reuse one validated type/dimension-compatible decomposition throughout 2-D UCP reads |
| Cleanup | Release canyon ratio after scalars; release remaining shared UCP resources after thermal output |

The percentage phase and UCP phase still construct separate normalization-specific routes.
One preserved Grid therefore does not imply one route for the entire urban workflow.
Common fields still undergo separate reads between the percentage and UCP phases.
The main program now invokes continuous UCP processing before urban topography, while the shared Grid remains available.
Continuous transient-land-use behavior remains unverified.

### DEV05 — Input throughput and bounded batching

| Revision | Current interpretation |
|---|---|
| Compressed NetCDF-4 | Earlier standalone/production input; standalone reader uses NETCDF4P |
| Uncompressed CDF5 | Current production urban input; explicit PNETCDF opens |
| Common-field reuse | Avoid ordinary scalar rereads of canyon ratio and roof/road fractions |
| Scalar batching | Earlier wide batches reduced to one active variable per call |
| Wind companion | Process `HT_ROOF` with derived wind output; only height enters the source regrid |
| Radiative batching | Four active spatial albedos in one call |
| Thermal grouping | Earlier multi-variable grouping replaced by one variable carrying all ten levels |

Current call counts exclude route construction:

| Operation | Regrid applications |
|---|---:|
| Urban percentage | 1 |
| Cached UCP denominators | 5 |
| Active scalar UCPs | 12 |
| Radiative batch | 1 |
| Thermal variables | 6 |
| UCP subtotal | 24 |
| Percentage plus UCP total | 25 |

These counts do not establish a successful full 1 km run.
Thermal reading still constructs a full ten-level decomposition and allocates ten-level data arrays.
Level slicing, persistent regridding fields, and output-backend separation remain proposed work.

### DEV06 — PIO output lifecycle and error propagation

| Revision | Current implementation |
|---|---|
| Write staging | Populate contiguous `data_scalar_o` before scalar writes |
| Output decomposition | Reuse scalar real/integer descriptors through the scalar phase |
| Bounded flushing | Sync every three scalar writes; flush remaining writes before freeing descriptors |
| Status propagation | Check PIO inquiries, reads and writes; return failures to the main caller |
| Metadata cleanup | Release temporary output-dimension arrays |
| Instrumentation | Log write/flush start and completion |

The first stabilization run reached all scalar write calls but failed during consolidated synchronization.
The subsequent three-write flush also failed; this does not establish buffered-variable count as the root cause.
PIO status propagation cannot recover from an MPI abort inside a library call.
Existing output still uses PnetCDF; serial NetCDF output is only a proposed controlled test.

## History and validation evidence

### Preserved source versions

| Reference | Date | Meaning |
|---|---|---|
| `cf41209fd` | Upstream baseline | Categorical CTSM `ctsm5.3.073` |
| `c2d1a4513` | 2025-09-23 | Initial continuous-input prototype |
| `776b29182` | 2025-09-25 11:26:45 -06:00 | Expanded continuous-input release |
| `contucp-2025-09-release` | Tag on `776b29182` | Named release snapshot; original commit remains unchanged |
| Current working tree | August 2026 work; September documentation cleanup | DEV03–06 and later DEV01–02 revisions; no individual August commits |

The recovered run began before the September 25 commit.
Its metadata records no exact source hash; the release tag does not certify an identical tested executable.
Notebook checkpoints are historical artifacts excluded from `src/CMakeLists.txt`.
The two urban checkpoints contain baseline-style code, not separate maintained continuous implementations.

### Successful 0.05° baseline

The user relocated these artifacts into CODE_DIR after their recovery from `temp_mksurfdata_dev_output/`.

| Artifact | Evidence |
|---|---|
| [Baseline model log](../tools/mksurfdata_esmf/surfdata_0.9x1.25_hist_2015_78pfts_c250915.log) | Percentage completion, 23 UCP completions, output creation and final program completion |
| [Baseline NetCDF](../tools/mksurfdata_esmf/surfdata_0.9x1.25_hist_2015_78pfts_c250915.nc) | 1,932,283,336 bytes; readable header; matching urban-input provenance |
| [Baseline namelist](../tools/mksurfdata_esmf/surfdata_0.9x1.25_hist_2015_78pfts_c250915.namelist) | Companion configuration; duplicate continuous paths mean the model log is the execution authority |

| Run property | Recorded value |
|---|---|
| Creation metadata | `09-25-25 09:20:29`; filename retains `c250915` |
| Urban data | `Urban_input_dummy_vars_3minx3min_wlandmask.nc` |
| Urban source mesh | `UNSTRUCTgrid_3x3min_nomask_cdf5_c200129.nc` |
| Source resolution | Three arc minutes, equivalent to 0.05° |
| Output | 0.9° × 1.25°; 288 × 192 cells; simulation year 2015 |
| MPI tasks | 32 |

The model log ends with successful surface-file creation and successful `mksurfdata_esmf` completion.
This confirms execution of the continuous baseline, not an independent numerical audit of every UCP.
The later October 2025 failed log does not invalidate this recovered September success.

### Global 1 km experiments

Job logs below reside in CODE_DIR or its `grid_loading_test/` folder.

| Evidence | Observation | DEV |
|---|---|---|
| Mesh validation | All coordinates, masks and 3,212,171,552 connectivity entries passed | 03 |
| `7053542` and saved PET logs | ESMFMESH reader rejected node IDs | 03 |
| `7062237` | SCRIP Grid loaded on 16 ranks; 1m16.794s | 03 |
| `7063311` | Conservative constant-field test passed on 64 ranks; 11m23.088s | 03 |
| `7063629` | Real percentage passed; 55,296 destinations covered; conservation error 5.0856241289071362e-16 | 01,03 |
| `7067329` | Real percentage followed by topography Mesh loading passed | 04 |
| `7139175` | Second Grid lifecycle reached stage 4; rank 0 received SIGKILL | 04 |
| `7141337` | Production exceeded six-hour walltime | 04,05 |
| `7148549`, `7200688`, later jobs | Repeated PIO/PnetCDF/MPI output failures | 05,06 |
| `7215068` | Consolidated scalar synchronization failed | 06 |
| `7215508` | Three-variable scalar flush failed in PnetCDF/MPI-IO | 06 |

The successful real-percentage test used compressed NetCDF-4 and did not write surfdata.
The latest production stack enters MPI file output; it does not establish a SUBSET-rearranger defect.
Older memory estimates and investigative hypotheses remain in the archived notes, not as confirmed root causes.

## Maintenance and remaining validation

### Annotation convention

```fortran
! [YC DEV04 BEGIN] Cache facet denominators
...
! [YC DEV04 END]
```

IDs remain stable across files and later revisions.
One pair can cover a coherent helper or branch; repeated operations do not receive individual IDs.
Nested labels identify genuinely different responsibilities within a larger block.
Existing runtime messages retain their text; this cleanup changes no executable statements.

| Document | Responsibility |
|---|---|
| [dev_tracker.md](dev_tracker.md) | Engineering registry, chronology, source ownership and experiment evidence |
| [project_features.md](project_features.md) | CESM user feature guide and contributor workflow |
| [Archived engineering notes](archive/2026-09-04_dev_tracker.md) | Exact pre-cleanup notes; superseded descriptions and hypotheses |
| [Archived community notes](archive/2026-09-04_project_features.md) | Exact pre-cleanup guide; historical Mesh instructions |

### Open work, not implemented by this cleanup

| Area | Required next evidence or decision |
|---|---|
| Output lifecycle | Write, sync, close and readback while the large urban context remains live |
| Memory | Bounded thermal hyperslabs and measured resource lifetime |
| Missing values | Validate active weights/UCPs; prevent NaN contributions from inactive cells |
| Facet semantics | Reconcile pervious-road weighting with CTSM's road-relative fraction definition |
| Integer semantics | Define valid `NLEV_IMPROAD` aggregation and corresponding thermal profiles |
| Coordinate contract | Validate source coordinate ordering, not only dimension sizes |
| Output contract | Decide continuous region-ID behavior and test density/radiation compatibility |
| Execution | Preserve launcher exit status and separate logs/configuration for each run |
| Generality | Test another destination resolution, MPI layout and categorical workflow |

The six IDs describe implemented development responsibilities.
Proposed repairs require separate implementation and validation records before their status changes.
