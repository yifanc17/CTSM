The September 2025 Mesh-based implementation successfully generated 0.9° × 1.25° surfdata from 0.05° continuous urban input.
The later global 1 km Grid implementation remains under validation; DEV01–06 identify functional responsibilities across both generations.

## Development registry

Reviewed 2026-09-05; labels identify responsibilities, not individual patches or exact implementation dates.
Source paths below are relative to `tools/mksurfdata_esmf/`, unless explicitly stated.

| ID | Responsibility | Origin | Current entry points |
|---|---|---|---|
| DEV01 | Continuous urban fraction and activation | September 2025 | `mkinputMod`; `mkurbanInit`; `mkurban`; XML registration; namelist generator |
| DEV02 | Continuous UCP aggregation and output semantics | September 2025; later derived-field changes | `mkurbanpar`; `ucp_facet`; scalar, radiative, thermal output branches |
| DEV03 | Global high-resolution source geometry and reading | August 2026 | Mesh helpers; Grid readers in `mkpioMod`; Grid-to-Mesh overloads in `mkesmfMod` |
| DEV04 | Shared urban resources and cached aggregation | August 2026 | Shared Grid; UCP setup/cleanup; denominator cache; cached source decomposition |
| DEV05 | Input throughput and bounded batching | August–September 2026 | CDF5/PnetCDF selection; scalar/radiative batches; streamed thermal levels |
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
Thermal input adds a fixed `nlevurb` dimension; streamed reads use spatial-only decomposition indices.
The retained all-level reader uses `PIO_OFFSET_KIND` for its 3-D decomposition.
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
| Thermal streaming | One variable, one level per read/regrid; reuse its spatial decomposition across levels |

Current call counts exclude route construction:

| Operation | Regrid applications |
|---|---:|
| Urban percentage | 1 |
| Cached UCP denominators | 5 |
| Active scalar UCPs | 12 |
| Radiative batch | 1 |
| Thermal variables | 60, with six variables and ten levels |
| UCP subtotal | 78 |
| Percentage plus UCP total | 79 |

These counts do not establish a successful full 1 km run.
Previously, thermal processing used six all-level calls and ten-level source arrays; the combined total was 25 calls.
Level streaming reduces simultaneous source storage, not mathematical work or guaranteed runtime.
Persistent regridding fields remain proposed work; this branch retains the existing scalar regridding helper.

### DEV05 thermal-level streaming — 2026-09-05

| Item | Implementation |
|---|---|
| Branch | `dev05/thermal-level-streaming`, based on `e755dc236`; no merge |
| Worktree | `/glade/work/yifanc17/code/CTSM_mksurfdata_dev_thermal_levels` |
| Reader | Optional `level` in `mkpio_get_rawdata_grid_cached`; retain default scalar behavior |
| Decomposition | Optional `level` in `mkpio_iodesc_rawdata_grid`; map only `lon,lat` |
| Contract | Fixed `nlevurb`, matching level count, spatial shape, dimension names, type and in-range level |
| PIO selection | PIO 2.6.6 `setframe` selects a fixed trailing Fortran dimension with a lower-rank decomposition |
| Frame lifetime | Restore non-record state after each framed read, including returned read errors |
| Aggregation | Read into one real8 source vector; apply existing mask/facet formulas in place |
| Regridding | Reuse the existing scalar Grid-to-Mesh overload, route and destination denominators |
| Destination | Fill each level and density class in the existing small output array |
| Cleanup | Free the source decomposition and source/destination vectors before returning to the thermal writer |
| Unchanged | Scalar/radiative processing, output backend, output writes, scientific formulas and categorical branches |

The thermal helper no longer allocates source arrays proportional to `nlevurb`.
Its main source vector replaces two ten-level real8 arrays; float32 conversion needs one additional single-level real4 buffer.
Each scalar ESMF application also allocates its existing single-level source Field.
PIO decomposition/rearrangement now describes one spatial field, rather than ten levels.
These bounds exclude the shared Grid, routes, common fields and library overhead; full-scale peak memory remains unmeasured.
The decomposition spans all levels of one variable, then gets freed before output; different variables can use different types.

| Verification | Result |
|---|---|
| Baseline production build | Passed before edits |
| Test-first check | Baseline rejected the new optional `level` arguments |
| Production rebuild | Passed with the existing Derecho ESMF 8.8.1 / PIO 2.6.6 stack |
| Fixed-level reads | Float32/float64, all ten levels in reverse order, PnetCDF and serial NetCDF passed |
| Input guards | Invalid levels, wrong rank/name/count, spatial mismatch and cached-type mismatch rejected |
| Reader lifecycle | Cached scalar reads and all-level reads after framed reads passed |
| Regrid comparison | Streamed and all-level weighted outputs agree within `1e-10` on the small fixture |
| Output regression | Existing scalar/integer/radiative/thermal backend round trips passed for both backends |
| Distributed regression | PBS `7331464`: four ranks, one PIO task; both backends passed; exit 0 |
| Full 1 km production | Pending; these component tests do not establish end-to-end success |

The regression links production PIO and regridding helpers; it does not invoke the internal `mkurbanpar` aggregator directly.
It exercises three synthetic weight fields, zero-weight cells, a coarser destination, and reused conservative routes.
The [thermal log](/glade/derecho/scratch/yifanc17/tmp/dev05_final.wRoB5B/thermal.log) records the final singleton comparison.
The [output log](/glade/derecho/scratch/yifanc17/tmp/dev05_final.wRoB5B/output.log) records the final backend regression.
The [four-rank thermal log](/glade/work/yifanc17/code/CTSM_mksurfdata_dev_thermal_levels/tools/mksurfdata_esmf/grid_loading_test/test_PIOThermalLevels.o7331464) records the subsequent distributed pass.
Independent review found no production blocker; corrected an unsupported-type path to reject input before changing frame state.

Run from this worktree's `tools/mksurfdata_esmf/`:

```bash
source tool_bld/.env_mach_specific.sh
export TMPDIR=/glade/derecho/scratch/yifanc17/tmp/
cmake --build tool_bld -j 4
make -C grid_loading_test -f Makefile.ESMFGridTest test_PIOThermalLevels
cd grid_loading_test
qsub test_PIOThermalLevels.sh
```

The launcher requests four MPI ranks and one PIO task; each submission preserves fixtures in private scratch.
The new executable is `tool_bld/mksurfdata`; existing production launchers still need deliberate selection of this worktree.

### DEV05/DEV06 real thermal pipeline test — 2026-09-05

| Item | Implementation |
|---|---|
| Branch | `dev05/thermal-pipeline-test`, based on `8548af3ad`; no merge |
| Worktree | `/glade/work/yifanc17/code/CTSM_mksurfdata_dev_thermal_pipeline` |
| Scope | Standalone test, fixture and launcher; production source unchanged |
| Driver | `grid_loading_test/test_PIOThermalPipeline.F90`, linked against production PIO and regridding helpers |
| Input | Real uncompressed CDF5 thermal fields, matching SCRIP Grid and destination ESMF Mesh |
| Aggregation | Six variables × ten streamed levels; existing roof, wall and impervious-road weights |
| Regrid applications | Three cached denominators plus sixty level numerators: 63 total |
| Output | Serial NetCDF backend, CDF5; Fortran dimensions `(lon,lat,numurbl,nlevurb)` |
| Write lifecycle | Free source descriptor/vector before each variable write; use production output decomposition |
| Readback | Sync, close, independently verify CDF5 format, reopen and compare every output value exactly |
| Retained context | One Grid, route and five common source arrays remain live through close/readback |
| Guards | Coordinate alignment, finite/range checks, destination coverage, existing-output protection |
| Memory | Stage timings, rank RSS/high-water RSS, total rank RSS and maximum node-summed RSS |

The driver mirrors thermal aggregation; it does not call the private `mkurbanpar` helper directly.
It omits percentage, scalar, radiative and topography processing, including their previous allocation history.
It diagnoses invalid input without repairing values or changing production masking semantics.
Process RSS sums can double-count shared pages; sampled node totals do not establish the scheduler's exact peak memory.

| Verification | Result |
|---|---|
| Build | Native production build and all three PIO test targets passed |
| Small pipeline | All six variables, ten levels and three density classes passed write/readback |
| Independent oracle | Identity-grid expected values passed; altered values and unwritten fill values failed |
| Failure handling | Existing output remained unchanged; nonfinite thermal input stopped before regridding |
| Regressions | Thermal-level comparisons and output-backend round trips passed for both backends |
| Review correction | Disabled automatic masking in the Python oracle; reproduced and rejected its previous false pass |
| Global execution | PBS `7331629` stopped at nonfinite `WTLUNIT_ROOF`; thermal regridding/output remain untested |

The [final smoke log](/glade/derecho/scratch/yifanc17/tmp/thermal_pipeline_final.T0Znle/smoke.log) records the complete small pipeline and independent oracle.
Its [memory log](/glade/derecho/scratch/yifanc17/tmp/thermal_pipeline_local.EN4tC5/thermal_memory.log) records stage checkpoints.
The earlier thermal-level test supplies coarsened-grid weighting comparisons; this identity fixture emphasizes layout and output lifecycle.

```bash
cd /glade/work/yifanc17/code/CTSM_mksurfdata_dev_thermal_pipeline/tools/mksurfdata_esmf/grid_loading_test
qsub test_PIOThermalPipeline_USurf_1km.sh
```

The original launcher requested eight nodes, eight MPI ranks/node, 200 GB/node and twelve hours on Derecho `main`.
The user selected `develop` and six hours for job `7331629`.
Each run preserves `thermal_pipeline.nc`, `thermal_memory.log` and PET logs in a new private scratch directory.
The output contains thermal diagnostics, not a complete surfdata dataset.
For an optional four-rank smoke run of this new driver:

```bash
qsub -v THERMAL_TEST_SMALL=1 -q develop \
  -l select=1:ncpus=4:mpiprocs=4:mem=8GB \
  -l walltime=00:15:00 test_PIOThermalPipeline_USurf_1km.sh
```

### DEV05 missing-value fixture — 2026-09-05

Extended the existing `thermal_pipeline_fixture.py`; no new worktree, production changes, rebuild or PBS submission.
Select cases with `THERMAL_FIXTURE_CASE`; omitted selection retains the finite baseline.

| Case | Input distinction | Verified current result | Required behavior after masking repair |
|---|---|---|---|
| `finite` | Original finite fields | Exact readback and independent oracle passed | Pass |
| `inactive_nan` | Nonurban land and ocean contain NaN morphology and all thermal profiles | Reproduced `WTLUNIT_ROOF` failure; exit 1 | Zero inactive outputs; retain active profiles |
| `active_roof_nan` | Urban cell has NaN roof fraction | Rejected `WTLUNIT_ROOF`; exit 1 | Reject |
| `active_thermal_nan` | Contributing roof has NaN `TK_ROOF`, level 5 | Rejected level 5; exit 1 | Reject |

The inactive case uses zero-based cell `(lat=1,lon=0)` with `LANDMASK=1` and `PCT_URBAN=0`.
Its independent output oracle requires zero there across all variables, levels and density classes.
Negative cases use urban cell `(lat=1,lon=1)`; output verification must never accept these cases.
The fixture records its case inside the input file for independent output checking.
The [inactive-case log](/glade/derecho/scratch/yifanc17/tmp/thermal_nan_fixture.uH6GSw/inactive_nan/driver.log) reproduces the real-input failure locally.
Sibling directories preserve the finite and active-invalid test logs.
This fixture initially failed for inactive NaNs; the September 6 masking repair below resolves that case.

```bash
cd /glade/work/yifanc17/code/CTSM_mksurfdata_dev_thermal_pipeline/tools/mksurfdata_esmf/grid_loading_test
THERMAL_TEST_SMALL=1 THERMAL_FIXTURE_CASE=inactive_nan bash test_PIOThermalPipeline_USurf_1km.sh
```

Run this singleton command outside PBS; it directly executes the test without `mpibind`.
The site wrapper can obscure executable failure status; this fixture change does not repair that launcher limitation.

### DEV02 inactive urban/facet masking — 2026-09-06

Implemented in the existing thermal-pipeline worktree; original checkout, other worktrees and user launcher settings remain unchanged.
Edits retain `[YC DEV02]` responsibility brackets; no production I/O, regridding formulas or batch-size changes.

| Component | Change |
|---|---|
| `mkutilsMod:mask_continuous_field` | Zero inactive cells before checking finite values; report nonfinite contributing values |
| Common fields | Validate land mask; mask percentage outside land; mask morphology where urban percentage is zero |
| Scalar/radiative inputs | Mask using the existing variable's facet before numerator multiplication |
| Thermal inputs | Apply identical facet masking to each streamed level |
| Retained all-level helper | Apply the same masking to both spatial and layered input |
| Validation failure | Abort production UCP processing before rank-local failure can enter collective PIO cleanup |
| Standalone pipeline | Call the production masking helper; retain independent expected-output checks |

Common roof/road fractions and canyon ratio must remain finite on urban cells because they define shared weights and outputs.
Individual UCP values may remain missing where their corresponding facet contributes zero weight.
The fix checks NaN/Inf; it does not add recognition of finite missing-value sentinels or new physical-range validation.
Mask expressions require temporary local logical vectors; no new persistent source arrays or multilevel buffers are introduced.
Categorical branches remain unchanged; these component tests do not establish full-production or categorical runtime success.

| Verification | Result |
|---|---|
| Production and three test builds | Passed with the existing Derecho toolchain |
| `finite` | Exact CDF5 readback and independent oracle passed |
| `inactive_nan` | Previously failed; now passes with zero inactive outputs |
| `zero_facet_nan` | Roof, wall and impervious-road zero-facet profiles passed |
| `active_roof_nan` | Rejected missing roof fraction; nonzero executable exit |
| `active_thermal_nan` | Rejected missing `TK_ROOF` at level 5; nonzero executable exit |
| Existing PIO regressions | Thermal-level and output-backend tests passed |
| Full-scale validation | Not rerun or submitted during this change |

The [fixed inactive-case log](/glade/derecho/scratch/yifanc17/tmp/thermal_mask_fix.rSvB6s/inactive_nan/driver.log) records successful thermal write/readback.
Review identified and corrected a potential mismatched-collective cleanup path after a rank-local thermal validation failure.
Sibling case directories preserve the other fixture and regression logs.
The existing small-run command above now succeeds; no executable rebuild is needed before rerunning it.
The [launcher verification log](/glade/derecho/scratch/yifanc17/tmp/mask_launcher.ndGrDR.log) confirms that exact command passes after rebuilding.
The rebuilt production executable is `tools/mksurfdata_esmf/tool_bld/mksurfdata` inside this worktree only.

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
The isolated output-backend experiment now selects serial NetCDF for continuous-mode CDF5 output.
Inputs retain their existing backends; categorical output retains the configured default.

### DEV06 output-backend experiment — 2026-09-04

| Item | Implementation |
|---|---|
| Branch | `dev06/output-backend`; no merge into the original checkout |
| Worktree | `/glade/work/yifanc17/code/CTSM_mksurfdata_dev_output_backend` |
| Baseline | `c77239382`, tagged `dev06-pre-output-backend`; preserves pre-experiment source, Docs and test sources |
| Original checkout | Remains on `mksurfdata_esmf_cont_ucps` at `776b29182`, with its uncommitted development intact |
| Opener | `mkpio_wopen(..., rc, iotype)`; required status, optional backend override |
| Selection | Continuous surface/transient output uses `PIO_IOTYPE_NETCDF`; other modes retain `pio_iotype` |
| File format | Existing `PIO_64BIT_DATA` retains CDF5 |
| Errors | Reject unavailable backends; check returned create/open status before reporting success |
| Unchanged | Input libraries, PIO system/rearranger, Grid/routes, formulas, batch sizes and flush cadence |

The native Derecho build uses the existing Intel/Cray-MPICH, ESMF 8.8.1 and PIO 2.6.6 environment.
The isolated CMake build creates `tools/mksurfdata_esmf/tool_bld/mksurfdata`; it does not replace the original executable.
The worktree does not copy external submodules, large datasets, old executables or run logs.

| Verification | Result |
|---|---|
| Preserved baseline build | Passed before implementation |
| Test-first interface check | Failed against the baseline because the backend/status arguments did not exist |
| Modified production build | Passed |
| Singleton round trip | Both backends passed scalar, integer, radiative and ten-level thermal value checks |
| Lifecycle | Shared-decomposition three-scalar flush, subsequent thermal write, close/reopen and independent CDF5 inquiry passed |
| Failure returns | Unavailable backend and missing-parent create failures returned errors without creating output |
| Multi-rank/full-context tests | Prepared; PBS validation pending |
| Full surfdata/transient/categorical regression | Pending |

The test links the production `mkpioMod` object; it does not duplicate the output-opening implementation.
Initial test development exposed mismatched buffer/decomposition types; corrected tests match production double-precision output.
Passing these small tests does not establish the cause of earlier production failures.
PIO's Fortran sync/close wrappers expose no status argument; the test verifies their effect through readback.
The negative test temporarily selects `PIO_BCAST_ERROR` to verify returned-status handling.
Production retains `PIO_INTERNAL_ERROR`; library failures can abort before the helper returns.
A two-rank launch outside PBS stopped with `No host list provided`; it did not execute the test.
The [singleton verification log](/glade/derecho/scratch/yifanc17/tmp/dev06_output_final.fRXsz7/regression.log) records both backend passes.

Run commands from this worktree's `tools/mksurfdata_esmf/`:

```bash
source tool_bld/.env_mach_specific.sh
export TMPDIR=/glade/derecho/scratch/yifanc17/tmp/
cmake --build tool_bld -j 4
make -C grid_loading_test -f Makefile.ESMFGridTest test_PIOOutputBackend
cd grid_loading_test
qsub test_PIOOutputBackend.sh
```

After the small PBS test passes, test serial output with the global Grid and conservative route live:

```bash
qsub -v PIO_TEST_LARGE_CONTEXT=1,PIO_TEST_BACKEND=netcdf,PIO_TEST_STRIDE=8 \
  -l select=8:ncpus=8:mpiprocs=8:mem=200GB -l walltime=02:00:00 test_PIOOutputBackend.sh
```

This lifecycle test retains five synthetic source buffers; it does not reproduce the complete production memory footprint.
It does not read real urban input or perform the full UCP pipeline.
Use `PIO_TEST_BACKEND=pnetcdf` for a separate comparison; `both` runs PnetCDF first, then serial NetCDF.
Each submission creates a fresh private scratch directory and preserves launcher failure status.
Merge requires user approval after the relevant PBS and production checks pass.

### DEV06 test synchronization — 2026-09-05

| Item | Evidence or change |
|---|---|
| Branch | `dev06/output-check-race`, based on `d1d7a559e`; no merge |
| Worktree | `/glade/work/yifanc17/code/CTSM_mksurfdata_dev_output_check` |
| Small PBS `7324712` | Four ranks, one I/O task; both backends passed in 2.525 seconds |
| Global PBS `7329766` | All 64 PETs reached the live Grid/route/buffer stage; file-existence guard aborted |
| Cause | Independent rank-local inquiries raced with root's output creation |
| Fix | Root inquires once; broadcasts the logical result; every rank checks the same snapshot |
| Scope | Standalone test and its launcher only; production source unchanged |
| Build/local validation | Rebuilt; singleton round trips passed for both backends |
| Small PBS retry | `7329961.desched1`; 64 ranks, eight I/O tasks; both backends passed in 7.600 seconds; exit 0 |
| Global retry | `7329968.desched1`; serial backend, global Grid, 64 ranks, eight I/O tasks; passed in 10m53.396s |

The new launcher preserves the user's PBS email settings and selects this worktree's test executable.
The existence guard still rejects genuinely pre-existing output; no files need deletion.
Historical `7324712` and `7329766` logs remain in the output-backend worktree.
The [64-rank retry log](../tools/mksurfdata_esmf/grid_loading_test/test_PIOOutputCheck64.o7329961) confirms flush and exact readback.
The global retry passed shared-decomposition flushing, CDF5 close/reopen and exact readback with the large synthetic context live.
Its [log](/glade/work/yifanc17/code/CTSM_mksurfdata_dev_output_check/tools/mksurfdata_esmf/grid_loading_test/test_PIOOutputCheck1km.o7329968) records completion.
This confirms the output component, not a full real-input surfdata run.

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
| [Baseline model log](/glade/work/yifanc17/code/CTSM_mksurfdata_dev/tools/mksurfdata_esmf/surfdata_0.9x1.25_hist_2015_78pfts_c250915.log) | Percentage completion, 23 UCP completions, output creation and final program completion |
| [Baseline NetCDF](/glade/work/yifanc17/code/CTSM_mksurfdata_dev/tools/mksurfdata_esmf/surfdata_0.9x1.25_hist_2015_78pfts_c250915.nc) | 1,932,283,336 bytes; readable header; matching urban-input provenance |
| [Baseline namelist](/glade/work/yifanc17/code/CTSM_mksurfdata_dev/tools/mksurfdata_esmf/surfdata_0.9x1.25_hist_2015_78pfts_c250915.namelist) | Companion configuration; duplicate continuous paths mean the model log is the execution authority |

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

Historical job logs remain in the original CODE_DIR or its `grid_loading_test/` folder, outside this isolated worktree.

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
| Output lifecycle | Large synthetic context passed; validate full real-input production |
| Memory | Thermal level streaming implemented; measure distributed/full-resolution peak and runtime |
| Missing values | Inactive NaN masking implemented; validate full-scale data and finite missing-value sentinels |
| Facet semantics | Reconcile pervious-road weighting with CTSM's road-relative fraction definition |
| Integer semantics | Define valid `NLEV_IMPROAD` aggregation and corresponding thermal profiles |
| Coordinate contract | Validate source coordinate ordering, not only dimension sizes |
| Output contract | Decide continuous region-ID behavior and test density/radiation compatibility |
| Execution | Preserve launcher exit status and separate logs/configuration for each run |
| Generality | Test another destination resolution, MPI layout and categorical workflow |

The six IDs describe implemented development responsibilities.
Proposed repairs require separate implementation and validation records before their status changes.
