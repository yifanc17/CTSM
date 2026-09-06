Continuous urban input lets CTSM users generate surface datasets directly from gridded urban percentage and canopy properties.
The 0.05° Mesh-based baseline completed successfully; the global 1 km SCRIP Grid extension remains under development.

## Feature and input contract

The categorical urban workflow remains the default.
Continuous mode preserves standard CTSM variable names and output dimensions.

| Capability | User-visible behavior | Development |
|---|---|---|
| Urban extent | Read spatial `PCT_URBAN` and `LANDMASK`; aggregate percentage to the requested model grid | DEV01 |
| Urban properties | Aggregate morphology, radiative and thermal fields with facet weights | DEV02 |
| Source geometry | Load a structured SCRIP Grid; retain an ESMF Mesh destination | DEV03 |
| Shared processing | Reuse the urban Grid, common weighting data and denominator aggregates | DEV04 |
| Large inputs | Read uncompressed CDF5; stream thermal properties one level at a time | DEV05 |
| Output handling | Separate serial CDF5 output from parallel input; retain write staging and progress reporting | DEV06 |

The IDs identify major responsibilities, not individual changes or release numbers.

### Required data

| Group | Variables | File dimensions |
|---|---|---|
| Extent | `LANDMASK`, `PCT_URBAN` | `(lat,lon)` |
| Shared morphology | `CANYON_HWR`, `WTLUNIT_ROOF`, `WTROAD_PERV` | `(lat,lon)` |
| Remaining scalar inputs | `EM_IMPROAD`, `EM_PERROAD`, `EM_ROOF`, `EM_WALL`, `HT_ROOF` | `(lat,lon)` |
| Building and road scalars | `THICK_ROOF`, `THICK_WALL`, `T_BUILDING_MIN`, `NLEV_IMPROAD` | `(lat,lon)` |
| Albedo | `ALB_IMPROAD`, `ALB_PERROAD`, `ALB_ROOF`, `ALB_WALL` | `(lat,lon)` |
| Thermal properties | `TK_ROOF`, `TK_WALL`, `CV_ROOF`, `CV_WALL`, `CV_IMPROAD`, `TK_IMPROAD` | `(nlevurb,lat,lon)` |
| Coordinates | `lon`, `lat` matching the SCRIP cell ordering | One-dimensional |

These shapes use `ncdump` order; Fortran/PIO sees reversed dimension order.
The current configuration uses ten thermal levels and static input fields.
The `dev05/thermal-level-streaming` branch reads each thermal level separately using the existing input file layout.
It reuses the conservative route and aggregated facet weights; output dimensions and weighting formulas remain unchanged.
More regrid applications reduce simultaneous source storage; full-scale runtime and memory measurements remain pending.
The cached 2-D reader requires common variable types; the current dataset supplies float32 spatial fields.
The current production opener selects PnetCDF for uncompressed CDF5 urban input.
The isolated `dev06/output-backend` branch selects serial NetCDF for continuous surface and transient output.
Both output files retain CDF5 format; categorical output keeps its existing backend.

The tool derives `WIND_HGT_CANYON = 0.5 * HT_ROOF` after aggregation.
Users do not need to provide that variable for the current workflow.
Dataset preparation must supply valid values wherever their associated urban facets contribute.
The thermal-pipeline branch zeros inactive urban and zero-facet contributions before aggregation.
It requires finite common morphology on urban cells and finite UCP values on contributing facets.

### Geometry and output interpretation

Provide a matching structured SCRIP file with cell centers and corners.
Its coordinates describe the source cells; the urban data file supplies their properties.
The historical `mksrf_furban_cont_ucp_mesh` option now accepts the SCRIP path in the current Grid implementation.

The September 2025 release instead expects an ESMF source Mesh.
Use geometry appropriate to the selected code version.
The direct mesh generator remains available for historical workflows; the current continuous Grid path does not require it.

| Output | Interpretation |
|---|---|
| Urban percentage | Continuous total urban cover assigned to density class 3 |
| Scalar UCPs | One spatial aggregate replicated across three density classes |
| Albedo | One input value replicated across radiation bands and direct/diffuse categories |
| Thermal UCPs | Layer-specific aggregates replicated across density classes |
| Wind height | Half the aggregated roof height |
| Region IDs | Continuous mode skips categorical region detection and region-ID writing |

The region variable remains in the output schema; its long-term continuous-mode convention awaits validation.
Facet aggregation uses `regrid(value × weight) / regrid(weight)`.
The engineering tracker records the implemented formulas and scientific questions requiring validation.

## User workflow

### Configure the current Grid implementation

```fortran
use_continuous_ucp = .true.
mksrf_furban_cont_ucp = '/path/to/urban_input_uncompressed_cdf5.nc'
mksrf_furban_cont_ucp_mesh = '/path/to/urban_source_SCRIP.nc'
```

Select the destination through the standard `mksrf_fgrid_mesh` configuration.
The tool constructs the mapping for that destination at runtime.
It does not require a fixed mapping to 0.9° × 1.25°.

The existing namelist generator exposes the continuous switch:

```bash
./gen_mksurfdata_namelist --res <resolution> --start-year <year> --end-year <year> --use-continuous-ucp
```

Inspect the generated namelist before running.
The current XML defaults contain project-specific Derecho paths; replace them for other datasets or systems.

### Build and run

Use the existing site build environment and tool workflow described in
[`tools/mksurfdata_esmf/README.md`](../tools/mksurfdata_esmf/README.md).
Changing the source geometry does not require a separate production executable.

| Step | User action |
|---|---|
| Prepare | Match urban data dimensions, coordinate ordering and SCRIP geometry |
| Configure | Set continuous inputs, destination mesh, year and output filename |
| Build | Build the selected source version with matching ESMF, PIO and NetCDF libraries |
| Run | Use a site-appropriate MPI layout and preserve configuration alongside run logs |
| Evaluate | Check completion, output readability and urban-variable values |

Earlier full-scale component tests used ESMF 8.8.1, PIO 2.6.6 and 64 MPI ranks across eight Derecho nodes.
Those results describe a tested configuration, not a universal resource recommendation.
The output-backend experiment builds separately at `tools/mksurfdata_esmf/tool_bld/mksurfdata` inside its worktree.
Output round trips passed on 64 ranks, including a live global Grid and synthetic source buffers.
Thermal streaming passed small read/regrid comparisons on four MPI ranks with both input backends.
The `dev05/thermal-pipeline-test` branch adds real-input thermal regridding, CDF5 readback and memory checkpoints.
Its small end-to-end fixture passed; global thermal and full-production validation remain pending.

### Evaluate the resulting dataset

| Check | Acceptance target |
|---|---|
| Completion | Model completion message, closed output and successful readback |
| Percentage | Physical bounds and appropriate area-conservation checks |
| Parameters | Valid values where urban cover exists; deterministic facet-weight tests |
| Dimensions | Expected density classes, radiation fields and ten thermal levels |
| Derived values | `WIND_HGT_CANYON = 0.5 * HT_ROOF` |
| Integration | Intended CTSM configuration accepts and uses the dataset |

## Development status and contributor workflow

### Demonstrated baseline and current extension

| Milestone | Evidence |
|---|---|
| September 2025 continuous baseline | 0.05° source to 0.9° × 1.25° surfdata; percentage and all 23 UCP inputs completed |
| Preserved release | Local tag `contucp-2025-09-release` identifies commit `776b29182` |
| Global 1 km geometry | SCRIP Grid loading and conservative Grid-to-Mesh component tests passed |
| Real global urban percentage | Full destination coverage; relative conservation error approximately 5.09e-16 |
| Global 1 km production | End-to-end validation remains in progress |
| Broader resolution support | Runtime destination selection exists; additional resolutions require validation |

The baseline log and NetCDF output remain in the original checkout's `tools/mksurfdata_esmf/`, with the `c250915` suffix.
Their actual creation date is September 25, 2025.
The run metadata does not establish an exact source-to-commit match.

### Contributor workflow

| Stage | Deliverable |
|---|---|
| Scope | Choose DEV01–06 ownership and define the expected behavior |
| Implement | Preserve categorical compatibility and add concise responsibility markers |
| Verify | Exercise small expected-value cases and affected I/O or resource lifecycles |
| Scale | Measure full-resolution behavior after smaller checks pass |
| Record | Update implementation history, evidence and current user-facing behavior |

Use [dev_tracker.md](dev_tracker.md) for source locations, historical revisions and experiment results.
Keep this guide focused on the feature, input contract and user workflow.
The [archived guide](archive/2026-09-04_project_features.md) preserves the previous Mesh-oriented instructions.
