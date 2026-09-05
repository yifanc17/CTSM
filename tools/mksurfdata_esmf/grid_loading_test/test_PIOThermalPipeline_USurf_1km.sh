#!/bin/bash
# [YC DEV05 BEGIN] Full-resolution thermal lifecycle; optional tiny smoke fixture
#PBS -A UIUC0043
#PBS -N test_PIOThermalPipeline
#PBS -q main
#PBS -l select=8:ncpus=8:mpiprocs=8:mem=200GB
#PBS -l walltime=12:00:00
#PBS -j oe
#PBS -m abe
#PBS -M yifanc17@illinois.edu

set -euo pipefail
CODE_DIR="/glade/work/yifanc17/code/CTSM_mksurfdata_dev_thermal_pipeline/tools/mksurfdata_esmf"
TEST_DIR="${CODE_DIR}/grid_loading_test"
TEST_EXE="${TEST_DIR}/test_PIOThermalPipeline"
SMALL="${THERMAL_TEST_SMALL:-0}"
case "${SMALL}" in 0|1) ;; *) echo "THERMAL_TEST_SMALL must be 0 or 1"; exit 1;; esac
source "${CODE_DIR}/tool_bld/.env_mach_specific.sh"
export TMPDIR=/glade/derecho/scratch/yifanc17/tmp/
export OMP_NUM_THREADS=1
test -x "${TEST_EXE}"
if [[ "${SMALL}" == 0 ]]; then
    test -r "${PBS_NODEFILE:?The 1km test requires a PBS allocation}"
    if (( $(wc -l < "${PBS_NODEFILE}") < 64 )); then
        echo "The 1km test requires at least 64 MPI ranks."
        exit 1
    fi
fi
RUN_DIR=$(mktemp -d "${TMPDIR}/thermal_pipeline_${PBS_JOBID:-local}.XXXXXX")
cd "${RUN_DIR}"
echo "Run directory: ${RUN_DIR}"
date -Is
if [[ "${SMALL}" == 1 ]]; then
    PYTHON="${THERMAL_TEST_PYTHON:-/glade/u/apps/opt/conda/envs/npl/bin/python}"
    "${PYTHON}" "${TEST_DIR}/thermal_pipeline_fixture.py"
    arguments=(thermal_scrip.nc thermal_source.nc thermal_mesh.nc 8 4)
else
    SCRIP_FILE="/glade/work/yifanc17/01_scripts/00_ESM_simulations/E3SM_simulations/CAx32.pg2_ne0/USurf_1km_SCRIP.nc"
    INPUT_FILE="/glade/derecho/scratch/yifanc17/USurf_dummy_1km_input_uncompressed_cdf5.nc"
    MESH_FILE="/glade/campaign/cesm/cesmdata/inputdata/share/meshes/fv0.9x1.25_141008_polemod_ESMFmesh.nc"
    test -r "${SCRIP_FILE}"
    test -r "${INPUT_FILE}"
    test -r "${MESH_FILE}"
    arguments=("${SCRIP_FILE}" "${INPUT_FILE}" "${MESH_FILE}" 288 192)
fi
if [[ -n "${PBS_NODEFILE:-}" ]]; then
    time mpibind "${TEST_EXE}" "${arguments[@]}"
else
    time "${TEST_EXE}" "${arguments[@]}"
fi
if [[ "${SMALL}" == 1 ]]; then
    "${PYTHON}" "${TEST_DIR}/thermal_pipeline_fixture.py" check
fi
echo "Outputs: ${RUN_DIR}/thermal_pipeline.nc and ${RUN_DIR}/thermal_memory.log"
# [YC DEV05 END]
