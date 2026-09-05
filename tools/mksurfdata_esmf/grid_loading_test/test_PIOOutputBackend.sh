#!/bin/bash
# [YC DEV06 BEGIN] Isolated small or large-context output-backend test
#PBS -A UIUC0043
#PBS -N test_PIOOutputBackend
#PBS -q develop
#PBS -l select=1:ncpus=4:mpiprocs=4:mem=8GB
#PBS -l walltime=00:15:00
#PBS -j oe
#PBS -m abe
#PBS -M yifanc17@illinois.edu

set -euo pipefail
CODE_DIR="/glade/work/yifanc17/code/CTSM_mksurfdata_dev_output_check/tools/mksurfdata_esmf"
TEST_EXE="${CODE_DIR}/grid_loading_test/test_PIOOutputBackend"
source "${CODE_DIR}/tool_bld/.env_mach_specific.sh"
export TMPDIR=/glade/derecho/scratch/yifanc17/tmp/
export OMP_NUM_THREADS=1
export PIO_TEST_STRIDE="${PIO_TEST_STRIDE:-4}"
export PIO_TEST_BACKEND="${PIO_TEST_BACKEND:-both}"
test -x "${TEST_EXE}"

arguments=()
if [[ "${PIO_TEST_LARGE_CONTEXT:-0}" == 1 ]]; then
    if (( $(wc -l < "${PBS_NODEFILE}") < 64 )); then
        echo "Full 1km context requires the documented 64-rank allocation; see Docs/dev_tracker.md."
        exit 1
    fi
    SCRIP_FILE="/glade/work/yifanc17/01_scripts/00_ESM_simulations/E3SM_simulations/CAx32.pg2_ne0/USurf_1km_SCRIP.nc"
    DESTINATION_MESH="/glade/campaign/cesm/cesmdata/inputdata/share/meshes/fv0.9x1.25_141008_polemod_ESMFmesh.nc"
    test -r "${SCRIP_FILE}"
    test -r "${DESTINATION_MESH}"
    arguments=("${SCRIP_FILE}" "${DESTINATION_MESH}")
fi
RUN_DIR=$(mktemp -d "${TMPDIR}/dev06_output_${PBS_JOBID}.XXXXXX")
cd "${RUN_DIR}"
echo "Run directory: ${RUN_DIR}"
time mpibind "${TEST_EXE}" "${arguments[@]}"
# [YC DEV06 END]
