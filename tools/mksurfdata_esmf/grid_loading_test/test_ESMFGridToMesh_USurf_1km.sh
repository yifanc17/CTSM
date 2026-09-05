#!/bin/bash

#PBS -A UIUC0043
#PBS -N test_GridToMesh_USurf_1km
#PBS -q develop
#PBS -l select=8:ncpus=8:mpiprocs=8:mem=200GB
#PBS -l walltime=06:00:00
#PBS -j oe
#PBS -m abe
#PBS -M yifanc17@illinois.edu

set -euo pipefail

CODE_DIR="/glade/work/yifanc17/code/CTSM_mksurfdata_dev/tools/mksurfdata_esmf"
TEST_EXE="${CODE_DIR}/grid_loading_test/test_ESMFGridToMesh_Regrid"
SCRIP_FILE="/glade/work/yifanc17/01_scripts/00_ESM_simulations/E3SM_simulations/CAx32.pg2_ne0/USurf_1km_SCRIP.nc"
DESTINATION_MESH="/glade/campaign/cesm/cesmdata/inputdata/share/meshes/fv0.9x1.25_141008_polemod_ESMFmesh.nc"

source "${CODE_DIR}/tool_bld/.env_mach_specific.sh"

if [[ ! -x "${TEST_EXE}" ]]; then
  echo "Missing executable: ${TEST_EXE}"
  echo "Build it with: make -f Makefile.ESMFGridTest test_ESMFGridToMesh_Regrid"
  exit 1
fi

if [[ ! -f "${SCRIP_FILE}" ]]; then
  echo "Missing source SCRIP file: ${SCRIP_FILE}"
  exit 1
fi

if [[ ! -f "${DESTINATION_MESH}" ]]; then
  echo "Missing destination ESMF mesh: ${DESTINATION_MESH}"
  exit 1
fi

RUN_DIR="/glade/derecho/scratch/yifanc17/esmf_grid_to_mesh_${PBS_JOBID}"
mkdir -p "${RUN_DIR}"
cd "${RUN_DIR}"

echo "Run directory: ${RUN_DIR}"
time mpibind "${TEST_EXE}" \
  "${SCRIP_FILE}" \
  "${DESTINATION_MESH}" \
  --require-full-coverage
