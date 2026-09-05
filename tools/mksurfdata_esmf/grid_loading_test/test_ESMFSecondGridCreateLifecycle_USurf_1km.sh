#!/bin/bash

#PBS -A UIUC0043
#PBS -N test_ESMFSecondGridCreateLifecycle_USurf_1km
#PBS -q develop
#PBS -l select=8:ncpus=8:mpiprocs=8:mem=200GB
#PBS -l walltime=06:00:00
#PBS -j oe
#PBS -m abe
#PBS -M yifanc17@illinois.edu

set -euo pipefail

CODE_DIR="/glade/work/yifanc17/code/CTSM_mksurfdata_dev/tools/mksurfdata_esmf"
TEST_EXE="${CODE_DIR}/grid_loading_test/test_ESMFSecondGridCreateLifecycle"
SCRIP_FILE="/glade/work/yifanc17/01_scripts/00_ESM_simulations/E3SM_simulations/CAx32.pg2_ne0/USurf_1km_SCRIP.nc"
URBAN_DATA_FILE="/glade/derecho/scratch/yifanc17/USurf_dummy_1km_input_rad_morph_therm_wlandMask_float32_compressed.nc"
DESTINATION_MESH="/glade/campaign/cesm/cesmdata/inputdata/share/meshes/fv0.9x1.25_141008_polemod_ESMFmesh.nc"
URBAN_TOPO_DATA_FILE="/glade/campaign/cesm/cesmdata/inputdata/lnd/clm2/rawdata/mksrf_topo.10min.cdf5.c220201.nc"
URBAN_TOPO_MESH="/glade/campaign/cesm/cesmdata/inputdata/lnd/clm2/mappingdata/grids/UNSTRUCTgrid_10x10min_nomask_cdf5_c200129.nc"
TOPOSTATS_DATA_FILE="/glade/campaign/cesm/cesmdata/inputdata/lnd/clm2/rawdata/mksrf_topostats_1km-merge-10min_HYDRO1K-merge-nomask_simyr2000.c130402.nc"
TOPOSTATS_MESH="/glade/campaign/cesm/cesmdata/inputdata/lnd/clm2/mappingdata/grids/UGRID_1km-merge-10min_HYDRO1K-merge-nomask_cdf5_c130402.nc"

source "${CODE_DIR}/tool_bld/.env_mach_specific.sh"
export OMP_NUM_THREADS=1

if [[ ! -x "${TEST_EXE}" ]]; then
  echo "Missing executable: ${TEST_EXE}"
  echo "Build it with: make -f Makefile.ESMFGridTest test_ESMFSecondGridCreateLifecycle"
  exit 1
fi

for required_file in \
  "${SCRIP_FILE}" \
  "${URBAN_DATA_FILE}" \
  "${DESTINATION_MESH}" \
  "${URBAN_TOPO_DATA_FILE}" \
  "${URBAN_TOPO_MESH}" \
  "${TOPOSTATS_DATA_FILE}" \
  "${TOPOSTATS_MESH}"; do
  if [[ ! -f "${required_file}" ]]; then
    echo "Missing input file: ${required_file}"
    exit 1
  fi
done

RUN_DIR="/glade/derecho/scratch/yifanc17/esmf_second_grid_lifecycle_${PBS_JOBID}"
mkdir -p "${RUN_DIR}"
cd "${RUN_DIR}"

echo "Run directory: ${RUN_DIR}"
time mpibind "${TEST_EXE}" \
  "${SCRIP_FILE}" \
  "${URBAN_DATA_FILE}" \
  "${DESTINATION_MESH}" \
  "${URBAN_TOPO_DATA_FILE}" \
  "${URBAN_TOPO_MESH}" \
  "${TOPOSTATS_DATA_FILE}" \
  "${TOPOSTATS_MESH}"
