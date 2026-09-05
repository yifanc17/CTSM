#!/bin/bash

#PBS -A UIUC0043
#PBS -N test_ESMFGrid_USurf_1km
#PBS -q develop
#PBS -l select=4:ncpus=4:mpiprocs=4:mem=100GB
#PBS -l walltime=06:00:00
#PBS -j oe
#PBS -m abe
#PBS -M yifanc17@illinois.edu

set -euo pipefail

CODE_DIR="/glade/work/yifanc17/code/CTSM_mksurfdata_dev/tools/mksurfdata_esmf"
TEST_EXE="${CODE_DIR}/grid_loading_test/test_ESMFGrid_from_SCRIP"
SCRIP_FILE="/glade/work/yifanc17/01_scripts/00_ESM_simulations/E3SM_simulations/CAx32.pg2_ne0/USurf_1km_SCRIP.nc"

source "${CODE_DIR}/tool_bld/.env_mach_specific.sh"

RUN_DIR="/glade/derecho/scratch/yifanc17/esmf_grid_load_${PBS_JOBID}"
mkdir -p "${RUN_DIR}"
cd "${RUN_DIR}"

time mpibind "${TEST_EXE}" "${SCRIP_FILE}"