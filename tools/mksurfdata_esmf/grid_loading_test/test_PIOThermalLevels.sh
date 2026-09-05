#!/bin/bash
# [YC DEV05 BEGIN] Small distributed fixed-level thermal regression
#PBS -A UIUC0043
#PBS -N test_PIOThermalLevels
#PBS -q develop
#PBS -l select=1:ncpus=4:mpiprocs=4:mem=8GB
#PBS -l walltime=00:15:00
#PBS -j oe
#PBS -m abe
#PBS -M yifanc17@illinois.edu

set -euo pipefail
CODE_DIR="/glade/work/yifanc17/code/CTSM_mksurfdata_dev_thermal_levels/tools/mksurfdata_esmf"
TEST_EXE="${CODE_DIR}/grid_loading_test/test_PIOThermalLevels"
source "${CODE_DIR}/tool_bld/.env_mach_specific.sh"
export TMPDIR=/glade/derecho/scratch/yifanc17/tmp/
export OMP_NUM_THREADS=1
test -x "${TEST_EXE}"
RUN_DIR=$(mktemp -d "${TMPDIR}/dev05_thermal_${PBS_JOBID}.XXXXXX")
cd "${RUN_DIR}"
echo "Run directory: ${RUN_DIR}"
time mpibind "${TEST_EXE}"
# [YC DEV05 END]
