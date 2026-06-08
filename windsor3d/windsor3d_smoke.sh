#!/bin/bash --login
##
#SBATCH -p gpuH_short          # H200 141GB GPUs
#SBATCH -G 1                   # Single GPU smoke test
#SBATCH -n 1                   # 1 task (no MPI)
#SBATCH -c 8                   # CPUs per task
#SBATCH --mem=180G             # L0 + L1 host staging
#SBATCH -t 0-3                 # 3-hour wallclock cap
#SBATCH --account gpu-ar-nwtf
##
module purge
module load mpi/gcc/openmpi/5.0.7-cuda-12.8.1-gcc-14.2.0

echo "windsor3d smoke run: 1x H200, $SLURM_GPUS GPU(s), ID(s) $CUDA_VISIBLE_DEVICES"

export LD_LIBRARY_PATH=$PWD:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=1

# --- windsor3d smoke parameters ------------------------------------------
# Diagnostic single-GPU smoke at Re=1e5 with 2x refinement around the body and
# near wake. Verifies the full pipeline (geometry, both BCs, coupler, forces,
# VTK) before pushing to the true Re=2.9e6 production run.
# Re is on the VEHICLE length (driver charPhysLength = L_VEHICLE = 1.044 m).
#   - L0: RES=64 -> dx ~= 16.3 mm (1.044/64), full domain
#   - L1: 2x refined box [-0.7,2.0] x [-0.45,0.45] x [0,0.5] -> dx ~= 8.2 mm
#   - Re=1e5 keeps tau ~ 0.5001 (numerical headroom); verifies pipeline
#     before pushing to true Re.
# Numerics changes carried from production: convective outlet (material 4),
# LATTICE_CHAR_VELOCITY 0.04, SMAGORINSKY 0.10.
ARGS="--REYNOLDS 100000 \
      --RESOLUTION 64 \
      --LATTICE_CHAR_VELOCITY 0.04 \
      --SMAGORINSKY 0.10 \
      --CONST_HRR_HYBRID 0.99 \
      --OVERLAP 5 \
      --METHOD_OF_RHO 0 \
      --METHOD_OF_FNEQ 2 \
      --METHOD_WALL_FUNCTION_PROFILE 1 \
      --LATTICE_DISTANCE_TO_WALL 0.5 \
      --LATTICE_DISTANCE_SAMPLING 3.5 \
      --MAX_PHYS_T 0.05 \
      --PHYS_START_T 0.04 \
      --RAMP_UP_FRACTION 0.5 \
      --SOFTSTART_TAU 0.51 \
      --SOFTSTART_FRACTION 0.5 \
      --PHYS_BOUNDARY_VALUE_UPDATE_T 0.005 \
      --PHYS_STAT_ITER_T 0.005 \
      --PHYS_VTK_ITER_T 0.025 \
      --REF_X_MIN -0.7 \
      --REF_X_MAX 2.0 \
      --REF_Y_MIN -0.45 \
      --REF_Y_MAX 0.45 \
      --REF_Z_MIN 0.0 \
      --REF_Z_MAX 0.5 \
      --REF_FACTOR 2"

./windsor3d ${ARGS}
