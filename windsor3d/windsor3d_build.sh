#!/bin/bash --login
##
#SBATCH -p gpuH_short          # GPU node guarantees the CUDA toolchain for nvcc
#SBATCH -G 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 0-4                 # core rebuild can be slow; no-op build is fast
#SBATCH --account gpu-ar-nwtf
##
# Build the OpenLB core (no-op if already current for this CUDA_ARCH) and the
# windsor3d example, through the scheduler. Submit from the windsor3d dir:
#   sbatch windsor3d_build.sh
module purge
module load mpi/gcc/openmpi/5.0.7-cuda-12.8.1-gcc-14.2.0

cd "$SLURM_SUBMIT_DIR"

echo "=== config.mk (expect PARALLEL_MODE=MPI, PLATFORMS include GPU_CUDA, CUDA_ARCH=90) ==="
grep -E "PARALLEL_MODE|CUDA_ARCH|PLATFORMS" ../../../config.mk

echo "=== building OpenLB core (no-op if up to date) ==="
make -C ../../../ || { echo "CORE BUILD FAILED"; exit 1; }

echo "=== building windsor3d example ==="
make || { echo "EXAMPLE BUILD FAILED"; exit 1; }

echo "=== result ==="
ls -la windsor3d && echo "BUILD OK"
