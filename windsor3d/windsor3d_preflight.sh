#!/bin/bash --login
##
#SBATCH -p gpuH_short          # H200 141GB GPUs
#SBATCH -N 1
#SBATCH -G 2                   # SAME GPU count as the ramp stages
#SBATCH -n 2
#SBATCH -c 8
#SBATCH --mem=180G
#SBATCH -t 0-2
#SBATCH --account gpu-ar-nwtf
##
# ON-HARDWARE VRAM / allocation check at the PRODUCTION decomposition (RES=218,
# 2 GPUs). Allocates BOTH lattices + coupler and runs a handful of steps at low
# Re, so it confirms the binding GPU fits under 141 GB and the first steps are
# finite -- BEFORE committing to the day-long ramp chain. Submit:
#   sbatch windsor3d_preflight.sh
# Then in the log check: per-cuboid/per-GPU cell counts, NO CUDA out-of-memory,
# and getAverageRho stays finite. (CHECKPOINT_ITER_T<0 disables all saving, so
# this does NOT write the ~175 GB production checkpoint.)
module purge
module load mpi/gcc/openmpi/5.0.7-cuda-12.8.1-gcc-14.2.0

export LD_LIBRARY_PATH=$PWD:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=1
export UCX_MEMTYPE_CACHE=n
export UCX_TLS=self,tcp

# Production geometry, tiny run: low Re (stable), ~200 coarse steps, VTK off.
ARGS="--REYNOLDS 100000 \
      --RESOLUTION 218 \
      --REF_X_MIN -0.7 --REF_X_MAX 2.0 \
      --REF_Y_MIN -0.45 --REF_Y_MAX 0.45 \
      --REF_Z_MIN 0.0  --REF_Z_MAX 0.5 \
      --REF_FACTOR 2 \
      --LATTICE_CHAR_VELOCITY 0.04 \
      --SMAGORINSKY 0.10 --CONST_HRR_HYBRID 0.99 --OVERLAP 5 \
      --METHOD_OF_RHO 0 --METHOD_OF_FNEQ 2 --METHOD_WALL_FUNCTION_PROFILE 1 \
      --LATTICE_DISTANCE_TO_WALL 0.5 --LATTICE_DISTANCE_SAMPLING 3.5 \
      --MAX_PHYS_T 0.001 --RAMP_UP_FRACTION 0.5 \
      --PHYS_STAT_ITER_T 0.0005 --PHYS_VTK_ITER_T 1 --VTK_ENABLED 0 \
      --CHECKPOINT_ITER_T -1 --CHECKPOINT_NAME preflight"

mpirun -np ${SLURM_NTASKS} \
  -x UCX_MEMTYPE_CACHE -x UCX_TLS \
  bash -c \
  "export UCX_MEMTYPE_CACHE=n UCX_TLS=self,tcp; \
   CUDA_VISIBLE_DEVICES=\${OMPI_COMM_WORLD_LOCAL_RANK} ./windsor3d ${ARGS}"
