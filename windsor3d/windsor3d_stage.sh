#!/bin/bash --login
##
#SBATCH -p gpuH_short
#SBATCH -N 1
#SBATCH -G 2
#SBATCH -n 2
#SBATCH -c 8
#SBATCH --mem=180G
#SBATCH -t 1-0
#SBATCH --account gpu-ar-nwtf
##
# One ramp STAGE. The chain driver (windsor3d_ramp.sh) exports:
#   STAGE_REYNOLDS, STAGE_UFRAC_BEGIN, STAGE_UFRAC_END,
#   STAGE_LOAD (checkpoint name to load, empty for the cold stage),
#   STAGE_SAVE (checkpoint name to write = VTK series name),
#   STAGE_MAXT, STAGE_RESTART_T
# Geometry args (RESOLUTION + REF_*) are fixed here and MUST match
# windsor3d_geometry.sh and every other stage (checkpoints are decomposition-
# specific: same RES, same REF_*, same -G/-n across all stages).
module purge
module load mpi/gcc/openmpi/5.0.7-cuda-12.8.1-gcc-14.2.0

export LD_LIBRARY_PATH=$PWD:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=1
# CSF multi-GPU: UCX lacks CUDA transports -> force self,tcp (see windsor3d.sh).
export UCX_MEMTYPE_CACHE=n
export UCX_TLS=self,tcp

RES=218
REF="--REF_X_MIN -0.7 --REF_X_MAX 2.0 \
     --REF_Y_MIN -0.45 --REF_Y_MAX 0.45 \
     --REF_Z_MIN 0.0  --REF_Z_MAX 0.5 \
     --REF_FACTOR 2"

ARGS="--REYNOLDS ${STAGE_REYNOLDS} \
      --RESOLUTION ${RES} ${REF} \
      --LATTICE_CHAR_VELOCITY 0.04 \
      --SMAGORINSKY 0.10 \
      --CONST_HRR_HYBRID 0.99 \
      --OVERLAP 5 \
      --METHOD_OF_RHO 0 --METHOD_OF_FNEQ 2 \
      --METHOD_WALL_FUNCTION_PROFILE 1 \
      --LATTICE_DISTANCE_TO_WALL 0.5 --LATTICE_DISTANCE_SAMPLING 3.5 \
      --U_FRACTION_BEGIN ${STAGE_UFRAC_BEGIN} \
      --U_FRACTION_END ${STAGE_UFRAC_END} \
      --MAX_PHYS_T ${STAGE_MAXT} \
      --RAMP_UP_FRACTION 0.2 \
      --PHYS_STAT_ITER_T 0.005 \
      --PHYS_VTK_ITER_T 0.05 \
      --CHECKPOINT_ITER_T 0.05 \
      --CHECKPOINT_NAME ${STAGE_SAVE} \
      --RESTART_PHYS_T ${STAGE_RESTART_T} \
      ${STAGE_LOAD:+--LOAD_CHECKPOINT ${STAGE_LOAD}}"

echo "STAGE: Re=${STAGE_REYNOLDS} uFrac ${STAGE_UFRAC_BEGIN}->${STAGE_UFRAC_END} load='${STAGE_LOAD}' save='${STAGE_SAVE}' t0=${STAGE_RESTART_T} dt_run=${STAGE_MAXT}"

mpirun -np ${SLURM_NTASKS} \
  -x UCX_MEMTYPE_CACHE -x UCX_TLS \
  bash -c \
  "export UCX_MEMTYPE_CACHE=n UCX_TLS=self,tcp; \
   CUDA_VISIBLE_DEVICES=\${OMPI_COMM_WORLD_LOCAL_RANK} ./windsor3d ${ARGS}"
