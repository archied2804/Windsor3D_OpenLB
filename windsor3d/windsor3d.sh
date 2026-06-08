#!/bin/bash --login
##
#SBATCH -p gpuH_short          # H200 141GB GPUs
#SBATCH -N 1                   # single node (both GPUs local -> simple rank->GPU map)
#SBATCH -G 2                   # 2 GPUs (must equal -n)
#SBATCH -n 2                   # 2 tasks (1 MPI rank per GPU)
#SBATCH -c 8                   # CPUs per task
#SBATCH --mem=180G             # host RAM cap (VTK staging; no time-averaging buffers)
#SBATCH -t 1-0                 # wallclock limit (1 day)
#SBATCH --account gpu-ar-nwtf
##
module purge
module load mpi/gcc/openmpi/5.0.7-cuda-12.8.1-gcc-14.2.0

echo "windsor3d production run: $SLURM_GPUS GPU(s) with ID(s) $CUDA_VISIBLE_DEVICES and $SLURM_NTASKS task(s)"

export LD_LIBRARY_PATH=$PWD:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=1       # multiple GPUs cannot be combined with OpenMP

# --- Multi-GPU MPI fix ---------------------------------------------------
# This cluster's UCX (1.18.0) is built WITHOUT CUDA support: the cuda_copy /
# cuda_ipc transports are unavailable (UCX prints a WARN listing only
# dc/ib/mm/posix/rc/self/shm/sm/sysv/tcp/ud). So UCX cannot move GPU memory
# directly, and any host shared-memory transport (mm/sm/posix/sysv) crashes if
# handed a GPU device pointer -> SIGSEGV in uct_mm_ep_am_bcopy at the first halo
# exchange (step 0). NO UCX_MEMTYPE_CACHE / UCX_RNDV_FRAG_MEM_TYPE value fixes
# this -- the transport itself cannot touch GPU memory.
# Restricting UCX to self+tcp forces all inter-rank traffic over tcp, which
# OpenMPI stages through host memory: correct, but NOT GPUDirect, so halos go
# GPU->host->tcp->host->GPU (comms-bound; ~slower per-MLUP than a single GPU).
# Multi-GPU is still required here for memory. A CUDA-enabled UCX module (ask
# RSE/admins if one exists) would allow UCX_TLS=self,sm,cuda_copy,cuda_ipc.
export UCX_MEMTYPE_CACHE=n
export UCX_TLS=self,tcp
# -------------------------------------------------------------------------

# --- windsor3d PRODUCTION parameters -------------------------------------
# TRUE AutoCFD5 Case 1 (Re = 2.9e6 on the VEHICLE length 1.044 m) with rohde
# cell-centred refinement. The driver sets charPhysLength = L_VEHICLE = 1.044 m
# (NOT the wheelbase), so nu = 40*1.044/2.9e6 = 1.44e-5 m^2/s (real air) and
# Re = 2.9e6 is exact on the vehicle.
#   - L0: RES=218 -> dx ~= 4.79 mm (1.044/218), full domain
#   - L1: 2x refined box [-0.7,2.0]x[-0.45,0.45]x[0,0.5] -> dx ~= 2.39 mm
#         (matches the AutoCFD5 g2 baseline 2.4 mm on body + near wake)
#
# VRAM NOTE: RES went 128 -> 218 vs the original refined case, so the L0 cell
# count is ~(218/128)^3 ~= 4.9x larger AND the L1 box y-extent widened
# (+/-0.4 -> +/-0.45). The old "~83 GB / well under 141 GB H200" headroom no
# longer holds -- check the [CuboidDecomposition] weights and per-GPU cell
# counts printed at startup against the 141 GB H200 budget before committing to
# a long run; drop RESOLUTION or shrink the L1 box if a rank exceeds ~120 GB.
#
# Stability tuning (CHANGE 2/3 vs the original refined case):
#   - Outlet (material 4) is the convective/Sommerfeld InterpolatedConvection,
#     non-reflecting -- the primary fix for the trapped acoustic mode that NaN'd.
#   - LATTICE_CHAR_VELOCITY 0.04 (Ma ~= 0.07): lower acoustic amplitude.
#   - SMAGORINSKY 0.10: Cs 0.17 over-dissipated the attached shear and
#     under-damped the separating wake shear layer; the wall model owns the
#     near-wall stress.
#   - Soft-start viscosity ramp still elevates tau early and relaxes to molecular
#     before stats begin (tau sits very close to 0.5 at this Re/RES).
ARGS="--REYNOLDS 2900000 \
      --RESOLUTION 218 \
      --LATTICE_CHAR_VELOCITY 0.04 \
      --SMAGORINSKY 0.10 \
      --CONST_HRR_HYBRID 0.99 \
      --OVERLAP 5 \
      --METHOD_OF_RHO 0 \
      --METHOD_OF_FNEQ 2 \
      --METHOD_WALL_FUNCTION_PROFILE 1 \
      --LATTICE_DISTANCE_TO_WALL 0.5 \
      --LATTICE_DISTANCE_SAMPLING 3.5 \
      --MAX_PHYS_T 0.3 \
      --PHYS_START_T 0.2 \
      --RAMP_UP_FRACTION 0.2 \
      --SOFTSTART_TAU 0.52 \
      --SOFTSTART_FRACTION 0.4 \
      --PHYS_BOUNDARY_VALUE_UPDATE_T 0.005 \
      --PHYS_STAT_ITER_T 0.005 \
      --PHYS_VTK_ITER_T 0.05 \
      --REF_X_MIN -0.7 \
      --REF_X_MAX 2.0 \
      --REF_Y_MIN -0.45 \
      --REF_Y_MAX 0.45 \
      --REF_Z_MIN 0.0 \
      --REF_Z_MAX 0.5 \
      --REF_FACTOR 2"

mpirun -np ${SLURM_NTASKS} \
  -x UCX_MEMTYPE_CACHE -x UCX_TLS \
  bash -c \
  "export UCX_MEMTYPE_CACHE=n UCX_TLS=self,tcp; \
   echo \"[rank \${OMPI_COMM_WORLD_RANK}] UCX_TLS=\$UCX_TLS GPU=\${OMPI_COMM_WORLD_LOCAL_RANK}\"; \
   CUDA_VISIBLE_DEVICES=\${OMPI_COMM_WORLD_LOCAL_RANK} ./windsor3d ${ARGS}"
