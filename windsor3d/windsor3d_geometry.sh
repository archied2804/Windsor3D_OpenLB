#!/bin/bash
# Local geometry inspection (NO SLURM, single process). Builds the case and
# writes the material field for L0 + L1, then exits before any simulation.
# Open the two .vtm files printed at the end in ParaView and threshold by
# material number to verify the layout before a run.
#
# Edit RESOLUTION and the REF_* box here while finalising the geometry. These
# must match the values you later pass to the cluster ramp stages.
set -e
cd "$(dirname "$0")"

make

RES=218
REF="--REF_X_MIN -0.7 --REF_X_MAX 2.0 \
     --REF_Y_MIN -0.45 --REF_Y_MAX 0.45 \
     --REF_Z_MIN 0.0  --REF_Z_MAX 0.5 \
     --REF_FACTOR 2"

rm -rf tmp/vtkData
./windsor3d --GEOMETRY_ONLY --RESOLUTION ${RES} ${REF}

echo
echo "Geometry written. In ParaView open these .vtm files (NOT the .pvd):"
ls -1 "$(pwd)"/tmp/vtkData/windsor3d_L0_geometry_iT*.vtm 2>/dev/null
ls -1 "$(pwd)"/tmp/vtkData/windsor3d_L1_geometry_iT*.vtm 2>/dev/null
