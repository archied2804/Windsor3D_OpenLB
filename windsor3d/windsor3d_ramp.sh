#!/bin/bash
# Submit the ramp as an sbatch dependency chain. Each stage starts only after the
# previous one finishes OK (afterok), loading its checkpoint. EDIT the schedule
# arrays as runs reveal where the flow struggles (see PHYSICS.md "Ramp schedule"):
#   - viscosity lever: raise REY[] toward 2900000
#   - velocity lever:  raise UEND[] toward 1.0
#   - combined: do both early, dial both later
# Each stage's elapsed-time offset (T0) is the running sum of the prior MAXT.
set -e
cd "$(dirname "$0")"

# Per-stage schedule (index-aligned). NSTAGE = length of these arrays.
REY=(   100000   300000  1000000  2900000 )   # --REYNOLDS
UBEG=(  0.0      1.0      1.0      1.0     )   # --U_FRACTION_BEGIN
UEND=(  1.0      1.0      1.0      1.0     )   # --U_FRACTION_END
# One domain flow-through is ~0.275 s (11 m @ 40 m/s); give the wake a couple of
# flow-throughs to develop between Re jumps, and the final stage longer to settle.
MAXT=(  0.30     0.40     0.50     0.80    )   # --MAX_PHYS_T (this stage)

NAME=windsor3d
NSTAGE=${#REY[@]}

prev_save=""        # empty => cold start for stage 0
t0=0.0
dep=""
for ((i=0; i<NSTAGE; i++)); do
  save="${NAME}_s${i}_re${REY[$i]}"
  export STAGE_REYNOLDS="${REY[$i]}"
  export STAGE_UFRAC_BEGIN="${UBEG[$i]}"
  export STAGE_UFRAC_END="${UEND[$i]}"
  export STAGE_LOAD="${prev_save}"
  export STAGE_SAVE="${save}"
  export STAGE_MAXT="${MAXT[$i]}"
  export STAGE_RESTART_T="${t0}"

  if [[ -z "$dep" ]]; then
    jid=$(sbatch --parsable \
          --export=ALL,STAGE_REYNOLDS,STAGE_UFRAC_BEGIN,STAGE_UFRAC_END,STAGE_LOAD,STAGE_SAVE,STAGE_MAXT,STAGE_RESTART_T \
          windsor3d_stage.sh)
  else
    jid=$(sbatch --parsable --dependency=afterok:${dep} \
          --export=ALL,STAGE_REYNOLDS,STAGE_UFRAC_BEGIN,STAGE_UFRAC_END,STAGE_LOAD,STAGE_SAVE,STAGE_MAXT,STAGE_RESTART_T \
          windsor3d_stage.sh)
  fi
  echo "stage $i: Re=${REY[$i]} save=${save} job=${jid} dep=${dep:-none} t0=${t0}"
  dep="${jid}"
  prev_save="${save}"
  t0=$(awk "BEGIN{print ${t0} + ${MAXT[$i]}}")
done
echo "Submitted ${NSTAGE} chained stages. Final checkpoint: ${prev_save}_L0/_L1"
