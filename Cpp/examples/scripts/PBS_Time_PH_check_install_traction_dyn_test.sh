#!/bin/bash
# Validate on the submission host, then submit the first job of the PBS dependency chain. Safe to source.
(
    set -euo pipefail
    ph_input=../examples/coupled_traction_dyn_test/Time_PH_solver/Barre_traction/PBS_setup_Time_PH_solver.txt
    command -v qsub >/dev/null || { echo 'qsub is not available.' >&2; exit 1; }
    bash ../examples/scripts/Time_PH_setup_from_input.sh "$ph_input" PBS
    run_folder=$(awk '$1=="RunFolder" {print $2}' "$ph_input")
    # The preparation job submits its successors; no persistent allocation.
    bash -n "$run_folder/run.pbs"
    absrun=$(cd "$run_folder" && pwd -P)
    job_id=$(qsub -N PH_prepare -v PH_STAGE=PREPARE,PH_STEP=0,PH_ITER=0 -o "$absrun/pbs/logs/prepare.out" -e "$absrun/pbs/logs/prepare.err" "$absrun/run.pbs")
    printf '%s\n' "$job_id" > "$run_folder/PBS_job.dat"
    echo "Time_PH preparation submitted: $job_id"
    echo "Next PBS jobs: $run_folder/pbs/jobs.log"
    echo "Results: $run_folder/Results"
)
