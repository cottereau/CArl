#!/bin/bash
# Run the calculation prepared by the LOCAL check/install script.
(
    set -euo pipefail
    ph_input=../examples/coupled_traction_dyn_test/Time_PH_solver/Barre_traction/LOCAL_setup_Time_PH_solver.txt
    run_folder=$(awk '$1=="RunFolder" {print $2}' "$ph_input")
    if [[ ! -f "$run_folder/run.sh" ]]; then
        echo 'No PH setup found: run the LOCAL_Time_PH_check_install script first.' >&2
        exit 1
    fi
    # A prepared calculation uses the frozen inputs, not edits made afterwards.
    [[ -f "$run_folder/prepared.ok" ]] || { echo 'PH assembly has not completed.' >&2; exit 1; }
    echo "Running prepared PH configuration in $run_folder (inputs frozen at setup)."
    bash "$run_folder/run.sh"
)
