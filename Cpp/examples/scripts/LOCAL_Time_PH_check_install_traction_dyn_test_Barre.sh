#!/bin/bash
# Validate time grids, generate inputs and assemble PH matrices. Safe to source.
(
    set -euo pipefail
    ph_dir=../examples/coupled_traction_dyn_test/Time_PH_solver/Barre_traction
    ph_input="$ph_dir/LOCAL_setup_Time_PH_solver.txt"
    bash ../examples/scripts/Time_PH_setup_from_input.sh "$ph_input" LOCAL
    run_folder=$(awk '$1=="RunFolder" {print $2}' "$ph_input")
    bash "$run_folder/prepare.sh"
)
