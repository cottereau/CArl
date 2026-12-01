#!/bin/bash
# Common PH input preparation. Run from Cpp/bin; called by LOCAL and PBS.
set -euo pipefail
ph_input=${1:?Usage: Time_PH_setup_from_input.sh PH_input LOCAL_or_PBS}
scheduler_expected=${2:?Missing scheduler}
read_parameter() {
    awk -v key="$1" '$1 == key { if (NF < 2 || (NF > 2 && $3 !~ /^#/)) bad=1; value=$2; count++ }
        END { if (bad || count != 1 || value == "") exit 1; print value }' "$2"
}
for exe in CArl_Time_PH_setup CArl_Time_PH_iterate_finish CArl_FETI_setup_init CArl_FETI_setup_finish CArl_FETI_iterate CArl_FETI_solution libmesh_init_dyn_lin_homogeneous__min_x_clamped libmesh_init_dyn_lin_homogeneous__max_x_traction libmesh_assemble_rhs_dyn__min_x_clamped libmesh_assemble_rhs_dyn__max_x_dirichlet libmesh_solve_linear_system libmesh_update_init_cond CArl_build_intersections CArl_assemble_coupling; do
    [[ -x ./$exe ]] || { echo "Missing executable: $exe (compile from Cpp/bin)." >&2; exit 1; }
done
scheduler=$(read_parameter ClusterSchedulerType "$ph_input")
[[ "$scheduler" == "$scheduler_expected" ]] || { echo "Expected ClusterSchedulerType $scheduler_expected" >&2; exit 1; }
run_folder=$(read_parameter RunFolder "$ph_input")
[[ ! -e "$run_folder" && ! -L "$run_folder" ]] || { echo "RunFolder already exists: $run_folder; choose a fresh name." >&2; exit 1; }
# Named examples may contain a complete flat input, or use a separate FETI file.
combined=$(mktemp "${TMPDIR:-/tmp}/carl_time_ph.XXXXXXXX")
trap 'rm -f "$combined"' EXIT
if grep -q '^[[:space:]]*FETISetupParametersFile[[:space:]]' "$ph_input"; then
    feti_input=$(read_parameter FETISetupParametersFile "$ph_input")
    cat "$ph_input" > "$combined"; printf '\n' >> "$combined"
    cat "$feti_input" >> "$combined"; printf '\n' >> "$combined"
else
    cp "$ph_input" "$combined"
fi
awk 'NF && $1 !~ /^#/ { if (seen[$1]++) { print "Duplicate parameter: " $1 > "/dev/stderr"; bad=1 } } END { exit bad }' "$combined"
# Validation is in C++, BEFORE any mesh processing or qsub.
# Singleton MPI initialization is sufficient for this setup (one rank).
./CArl_Time_PH_setup -i "$combined"
cp "$combined" "$run_folder/${scheduler}_setup_combined.txt"
