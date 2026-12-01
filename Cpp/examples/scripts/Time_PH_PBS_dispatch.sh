#!/bin/bash
# Sourced by generated run.sh. All numerical operations are shared with LOCAL.
# A successful job submits its successors before exiting; afterok gates them.
# No job waits for other jobs while holding a compute allocation.
pbs_fail() {
    local rc=${1:-1} id
    trap - ERR
    set +e
    printf '%s %s %s %s %s\n' "$PBS_JOBID" "$stage" "$step" "$iteration" "$rc" > "$root/pbs/failed_${PBS_JOBID}.dat"
    # Only the first failed worker reports global failure; local state belongs
    # to its own domain. A sibling may finish, but the afterok join cannot run.
    if mkdir "$root/pbs/failure.lock" 2>/dev/null; then
        global_progress "$global_phase" FAILED
    fi
    # Cancel only successors submitted by this failing job (partial submission).
    for id in "${submitted[@]:-}"; do
        if [[ -n "$id" ]]; then qdel "$id" || :; fi
    done
    echo "PH PBS stage $stage failed ($rc); inspect $root/pbs and scratch. No restart." >&2
    exit "$rc"
}
pbs_submit() {
    local next=$1 nextstep=$2 nextiter=$3 deps=$4 name stem id
    case "$next" in
        INIT) name=FETI_setup_init;;
        SETUP_FINISH) name=FETI_setup_fin;;
        ITERATE) name=FETI_iterate;;
        SOLUTION) name=FETI_solution;;
        RECONSTRUCT_START) name=PH_reconstruct;;
        VERIFY) name=PH_iter_finish;;
        CORRECT_A|CORRECT_B) name="Solver_${next##*_}_CORR";;
        FREE_A|FREE_B|LINKED_A|LINKED_B) name="Solver_${next##*_}_${next%_*}";;
        RECONSTRUCT_A|RECONSTRUCT_B) name="Reconstruct_${next##*_}";;
        *) return 1;;
    esac
    stem="${nextstep}_${nextiter}_${next}"
    id=$(qsub -N "$name" -W "depend=afterok:$deps" \
        -v "PH_STAGE=$next,PH_STEP=$nextstep,PH_ITER=$nextiter" \
        -o "$absroot/pbs/logs/$stem.out" -e "$absroot/pbs/logs/$stem.err" "$absroot/run.pbs") || return $?
    [[ "$id" =~ ^[0-9][A-Za-z0-9_.-]*$ ]] || { echo "Unexpected qsub job ID: $id" >&2; return 1; }
    submitted+=("$id")
    printf '%s %s %s %s %s %s\n' "$id" "$name" "$nextstep" "$nextiter" "$next" "$deps" >> "$root/pbs/jobs.log" || return $?
    last_job=$id
}
pbs_pair() {
    local mode=$1 join=$2 a b bdeps
    global_progress "$mode" RUNNING
    domain_progress A "$mode" 0 0 WAIT WAITING >> "$folder/A_${mode}.log" 2>&1
    domain_progress B "$mode" 0 0 WAIT WAITING >> "$folder/B_${mode}.log" 2>&1
    pbs_submit "${mode}_A" "$step" "$iteration" "$PBS_JOBID"; a=$last_job
    bdeps=$PBS_JOBID
    if [[ "$parallel" == NO ]]; then bdeps="$PBS_JOBID:$a"; fi
    pbs_submit "${mode}_B" "$step" "$iteration" "$bdeps"; b=$last_job
    pbs_submit "$join" "$step" "$iteration" "$a:$b"
}
pbs_next_interface() {
    local status
    status=$(cat "$folder/PH_interface_status.dat")
    case "$status" in
        ITERATING)
            iteration=$((feti_completed+1)); feti_iteration=$iteration
            pbs_pair LINKED ITERATE
            ;;
        CONVERGED)
            pbs_submit SOLUTION "$step" "$feti_completed" "$PBS_JOBID"
            ;;
        *) echo "Invalid FETI status: $status" >&2; return 1;;
    esac
}
pbs_main() {
    stage=${1:?missing stage}; step=${2:?missing macro step}; iteration=${3:?missing iteration}
    [[ ${PBS_JOBID:-} =~ ^[0-9][A-Za-z0-9_.-]*$ ]] || { echo 'PBS_JOBID missing or invalid' >&2; exit 1; }
    [[ "$step" =~ ^(0|[1-9][0-9]*)$ && "$iteration" =~ ^(0|[1-9][0-9]*)$ ]] || exit 1
    ((step<=nmacro)) || exit 1
    absroot=$(cd "$root" && pwd -P)
    accepted=$(cat "$root/Time_PH_state.dat")
    [[ "$accepted" =~ ^(0|[1-9][0-9]*)$ ]] || exit 1
    feti_iteration=0; feti_completed=0; global_phase=$stage
    submitted=()
    if [[ "$stage" == PREPARE ]]; then
        ((step==0 && iteration==0 && accepted==0)) || exit 1
        mkdir "$root/run_started" || { echo 'Run already started. Use a fresh RunFolder.' >&2; exit 1; }
    else
        ((step>0 && accepted==step-1)) || { echo 'Stale PBS stage or accepted macro-step counter' >&2; exit 1; }
        [[ ! -d "$root/pbs/failure.lock" ]] || { echo 'An earlier PBS job failed.' >&2; exit 1; }
        folder="$root/scratch/step_$step"
        case "$stage" in
            LINKED_A|LINKED_B|ITERATE) ((iteration>0)) || exit 1; feti_iteration=$iteration; feti_completed=$((iteration-1));;
            SOLUTION|CORRECT_A|CORRECT_B|RECONSTRUCT_START|RECONSTRUCT_A|RECONSTRUCT_B|VERIFY) feti_completed=$iteration;;
            INIT|FREE_A|FREE_B|SETUP_FINISH) ((iteration==0)) || exit 1;;
            *) exit 1;;
        esac
    fi
    # Catch ordinary shell / MPI / qsub failures, including inside functions.
    set -E
    trap 'pbs_fail "$?"' ERR
    case "$stage" in
        PREPARE)
            global_progress PREPARE RUNNING
            bash "$root/prepare.sh"
            global_progress INITIALIZE RUNNING
            initialize_results
            pbs_submit INIT 1 0 "$PBS_JOBID"
            ;;
        INIT)
            mkdir "$folder"
            global_progress FETI_SETUP_INIT RUNNING
            run_interface CArl_FETI_setup_init
            pbs_pair FREE SETUP_FINISH
            ;;
        FREE_A|FREE_B|LINKED_A|LINKED_B|CORRECT_A|CORRECT_B|RECONSTRUCT_A|RECONSTRUCT_B)
            local mode=${stage%_*} domain=${stage##*_}
            global_phase=$mode
            solve_domain "$domain" "$mode" >> "$folder/${domain}_${mode}.log" 2>&1
            ;;
        SETUP_FINISH)
            global_progress FETI_SETUP_FINISH RUNNING
            run_interface CArl_FETI_setup_finish
            pbs_next_interface
            ;;
        ITERATE)
            global_progress FETI_ITERATE RUNNING
            run_interface CArl_FETI_iterate
            feti_completed=$feti_iteration
            global_progress FETI_ITERATE COMPLETED
            pbs_next_interface
            ;;
        SOLUTION)
            global_progress FETI_SOLUTION RUNNING
            run_interface CArl_FETI_solution
            pbs_pair CORRECT RECONSTRUCT_START
            ;;
        RECONSTRUCT_START)
            pbs_pair RECONSTRUCT VERIFY
            ;;
        VERIFY)
            global_progress VERIFY RUNNING
            run_interface CArl_Time_PH_iterate_finish
            global_progress PUBLISH RUNNING
            publish_step
            if ((step<nmacro)); then
                pbs_submit INIT "$((step+1))" 0 "$PBS_JOBID"
            else
                global_progress FINISHED COMPLETED
                echo "Time_PH finished: $nmacro accepted macro steps."
            fi
            ;;
    esac
    trap - ERR
}
