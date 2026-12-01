#include "Time_PH_common.h"
#include <unistd.h>

// The setup writes the LOCAL driver and a PBS stage dispatcher.
// Both reuse exactly the same local solver and FETI operations.
namespace {
using namespace carl::time_ph;
void write_domain(GetPot& parser,const std::string& root,const std::string& id,
                  const std::string& grid,const std::string& newmark,bool micro,unsigned int m) {
    const std::string path=root+"/domain_"+id+".txt";
    std::ofstream out(path.c_str());
    out<<"Domain "<<id<<'\n'
       <<"RunFolder "<<root<<'\n'
       <<"TimeRole "<<(micro?"MICRO":"MACRO")<<'\n'
       <<"Substeps "<<(micro?m:1)<<'\n'
       <<"TimeDiscretization "<<grid<<'\n'
       <<"NewmarkParameters "<<newmark<<'\n'
       <<"Mesh "<<required(parser,"Mesh"+id)<<'\n'
       <<"PhysicalParameters "<<required(parser,"PhysicalParameters"+id)<<'\n'
       <<"MeshWeight "<<required(parser,"MeshWeight")<<'\n'
       <<"WeightIndexes "<<required(parser,"WeightIndexes")<<'\n'
       <<"SystemType "<<required(parser,"SystemType"+id)<<'\n'
       <<"OutputBaseMatrix "<<root<<"/system_matrices/traction_model_"<<id<<'\n'
       <<"OutputBaseInitCond "<<root<<"/system_initial_conditions/init_cond_"<<id<<'\n'
       <<"ExportBoxMap "<<(optional(parser,"CouplingBoxMediatorMap","").empty()?"NO":"YES")<<'\n'
       <<"BoundaryType "<<required(parser,"BoundaryType"+id)<<'\n'
       <<"Penalty "<<optional(parser,"Penalty"+id,"1e10")<<'\n'
       <<"Amplitude "<<optional(parser,"Amplitude"+id,"1")<<'\n'
       <<"Omega "<<optional(parser,"Omega"+id,"17500")<<'\n'
       <<"ExcitationCycles "<<optional(parser,"ExcitationCycles"+id,"1")<<'\n'
       <<"SysEps "<<optional(parser,"SysEps"+id,"1e-11")<<'\n'
       <<"SysIterDiv "<<optional(parser,"SysIterDiv"+id,"5000")<<'\n';
    if(id=="B" && !optional(parser,"ExternalSolverB","").empty())
        out<<"SEMCase "<<required(parser,"SEMCaseB")<<'\n';
    check_stream(out,path);
}
void write_interface(GetPot& parser,const std::string& root,bool A_macro,unsigned int m,unsigned int nmacro) {
    const std::string path=root+"/interface.txt";
    std::ofstream out(path.c_str());
    out<<"RunFolder "<<root<<'\n'
       <<"CouplingMatricesFolder "<<root<<"/coupling_matrices\n"
       <<"TimeRoleA "<<(A_macro?"MACRO":"MICRO")<<'\n'
       <<"TimeRoleB "<<(A_macro?"MICRO":"MACRO")<<'\n'
       <<"Subcycling "<<m<<'\n'
       <<"MacroSteps "<<nmacro<<'\n'
       <<"CGPreconditionerType "<<optional(parser,"CGPreconditionerType","Coupling_operator_jacobi")<<'\n'
       <<"CoupledConvRel "<<optional(parser,"CoupledConvRel","1e-12")<<'\n'
       <<"CoupledConvAbs "<<optional(parser,"CoupledConvAbs","1e-24")<<'\n'
       <<"CoupledDiv "<<optional(parser,"CoupledDiv","1e5")<<'\n'
       <<"CoupledIterMax "<<optional(parser,"CoupledIterMax","1000")<<'\n'
       <<"InterfaceCheckRel "<<optional(parser,"InterfaceCheckRel","1e-6")<<'\n'
       <<"InterfaceCheckAbs "<<optional(parser,"InterfaceCheckAbs","1e-12")<<'\n';
    check_stream(out,path);
}
void write_preparation(GetPot& parser,const std::string& root,const std::string& cwd) {
    const std::string a=required(parser,"MeshA"), b=required(parser,"MeshB");
    const std::string box_map=optional(parser,"CouplingBoxMediatorMap","");
    {
        std::ofstream out((root+"/intersections.txt").c_str());
        out<<"MeshA "<<a<<"\nMeshB "<<b<<"\nMeshC "<<required(parser,"MeshC")
           <<"\nOutputBase "<<root<<"/intersection/inter\nMeshingMethod CGAL\n";
        check_stream(out,"intersections.txt");
    }
    {
        std::ofstream out((root+"/assemble_coupling.txt").c_str());
        out<<"MeshA "<<a<<"\nMeshB "<<b<<"\nInterBase "<<root<<"/intersection/inter\n"
           <<"CouplingWidth "<<required(parser,"CouplingWidth")<<'\n'
           <<"CouplingRigidity "<<required(parser,"CouplingRigidity")<<'\n'
           <<"OutputFolder "<<root<<"/coupling_matrices\n";
        check_stream(out,"assemble_coupling.txt");
    }
    if(!box_map.empty()) {
        std::ofstream out((root+"/assemble_coupling_box.txt").c_str());
        out<<"MapA "<<root<<"/system_matrices/traction_model_A_box.map\n"
           <<"MapB "<<root<<"/system_matrices/traction_model_B_box.map\n"
           <<"MediatorMap "<<box_map<<'\n'
           <<"CouplingWidth "<<required(parser,"CouplingWidth")<<'\n'
           <<"CouplingRigidity "<<required(parser,"CouplingRigidity")<<'\n'
           <<"OutputFolder "<<root<<"/coupling_matrices\n";
        check_stream(out,"assemble_coupling_box.txt");
    }
    const std::string path=root+"/prepare.sh";
    std::ofstream out(path.c_str());
    out<<"#!/bin/bash\nset -euo pipefail\ncd "<<shell_quote(cwd)<<"\nroot="<<shell_quote(root)<<'\n';
    out<<"box_exact="<<(box_map.empty()?"NO":"YES")<<'\n'
       <<"external_B="<<shell_quote(optional(parser,"ExternalSolverB",""))<<'\n';
    out<<R"SH(
if [[ -f "$root/prepared.ok" ]]; then echo 'PH already prepared.'; exit 0; fi
mkdir "$root/preparation_started" || { echo 'Preparation already attempted. Choose a fresh RunFolder.' >&2; exit 1; }
if [[ "$box_exact" == NO ]]; then
    mpirun -n 1 ./CArl_build_intersections -i "$root/intersections.txt" > "$root/intersections.log" 2>&1
    mpirun -n 1 ./CArl_assemble_coupling -i "$root/assemble_coupling.txt" > "$root/assemble_coupling.log" 2>&1
else
    [[ -x ./CArl_assemble_coupling_box_exact ]] || { echo 'Missing exact box assembler.' >&2; exit 1; }
fi
mpirun -n 1 ./libmesh_init_dyn_lin_homogeneous__min_x_clamped --time-ph -i "$root/domain_A.txt" > "$root/assembly_A.log" 2>&1
if [[ -z "$external_B" ]]; then
    mpirun -n 1 ./libmesh_init_dyn_lin_homogeneous__max_x_traction --time-ph -i "$root/domain_B.txt" > "$root/assembly_B.log" 2>&1
else
    "$external_B" prepare -i "$root/domain_B.txt" > "$root/assembly_B.log" 2>&1
    for f in "$root/system_initial_conditions/init_cond_B"_{disp,vel,acc}.petscvec \
             "$root/system_matrices/traction_model_B_load_shape.petscvec" \
             "$root/system_matrices/traction_model_B_box.map"; do
        [[ -s "$f" ]] || { echo "Missing external B output: $f" >&2; exit 1; }
    done
fi
if [[ "$box_exact" == YES ]]; then
    ./CArl_assemble_coupling_box_exact -i "$root/assemble_coupling_box.txt" > "$root/assemble_coupling.log" 2>&1
fi
touch "$root/prepared.ok"
echo 'PH assembly completed with the two actual PH time grids.'
)SH";
    check_stream(out,path);
}
// Freeze only the chosen inputs, never introduce a second/reference discretization.
void snapshot_file(const std::string& source,const std::string& dest) {
    std::ifstream in(source.c_str(),std::ios::binary);
    homemade_assert_msg(in.good(),"Cannot open "+source);
    std::ofstream out(dest.c_str(),std::ios::binary);
    out<<in.rdbuf(); check_stream(out,dest);
}
void write_driver(GetPot& parser,const std::string& root,unsigned int nmacro,unsigned int m,bool A_macro,
                  const std::string& launch_dir) {
    const std::string path=root+"/run.sh";
    const std::string mpiA=optional(parser,"MPILaunchA","mpirun -n 1"), mpiB=optional(parser,"MPILaunchB","mpirun -n 1"),
                      mpiI=optional(parser,"MPILaunchInterface","mpirun -n 1");
    const std::string parallel=optional(parser,"ParallelDomains","YES");
    homemade_assert_msg(parallel=="YES" || parallel=="NO","ParallelDomains must be YES or NO");
    const std::string initA=root+"/system_initial_conditions/init_cond_A", initB=root+"/system_initial_conditions/init_cond_B";
    std::ofstream out(path.c_str());
    out<<"#!/bin/bash\nset -euo pipefail\n"
       <<"cd "<<shell_quote(launch_dir)<<"\n"
       <<"root="<<shell_quote(root)<<"\n"
       <<"nmacro="<<nmacro<<"\n"
       <<"m="<<m<<"\n"
       <<"macro="<<(A_macro?"A":"B")<<"\n"
       <<"parallel="<<parallel<<"\n"
       <<"external_B="<<shell_quote(optional(parser,"ExternalSolverB",""))<<'\n'
       <<"initial_A="<<shell_quote(initA)<<"\n"
       <<"initial_B="<<shell_quote(initB)<<"\n"
       <<"substeps_A="<<(A_macro?1:m)<<"\n"
       <<"substeps_B="<<(A_macro?m:1)<<"\n"
       <<"eps_A="<<shell_quote(optional(parser,"SysEpsA","1e-11"))<<"\n"
       <<"eps_B="<<shell_quote(optional(parser,"SysEpsB","1e-11"))<<"\n"
       <<"maxiter_A="<<shell_quote(optional(parser,"SysIterDivA","5000"))<<"\n"
       <<"maxiter_B="<<shell_quote(optional(parser,"SysIterDivB","5000"))<<"\n"
       <<"mpi_A() { "<<mpiA<<" \"$@\"; }\n"
       <<"mpi_B() { "<<mpiB<<" \"$@\"; }\n"
       <<"mpi_interface() { "<<mpiI<<" \"$@\"; }\n";
    out<<R"SH(
# Progress snapshots are separate from the accepted-step counter. The parent
# writes the global snapshot; only one worker at a time writes each domain's
# snapshot. Atomic rename keeps concurrent monitoring readers from seeing a
# partially written file. Global progress is diagnostic; each local snapshot
# also drives that domain's substep loop and RHS/Newmark inputs.
global_progress() {
    global_phase=$1
    local status=$2 now
    now=$(date -u +%Y-%m-%dT%H:%M:%SZ) || return $?
    printf 'MacroStep %s\nMacroSteps %s\nAcceptedMacroSteps %s\nPhase %s\nFETIIteration %s\nCompletedFETIIterations %s\nStatus %s\nUpdatedUTC %s\n' \
        "$step" "$nmacro" "$accepted" "$global_phase" "$feti_iteration" "$feti_completed" "$status" "$now" \
        > "$root/Time_PH_progress.dat.tmp" || return $?
    mv "$root/Time_PH_progress.dat.tmp" "$root/Time_PH_progress.dat" || return $?
    printf '[%s] Macro %s/%s accepted=%s FETI=%s completed=%s %s %s\n' \
        "$now" "$step" "$nmacro" "$accepted" "$feti_iteration" "$feti_completed" "$global_phase" "$status" \
        >> "$root/Time_PH_progress.log" || return $?
}
domain_progress() {
    local domain=$1 mode=$2 j=$3 done=$4 operation=$5 status=$6
    local nvar="substeps_$domain" n role localstep now file
    n=${!nvar}
    role=MICRO; if [[ "$domain" == "$macro" ]]; then role=MACRO; fi
    localstep=0; if ((j>0)); then localstep=$(((step-1)*n+j)); fi
    now=$(date -u +%Y-%m-%dT%H:%M:%SZ) || return $?
    file="$root/Time_PH_state_${domain}.dat"
    printf 'Domain %s\nTimeRole %s\nMacroStep %s\nMacroSteps %s\nPhase %s\nFETIIteration %s\nSubstep %s\nSubsteps %s\nCompletedSubsteps %s\nLocalTimeStep %s\nOperation %s\nStatus %s\nUpdatedUTC %s\n' \
        "$domain" "$role" "$step" "$nmacro" "$mode" "$feti_iteration" "$j" "$n" "$done" "$localstep" "$operation" "$status" "$now" \
        > "$file.tmp" || return $?
    mv "$file.tmp" "$file" || return $?
    printf '[%s] Macro %s/%s FETI=%s Domain=%s %s %s Substep %s/%s completed=%s %s %s\n' \
        "$now" "$step" "$nmacro" "$feti_iteration" "$domain" "$role" "$mode" "$j" "$n" "$done" "$operation" "$status"
}
# Report the operation before launching it and preserve its exit code. This
# also works when solve_domain is invoked in a background job / conditional.
domain_action() {
    local domain=$1 mode=$2 j=$3 done=$4 operation=$5 rc
    shift 5
    domain_progress "$domain" "$mode" "$j" "$done" "$operation" RUNNING || return $?
    "$@" || {
        rc=$?
        domain_progress "$domain" "$mode" "$j" "$done" "$operation" FAILED || :
        return "$rc"
    }
}
require_vector() {
    [[ -s "$1" ]] || { echo "Missing vector: $1" >&2; return 1; }
}
# The local counter is the stopping criterion for the external solver call.
# Read one complete snapshot, reject a stale phase/iteration or invalid count.
read_local_completed() {
    local domain=$1 mode=$2 n=$3
    awk -v domain="$domain" -v phase="$mode" -v step="$step" \
        -v iteration="$feti_iteration" -v total="$n" '
        NF != 2 || seen[$1]++ { bad=1 }
        { v[$1]=$2 }
        END {
            c=v["CompletedSubsteps"]
            initial=(v["Operation"] == "PREPARE_LINEAR_INPUT" && v["Status"] == "RUNNING")
            completed=(v["Operation"] == "SUBSTEP" && v["Status"] == "COMPLETED")
            if (bad || v["Domain"] != domain || v["Phase"] != phase ||
                v["MacroStep"] != step || v["FETIIteration"] != iteration ||
                v["Substeps"] != total || c !~ /^(0|[1-9][0-9]*)$/ ||
                c+0 > total || v["Substep"] != c ||
                (c+0 == 0 && !initial) || (c+0 > 0 && !completed)) {
                print "Invalid local PH state: " FILENAME > "/dev/stderr"; exit 1
            }
            print c
        }' "$root/Time_PH_state_${domain}.dat"
}
# PH is orchestrated here. The generic linear solver knows only K, rhs and x.
solve_domain() {
    local domain=$1 mode=$2 rhs_exe n j completed
    local nvar="substeps_$domain" epsvar="eps_$domain" itvar="maxiter_$domain"
    n=${!nvar}
    local work="$folder/local_$domain" input="$folder/linear_${domain}.txt"
    local -a args=(-i "$root/domain_${domain}.txt")
    if [[ "$domain" == A ]]; then rhs_exe=libmesh_assemble_rhs_dyn__min_x_clamped
    else rhs_exe=libmesh_assemble_rhs_dyn__max_x_dirichlet; fi
    if [[ "$mode" == RECONSTRUCT ]]; then
        domain_action "$domain" "$mode" 0 0 RECONSTRUCT \
            "mpi_$domain" ./libmesh_update_init_cond --time-ph "${args[@]}" || return $?
        domain_progress "$domain" "$mode" 0 0 RECONSTRUCT COMPLETED || return $?
        return 0
    fi
    case "$mode" in FREE|LINKED|CORRECT) ;; *) return 1 ;; esac
    if [[ "$domain" == B && -n "$external_B" ]]; then
        local prefix terminal f
        case "$mode" in
            FREE) prefix=free_B_; terminal=ext_solver_u0_B_sys_sol_vec.petscvec;;
            LINKED) prefix=linked_work_B_; terminal=ext_solver_B_sys_sol_vec.petscvec;;
            CORRECT) prefix=linked_final_B_; terminal=ext_solver_B_sys_sol_vec.petscvec;;
        esac
        # Each external response starts afresh; never accept stale CG states.
        rm -f "$folder"/"$prefix"*.petscvec* "$folder/$terminal" "$folder/$terminal.info" || return $?
        domain_action B "$mode" "$n" 0 EXTERNAL_SOLVER \
            "$external_B" advance -i "$root/domain_B.txt" --mode "$mode" --step "$step" --iteration "$feti_iteration" || return $?
        for ((j=1;j<=n;j++)); do
            for f in disp vel acc; do
                domain_action B "$mode" "$n" 0 CHECK_EXTERNAL_OUTPUT require_vector "$folder/$prefix${j}_$f.petscvec" || return $?
            done
        done
        domain_action B "$mode" "$n" 0 CHECK_EXTERNAL_OUTPUT require_vector "$folder/$terminal" || return $?
        domain_progress B "$mode" "$n" "$n" SUBSTEP COMPLETED || return $?
        return 0
    fi
    domain_progress "$domain" "$mode" 0 0 PREPARE_LINEAR_INPUT RUNNING || return $?
    cat > "$input" <<EOF || { domain_progress "$domain" "$mode" 0 0 PREPARE_LINEAR_INPUT FAILED || :; return 1; }
SysMatrix $root/system_matrices/traction_model_${domain}_sys_mat.petscmat
SysRHSVector ${work}_rhs.petscvec
OutputBase $work
SysEps ${!epsvar}
SysIterDiv ${!itvar}
EOF
    # In libMesh 1.1.0 init("sys") sets the literal PETSc prefix "sys".
    # These are GENERIC PETSc runtime options, not PH arguments. Keep the
    # CG/Jacobi configuration of the validated local response solver.
    while :; do
        completed=$(read_local_completed "$domain" "$mode" "$n") || return $?
        if ((completed == n)); then break; fi
        j=$((completed+1))
        domain_action "$domain" "$mode" "$j" "$((j-1))" CLEAR_RHS \
            rm -f "${work}_rhs.petscvec" "${work}_rhs.petscvec.info" || return $?
        domain_action "$domain" "$mode" "$j" "$((j-1))" ASSEMBLE_RHS \
            "mpi_$domain" "./$rhs_exe" --time-ph "${args[@]}" || return $?
        domain_action "$domain" "$mode" "$j" "$((j-1))" CHECK_RHS \
            require_vector "${work}_rhs.petscvec" || return $?
        domain_action "$domain" "$mode" "$j" "$((j-1))" CLEAR_SOLUTION \
            rm -f "${work}_sys_sol_vec.petscvec" "${work}_sys_sol_vec.petscvec.info" || return $?
        domain_action "$domain" "$mode" "$j" "$((j-1))" SOLVE_LINEAR_SYSTEM \
            "mpi_$domain" ./libmesh_solve_linear_system -i "$input" \
            -sysksp_type cg -syspc_type jacobi -sysksp_norm_type unpreconditioned \
            -sysksp_atol 1e-50 -sysksp_initial_guess_nonzero false || return $?
        domain_action "$domain" "$mode" "$j" "$((j-1))" CHECK_SOLUTION \
            require_vector "${work}_sys_sol_vec.petscvec" || return $?
        domain_action "$domain" "$mode" "$j" "$((j-1))" UPDATE_NEWMARK \
            "mpi_$domain" ./libmesh_update_init_cond --time-ph "${args[@]}" || return $?
        domain_progress "$domain" "$mode" "$j" "$j" SUBSTEP COMPLETED || return $?
    done
}
# One process group per domain. A failed domain prevents interface updates.
# Always wait for BOTH groups. They never write the same files.
run_pair() {
    local mode=$1 sa=0 sb=0 pa pb
    # Reset BOTH snapshots before either worker starts (also in serial mode).
    domain_progress A "$mode" 0 0 WAIT WAITING >> "$folder/A_${mode}.log" 2>&1 || return $?
    domain_progress B "$mode" 0 0 WAIT WAITING >> "$folder/B_${mode}.log" 2>&1 || return $?
    if [[ "$parallel" == YES ]]; then
        solve_domain A "$mode" >> "$folder/A_${mode}.log" 2>&1 & pa=$!
        solve_domain B "$mode" >> "$folder/B_${mode}.log" 2>&1 & pb=$!
        wait "$pa" || sa=$?
        wait "$pb" || sb=$?
    else
        solve_domain A "$mode" >> "$folder/A_${mode}.log" 2>&1 || sa=$?
        solve_domain B "$mode" >> "$folder/B_${mode}.log" 2>&1 || sb=$?
    fi
    if [[ $sa != 0 || $sb != 0 ]]; then
        echo "PH $mode failed at macro step $step (A=$sa B=$sb). See $folder/*_${mode}.log" >&2
        return 1
    fi
}
run_interface() {
    local exe=$1
    local -a args=(-i "$root/interface.txt" --step "$step")
    if [[ "$exe" != CArl_Time_PH_iterate_finish ]]; then args=(--time-ph "${args[@]}"); fi
    # Only the steps that write a new convergence status may clear it.
    case "$exe" in CArl_FETI_setup_finish|CArl_FETI_iterate) rm -f "$folder/PH_interface_status.dat" ;; esac
    mpi_interface "./$exe" "${args[@]}" >> "$folder/interface.log" 2>&1 || {
        echo "PH $exe failed at macro step $step. See $folder/interface.log" >&2
        return 1
    }
}
initialize_results() {
cp "$initial_A"_disp.petscvec "$root/Results/coupled_solution_A_0.petscvec"
cp "$initial_B"_disp.petscvec "$root/Results/coupled_solution_B_0.petscvec"
if [[ -f "$initial_A"_disp.petscvec.info ]]; then cp "$initial_A"_disp.petscvec.info "$root/Results/coupled_solution_A_0.petscvec.info"; fi
if [[ -f "$initial_B"_disp.petscvec.info ]]; then cp "$initial_B"_disp.petscvec.info "$root/Results/coupled_solution_B_0.petscvec.info"; fi
}
publish_step() {
    # Publish only checked results. The correctors save in scratch first.
    for file in "$folder"/result_*.petscvec; do
        name=${file##*/}
        mv "$file" "$root/Results/${name#result_}"
        mv "$file.info" "$root/Results/${name#result_}.info"
    done
    cp "$folder/FETI_iter__phi__current.petscvec" "$root/Results/lambda_${step}.petscvec"
    cp "$folder/FETI_iter__phi__current.petscvec.info" "$root/Results/lambda_${step}.petscvec.info"
    cp "$folder/FETI_convergence.dat" "$root/Results/FETI_convergence_${step}.dat"
    printf '%s ' "$step" >> "$root/Results/PH_velocity_jump.dat"
    cat "$folder/PH_velocity_jump.dat" >> "$root/Results/PH_velocity_jump.dat"
    # The counter is the number of fully accepted macro steps, not of substeps.
    printf '%s\n' "$step" > "$root/Time_PH_state.dat.tmp"
    mv "$root/Time_PH_state.dat.tmp" "$root/Time_PH_state.dat"
    accepted=$step
    domain_progress A ACCEPTED "$substeps_A" "$substeps_A" ACCEPTED COMPLETED >> "$folder/A_RECONSTRUCT.log" 2>&1
    domain_progress B ACCEPTED "$substeps_B" "$substeps_B" ACCEPTED COMPLETED >> "$folder/B_RECONSTRUCT.log" 2>&1
    global_progress MACRO_STEP COMPLETED
    # Keep terminal states, final C_i^T Lambda, phi, convergence and logs for audit.
    # Iteration histories/free trajectories are no longer needed once accepted.
    rm -f "$folder"/local_*.petscvec* "$folder"/linked_work_*.petscvec* "$folder"/linked_final_*.petscvec* "$folder"/free_*.petscvec* "$folder"/FETI_iter__p__*.petscvec* "$folder"/FETI_iter__q__*.petscvec* \
        "$folder"/local_*.m "$folder"/free_*.m "$folder"/FETI_iter__p__*.m "$folder"/FETI_iter__q__*.m
}
# PBS workers reuse the above functions, without entering the LOCAL loop.
if [[ ${1:-} == --pbs-stage ]]; then
    shift
    source "$root/pbs_dispatch.sh"
    pbs_main "$@"
    exit 0
fi
# Assemble using the same PH input files before the first physical step.
if [[ ! -f "$root/prepared.ok" ]]; then bash "$root/prepare.sh"; fi
# A run is immutable after launch; no automatic restart or deletion of scratch.
mkdir "$root/run_started" || { echo 'Run already started. Use a fresh RunFolder.' >&2; exit 1; }
step=0; accepted=0; feti_iteration=0; feti_completed=0; global_phase=INITIALIZE
on_error() {
    local rc=$1
    global_progress "$global_phase" FAILED || :
    echo "PH stopped. Inspect scratch logs, Time_PH_progress.dat and Time_PH_state.dat; no automatic restart." >&2
    exit "$rc"
}
trap 'on_error "$?"' ERR
global_progress INITIALIZE RUNNING
initialize_results
for ((step=1;step<=nmacro;step++)); do
    folder="$root/scratch/step_$step"
    mkdir "$folder"
    echo "PH macro step $step / $nmacro (macro=$macro, m=$m)"
    feti_iteration=0; feti_completed=0
    global_progress FETI_SETUP_INIT RUNNING
    run_interface CArl_FETI_setup_init
    global_progress FREE RUNNING
    run_pair FREE
    global_progress FETI_SETUP_FINISH RUNNING
    run_interface CArl_FETI_setup_finish
    while :; do
        status=$(cat "$folder/PH_interface_status.dat")
        case "$status" in
            CONVERGED) break ;;
            ITERATING)
                feti_iteration=$((feti_completed+1))
                global_progress LINKED RUNNING
                run_pair LINKED
                global_progress FETI_ITERATE RUNNING
                run_interface CArl_FETI_iterate
                feti_completed=$feti_iteration
                global_progress FETI_ITERATE COMPLETED
                ;;
            *) echo "Invalid FETI status: $status" >&2; on_error 1 ;;
        esac
    done
    # The corrector uses the converged multiplier, not a new CG direction.
    feti_iteration=0
    global_progress FETI_SOLUTION RUNNING
    run_interface CArl_FETI_solution
    global_progress CORRECT RUNNING
    run_pair CORRECT
    global_progress RECONSTRUCT RUNNING
    run_pair RECONSTRUCT
    global_progress VERIFY RUNNING
    run_interface CArl_Time_PH_iterate_finish
    global_progress PUBLISH RUNNING
    publish_step
 done
 step=$nmacro
 global_progress FINISHED COMPLETED
 echo "Time_PH finished: $nmacro accepted macro steps."
)SH";
    check_stream(out,path);
}
} // namespace

int main(int argc,char** argv) {
    using namespace carl::time_ph;
    libMesh::LibMeshInit init(argc,argv);
    homemade_assert_msg(init.comm().size()==1,"Run PH setup with one MPI rank");
    libMesh::PerfLog perf_log("Time_PH setup");
    GetPot cmd(argc,argv),parser; input_file(cmd,parser);
    const std::string root=required(parser,"RunFolder"), fileA=required(parser,"TimeDiscretizationA"),fileB=required(parser,"TimeDiscretizationB");
    const std::string newmarkA=required(parser,"NewmarkParametersA"),newmarkB=required(parser,"NewmarkParametersB");
    homemade_assert_msg(root.find_first_of(" \t\n\r")==std::string::npos,"RunFolder must not contain whitespace (GetPot format)");
    const std::string scheduler=optional(parser,"ClusterSchedulerType","LOCAL");
    homemade_assert_msg(scheduler=="LOCAL" || scheduler=="PBS","PH supports LOCAL or PBS job mode");
    for(const char* key : {"MeshA","MeshB","MeshC","MeshWeight","WeightIndexes","PhysicalParametersA","PhysicalParametersB"}) {
        const std::string file=required(parser,key);
        std::ifstream check(file.c_str());
        homemade_assert_msg(check.good(),"Cannot open "+file);
    }
    const TimeGrid a=read_grid(fileA),b=read_grid(fileB);
    check_newmark(newmarkA); check_newmark(newmarkB);
    homemade_assert_msg(nearly_equal(a.t0,b.t0) && nearly_equal(a.dt*a.n,b.dt*b.n) && nearly_equal(a.t0+a.dt*a.n,b.t0+b.dt*b.n),"PH grids must have identical initial time and duration");
    const bool A_macro=a.n<=b.n; // Equal grids: A is time-macro by convention.
    const TimeGrid big=A_macro?a:b,small=A_macro?b:a;
    homemade_assert_msg(small.n%big.n==0,"PH requires integer subcycling ratio");
    const unsigned int m=small.n/big.n;
    homemade_assert_msg(nearly_equal(big.dt,small.dt*m),"Time steps are not commensurate");
    // The linear input file now belongs to the generic historical solver.
    // Validate its tolerances before generating the run, just as for the grids.
    for(const std::string& id : {std::string("A"),std::string("B")}) {
        const std::string eps_text=optional(parser,"SysEps"+id,"1e-11");
        const std::string iter_text=optional(parser,"SysIterDiv"+id,"5000");
        std::size_t used=0;
        const double eps=std::stod(eps_text,&used);
        homemade_assert_msg(used==eps_text.size() && std::isfinite(eps) && eps>0. && eps<1.,"Invalid SysEps"+id);
        const int it=std::stoi(iter_text,&used);
        homemade_assert_msg(used==iter_text.size() && it>0,"Invalid SysIterDiv"+id);
    }
    // Validate the remaining mandatory spatial keys before creating any run folder.
    for(const char* key : {"SystemTypeA","SystemTypeB","BoundaryTypeA","BoundaryTypeB","CouplingWidth","CouplingRigidity"})
        required(parser,key);
    const std::string box_map=optional(parser,"CouplingBoxMediatorMap","");
    if(!box_map.empty()) {
        std::ifstream check(box_map.c_str());
        homemade_assert_msg(check.good(),"Cannot open CouplingBoxMediatorMap: "+box_map);
    }
    const std::string external=optional(parser,"ExternalSolverB","");
    if(!external.empty()) {
        // No silent fallback to a FEM solver when an external solver was requested.
        homemade_assert_msg(!box_map.empty(),"ExternalSolverB needs CouplingBoxMediatorMap");
        homemade_assert_msg(A_macro,"Experimental external B requires A=macro, B=micro");
        homemade_assert_msg(required(parser,"BoundaryTypeB")=="NONE","External B currently supports no physical B load");
        homemade_assert_msg(external[0]=='/' && ::access(external.c_str(),X_OK)==0,"ExternalSolverB must be an executable absolute path");
        const std::string caseB=required(parser,"SEMCaseB");
        struct stat st;
        homemade_assert_msg(caseB[0]=='/' && ::stat(caseB.c_str(),&st)==0 && S_ISDIR(st.st_mode),"SEMCaseB must be an existing absolute directory");
        homemade_assert_msg(optional(parser,"ExternalSolverBValidated","NO")=="YES","External B not validated: validate solver response, time grid and PH operator before enabling");
    }
    if(scheduler=="PBS") {
        const std::string common=required(parser,"ScriptFile");
        std::ifstream in(common.c_str()); homemade_assert_msg(in.good(),"Cannot open PBS common script: "+common);
        const std::string dispatch=optional(parser,"PBSDispatcherFile","../examples/scripts/Time_PH_PBS_dispatch.sh");
        std::ifstream helper(dispatch.c_str()); homemade_assert_msg(helper.good(),"Cannot open PBS dispatcher: "+dispatch);
    }
    std::cout<<"PH grids checked: A dt="<<a.dt<<", B dt="<<b.dt
             <<", time-macro="<<(A_macro?"A":"B")<<", time-micro="<<(A_macro?"B":"A")
             <<", m="<<m<<", macro steps="<<big.n<<std::endl;
    char cwd[4096]; homemade_assert_msg(::getcwd(cwd,sizeof(cwd))!=NULL,"Cannot determine working directory");
    make_new_directory(root); make_new_directory(root+"/scratch"); make_new_directory(root+"/Results");
    make_new_directory(root+"/system_matrices"); make_new_directory(root+"/system_initial_conditions");
    make_new_directory(root+"/intersection"); make_new_directory(root+"/coupling_matrices");
    make_new_directory(root+"/inputs");
    snapshot_file(fileA,root+"/inputs/Time_discretization_A.dat");
    snapshot_file(fileB,root+"/inputs/Time_discretization_B.dat");
    snapshot_file(newmarkA,root+"/inputs/Newmark_A.dat");
    snapshot_file(newmarkB,root+"/inputs/Newmark_B.dat");
    write_domain(parser,root,"A",root+"/inputs/Time_discretization_A.dat",root+"/inputs/Newmark_A.dat",!A_macro,m);
    write_domain(parser,root,"B",root+"/inputs/Time_discretization_B.dat",root+"/inputs/Newmark_B.dat",A_macro,m);
    write_interface(parser,root,A_macro,m,big.n);
    write_preparation(parser,root,cwd);
    write_driver(parser,root,big.n,m,A_macro,cwd);
    {
        std::ofstream state((root+"/Time_PH_state.dat").c_str()); state<<"0\n"; check_stream(state,"Time_PH_state.dat");
        std::ofstream progress((root+"/Time_PH_progress.dat").c_str());
        progress<<"MacroStep 0\nMacroSteps "<<big.n<<"\nAcceptedMacroSteps 0\nPhase SETUP\nFETIIteration 0\nCompletedFETIIterations 0\nStatus WAITING\nUpdatedUTC -\n";
        check_stream(progress,"Time_PH_progress.dat");
        for(const std::string& id : {std::string("A"),std::string("B")}) {
            const bool is_macro=(id=="A")==A_macro;
            const std::string file="Time_PH_state_"+id+".dat";
            std::ofstream local((root+"/"+file).c_str());
            local<<"Domain "<<id<<"\nTimeRole "<<(is_macro?"MACRO":"MICRO")<<"\nMacroStep 0\nMacroSteps "<<big.n
                 <<"\nPhase SETUP\nFETIIteration 0\nSubstep 0\nSubsteps "<<(is_macro?1:m)
                 <<"\nCompletedSubsteps 0\nLocalTimeStep 0\nOperation WAIT\nStatus WAITING\nUpdatedUTC -\n";
            check_stream(local,file);
        }
        std::ofstream meta((root+"/Time_PH_grids.dat").c_str());
        meta<<std::setprecision(17)<<"A "<<a.t0<<' '<<a.dt<<' '<<a.n<<"\nB "<<b.t0<<' '<<b.dt<<' '<<b.n<<"\nMacro "<<(A_macro?"A":"B")<<"\nMicro "<<(A_macro?"B":"A")<<"\nSubcycling "<<m<<'\n'; check_stream(meta,"Time_PH_grids.dat");
    }
    std::cout<<"PH: time-macro="<<(A_macro?"A":"B")<<", m="<<m<<", macro steps="<<big.n<<std::endl;
    if(scheduler=="PBS") {
        make_new_directory(root+"/pbs"); make_new_directory(root+"/pbs/logs");
        { std::ofstream jobs((root+"/pbs/jobs.log").c_str()); check_stream(jobs,"pbs/jobs.log"); }
        snapshot_file(optional(parser,"PBSDispatcherFile","../examples/scripts/Time_PH_PBS_dispatch.sh"),root+"/pbs_dispatch.sh");
        const std::string pbs_path=root+"/run.pbs";
        const std::string common=required(parser,"ScriptFile");
        std::ifstream in(common.c_str()); homemade_assert_msg(in.good(),"Cannot open PBS common script: " + common);
        std::ofstream out(pbs_path.c_str());
        out<<"#!/bin/bash\n#PBS -S /bin/bash\n#PBS -r n\n#PBS -N PH_prepare\n"<<in.rdbuf()<<"\nset -e\ncd "<<shell_quote(cwd)<<"\nexec bash "<<shell_quote(root+"/run.sh")<<" --pbs-stage \"${PH_STAGE:-PREPARE}\" \"${PH_STEP:-0}\" \"${PH_ITER:-0}\"\n";
        check_stream(out,pbs_path);
        std::cout<<"qsub "<<shell_quote(pbs_path)<<std::endl;
    } else std::cout<<"bash "<<shell_quote(root+"/run.sh")<<std::endl;
    return 0;
}
