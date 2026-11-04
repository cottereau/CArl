#!/bin/bash
# =============================================================================
# CArl - Coupled Dynamic Tutorial Launcher (local / Docker)
# Example: coupled_dynamic, 1k mesh
#
# Usage (inside the container):
#   cd /opt/CArl/build/bin
#   bash /opt/CArl/Cpp/examples/coupled_dynamic/scripts/run_coupled_dynamic.sh
#
# Or from outside the container:
#   docker exec -it carl bash /opt/CArl/Cpp/examples/coupled_dynamic/scripts/run_coupled_dynamic.sh
# =============================================================================

set -e  # exit on any error

# -----------------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------------

NP=4                          # number of MPI processes
BIN_DIR=/opt/CArl/build/bin   # CArl executables
EXAMPLE_DIR=/opt/CArl/Cpp/examples/coupled_dynamic

# Time integration parameters
DELTAT=0.25
N_TIMESTEPS=20
WRITE_INTERVAL=1
SOLVER_QUIET=false
REL_STEP_TOL=1e-3
REL_RES_TOL=1e-3

COMMON_OPTIONS="write_interval=${WRITE_INTERVAL} solver_quiet=${SOLVER_QUIET} relative_step_tolerance=${REL_STEP_TOL} relative_residual_tolerance=${REL_RES_TOL}"
PETSC_OPTIONS="-ksp_type cg -pc_type jacobi"
DYN_OPTIONS="deltat=${DELTAT} n_timesteps=${N_TIMESTEPS} time_solver=newmark ${COMMON_OPTIONS} ${PETSC_OPTIONS}"

# Colour output helpers
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
RED='\033[0;31m'
NC='\033[0m'

log()  { echo -e "${GREEN}[$(date '+%H:%M:%S')] $*${NC}"; }
warn() { echo -e "${YELLOW}[$(date '+%H:%M:%S')] WARNING: $*${NC}"; }
die()  { echo -e "${RED}[$(date '+%H:%M:%S')] ERROR: $*${NC}"; exit 1; }

# -----------------------------------------------------------------------------
# Sanity checks
# -----------------------------------------------------------------------------

log "Checking environment..."
[ -d "${BIN_DIR}" ]     || die "Binary directory not found: ${BIN_DIR}"
[ -d "${EXAMPLE_DIR}" ] || die "Example directory not found: ${EXAMPLE_DIR}"

for exe in CArl_build_intersections \
           CArl_assemble_coupling \
           CArl_loop_dyn_setup \
           CArl_loop_dyn_pre_Alink \
           CArl_loop_dyn_pre_Blink \
           CArl_loop_dyn_Alink \
           CArl_loop_dyn_Blink \
           CArl_loop_dyn_coupling \
           CArl_loop_dyn_Afree \
           CArl_loop_dyn_Bfree; do
  [ -x "${BIN_DIR}/${exe}" ] || warn "Executable not found or not built: ${exe}"
done

cd "${BIN_DIR}"
log "Working directory: $(pwd)"

# -----------------------------------------------------------------------------
# Step 0 - Create output directories
# -----------------------------------------------------------------------------

log "Creating output directories..."
mkdir -p "${EXAMPLE_DIR}/intersection/output/inter_1k"
mkdir -p "${EXAMPLE_DIR}/FETI_solver/brick_dynamic_1k/system_matrices"
mkdir -p "${EXAMPLE_DIR}/FETI_solver/brick_dynamic_1k/coupling_matrices"
mkdir -p "${EXAMPLE_DIR}/FETI_solver/brick_dynamic_1k/scratch_folder"
mkdir -p "${EXAMPLE_DIR}/FETI_solver/brick_dynamic_1k/coupled_solution"

# -----------------------------------------------------------------------------
# Step 1 - Build intersections
# -----------------------------------------------------------------------------

log "Step 1/5 - Building intersections (CArl_build_intersections)..."
mpirun --allow-run-as-root -np ${NP} \
  ${BIN_DIR}/CArl_build_intersections \
  -i ${EXAMPLE_DIR}/intersection/inter_dynamic_1k.txt \
  || die "CArl_build_intersections failed"
log "Step 1 complete."

# -----------------------------------------------------------------------------
# Step 2 - Assemble external dynamic solvers (model A and B)
# -----------------------------------------------------------------------------

log "Step 2/5 - Assembling dynamic model A..."
mpirun --allow-run-as-root -np ${NP} \
  ${BIN_DIR}/libmesh_assemble_lin_homogeneous__min_x_clamped_dyn \
  -i ${EXAMPLE_DIR}/FETI_solver/brick_dynamic_1k/assemble_brick_dynamic_A_1k.txt \
  ${DYN_OPTIONS} \
  || die "Assembly of model A failed"

log "Assembling dynamic model B..."
mpirun --allow-run-as-root -np ${NP} \
  ${BIN_DIR}/libmesh_assemble_lin_homogeneous__min_x_clamped_dyn \
  -i ${EXAMPLE_DIR}/FETI_solver/brick_dynamic_1k/assemble_brick_dynamic_B_1k.txt \
  ${DYN_OPTIONS} \
  || die "Assembly of model B failed"
log "Step 2 complete."

# -----------------------------------------------------------------------------
# Step 3 - Assemble coupling matrices
# -----------------------------------------------------------------------------

log "Step 3/5 - Assembling coupling matrices (CArl_assemble_coupling)..."
mpirun --allow-run-as-root -np ${NP} \
  ${BIN_DIR}/CArl_assemble_coupling \
  -i ${EXAMPLE_DIR}/FETI_solver/assemble_coupling_1k.txt \
  || die "CArl_assemble_coupling failed"
log "Step 3 complete."

# -----------------------------------------------------------------------------
# Step 4 - Dynamic loop setup
# -----------------------------------------------------------------------------

log "Step 4/5 - Dynamic loop setup (CArl_loop_dyn_setup)..."
mpirun --allow-run-as-root -np ${NP} \
  ${BIN_DIR}/CArl_loop_dyn_setup \
  -i ${EXAMPLE_DIR}/FETI_solver/LOCAL_setup_FETI_solver_1k.txt \
  || die "CArl_loop_dyn_setup failed"
log "Step 4 complete."

# -----------------------------------------------------------------------------
# Step 5 - Dynamic time loop
# -----------------------------------------------------------------------------

log "Step 5/5 - Running dynamic time loop (${N_TIMESTEPS} timesteps, dt=${DELTAT})..."

for (( STEP=0; STEP<N_TIMESTEPS; STEP++ )); do
  log "  Timestep $((STEP+1))/${N_TIMESTEPS}..."

  mpirun --allow-run-as-root -np ${NP} ${BIN_DIR}/CArl_loop_dyn_pre_Alink \
    -i ${EXAMPLE_DIR}/FETI_solver/LOCAL_setup_FETI_solver_1k.txt \
    || die "CArl_loop_dyn_pre_Alink failed at step ${STEP}"

  mpirun --allow-run-as-root -np ${NP} ${BIN_DIR}/CArl_loop_dyn_pre_Blink \
    -i ${EXAMPLE_DIR}/FETI_solver/LOCAL_setup_FETI_solver_1k.txt \
    || die "CArl_loop_dyn_pre_Blink failed at step ${STEP}"

  mpirun --allow-run-as-root -np ${NP} ${BIN_DIR}/CArl_loop_dyn_Alink \
    -i ${EXAMPLE_DIR}/FETI_solver/LOCAL_setup_FETI_solver_1k.txt \
    || die "CArl_loop_dyn_Alink failed at step ${STEP}"

  mpirun --allow-run-as-root -np ${NP} ${BIN_DIR}/CArl_loop_dyn_Blink \
    -i ${EXAMPLE_DIR}/FETI_solver/LOCAL_setup_FETI_solver_1k.txt \
    || die "CArl_loop_dyn_Blink failed at step ${STEP}"

  mpirun --allow-run-as-root -np ${NP} ${BIN_DIR}/CArl_loop_dyn_coupling \
    -i ${EXAMPLE_DIR}/FETI_solver/LOCAL_setup_FETI_solver_1k.txt \
    || die "CArl_loop_dyn_coupling failed at step ${STEP}"

  mpirun --allow-run-as-root -np ${NP} ${BIN_DIR}/CArl_loop_dyn_Afree \
    -i ${EXAMPLE_DIR}/FETI_solver/LOCAL_setup_FETI_solver_1k.txt \
    || die "CArl_loop_dyn_Afree failed at step ${STEP}"

  mpirun --allow-run-as-root -np ${NP} ${BIN_DIR}/CArl_loop_dyn_Bfree \
    -i ${EXAMPLE_DIR}/FETI_solver/LOCAL_setup_FETI_solver_1k.txt \
    || die "CArl_loop_dyn_Bfree failed at step ${STEP}"

done

log "Step 5 complete."

# -----------------------------------------------------------------------------
# Done
# -----------------------------------------------------------------------------

log "======================================================"
log " CArl coupled dynamic tutorial completed successfully!"
log " Results in:"
log "   ${EXAMPLE_DIR}/FETI_solver/brick_dynamic_1k/coupled_solution/"
log "======================================================"
