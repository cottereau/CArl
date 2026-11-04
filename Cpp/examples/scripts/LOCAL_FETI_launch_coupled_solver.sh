#!/bin/bash

#mpirun -np -n 4 ./CArl_FETI_setup_init -i ../examples/coupled_static_traction_test/FETI_solver/brick_traction_1k/LOCAL_setup_FETI_solver_1k.txt
mpirun --allow-run-as-root -n 4 ./CArl_FETI_setup_init -i ../examples/coupled_static_traction_test/FETI_solver/brick_traction_1k/LOCAL_setup_FETI_solver_1k.txt
