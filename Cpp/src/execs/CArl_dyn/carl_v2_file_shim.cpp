// ===========================================================================
//  carl_v2_file_shim: romain-Time-PH-clean compatible CLI bridge
//  Bridges PETSc mediator-space vectors (in/out) to a resident V2 host running
//  under --transport file:<spool> via CArl-owned C_B (zero C_B in host!).
//
//  Usage:
//    carl_v2_file_shim --spool <dir> --model <1|2> --cb_bin <cb_sem.bin>
//                      --cb_mat <coupling_matrix_micro_band.petscmat>
//                      --nsub <m> --dt <dT> --cmd <prepare|FREE|LINKED|CORRECT|STOP>
//                      [--in <p.petscvec>] [--out <v.petscvec>] [--step <n>] [--iter <k>]
// ===========================================================================
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

#include <mpi.h>
#include <petscmat.h>
#include <petscvec.h>

#include "carl_ph_server.h"

namespace {
void load_cb_xyz(const std::string &cb_bin, int32_t &L, int64_t &NB, std::vector<double> &XB) {
    FILE *fp = std::fopen(cb_bin.c_str(), "rb");
    if (!fp) { std::cerr << "[file-shim] cannot open " << cb_bin << "\n"; MPI_Abort(MPI_COMM_WORLD, 1); }
    int32_t magic = 0, n_nodes = 0;
    int64_t nnz = 0;
    if (std::fread(&magic, 4, 1, fp) != 1 || magic != 20260501 ||
        std::fread(&L, 4, 1, fp) != 1 || std::fread(&n_nodes, 4, 1, fp) != 1 ||
        std::fread(&nnz, 8, 1, fp) != 1) {
        std::cerr << "[file-shim] corrupt cb_sem.bin\n"; MPI_Abort(MPI_COMM_WORLD, 1);
    }
    NB = n_nodes;
    XB.resize(static_cast<size_t>(3 * NB));
    if (std::fread(XB.data(), sizeof(double), static_cast<size_t>(3 * NB), fp) != static_cast<size_t>(3 * NB)) {
        std::cerr << "[file-shim] truncated xyz in cb_sem.bin\n"; MPI_Abort(MPI_COMM_WORLD, 1);
    }
    std::fclose(fp);
}
} // namespace

int main(int argc, char **argv) {
    PetscInitialize(&argc, &argv, nullptr, nullptr);

    char spool[1024] = "", cb_bin[1024] = "", cb_mat[1024] = "";
    char cmd[64] = "prepare", in_vec[1024] = "", out_vec[1024] = "";
    PetscInt model_id = 2, nsub = 8, step_n = 0, iter_k = 0;
    PetscReal dT = 2e-3;

    PetscOptionsGetString(NULL, NULL, "-spool",  spool,   sizeof(spool),   NULL);
    PetscOptionsGetString(NULL, NULL, "-cb_bin", cb_bin,  sizeof(cb_bin),  NULL);
    PetscOptionsGetString(NULL, NULL, "-cb_mat", cb_mat,  sizeof(cb_mat),  NULL);
    PetscOptionsGetString(NULL, NULL, "-cmd",    cmd,     sizeof(cmd),     NULL);
    PetscOptionsGetString(NULL, NULL, "-in",     in_vec,  sizeof(in_vec),  NULL);
    PetscOptionsGetString(NULL, NULL, "-out",    out_vec, sizeof(out_vec), NULL);
    PetscOptionsGetInt(NULL, NULL, "-model", &model_id, NULL);
    PetscOptionsGetInt(NULL, NULL, "-nsub",  &nsub,     NULL);
    PetscOptionsGetInt(NULL, NULL, "-step",  &step_n,   NULL);
    PetscOptionsGetInt(NULL, NULL, "-iter",  &iter_k,   NULL);
    PetscOptionsGetReal(NULL, NULL, "-dt",   &dT,       NULL);

    std::string tr = std::string("file:") + spool;
    MPI_Comm carl_comm = MPI_COMM_NULL;
    carl_ph_srv_t *srv = nullptr;
    carl_ph_srv_open(PETSC_COMM_WORLD, tr.c_str(), &carl_comm, &srv);

    int32_t L = 0;
    int64_t NB = 0;
    std::vector<double> XB;
    load_cb_xyz(cb_bin, L, NB, XB);
    std::vector<double> alpha(static_cast<size_t>(nsub));
    for (int j = 0; j < nsub; ++j) alpha[static_cast<size_t>(j)] = (double)(j + 1) / (double)nsub;

    std::vector<double> MB(static_cast<size_t>(3 * NB), 0.0);
    int has_m = 0;
    carl_ph_srv_band(srv, (int)model_id, NB, XB.data(), 1e-5, (int32_t)nsub, alpha.data(), dT, MB.data(), &has_m);

    std::string scmd(cmd);
    if (scmd == "STOP") {
        carl_ph_srv_stop_model(srv, (int)model_id);
    } else if (scmd == "FREE" || scmd == "LINKED" || scmd == "CORRECT") {
        Mat CB;
        PetscViewer vw;
        PetscViewerBinaryOpen(carl_comm, cb_mat, FILE_MODE_READ, &vw);
        MatCreate(carl_comm, &CB); MatSetType(CB, MATMPIAIJ); MatLoad(CB, vw);
        PetscViewerDestroy(&vw);

        Vec pL, fB, vB, yL;
        MatCreateVecs(CB, &fB, &pL);
        VecDuplicate(fB, &vB); VecDuplicate(pL, &yL);

        std::vector<double> f_host(static_cast<size_t>(3 * NB), 0.0);
        std::vector<double> v_host(static_cast<size_t>(3 * NB), 0.0);

        int mode = (scmd == "FREE") ? CARL_FREE : (scmd == "LINKED") ? CARL_LINKED : CARL_CORRECT;
        if (mode != CARL_FREE && in_vec[0] != '\0') {
            PetscViewerBinaryOpen(carl_comm, in_vec, FILE_MODE_READ, &vw);
            VecLoad(pL, vw);
            PetscViewerDestroy(&vw);
            MatMultTranspose(CB, pL, fB);
            const PetscScalar *a; VecGetArrayRead(fB, &a);
            PetscInt nloc; VecGetLocalSize(fB, &nloc);
            for (PetscInt i = 0; i < nloc; ++i) f_host[static_cast<size_t>(i)] = PetscRealPart(a[i]);
            VecRestoreArrayRead(fB, &a);
        }

        carl_ph_srv_pass(srv, (int)model_id, mode, step_n, (int32_t)iter_k, CARL_FLAG_NONE,
                         mode == CARL_FREE ? nullptr : f_host.data(), v_host.data());

        PetscScalar *va; VecGetArrayWrite(vB, &va);
        PetscInt nloc; VecGetLocalSize(vB, &nloc);
        for (PetscInt i = 0; i < nloc; ++i) va[i] = v_host[static_cast<size_t>(i)];
        VecRestoreArrayWrite(vB, &va);
        MatMult(CB, vB, yL);

        if (out_vec[0] != '\0') {
            PetscViewerBinaryOpen(carl_comm, out_vec, FILE_MODE_WRITE, &vw);
            VecView(yL, vw);
            PetscViewerDestroy(&vw);
        }
        VecDestroy(&pL); VecDestroy(&fB); VecDestroy(&vB); VecDestroy(&yL);
        MatDestroy(&CB);
    }

    carl_ph_srv_close(&srv);
    PetscFinalize();
    return 0;
}
