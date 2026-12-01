dim = 3;
run_name = "Barre_B_Arlequin_zero_load";
ngll = 5;
sim_time = 0.00287084;
mesh_file = "mesh4spec";
mat_file = "material.input";
fmax = 6000.0;
snapshots {
    save_snap = true;
    snap_interval = 0.0000358855;
    select all;
};
save_traces = true;
traces_format = hdf5;
prorep = false;
prorep_iter = 0;
# No sources; the future adapter must inject PH nodal forces.
time_scheme {
    accel_scheme = false;
    veloc_scheme = true;
    alpha = 0.5;
    beta = 0.5;
    gamma = 1.0;
    courant = 0.2;
};
amortissement { nsolids = 0; };
capteurs "Barre" {
    type = points;
    file = "stations.txt";
    period = 1;
};
out_variables { dis = 1; vel = 1; acc = 1; };
