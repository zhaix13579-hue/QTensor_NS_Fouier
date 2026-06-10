function diag = test_BE2_periodic_runtime_scaling_report()
%TEST_BE2_PERIODIC_RUNTIME_SCALING_REPORT Synthetic n8/n16/n32 rows.
    rows = [profile_row(8, 1.4, 9, 9), ...
        profile_row(16, 5.4, 11, 9), profile_row(32, 18.7, 16, 8)];
    out = fullfile(tempdir, 'be2_round44_scaling');
    scaling = BE2_periodic_runtime_scaling_report(rows, ...
        struct('export_dir', out));
    legal = ["runtime_scaling_profile_generated", ...
        "runtime_scaling_limited_by_missing_data", ...
        "runtime_scaling_indicates_closure_hotspot", ...
        "runtime_scaling_indicates_gmres_hotspot", ...
        "runtime_scaling_indicates_export_hotspot", "unresolved"];
    if ~any(scaling.conclusion == legal) || isempty(scaling.hotspot_rank)
        error('test_BE2_periodic_runtime_scaling_report:BadScaling', ...
            'bad scaling report.');
    end
    if contains(string(scaling.estimated_scaling_notes), ...
            "production validated")
        error('test_BE2_periodic_runtime_scaling_report:BadClaim', ...
            'scaling report made a production validation claim.');
    end
    diag = struct();
    diag.grid_levels = scaling.grid_levels;
    diag.runtime_ratio = scaling.runtime_ratio;
    diag.hotspot_rank = scaling.hotspot_rank;
    diag.conclusion = scaling.conclusion;
end

function s = profile_row(n, runtime_per_step, gmres, closure_iter)
    s = struct();
    s.case_name = "synthetic_n" + string(n);
    s.Nx = n;
    s.Ny = n;
    s.runtime_per_step = runtime_per_step;
    s.mean_gmres_iterations = gmres;
    s.max_gmres_iterations = gmres;
    s.max_closure_iter = closure_iter;
    s.max_closure_grad_norm = 1.0e-6;
end
