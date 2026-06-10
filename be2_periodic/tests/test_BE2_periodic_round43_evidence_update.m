function diag = test_BE2_periodic_round43_evidence_update()
%TEST_BE2_PERIODIC_ROUND43_EVIDENCE_UPDATE Round 43 archive update.
    out = fullfile(tempdir, 'be2_round43_evidence_update');
    case16long = synthetic_case("n16", 16, "completed", ...
        "n16_bounded_long_run_passed");
    case32ext = synthetic_case("n32", 32, "completed", ...
        "n32_capped_extended_completed");
    trend = struct('conclusion', ...
        "cross_grid_diagnostics_stable_in_bounded_runs");
    archive43 = BE2_periodic_round43_evidence_update(struct( ...
        'export_dir', out, 'case16long', case16long, ...
        'case32ext', case32ext, 'trend', trend));
    if exist(archive43.markdown_path, 'file') ~= 2 || ...
            exist(archive43.mat_path, 'file') ~= 2
        error('test_BE2_periodic_round43_evidence_update:MissingFile', ...
            'archive update files were not generated.');
    end
    txt = lower(fileread(archive43.markdown_path));
    required = {'n8_extended_long_run_status', ...
        'n16_bounded_long_run_status', 'n32_archive_status', ...
        'n32_capped_extended_status', 'cross_grid_trend_status', ...
        'limitations'};
    for k = 1:numel(required)
        if ~contains(txt, required{k})
            error('test_BE2_periodic_round43_evidence_update:MissingText', ...
                'archive update missing %s.', required{k});
        end
    end
    if archive43.production_validated || ~archive43.pressure_diagnostic_only
        error('test_BE2_periodic_round43_evidence_update:BadPolicy', ...
            'archive policy fields are incorrect.');
    end

    diag = struct();
    diag.markdown_exists = exist(archive43.markdown_path, 'file') == 2;
    diag.n16_status = archive43.n16_bounded_long_run_status;
    diag.n32_extended_status = archive43.n32_capped_extended_status;
    diag.production_validated = archive43.production_validated;
end

function s = synthetic_case(name, n, status, conclusion)
    s = struct();
    s.case_name = string(name);
    s.Nx = n;
    s.Ny = n;
    s.status = string(status);
    s.success = true;
    s.reason = "completed";
    s.conclusion = string(conclusion);
    s.num_steps_requested = 4;
    s.num_steps_completed = 4;
    s.runtime_total = 1;
    s.runtime_per_step = 0.25;
    s.max_div_after_projection = 1.0e-7;
    s.min_q_margin = 0.3;
    s.threshold_pass = true;
end
