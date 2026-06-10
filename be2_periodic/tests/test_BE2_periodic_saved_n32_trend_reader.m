function diag = test_BE2_periodic_saved_n32_trend_reader()
%TEST_BE2_PERIODIC_SAVED_N32_TREND_READER Synthetic saved rows.
    rows = [synthetic_row("n32_a", 4, 16, 0), ...
        synthetic_row("n32_b", 8, 18, 0), ...
        synthetic_row("n16_ignore", 8, 5, 0)];
    out = fullfile(tempdir, 'be2_round44_trend_reader');
    trend = BE2_periodic_saved_n32_trend_reader(rows, ...
        struct('export_dir', out));
    legal = ["n32_saved_trends_stable", ...
        "n32_saved_trends_show_runtime_growth", ...
        "n32_saved_trends_show_diagnostic_degradation", ...
        "n32_saved_trends_incomplete", "unresolved"];
    if ~any(trend.conclusion == legal) || trend.run_count ~= 2
        error('test_BE2_periodic_saved_n32_trend_reader:BadTrend', ...
            'trend reader summary invalid.');
    end
    missing = BE2_periodic_saved_n32_trend_reader( ...
        fullfile(out, 'missing_n32.csv'), struct('export_dir', out));
    if missing.conclusion ~= "n32_saved_trends_incomplete"
        error('test_BE2_periodic_saved_n32_trend_reader:MissingBad', ...
            'missing files were not handled.');
    end
    diag = struct();
    diag.source_file_count = trend.source_file_count;
    diag.run_count = trend.run_count;
    diag.conclusion = trend.conclusion;
    diag.missing_conclusion = missing.conclusion;
end

function s = synthetic_row(name, steps, runtime_per_step, failures)
    s = struct();
    s.case_name = name;
    s.Nx = 32;
    s.Ny = 32;
    if contains(name, "n16")
        s.Nx = 16;
        s.Ny = 16;
    end
    s.total_steps_completed = steps;
    s.runtime_per_step = runtime_per_step;
    s.max_div_after_projection = 1.0e-10;
    s.min_q_margin = 0.3;
    s.max_closure_iter = 8;
    s.max_gmres_iterations = 16;
    s.closure_failure_count = failures;
    s.newton_failure_count = 0;
    s.success = failures == 0;
    s.reason = "completed";
    s.conclusion = "synthetic";
end
