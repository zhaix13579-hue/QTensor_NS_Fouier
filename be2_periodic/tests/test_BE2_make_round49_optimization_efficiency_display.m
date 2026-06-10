function diag = test_BE2_make_round49_optimization_efficiency_display()
%TEST_BE2_MAKE_ROUND49_OPTIMIZATION_EFFICIENCY_DISPLAY Export table smoke.
    out = fullfile(tempdir, 'be2_round49_display');
    bench = fake_bench();
    eq = struct('reason', "round49_optimizations_equivalent");
    display = BE2_make_round49_optimization_efficiency_display(eq, bench, ...
        struct('export_dir', out));
    recs = string({display.rows.recommendation});
    legal = ["recommend_next_round", "keep_experimental", ...
        "disabled_not_equivalent", "parallel_backend_unavailable", ...
        "no_speedup", "inconclusive"];
    if exist(display.md_path, 'file') ~= 2 || ...
            exist(display.csv_path, 'file') ~= 2 || ...
            exist(display.tex_path, 'file') ~= 2 || ...
            any(~ismember(recs, legal)) || ...
            ~contains(fileread(display.md_path), ...
            'All runtime comparisons are MATLAB bounded benchmark results')
        error('test_BE2_make_round49_optimization_efficiency_display:Failed', ...
            'Round 49 efficiency display generation failed.');
    end
    diag = struct('row_count', numel(display.rows), ...
        'md_exists', exist(display.md_path, 'file') == 2, ...
        'recommendation_case2', display.rows(2).recommendation);
end

function bench = fake_bench()
    rows = repmat(empty_row(), 2, 1);
    rows(1).name = "baseline";
    rows(1).enabled_flags = strings(0, 1);
    rows(1).success = true;
    rows(1).equivalence_pass = true;
    rows(1).runtime_total = 10;
    rows(1).runtime_per_step = 5;
    rows(1).closure_time = 4;
    rows(1).jvp_time = 2;
    rows(1).gmres_time = 1.5;
    rows(1).residual_time = 2.5;
    rows(1).speedup_vs_baseline = 1;
    rows(2) = rows(1);
    rows(2).name = "gmres_shape_buffers_only";
    rows(2).enabled_flags = "gmres_shape_buffers";
    rows(2).runtime_total = 8;
    rows(2).runtime_per_step = 4;
    rows(2).speedup_vs_baseline = 1.25;
    rows(2).memory_extra_estimate = 3072;
    bench = struct('rows', rows, ...
        'closure_backend_reason', "closure_parfor_equivalent");
end

function row = empty_row()
    row = struct('name', "", 'enabled_flags', strings(0, 1), ...
        'success', false, 'reason', "completed", ...
        'equivalence_pass', false, 'runtime_total', NaN, ...
        'runtime_per_step', NaN, 'closure_time', 0, 'jvp_time', 0, ...
        'gmres_time', 0, 'residual_time', 0, ...
        'speedup_vs_baseline', NaN, 'memory_extra_estimate', 0);
end
