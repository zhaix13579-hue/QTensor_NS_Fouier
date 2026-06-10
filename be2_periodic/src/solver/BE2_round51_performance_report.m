function summary = BE2_round51_performance_report( ...
        pbench32, jaudit, jreport, presult, display, opts)
%BE2_ROUND51_PERFORMANCE_REPORT Export Chinese Round 51 report bundle.
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    out_root = get_value(opts, 'export_dir', default_export_dir());
    out_dir = fullfile(out_root, 'round51');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    summary = struct();
    summary.performance_report = fullfile(out_dir, 'performance_report.md');
    summary.periodic_solver_round51_summary = fullfile(out_root, ...
        'periodic_solver_round51_summary.md');
    summary.production_validated = false;
    summary.pressure_diagnostic_only = true;
    write_performance(summary.performance_report, pbench32, jaudit, ...
        jreport, presult, display);
    write_solver_summary(summary.periodic_solver_round51_summary, ...
        pbench32, jaudit, presult);
end

function write_performance(path, pbench32, jaudit, jreport, presult, display)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 51 性能与求解器原型报告\n\n');
    fprintf(fid, '本轮围绕 closure/M4tensor 并行、expanded pointwise JVP 和 P0 右预条件 GMRES smoke 展开。所有优化仍为 default-off 或显式 benchmark/smoke 路径。\n\n');
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n');
    fprintf(fid, '- `interface_note`: %s\n\n', char(pbench32.interface_note));
    fprintf(fid, '## closure/M4tensor parfor\n\n');
    fprintf(fid, '- `recommendation`: %s\n', char(pbench32.recommendation));
    fprintf(fid, '- `reason`: %s\n', char(pbench32.reason));
    fprintf(fid, '- `parallel_pool_available`: %.16g\n', ...
        double(pbench32.parallel_pool_available));
    fprintf(fid, '- `max_speedup_excluding_pool`: %.16g\n\n', ...
        max_finite(pbench32.speedup_excluding_pool));
    fprintf(fid, '## expanded pointwise JVP\n\n');
    fprintf(fid, '- `success`: %.16g\n', double(jaudit.success));
    fprintf(fid, '- `jvp_rel_error`: %.16g\n', jaudit.jvp_rel_error);
    fprintf(fid, '- `split_completeness`: %s\n', char(jaudit.split_completeness));
    fprintf(fid, '- `uses_global_sparse`: %.16g\n', double(jaudit.uses_global_sparse));
    fprintf(fid, '- `uses_finite_difference_jvp`: %.16g\n', ...
        double(jaudit.uses_finite_difference_jvp));
    fprintf(fid, '- `pointwise_apply_time_mean`: %.16g\n\n', ...
        jreport.pointwise_apply_time_mean);
    fprintf(fid, '- `expanded_full_path_time_mean`: %.16g\n\n', ...
        jreport.expanded_full_path_time_mean);
    fprintf(fid, '## P0 右预条件 GMRES smoke\n\n');
    fprintf(fid, '- `success`: %.16g\n', double(presult.success));
    fprintf(fid, '- `reason`: %s\n', char(presult.reason));
    fprintf(fid, '- `gmres_iterations_without_prec`: %.16g\n', ...
        presult.gmres_iterations_without_prec);
    fprintf(fid, '- `gmres_iterations_with_prec`: %.16g\n', ...
        presult.gmres_iterations_with_prec);
    fprintf(fid, '- `preconditioner_replaces_jvp`: %.16g\n\n', ...
        double(presult.preconditioner_replaces_jvp));
    fprintf(fid, '## 效率展示\n\n');
    fprintf(fid, '%s\n\n', char(display.note));
    fprintf(fid, '- `closure_parfor_n32_efficiency`: %s\n', ...
        char(display.closure_md));
    fprintf(fid, '- `pointwise_jvp_efficiency`: %s\n', ...
        char(display.jvp_md));
    fprintf(fid, '- `P0_preconditioner_efficiency`: %s\n', ...
        char(display.prec_md));
    fprintf(fid, '- `round51_efficiency_summary_tex`: %s\n', ...
        char(display.tex));
end

function write_solver_summary(path, pbench32, jaudit, presult)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# 周期 BE2 求解器 Round 51 摘要\n\n');
    fprintf(fid, '周期 BE2 求解器当前是一个中等网格有界、closure 并行已测试、pointwise JVP 已扩展、P0 预条件器已有 smoke 原型的 production-candidate workflow。\n\n');
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n');
    fprintf(fid, '- `closure_parfor_recommendation`: %s\n', ...
        char(pbench32.recommendation));
    fprintf(fid, '- `closure_parfor_reason`: %s\n', char(pbench32.reason));
    fprintf(fid, '- `pointwise_jvp_success`: %.16g\n', double(jaudit.success));
    fprintf(fid, '- `pointwise_jvp_split`: %s\n', char(jaudit.split_completeness));
    fprintf(fid, '- `P0_smoke_success`: %.16g\n', double(presult.success));
    fprintf(fid, '- `P0_smoke_reason`: %s\n', char(presult.reason));
end

function value = max_finite(x)
    x = x(isfinite(x));
    if isempty(x)
        value = NaN;
    else
        value = max(x);
    end
end

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_round51_performance_report:OpenFailed', ...
            'could not open %s.', path);
    end
end

function out = default_export_dir()
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    out = fullfile(root, 'reports');
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
