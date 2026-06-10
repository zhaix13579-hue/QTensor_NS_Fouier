function summary = BE2_round50_performance_report(audit, eqgrid, bench, ...
        pbench, profile, eqprof, display, opts)
%BE2_ROUND50_PERFORMANCE_REPORT Export Round 50 Chinese report bundle.
    if nargin < 8 || isempty(opts)
        opts = struct();
    end
    out_root = get_value(opts, 'export_dir', default_export_dir());
    out_dir = fullfile(out_root, 'round50');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    summary = struct();
    summary.performance_report = fullfile(out_dir, 'performance_report.md');
    summary.periodic_solver_round50_summary = fullfile(out_root, ...
        'periodic_solver_round50_summary.md');
    summary.preconditioner_deferred = true;
    summary.production_validated = false;
    summary.pressure_diagnostic_only = true;
    write_performance_report(summary.performance_report, audit, eqgrid, ...
        bench, pbench, profile, eqprof, display);
    write_solver_summary(summary.periodic_solver_round50_summary, audit, ...
        bench, pbench, profile, eqprof);
end

function write_performance_report(path, audit, eqgrid, bench, pbench, ...
        profile, eqprof, display)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 50 性能巩固报告\n\n');
    fprintf(fid, '本轮目标是把 Round 49 中真正有效的 step-local cache 从原型推进为可信的 opt-in 实验配置候选，同时真实检查 closure parfor 环境是否可用。\n\n');
    fprintf(fid, '当前状态：periodic BE2 solver is a medium-grid-bounded, step-cache-accelerated, closure-parallel-benchmark-ready production-candidate workflow.\n\n');
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n');
    fprintf(fid, '- `preconditioner_deferred`: true\n');
    fprintf(fid, '- `recommended_after_cache_and_parallel_stabilize`: P0 block diagonal spectral-local right preconditioner\n\n');

    fprintf(fid, '## Step-local cache 加固\n\n');
    fprintf(fid, '- `success`: %.16g\n', double(audit.success));
    fprintf(fid, '- `reason`: %s\n', char(audit.reason));
    fprintf(fid, '- `conclusion`: %s\n', char(audit.conclusion));
    fprintf(fid, '- `cache_reuse_same_dependency`: %.16g\n', ...
        double(audit.cache_reuse_same_dependency));
    fprintf(fid, '- `invalidate_on_qbar_change`: %.16g\n', ...
        double(audit.invalidate_on_qbar_change));
    fprintf(fid, '- `invalidate_on_dt_change`: %.16g\n', ...
        double(audit.invalidate_on_dt_change));
    fprintf(fid, '- `invalidate_on_param_change`: %.16g\n', ...
        double(audit.invalidate_on_param_change));
    fprintf(fid, '- `invalidate_on_grid_change`: %.16g\n\n', ...
        double(audit.invalidate_on_grid_change));

    fprintf(fid, '## 跨网格等价性\n\n');
    fprintf(fid, '- `reason`: %s\n', char(eqgrid.reason));
    fprintf(fid, '- `success`: %.16g\n', double(eqgrid.success));
    fprintf(fid, '- `max_combined_qv_l2`: %.16g\n\n', ...
        max(eqgrid.combined_qv_l2));

    fprintf(fid, '## Step-local cache benchmark matrix\n\n');
    fprintf(fid, '- `conclusion`: %s\n', char(bench.conclusion));
    fprintf(fid, '- `speedup_mean`: %.16g\n', bench.stats.speedup_mean);
    fprintf(fid, '- `speedup_std`: %.16g\n', bench.stats.speedup_std);
    fprintf(fid, '- `speedup_min`: %.16g\n', bench.stats.speedup_min);
    fprintf(fid, '- `speedup_max`: %.16g\n', bench.stats.speedup_max);
    fprintf(fid, '- `equivalence_pass_rate`: %.16g\n\n', ...
        bench.stats.equivalence_pass_rate);

    fprintf(fid, '## Closure parfor 真实 benchmark\n\n');
    fprintf(fid, '- `recommendation`: %s\n', char(pbench.recommendation));
    fprintf(fid, '- `reason`: %s\n', char(pbench.reason));
    fprintf(fid, '- `parallel_pool_available`: %.16g\n\n', ...
        double(pbench.parallel_pool_available));

    fprintf(fid, '## 选择性 profile\n\n');
    fprintf(fid, '- `profile_name`: %s\n', char(profile.name));
    fprintf(fid, '- `profile_flags`: %s\n', char(join_flags(profile.flags)));
    fprintf(fid, '- `profile_is_default`: %.16g\n', ...
        double(profile.is_default));
    fprintf(fid, '- `profile_is_opt_in`: %.16g\n', ...
        double(profile.is_opt_in));
    fprintf(fid, '- `profile_equivalence_success`: %.16g\n', ...
        double(eqprof.success));
    fprintf(fid, '- `all_safe_flags_recommended`: false\n\n');

    fprintf(fid, '## 效率展示\n\n');
    fprintf(fid, '%s\n\n', char(display.note));
    fprintf(fid, '- `step_local_cache_efficiency`: %s\n', ...
        char(display.step_md));
    fprintf(fid, '- `closure_parfor_efficiency`: %s\n', ...
        char(display.parfor_md));
    fprintf(fid, '- `selective_profile_efficiency`: %s\n', ...
        char(display.profile_md));
    fprintf(fid, '- `round50_efficiency_summary_tex`: %s\n\n', ...
        char(display.tex));

    fprintf(fid, '## 保持 experimental 的优化\n\n');
    fprintf(fid, '- `newton_local_jvp_cache_only`\n');
    fprintf(fid, '- `pointwise_block_jvp_only`\n');
    fprintf(fid, '- `gmres_shape_buffers_only`\n');
    fprintf(fid, '- `combined_safe_flags`\n\n');

    fprintf(fid, '这些优化在 Round 49 benchmark 中没有显示稳定正收益，或当前 split 过于 partial，本轮不纳入推荐 profile。\n');
end

function write_solver_summary(path, audit, bench, pbench, profile, eqprof)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Round 50 Summary\n\n');
    fprintf(fid, 'periodic BE2 solver is a medium-grid-bounded, step-cache-accelerated, closure-parallel-benchmark-ready production-candidate workflow.\n\n');
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n');
    fprintf(fid, '- `step_cache_hardening`: %s\n', char(audit.conclusion));
    fprintf(fid, '- `step_cache_speedup_mean`: %.16g\n', ...
        bench.stats.speedup_mean);
    fprintf(fid, '- `closure_parfor_recommendation`: %s\n', ...
        char(pbench.recommendation));
    fprintf(fid, '- `selective_profile`: %s\n', char(profile.name));
    fprintf(fid, '- `selective_profile_equivalent`: %.16g\n', ...
        double(eqprof.success));
end

function text = join_flags(flags)
    flags = string(flags);
    flags = flags(strlength(flags) > 0);
    if isempty(flags)
        text = "none";
    else
        text = string(strjoin(cellstr(flags(:).'), '+'));
    end
end

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_round50_performance_report:OpenFailed', ...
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
