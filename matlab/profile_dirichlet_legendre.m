function summary = profile_dirichlet_legendre(varargin)
%PROFILE_DIRICHLET_LEGENDRE  量化 LGL 主循环的 I/O、诊断和 closure 开销。
%
% 常用运行方式：
%   summary = profile_dirichlet_legendre();
%   summary = profile_dirichlet_legendre('n', 15, 'ntime', 20);
%   summary = profile_dirichlet_legendre('n', 31, 'ntime', 20, 'time', 1e-3);

    this_dir = fileparts(mfilename('fullpath'));
    project_dir = fileparts(this_dir);
    addpath(this_dir);

    cfg = parse_profile_inputs(varargin{:});
    outroot = fullfile(project_dir, sprintf('profile_dirichlet_legendre_%s', ...
        datestr(now, 'yyyymmdd_HHMMSS')));
    mkdir(outroot);

    params = struct('n', cfg.n, 'Length', 2, 'time', cfg.time, ...
        'ntime', cfg.ntime, 'nmax', cfg.nmax, ...
        'bc_kind', 'smooth_demo', 'initial_profile', 'smooth');
    init_opts = struct('seed', 20260607);

    base_solver = struct('verbose', false, ...
        'newton_rel_tol', 1e-8, ...
        'newton_abs_tol', 1e-10, ...
        'gmres_tol', 1e-8, ...
        'gmres_restart', [], ...
        'gmres_max_iter', [], ...
        'gmres_max_outer', 100, ...
        'use_parallel_closure', false, ...
        'parallel_threshold', 512, ...
        'auto_start_parallel_pool', false, ...
        'parallel_pool_kind', 'threads');

    scenario_names = {'default_like', 'production_default', 'no_io', ...
        'no_closure_blocks', 'sparse_io', 'no_energy_stop', ...
        'serial_closure', 'parallel_closure'};
    rows = repmat(empty_summary_row(), numel(scenario_names), 1);

    for sidx = 1:numel(scenario_names)
        scenario = scenario_names{sidx};
        scenario_dir = fullfile(outroot, scenario);
        mkdir(scenario_dir);

        run_opts = make_profile_run_opts(scenario, scenario_dir, params);
        solver_opts = make_profile_solver_opts(scenario, base_solver);

        if strcmp(scenario, 'parallel_closure')
            warm_up_parallel_pool(solver_opts);
        end

        old_dir = pwd;
        cleanup = onCleanup(@() cd(old_dir));
        cd(scenario_dir);

        fprintf('\n========== Profiling scenario: %s ==========\n', scenario);
        profile clear;
        profile on;
        diagnostics = run_dirichlet_legendre_case(params, run_opts, solver_opts, init_opts);
        profile off;
        profsave(profile('info'), fullfile(scenario_dir, 'profile_report'));

        cd(old_dir);
        delete(cleanup);

        rows(sidx) = make_summary_row(scenario, diagnostics, run_opts);
        save(fullfile(scenario_dir, 'diagnostics_profile.mat'), 'diagnostics', ...
            'run_opts', 'solver_opts', 'params', '-v7.3');
    end

    summary = struct2table(rows);
    summary_file = fullfile(outroot, 'profile_summary.csv');
    writetable(summary, summary_file);
    save(fullfile(outroot, 'profile_summary.mat'), 'summary', 'params', 'cfg', '-v7.3');

    fprintf('\n========== Profiling summary ==========\n');
    disp(summary);
    fprintf('Saved profiling output to %s\n', outroot);
    fprintf('Saved summary table to %s\n', summary_file);
end

function cfg = parse_profile_inputs(varargin)
    parser = inputParser;
    addParameter(parser, 'n', 31);
    addParameter(parser, 'ntime', 20);
    addParameter(parser, 'time', 1e-3);
    addParameter(parser, 'nmax', 50);
    parse(parser, varargin{:});

    cfg = parser.Results;
    validateattributes(cfg.n, {'numeric'}, {'scalar', 'integer', 'positive'});
    validateattributes(cfg.ntime, {'numeric'}, {'scalar', 'integer', 'positive'});
    validateattributes(cfg.time, {'numeric'}, {'scalar', 'positive'});
    validateattributes(cfg.nmax, {'numeric'}, {'scalar', 'integer', 'positive'});
end

function run_opts = make_profile_run_opts(scenario, scenario_dir, params)
    run_opts = BE_default_run_options_legendre();
    run_opts.step_output_dir = fullfile(scenario_dir, 'steps');
    run_opts.overwrite_step_files = true;
    run_opts.restart_from_step_files = false;
    run_opts.stop_step = params.ntime;
    run_opts.steady_min_steps = params.ntime + 1;
    run_opts.print_stride = 0;
    run_opts.compute_closure_eigs = false;
    run_opts.save_state_stride = 0;

    switch scenario
        case 'default_like'
            run_opts = apply_default_like_options(run_opts);

        case 'production_default'
            run_opts.save_step_files = true;
            run_opts.save_latest_every_step = true;
            run_opts.latest_save_mode = 'state_only';
            run_opts.save_closure_blocks = false;

        case 'no_io'
            run_opts = apply_default_like_options(run_opts);
            run_opts.save_step_files = false;
            run_opts.save_diagnostics_csv = false;
            run_opts.save_diagnostics_mat = false;

        case 'no_closure_blocks'
            run_opts = apply_default_like_options(run_opts);
            run_opts.save_closure_blocks = false;

        case 'sparse_io'
            run_opts = apply_default_like_options(run_opts);
            run_opts.save_closure_blocks = false;
            run_opts.save_step_stride = 100;
            run_opts.latest_save_mode = 'state_only';
            run_opts.diagnostics_csv_stride = 10;

        case 'no_energy_stop'
            run_opts = apply_default_like_options(run_opts);
            run_opts.enable_steady_stop = false;
            run_opts.steady_use_energy = false;
            run_opts.energy_stride = 0;
            run_opts.steady_energy_stride = 0;

        case {'serial_closure', 'parallel_closure'}
            run_opts.save_step_files = false;
            run_opts.save_diagnostics_csv = false;
            run_opts.save_diagnostics_mat = false;
            run_opts.enable_steady_stop = false;
            run_opts.steady_use_energy = false;
            run_opts.energy_stride = 0;
            run_opts.steady_energy_stride = 0;
            run_opts.eigen_diagnostic_stride = 0;
            run_opts.save_closure_blocks = false;
            run_opts.latest_save_mode = 'state_only';

        otherwise
            error('profile_dirichlet_legendre:UnknownScenario', ...
                'Unknown profiling scenario: %s.', scenario);
    end
end

function run_opts = apply_default_like_options(run_opts)
    run_opts.enable_steady_stop = true;
    run_opts.steady_use_energy = true;
    run_opts.energy_stride = 1;
    run_opts.steady_energy_stride = 1;
    run_opts.eigen_diagnostic_stride = 1;
    run_opts.save_step_files = true;
    run_opts.save_step_stride = 1;
    run_opts.save_latest_every_step = true;
    run_opts.latest_save_mode = 'full';
    run_opts.save_closure_blocks = true;
    run_opts.save_diagnostics_csv = true;
    run_opts.save_diagnostics_mat = true;
    run_opts.diagnostics_csv_stride = 1;
end

function solver_opts = make_profile_solver_opts(scenario, base_solver)
    solver_opts = base_solver;
    switch scenario
        case 'parallel_closure'
            solver_opts.use_parallel_closure = true;
            solver_opts.auto_start_parallel_pool = true;
        otherwise
            solver_opts.use_parallel_closure = false;
            solver_opts.auto_start_parallel_pool = false;
    end
end

function warm_up_parallel_pool(solver_opts)
    if exist('OCTAVE_VERSION', 'builtin')
        return;
    end
    try
        if license('test', 'Distrib_Computing_Toolbox') ~= 1
            return;
        end
        pool = gcp('nocreate');
        if isempty(pool) && solver_opts.auto_start_parallel_pool
            if strcmpi(solver_opts.parallel_pool_kind, 'threads')
                try
                    parpool('threads');
                catch
                    parpool('local');
                end
            else
                parpool(solver_opts.parallel_pool_kind);
            end
        end
    catch err
        warning('profile_dirichlet_legendre:ParallelWarmupFailed', ...
            'Parallel warm-up failed: %s', err.message);
    end
end

function row = empty_summary_row()
    row = struct();
    row.scenario = "";
    row.total_time = NaN;
    row.completed_step = NaN;
    row.avg_time_per_step = NaN;
    row.mean_closure_seconds = NaN;
    row.mean_newton_seconds = NaN;
    row.mean_gmres_seconds = NaN;
    row.mean_projection_seconds = NaN;
    row.mean_energy_seconds = NaN;
    row.mean_eigenframe_seconds = NaN;
    row.mean_eigen_diag_seconds = NaN;
    row.mean_io_seconds = NaN;
    row.sum_io_seconds = NaN;
    row.io_time_fraction = NaN;
    row.sum_io_MB_written = NaN;
    row.mean_newton_iterations = NaN;
    row.mean_gmres_iterations = NaN;
    row.output_dir_size_MB = NaN;
end

function row = make_summary_row(scenario, diagnostics, run_opts)
    steps_done = max(1, numel(diagnostics.step));
    row = empty_summary_row();
    row.scenario = string(scenario);
    row.total_time = diagnostics.total_time;
    row.completed_step = diagnostics.completed_step;
    row.avg_time_per_step = diagnostics.total_time / steps_done;
    row.mean_closure_seconds = finite_mean(diagnostics.closure_seconds);
    row.mean_newton_seconds = finite_mean(diagnostics.newton_seconds);
    row.mean_gmres_seconds = finite_mean(diagnostics.gmres_seconds);
    row.mean_projection_seconds = finite_mean(diagnostics.projection_seconds);
    row.mean_energy_seconds = finite_mean(diagnostics.energy_seconds);
    row.mean_eigenframe_seconds = finite_mean(diagnostics.eigenframe_seconds);
    row.mean_eigen_diag_seconds = finite_mean(diagnostics.eigen_diag_seconds);
    row.mean_io_seconds = finite_mean(diagnostics.io_seconds);
    row.sum_io_seconds = finite_sum(diagnostics.io_seconds);
    row.io_time_fraction = row.sum_io_seconds / max(eps, diagnostics.total_time);
    row.sum_io_MB_written = finite_sum(double(diagnostics.io_bytes)) / 1024^2;
    row.mean_newton_iterations = finite_mean(diagnostics.newton);
    row.mean_gmres_iterations = finite_mean(diagnostics.gmres);
    row.output_dir_size_MB = directory_size_MB(run_opts.step_output_dir);
end

function val = finite_mean(x)
    x = double(x(:));
    x = x(isfinite(x));
    if isempty(x)
        val = NaN;
    else
        val = mean(x);
    end
end

function val = finite_sum(x)
    x = double(x(:));
    x = x(isfinite(x));
    if isempty(x)
        val = 0;
    else
        val = sum(x);
    end
end

function mb = directory_size_MB(dirname)
    if exist(dirname, 'dir') ~= 7
        mb = 0;
        return;
    end
    listing = dir(fullfile(dirname, '**', '*'));
    bytes = 0;
    for k = 1:numel(listing)
        if ~listing(k).isdir
            bytes = bytes + listing(k).bytes;
        end
    end
    mb = bytes / 1024^2;
end
