function run_opts = BE_default_run_options_legendre(run_opts)
%BE_DEFAULT_RUN_OPTIONS_LEGENDRE  Dirichlet LGL 运行参数的公共默认值。

    if nargin < 1 || isempty(run_opts)
        run_opts = struct();
    end

    % 是否启用稳态自动停止。
    run_opts = set_default(run_opts, 'enable_steady_stop', true);

    % 状态相对变化阈值：norm(q^{n+1}-q^n)/max(1,norm(q^n))。
    run_opts = set_default(run_opts, 'steady_q_rel_tol', 1.0e-10);

    % 能量相对变化阈值：abs(E^{n+1}-E^n)/max(1,abs(E^n))。
    run_opts = set_default(run_opts, 'steady_energy_rel_tol', 1.0e-12);

    % 连续多少次满足稳态条件后停止。
    run_opts = set_default(run_opts, 'steady_patience', 20);

    % 最少推进多少步之后才允许稳态停止。
    run_opts = set_default(run_opts, 'steady_min_steps', 1000);

    % 调试用提前停止步数；0 表示按 params.ntime 完整运行。
    run_opts = set_default(run_opts, 'stop_step', 0);

    % 稳态停止是否同时使用能量变化；false 时只检查状态变化。
    run_opts = set_default(run_opts, 'steady_use_energy', true);

    % 稳态停止的能量采样间隔；不会因为启用稳态停止而每步计算能量。
    run_opts = set_default(run_opts, 'steady_energy_stride', 10);

    % 普通能量诊断采样间隔；0 表示不保存逐步能量诊断。
    run_opts = set_default(run_opts, 'energy_stride', 10);

    % Q 张量特征值范围诊断间隔；这里不是 closure 矩阵 M/M_inv 的特征值。
    run_opts = set_default(run_opts, 'eigen_diagnostic_stride', 50);

    % 命令行逐步打印间隔；0 表示不打印逐步信息。
    run_opts = set_default(run_opts, 'print_stride', 50);

    % 内存中保存完整状态快照的间隔；0 表示不在 diagnostics 里保存状态序列。
    run_opts = set_default(run_opts, 'save_state_stride', 0);

    % 是否写 step_XXXXXX.mat 和 latest_step.mat。
    run_opts = set_default(run_opts, 'save_step_files', true);

    % 完整 step 文件保存间隔；默认只做 checkpoint，不每步保存完整轨迹。
    run_opts = set_default(run_opts, 'save_step_stride', 100);

    % 是否每一步更新 latest_step.mat，便于中断后从最新状态重启。
    run_opts = set_default(run_opts, 'save_latest_every_step', true);

    % latest_step.mat 保存模式：
    % 'pointer_only' 只保存 latest 元数据；
    % 'state_only' 保存 latest 元数据、qv、p；
    % 'full' 保存 qv、p、diag，只适合短调试。
    run_opts = set_default(run_opts, 'latest_save_mode', 'state_only');

    % step 文件输出目录。
    run_opts = set_default(run_opts, 'step_output_dir', 'trajectory_dirichlet_legendre_steps');

    % step 文件里 qv/p 的保存精度：'double' 或 'single'。
    run_opts = set_default(run_opts, 'stepfile_precision', 'double');

    % 是否从 step 文件重启。
    run_opts = set_default(run_opts, 'restart_from_step_files', false);

    % 重启步数；'latest' 表示读取 latest_step.mat 指向的步。
    run_opts = set_default(run_opts, 'restart_step', 'latest');

    % 是否覆盖已有 step 输出目录；[] 表示非重启时覆盖，重启时不覆盖。
    run_opts = set_default(run_opts, 'overwrite_step_files', []);

    % 是否在迭代过程中计算 closure 矩阵 M/M_inv 的特征值。
    % 默认 false；如果需要特征值，建议保存 blocks 后处理计算。
    run_opts = set_default(run_opts, 'compute_closure_eigs', false);

    % 是否保存 closure 矩阵 M/M_inv 的 5x5 blocks。
    % 默认 false；需要后处理 M/M_inv 特征值时再显式打开。
    run_opts = set_default(run_opts, 'save_closure_blocks', false);

    % 是否在运行结束后保存 CSV 标量诊断。
    run_opts = set_default(run_opts, 'save_diagnostics_csv', true);

    % 是否在运行结束后保存 MATLAB diagnostics 结构。
    run_opts = set_default(run_opts, 'save_diagnostics_mat', true);

    % CSV 标量诊断写出间隔。
    run_opts = set_default(run_opts, 'diagnostics_csv_stride', 10);

    validateattributes(run_opts.enable_steady_stop, {'logical'}, {'scalar'});
    validateattributes(run_opts.steady_q_rel_tol, {'numeric'}, {'scalar', 'positive'});
    validateattributes(run_opts.steady_energy_rel_tol, {'numeric'}, {'scalar', 'positive'});
    validateattributes(run_opts.steady_patience, {'numeric'}, {'scalar', 'integer', 'positive'});
    validateattributes(run_opts.steady_min_steps, {'numeric'}, {'scalar', 'integer', 'nonnegative'});
    validateattributes(run_opts.stop_step, {'numeric'}, {'scalar', 'integer', 'nonnegative'});
    validateattributes(run_opts.steady_use_energy, {'logical'}, {'scalar'});
    validate_stride(run_opts.steady_energy_stride, 'steady_energy_stride');
    validate_stride(run_opts.energy_stride, 'energy_stride');
    validate_stride(run_opts.eigen_diagnostic_stride, 'eigen_diagnostic_stride');
    validate_stride(run_opts.print_stride, 'print_stride');
    validate_stride(run_opts.save_state_stride, 'save_state_stride');
    validate_stride(run_opts.save_step_stride, 'save_step_stride');
    validate_stride(run_opts.diagnostics_csv_stride, 'diagnostics_csv_stride');
    validateattributes(run_opts.save_step_files, {'logical'}, {'scalar'});
    validateattributes(run_opts.save_latest_every_step, {'logical'}, {'scalar'});
    validate_latest_save_mode(run_opts.latest_save_mode);
    validateattributes(run_opts.compute_closure_eigs, {'logical'}, {'scalar'});
    validateattributes(run_opts.save_closure_blocks, {'logical'}, {'scalar'});
    validateattributes(run_opts.save_diagnostics_csv, {'logical'}, {'scalar'});
    validateattributes(run_opts.save_diagnostics_mat, {'logical'}, {'scalar'});
end

function s = set_default(s, name, value)
    if ~isfield(s, name) || isempty(s.(name))
        s.(name) = value;
    end
end

function validate_stride(x, name)
    validateattributes(x, {'numeric'}, {'scalar', 'integer', 'nonnegative'}, mfilename, name);
end

function validate_latest_save_mode(mode)
    mode = lower(char(mode));
    allowed = {'pointer_only', 'state_only', 'full'};
    if ~any(strcmp(mode, allowed))
        error('BE_default_run_options_legendre:InvalidLatestSaveMode', ...
            'latest_save_mode must be pointer_only, state_only, or full.');
    end
end
