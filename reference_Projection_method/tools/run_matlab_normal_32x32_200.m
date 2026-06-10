clear;
clc;

matlab_dir = '/home/zhx/Desktop/second-order-matlab/anchoring_normal';
addpath(matlab_dir);

out_dir = getenv('COMPARE_MATLAB_QN_DIR');
if isempty(out_dir)
    out_dir = fullfile(pwd, 'compare_runs', 'matlab_normal_N31_Nt200', 'qn_steps');
end
if exist(out_dir, 'dir') ~= 7
    mkdir(out_dir);
end

params.N = 31;
params.time = 0.2;
params.Nt = 200;
params.dt = params.time / params.Nt;
params.c02 = 20;
params.c21 = 1.6e-1;
params.c22 = 2.0e-1;
params.c24 = 0;
params.N_integral = 5;
params.epsilon_projection = 1.0e-5;
params.newton_maxit = 100;
params.newton_tol = 1.0e-7;
params.newton_abs_tol = 1.0e-13;
params.linear_tol = 1.0e-12;
params.linear_maxit = 5 * params.N * params.N;
params.enable_steady_stop = false;
params.parallel_m4tensor = local_env_flag('REFERENCE_PARALLEL_M4TENSOR', false);
params.parallel_workers = local_env_nonnegative_integer('REFERENCE_PARALLEL_WORKERS', 0);
params.save_qn_history = true;
params.qn_history_dir = out_dir;

if params.parallel_m4tensor
    params.parallel_m4tensor = local_start_parallel_pool(params.parallel_workers);
end

fprintf('MATLAB comparison run: N=%d, grid=%dx%d, Nt=%d, T=%.17g, dt=%.17g, parallel=%d\n', ...
    params.N, params.N + 1, params.N + 1, params.Nt, params.time, params.dt, ...
    params.parallel_m4tensor);
fprintf('Output qn history: %s\n', out_dir);

disc = LegendreDirichletDiscretization(params.N);
bc_fun = @DirichletBC_general;

q0 = DirichletExtension(disc, bc_fun, 0);
q0 = apply_DirichletBoundary(q0, disc, bc_fun, 0);
local_save_qn_step(out_dir, 0, 0.0, q0);

nnewton = zeros(params.Nt, 1);
nlinear = zeros(params.Nt, 1);
step_seconds = zeros(params.Nt, 1);

total_timer = tic;
step_timer = tic;
[qcur, nnewton(1), nlinear(1), a_now, diag_info] = ...
    Qtensor_first_step_LegendreDirichlet(q0, disc, params, bc_fun, [], 1);
local_assert_newton_converged(1, diag_info);
step_seconds(1) = toc(step_timer);
local_save_qn_step(out_dir, 1, params.dt, qcur);
local_print_progress(1, params.Nt, step_seconds(1), nnewton(1), nlinear(1));

qprev = q0;
for step = 2:params.Nt
    step_timer = tic;
    [qnext, nnewton(step), nlinear(step), a_now, diag_info] = ...
        Qtensor_step_LegendreDirichlet(qprev, qcur, disc, params, bc_fun, a_now, step);
    local_assert_newton_converged(step, diag_info);
    step_seconds(step) = toc(step_timer);
    local_save_qn_step(out_dir, step, step * params.dt, qnext);
    if mod(step, 10) == 0 || step == params.Nt
        local_print_progress(step, params.Nt, step_seconds(step), nnewton(step), nlinear(step));
    end
    qprev = qcur;
    qcur = qnext;
end

wall_seconds = toc(total_timer);
local_write_index(out_dir, params);
save(fullfile(out_dir, 'matlab_step_stats.mat'), 'params', 'nnewton', 'nlinear', ...
    'step_seconds', 'wall_seconds');
fprintf('MATLAB comparison run completed in %.6f s.\n', wall_seconds);

function local_save_qn_step(out_dir, step, t, qn)
    qn = qn(:);
    filename = fullfile(out_dir, sprintf('qn_step_%06d.mat', step));
    save(filename, 'qn', 'step', 't');
end

function local_write_index(out_dir, params)
    index_file = fullfile(out_dir, 'qn_step_index.csv');
    fid = fopen(index_file, 'w');
    if fid < 0
        error('Failed to open qn_step_index.csv for writing.');
    end
    cleaner = onCleanup(@() fclose(fid));
    fprintf(fid, 'step,time,file\n');
    for step = 0:params.Nt
        fprintf(fid, '%d,%.17g,qn_step_%06d.mat\n', step, step * params.dt, step);
    end
end

function local_assert_newton_converged(step, diag_info)
    if ~diag_info.newton_converged
        error('Newton did not converge at step %d. final residual = %.17e', ...
            step, diag_info.newton_final_residual);
    end
end

function local_print_progress(step, Nt, step_seconds, nnewton, nlinear)
    fprintf('MATLAB step %d/%d, wall %.4f s, Newton %d, GMRES %d\n', ...
        step, Nt, step_seconds, nnewton, nlinear);
end

function value = local_env_nonnegative_integer(name, default_value)
    raw = strtrim(getenv(name));
    if isempty(raw)
        value = default_value;
        return;
    end
    value = str2double(raw);
    if ~isfinite(value) || value < 0 || round(value) ~= value
        error('Invalid nonnegative integer environment variable %s: %s', name, raw);
    end
end

function value = local_env_flag(name, default_value)
    raw = lower(strtrim(getenv(name)));
    if isempty(raw)
        value = default_value;
        return;
    end
    if any(strcmp(raw, {'1', 'true', 'yes', 'on'}))
        value = true;
    elseif any(strcmp(raw, {'0', 'false', 'no', 'off'}))
        value = false;
    else
        error('Invalid logical environment variable %s: %s', name, raw);
    end
end

function enabled = local_start_parallel_pool(worker_count)
    enabled = false;
    if exist('gcp', 'file') ~= 2 || ~license('test', 'Distrib_Computing_Toolbox')
        warning('Parallel Computing Toolbox is unavailable. M4tensor parallelism is disabled.');
        return;
    end
    pool = gcp('nocreate');
    if isempty(pool)
        if worker_count > 0
            parpool('local', worker_count);
        else
            parpool('local');
        end
    elseif worker_count > 0 && pool.NumWorkers ~= worker_count
        delete(pool);
        parpool('local', worker_count);
    end
    enabled = ~isempty(gcp('nocreate'));
end
