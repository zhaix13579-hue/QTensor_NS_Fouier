function diagnostics = run_dirichlet_legendre_case(params, run_opts, solver_opts, init_opts)
%RUN_DIRICHLET_LEGENDRE_CASE  Function entry point for Dirichlet LGL runs.

    if nargin < 1 || isempty(params)
        params = default_case_parameters();
    else
        params = default_case_parameters(params);
    end
    if nargin < 2 || isempty(run_opts)
        run_opts = BE_default_run_options_legendre();
    else
        run_opts = BE_default_run_options_legendre(run_opts);
    end
    if nargin < 3 || isempty(solver_opts)
        solver_opts = default_solver_options();
    else
        solver_opts = default_solver_options(solver_opts);
    end
    if nargin < 4 || isempty(init_opts)
        init_opts = struct();
    end

    solver_opts.compute_closure_eigs = run_opts.compute_closure_eigs;
    solver_opts.return_closure_blocks = false;

    ops = BE_legendre_operators(params.n, params.Length);
    bc = BE_default_dirichlet_bc(params.bc_kind);
    dt = params.time / params.ntime;

    if isempty(run_opts.overwrite_step_files)
        overwrite_step_files = ~run_opts.restart_from_step_files;
    else
        overwrite_step_files = run_opts.overwrite_step_files;
    end

    if run_opts.restart_from_step_files
        [qv, p, restart_time, start_step] = BE_stepfile_read_frame( ...
            run_opts.step_output_dir, run_opts.restart_step);
        fprintf('Restarting from %s at step %d, t = %.12g.\n', ...
            run_opts.step_output_dir, start_step, restart_time);
        init_meta = struct();
    else
        [qv, p, init_meta] = initial_BE_dirichlet_legendre( ...
            ops, bc, params.initial_profile, init_opts);
        start_step = 0;
    end

    qv = BE_apply_dirichlet_state(qv, BE_dirichlet_state(ops, bc, start_step * dt), ops);
    [~, div0_stats] = BE_velocity_divergence_legendre(qv, ops);
    fprintf('start div: step = %d, interior max = %.3e, all max = %.3e, boundary max = %.3e\n', ...
        start_step, div0_stats.max_interior, div0_stats.max_all, div0_stats.max_boundary);

    max_step = params.ntime;
    if run_opts.stop_step > 0
        max_step = min(params.ntime, run_opts.stop_step);
    end

    initial_energy = NaN;
    initial_energy_seconds = 0;
    need_initial_energy = should_compute_initial_energy(run_opts) ...
        || (run_opts.save_step_files && ~run_opts.restart_from_step_files);
    if need_initial_energy
        initial_energy_timer = tic;
        initial_energy = compute_total_energy_from_state_legendre(qv, ops, ...
            params.c02, params.c21, params.c22, params.c24, params.rhos);
        initial_energy_seconds = toc(initial_energy_timer);
    end

    a0 = cell(params.n, params.n);
    qv_save = {};
    if run_opts.save_state_stride > 0
        qv_save = cell(ceil(max(1, max_step - start_step) / run_opts.save_state_stride), 1);
    end
    save_counter = 0;

    step_writer = [];
    if run_opts.save_step_files
        meta = struct('project', 'dirichlet_legendre', 'n', params.n, ...
            'Length', params.Length, 'time', params.time, 'dt', dt, ...
            'components', 8, 'bc_description', bc.description, ...
            'run_options', run_opts, 'initial_meta', init_meta);
        step_writer = BE_stepfile_writer_open(run_opts.step_output_dir, qv, p, ...
            params.ntime, dt, meta, struct('precision', run_opts.stepfile_precision, ...
            'overwrite', overwrite_step_files, ...
            'latest_save_mode', run_opts.latest_save_mode));
        if ~run_opts.restart_from_step_files
            diag0 = struct('energy', initial_energy, ...
                'div_max_interior', div0_stats.max_interior, ...
                'div_max_all', div0_stats.max_all, ...
                'div_max_boundary', div0_stats.max_boundary, ...
                'div_l2_interior', div0_stats.l2_interior, ...
                'stop_reason', 'initial', ...
                'energy_seconds', initial_energy_seconds);
            step_writer = BE_stepfile_writer_append(step_writer, 0, 0, qv, p, diag0, true);
        end
    end

    Energy_system = NaN(params.ntime, 1);
    nnewton = NaN(params.ntime, 1);
    ngmres = NaN(params.ntime, 1);
    qmax = NaN(params.ntime, 1);
    qmin = NaN(params.ntime, 1);
    Max_M_eig = NaN(params.ntime, 1);
    Max_M_inv_eig = NaN(params.ntime, 1);
    Min_M_eig = NaN(params.ntime, 1);
    Min_M_inv_eig = NaN(params.ntime, 1);
    div_max_all = NaN(params.ntime, 1);
    div_max_interior = NaN(params.ntime, 1);
    div_max_boundary = NaN(params.ntime, 1);
    div_l2_interior = NaN(params.ntime, 1);
    projection_cleanup_passes = NaN(params.ntime, 1);
    q_relative_change = NaN(params.ntime, 1);
    energy_relative_change = NaN(params.ntime, 1);
    steady_counter_history = NaN(params.ntime, 1);
    newton_absres = NaN(params.ntime, 1);
    newton_relres = NaN(params.ntime, 1);
    closure_seconds = NaN(params.ntime, 1);
    newton_seconds = NaN(params.ntime, 1);
    gmres_seconds = NaN(params.ntime, 1);
    projection_seconds = NaN(params.ntime, 1);
    energy_seconds = NaN(params.ntime, 1);
    eigenframe_seconds = NaN(params.ntime, 1);
    eigen_diag_seconds = NaN(params.ntime, 1);
    io_seconds = NaN(params.ntime, 1);
    io_bytes = zeros(params.ntime, 1);
    converged = false(params.ntime, 1);
    stop_reason_history = strings(params.ntime, 1);

    last_energy = initial_energy;
    steady_counter = 0;
    stop_reason = "completed_requested_steps";
    last_step = start_step;

    time1 = tic;
    for j = (start_step + 1):max_step
        t_old = (j - 1) * dt;
        qv = BE_apply_dirichlet_state(qv, BE_dirichlet_state(ops, bc, t_old), ops);
        q_old_for_step = qv;

        if run_opts.save_state_stride > 0 && mod(j - 1, run_opts.save_state_stride) == 0
            save_counter = save_counter + 1;
            qv_save{save_counter} = qv;
        end

        planned_full_step_save = run_opts.save_step_files ...
            && run_opts.save_step_stride > 0 ...
            && (j == max_step || j == start_step + 1 || mod(j, run_opts.save_step_stride) == 0);
        latest_writes_full_diag = run_opts.save_step_files ...
            && run_opts.save_latest_every_step ...
            && strcmpi(char(run_opts.latest_save_mode), 'full');
        step_solver_opts = solver_opts;
        step_solver_opts.return_closure_blocks = run_opts.save_closure_blocks ...
            && (planned_full_step_save || latest_writes_full_diag);

        eigenframe_timer = tic;
        [mesh_eigenvalue, mesh_eigenvector] = BE_eigenframe_from_state(q_old_for_step, params.n);
        eigenframe_seconds(j) = toc(eigenframe_timer);

        [qnew, p, newton_iteration, gmres_iteration, a0, M_eig, M_inv_eig, projection_info, solver_info] = ...
            Qtensor_flow2D_step_legendre(q_old_for_step, p, mesh_eigenvalue, mesh_eigenvector, ...
            ops, bc, params.nmax, dt, params.c02, params.c21, params.c22, params.c24, ...
            a0, j, params.rhos, params.eta, step_solver_opts);

        q_rel = relative_state_change_legendre(qnew, q_old_for_step);
        do_energy_for_diag = run_opts.energy_stride > 0 ...
            && (j == start_step + 1 || mod(j - 1, run_opts.energy_stride) == 0 || j == max_step);
        do_energy_for_stop = run_opts.enable_steady_stop ...
            && run_opts.steady_use_energy ...
            && run_opts.steady_energy_stride > 0 ...
            && (j == start_step + 1 || mod(j - 1, run_opts.steady_energy_stride) == 0 || j == max_step);
        do_energy = do_energy_for_diag || do_energy_for_stop;
        energy_seconds(j) = 0;
        if do_energy
            energy_timer = tic;
            next_energy = compute_total_energy_from_state_legendre(qnew, ops, ...
                params.c02, params.c21, params.c22, params.c24, params.rhos);
            energy_seconds(j) = toc(energy_timer);
        else
            next_energy = NaN;
        end

        if run_opts.enable_steady_stop && run_opts.steady_use_energy ...
                && isfinite(next_energy) && isfinite(last_energy)
            e_rel = relative_energy_change_legendre(next_energy, last_energy);
        else
            e_rel = NaN;
        end
        [steady_counter, steady_now] = update_steady_stop_legendre( ...
            j, q_rel, e_rel, run_opts, steady_counter);

        if steady_now
            step_stop_reason = "steady_state";
        elseif run_opts.stop_step > 0 && j == max_step && max_step < params.ntime
            step_stop_reason = "stop_step";
        else
            step_stop_reason = "running";
        end

        Energy_system(j) = next_energy;
        nnewton(j) = newton_iteration;
        ngmres(j) = gmres_iteration;
        q_relative_change(j) = q_rel;
        energy_relative_change(j) = e_rel;
        steady_counter_history(j) = steady_counter;
        stop_reason_history(j) = step_stop_reason;
        newton_absres(j) = solver_info.final_residual_norm;
        newton_relres(j) = solver_info.final_relative_residual;
        closure_seconds(j) = solver_info.closure_seconds;
        newton_seconds(j) = solver_info.newton_seconds;
        gmres_seconds(j) = solver_info.gmres_seconds;
        projection_seconds(j) = solver_info.projection_seconds;
        io_seconds(j) = 0;
        io_bytes(j) = 0;
        converged(j) = solver_info.converged;

        if run_opts.eigen_diagnostic_stride > 0 ...
                && (j == start_step + 1 || mod(j - 1, run_opts.eigen_diagnostic_stride) == 0)
            eigen_diag_timer = tic;
            [lambda_min_Q, lambda_max_Q] = BE_q_eigenvalue_range(qnew, params.n);
            qmax(j) = lambda_max_Q;
            qmin(j) = lambda_min_Q;
            eigen_diag_seconds(j) = toc(eigen_diag_timer);
        else
            eigen_diag_seconds(j) = 0;
        end

        if run_opts.compute_closure_eigs
            Max_M_eig(j) = max(M_eig);
            Max_M_inv_eig(j) = max(M_inv_eig);
            Min_M_eig(j) = min(M_eig);
            Min_M_inv_eig(j) = min(M_inv_eig);
        end

        if isfield(projection_info, 'after')
            div_max_all(j) = projection_info.after.max_all;
            div_max_interior(j) = projection_info.after.max_interior;
            div_max_boundary(j) = projection_info.after.max_boundary;
            div_l2_interior(j) = projection_info.after.l2_interior;
            projection_cleanup_passes(j) = projection_info.cleanup_passes;
        else
            [~, div_stats] = BE_velocity_divergence_legendre(qnew, ops);
            div_max_all(j) = div_stats.max_all;
            div_max_interior(j) = div_stats.max_interior;
            div_max_boundary(j) = div_stats.max_boundary;
            div_l2_interior(j) = div_stats.l2_interior;
            projection_cleanup_passes(j) = 0;
        end

        if run_opts.save_step_files
            io_timer = tic;
            do_full_step_save = planned_full_step_save || steady_now;
            do_latest_save = run_opts.save_latest_every_step || do_full_step_save;
            write_full_diag = do_full_step_save || strcmpi(char(run_opts.latest_save_mode), 'full');
            if write_full_diag
                step_diag = make_step_diag(Energy_system(j), newton_iteration, gmres_iteration, ...
                    qmax(j), qmin(j), Max_M_eig(j), Min_M_eig(j), Max_M_inv_eig(j), Min_M_inv_eig(j), ...
                    div_max_interior(j), div_max_all(j), div_max_boundary(j), div_l2_interior(j), ...
                    projection_cleanup_passes(j), q_rel, e_rel, steady_counter, step_stop_reason, solver_info);
                step_diag.compute_closure_eigs = run_opts.compute_closure_eigs;
                step_diag.save_closure_blocks = run_opts.save_closure_blocks && isfield(solver_info, 'closure_blocks');
                step_diag.energy_seconds = energy_seconds(j);
                step_diag.eigenframe_seconds = eigenframe_seconds(j);
                step_diag.eigen_diag_seconds = eigen_diag_seconds(j);
                if run_opts.save_closure_blocks && isfield(solver_info, 'closure_blocks')
                    step_diag.M_blocks = solver_info.closure_blocks.M;
                    step_diag.M_inv_blocks = solver_info.closure_blocks.M_inv;
                end
            else
                step_diag = struct();
            end
            if do_latest_save
                step_writer = BE_stepfile_writer_append(step_writer, j, j * dt, qnew, p, step_diag, do_full_step_save);
                io_bytes(j) = estimate_step_io_bytes(run_opts.step_output_dir, j, do_full_step_save);
            end
            io_seconds(j) = toc(io_timer);
        end

        if run_opts.print_stride > 0 && (j == start_step + 1 || mod(j, run_opts.print_stride) == 0 || steady_now)
            if isfinite(next_energy)
                fprintf(['step %d/%d, E = %.9e, Newton = %d, GMRES = %d, ' ...
                    'q_rel = %.3e, E_rel = %.3e, steady_counter = %d, stop = %s, ' ...
                    'div_int = %.3e, div_all = %.3e, cleanup = %d\n'], ...
                    j, params.ntime, next_energy, newton_iteration, gmres_iteration, ...
                    q_rel, e_rel, steady_counter, char(step_stop_reason), ...
                    div_max_interior(j), div_max_all(j), projection_cleanup_passes(j));
            else
                fprintf(['step %d/%d, Newton = %d, GMRES = %d, ' ...
                    'q_rel = %.3e, steady_counter = %d, stop = %s, ' ...
                    'div_int = %.3e, div_all = %.3e, cleanup = %d\n'], ...
                    j, params.ntime, newton_iteration, gmres_iteration, ...
                    q_rel, steady_counter, char(step_stop_reason), ...
                    div_max_interior(j), div_max_all(j), projection_cleanup_passes(j));
            end
        end

        qv = qnew;
        if isfinite(next_energy)
            last_energy = next_energy;
        end
        last_step = j;

        if steady_now
            stop_reason = "steady_state";
            fprintf('Steady stop at step %d/%d, consecutive = %d.\n', ...
                j, params.ntime, steady_counter);
            break;
        end
    end

    if stop_reason == "completed_requested_steps" && run_opts.stop_step > 0 ...
            && max_step < params.ntime && last_step == max_step
        stop_reason = "stop_step";
    end

    total_time = toc(time1);

    if run_opts.save_step_files
        fprintf('Saved step files to %s (completed_step = %d).\n', ...
            run_opts.step_output_dir, last_step);
    end

    fprintf('\n================ MATLAB Timing ================\n');
    fprintf('Total time = %.6f seconds\n', total_time);
    fprintf('Completed steps = %d\n', last_step);
    fprintf('Average time per completed step = %.6f seconds\n', ...
        total_time / max(1, last_step - start_step));
    fprintf('Stop reason = %s\n', char(stop_reason));
    fprintf('================================================\n');

    diagnostic_steps = (start_step + 1:last_step).';
    diagnostics = struct();
    diagnostics.step = diagnostic_steps;
    diagnostics.time = dt * diagnostic_steps;
    diagnostics.energy = Energy_system(diagnostic_steps);
    diagnostics.newton = nnewton(diagnostic_steps);
    diagnostics.gmres = ngmres(diagnostic_steps);
    diagnostics.newton_absres = newton_absres(diagnostic_steps);
    diagnostics.newton_relres = newton_relres(diagnostic_steps);
    diagnostics.closure_seconds = closure_seconds(diagnostic_steps);
    diagnostics.newton_seconds = newton_seconds(diagnostic_steps);
    diagnostics.gmres_seconds = gmres_seconds(diagnostic_steps);
    diagnostics.projection_seconds = projection_seconds(diagnostic_steps);
    diagnostics.energy_seconds = energy_seconds(diagnostic_steps);
    diagnostics.eigenframe_seconds = eigenframe_seconds(diagnostic_steps);
    diagnostics.eigen_diag_seconds = eigen_diag_seconds(diagnostic_steps);
    diagnostics.io_seconds = io_seconds(diagnostic_steps);
    diagnostics.io_bytes = io_bytes(diagnostic_steps);
    diagnostics.converged = converged(diagnostic_steps);
    diagnostics.q_relative_change = q_relative_change(diagnostic_steps);
    diagnostics.energy_relative_change = energy_relative_change(diagnostic_steps);
    diagnostics.steady_counter = steady_counter_history(diagnostic_steps);
    diagnostics.stop_reason = stop_reason_history(diagnostic_steps);
    diagnostics.final_stop_reason = stop_reason;
    diagnostics.qmax = qmax(diagnostic_steps);
    diagnostics.qmin = qmin(diagnostic_steps);
    diagnostics.Max_M_eig = Max_M_eig(diagnostic_steps);
    diagnostics.Max_M_inv_eig = Max_M_inv_eig(diagnostic_steps);
    diagnostics.Min_M_eig = Min_M_eig(diagnostic_steps);
    diagnostics.Min_M_inv_eig = Min_M_inv_eig(diagnostic_steps);
    diagnostics.div_max_interior = div_max_interior(diagnostic_steps);
    diagnostics.div_max_all = div_max_all(diagnostic_steps);
    diagnostics.div_max_boundary = div_max_boundary(diagnostic_steps);
    diagnostics.div_l2_interior = div_l2_interior(diagnostic_steps);
    diagnostics.projection_cleanup_passes = projection_cleanup_passes(diagnostic_steps);
    diagnostics.total_time = total_time;
    diagnostics.completed_step = last_step;
    diagnostics.start_step = start_step;
    diagnostics.params = params;
    diagnostics.run_opts = run_opts;
    diagnostics.solver_opts = solver_opts;
    diagnostics.init_meta = init_meta;
    diagnostics.initial_energy_seconds = initial_energy_seconds;
    diagnostics.final_state = qv;
    diagnostics.final_pressure = p;
    diagnostics.saved_states = qv_save;

    if run_opts.save_diagnostics_mat
        if run_opts.restart_from_step_files
            diagnostics_filename = sprintf('diagnostics_dirichlet_legendre_from_step_%06d.mat', start_step);
        else
            diagnostics_filename = 'diagnostics_dirichlet_legendre.mat';
        end
        save(diagnostics_filename, 'diagnostics');
        fprintf('Saved diagnostics to %s.\n', diagnostics_filename);
    end

    if run_opts.save_diagnostics_csv
        write_diagnostics_csv(diagnostics, run_opts.diagnostics_csv_stride);
    end
end

function params = default_case_parameters(params)
    if nargin < 1 || isempty(params)
        params = struct();
    end

    params = set_default(params, 'c02', 13.111739244);
    params = set_default(params, 'c21', 1.6e-3);
    params = set_default(params, 'c22', 2.0e-3);
    params = set_default(params, 'c24', 1.5e-3);
    params = set_default(params, 'rhos', 1);
    params = set_default(params, 'eta', 1);
    params = set_default(params, 'Length', 2);
    params = set_default(params, 'n', 31);
    params = set_default(params, 'time', 10);
    params = set_default(params, 'ntime', 10000);
    params = set_default(params, 'nmax', 50);
    params = set_default(params, 'bc_kind', 'smooth_demo');
    params = set_default(params, 'initial_profile', 'smooth');
end

function opts = default_solver_options(opts)
    if nargin < 1 || isempty(opts)
        opts = struct();
    end

    opts = set_default(opts, 'verbose', false);
    opts = set_default(opts, 'newton_rel_tol', 1e-8);
    opts = set_default(opts, 'newton_abs_tol', 1e-10);
    opts = set_default(opts, 'gmres_tol', 1e-8);
    opts = set_default(opts, 'gmres_restart', []);
    opts = set_default(opts, 'gmres_max_iter', []);
    opts = set_default(opts, 'gmres_max_outer', 100);
    opts = set_default(opts, 'use_parallel_closure', 'auto');
    opts = set_default(opts, 'parallel_threshold', 512);
    opts = set_default(opts, 'auto_start_parallel_pool', false);
    opts = set_default(opts, 'parallel_pool_kind', 'threads');
end

function s = set_default(s, name, value)
    if ~isfield(s, name) || isempty(s.(name))
        s.(name) = value;
    end
end

function tf = should_compute_initial_energy(run_opts)
    tf = run_opts.energy_stride > 0 ...
        || (run_opts.enable_steady_stop && run_opts.steady_use_energy ...
        && run_opts.steady_energy_stride > 0);
end

function nbytes = estimate_step_io_bytes(outdir, step, wrote_full_step)
    nbytes = 0;
    latest_file = fullfile(outdir, 'latest_step.mat');
    nbytes = nbytes + file_size_bytes(latest_file);
    if wrote_full_step
        nbytes = nbytes + file_size_bytes(BE_stepfile_name(outdir, step));
    end
end

function nbytes = file_size_bytes(filename)
    info = dir(filename);
    if isempty(info)
        nbytes = 0;
    else
        nbytes = info.bytes;
    end
end

function step_diag = make_step_diag(energy, newton_iteration, gmres_iteration, ...
        qmax, qmin, Max_M_eig, Min_M_eig, Max_M_inv_eig, Min_M_inv_eig, ...
        div_max_interior, div_max_all, div_max_boundary, div_l2_interior, ...
        cleanup_passes, q_rel, e_rel, steady_counter, stop_reason, solver_info)
    step_diag = struct();
    step_diag.energy = energy;
    step_diag.newton = newton_iteration;
    step_diag.gmres = gmres_iteration;
    step_diag.qmax = qmax;
    step_diag.qmin = qmin;
    step_diag.Max_M_eig = Max_M_eig;
    step_diag.Min_M_eig = Min_M_eig;
    step_diag.Max_M_inv_eig = Max_M_inv_eig;
    step_diag.Min_M_inv_eig = Min_M_inv_eig;
    step_diag.div_max_interior = div_max_interior;
    step_diag.div_max_all = div_max_all;
    step_diag.div_max_boundary = div_max_boundary;
    step_diag.div_l2_interior = div_l2_interior;
    step_diag.projection_cleanup_passes = cleanup_passes;
    step_diag.q_relative_change = q_rel;
    step_diag.energy_relative_change = e_rel;
    step_diag.steady_counter = steady_counter;
    step_diag.stop_reason = char(stop_reason);
    step_diag.solver_info = strip_heavy_solver_info(solver_info);
end

function solver_info_light = strip_heavy_solver_info(solver_info)
    solver_info_light = solver_info;
    heavy_fields = {'closure_blocks'};
    for k = 1:numel(heavy_fields)
        if isfield(solver_info_light, heavy_fields{k})
            solver_info_light = rmfield(solver_info_light, heavy_fields{k});
        end
    end
end

function write_diagnostics_csv(diagnostics, stride)
    if isempty(diagnostics.step)
        return;
    end
    stride = max(1, stride);
    keep = false(size(diagnostics.step));
    keep(1:stride:end) = true;
    keep(end) = true;

    T = table(diagnostics.step(keep), diagnostics.time(keep), diagnostics.energy(keep), ...
        diagnostics.newton(keep), diagnostics.gmres(keep), ...
        diagnostics.q_relative_change(keep), diagnostics.energy_relative_change(keep), ...
        diagnostics.steady_counter(keep), diagnostics.stop_reason(keep), ...
        diagnostics.div_max_interior(keep), diagnostics.div_max_all(keep), ...
        'VariableNames', {'step', 'time', 'energy', 'newton', 'gmres', ...
        'q_relative_change', 'energy_relative_change', 'steady_counter', ...
        'stop_reason', 'div_max_interior', 'div_max_all'});
    writetable(T, 'diagnostics_dirichlet_legendre.csv');
    fprintf('Saved diagnostics CSV to diagnostics_dirichlet_legendre.csv.\n');
end
