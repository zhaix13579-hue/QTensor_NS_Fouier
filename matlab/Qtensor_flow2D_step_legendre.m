function [q_new, p_new, niter, iter_number, a_now, M_eig, M_inv_eig, projection_info, solver_info] = Qtensor_flow2D_step_legendre( ...
        q_old, p_old, mesh_eigenvalues, mesh_eigenvector, ops, bc, nmax, dt, ...
        c02, c21, c22, c24, a_i, iter_time, rhos, eta, solver_opts)
    % One time step for the nonhomogeneous Dirichlet Legendre discretization.
    %
    % The unknown is the 8-component nodal state
    %
    %     (q1,...,q5,v1,v2,v3)
    %
    % on an LGL tensor-product grid. Interior rows solve the semi-implicit
    % Beris-Edwards time-discrete equations. Boundary rows are replaced by
    %
    %     q_i^{n+1} = g_i(t_{n+1}),
    %
    % so the nonlinear system contains the general Dirichlet condition
    % directly. The Jacobian used by GMRES is Jacobi_G_legendre, an analytic
    % directional derivative of this residual with identity boundary rows.

    if nargin < 17 || isempty(solver_opts)
        solver_opts = default_solver_options_legendre();
    else
        solver_opts = default_solver_options_legendre(solver_opts);
    end

    n = ops.n;
    N = n * n;
    maxiter_number = min(5000, 8 * N);

    [q_index, v_index] = BE_state_indices(n);
    boundary_rows = BE_state_boundary_indices(ops, 1:8);
    bc_state = BE_dirichlet_state(ops, bc, iter_time * dt);

    % Start Newton's iteration on the affine Dirichlet constraint manifold.
    % This avoids asking the nonlinear solve to discover boundary values.
    q_new = BE_apply_dirichlet_state(q_old, bc_state, ops);

    tic;
    % M, M_inv, m4P and Q4 are pointwise 5-by-5 closure tensors. They are
    % stored as block5 operators, mathematically equivalent to 5N-by-5N
    % block diagonal matrices but cheaper for matvecs and field extraction.
    [M, M_inv, m4P, Q4, a_now, M_eig, M_inv_eig] = build_closure_matrices_legendre( ...
        mesh_eigenvalues, mesh_eigenvector, a_i, iter_time, n, solver_opts);
    time_m4tensor = toc;
    if solver_opts.verbose
        fprintf('The time for Q4Tensor is: %f. \n', time_m4tensor);
    end

    b_right = b_right_vec_legendre(q_old, p_old, ops, M, c02, c24, dt, m4P, rhos);

    Res_fun = @(q) residual_legendre(q, q_old, b_right, bc_state, boundary_rows, ops, ...
        c21, c22, c24, dt, M, m4P, Q4, rhos, eta);

    r0 = Res_fun(q_new);
    n0 = norm(r0, 2);
    newton_stop = max(solver_opts.newton_abs_tol, solver_opts.newton_rel_tol * max(1, n0));

    niter = 0;
    iter_number = 0;
    gmres_total = 0;
    projection_info = struct();
    solver_info = struct();
    solver_info.initial_residual_norm = n0;
    solver_info.final_residual_norm = n0;
    solver_info.final_relative_residual = n0 / max(1, n0);
    solver_info.newton_stop = newton_stop;
    solver_info.closure_seconds = time_m4tensor;
    solver_info.newton_seconds = 0;
    solver_info.gmres_seconds = 0;
    solver_info.projection_seconds = 0;
    if solver_opts.return_closure_blocks
        solver_info.closure_blocks = struct('M', M.blocks, 'M_inv', M_inv.blocks);
    end
    solver_info.gmres_flags = [];
    solver_info.gmres_relres = [];
    solver_info.gmres_iterations = [];
    solver_info.line_search_steps = [];
    solver_info.converged = n0 <= newton_stop;
    solver_info.failure_reason = '';

    newton_timer = tic;
    if n0 >= newton_stop
        for iter_step = 1:nmax
            niter = iter_step;
            r_now = Res_fun(q_new);

            A_fun = @(w) Jacobi_G_legendre(w, q_new, q_old, ops, c21, c22, c24, ...
                rhos, M, m4P, Q4, dt, eta, boundary_rows);
            % The preconditioner applies M_inv pointwise to Q-components and
            % rho^{-1} to velocity components. Boundary rows remain identity
            % because the residual rows are q_i - g_i.
            P_fun = @(be) block_preconditioner_legendre(be, M_inv, q_index, v_index, boundary_rows, rhos);

            tic;
            [w_new, FL, gmres_relres, gmres_iter] = run_gmres_legendre(A_fun, r_now, solver_opts, maxiter_number, P_fun);
            time_gmres = toc;
            solver_info.gmres_seconds = solver_info.gmres_seconds + time_gmres;
            gmres_count = gmres_iteration_count_legendre(gmres_iter);
            gmres_total = gmres_total + gmres_count;
            iter_number = gmres_total;
            solver_info.gmres_flags(end + 1, 1) = FL;
            solver_info.gmres_relres(end + 1, 1) = gmres_relres;
            solver_info.gmres_iterations(end + 1, 1) = gmres_count;
            if solver_opts.verbose
                fprintf('The time for gmres is: %f. \n', time_gmres);
                fprintf('The iteration flag of gmres is %d. \n', FL);
            end

            if FL ~= 0
                warning('QtensorFlowLegendre:GMRESNotConverged', ...
                    'GMRES did not converge cleanly. flag=%d, iterations=%s.', FL, mat2str(gmres_iter));
            end

            alpha = 1;
            q_candidate = q_new;
            line_search_halves = 0;

            while true
                q_candidate = q_new - alpha * w_new;
                q_candidate = BE_apply_dirichlet_state(q_candidate, bc_state, ops);

                % The entropy domain imposes admissibility of Q eigenvalues.
                % The line search currently enforces admissibility; residual
                % decrease is handled by Newton convergence after acceptance.
                if Quasi_entropy2_Flag(q_candidate, n) == 1
                    break;
                end

                alpha = 0.5 * alpha;
                line_search_halves = line_search_halves + 1;

                if alpha < 1e-8
                    error('QtensorFlowLegendre:LineSearchFailed', ...
                        'Line search failed to preserve Q admissibility.');
                end
            end

            solver_info.line_search_steps(end + 1, 1) = line_search_halves;
            q_new = q_candidate;
            nr = norm(Res_fun(q_new), 2);
            solver_info.final_residual_norm = nr;
            solver_info.final_relative_residual = nr / max(1, n0);

            if nr <= newton_stop
                solver_info.converged = true;
                break;
            end
        end

        if solver_info.final_residual_norm > newton_stop
            solver_info.converged = false;
            solver_info.failure_reason = 'newton_max_reached';
        end
    end
    solver_info.newton_seconds = toc(newton_timer);

    projection_timer = tic;
    [q_new, p_new, projection_info] = BE_pressure_project_legendre(q_new, p_old, ops, dt, rhos, bc_state);
    solver_info.projection_seconds = toc(projection_timer);
    q_new = BE_apply_dirichlet_state(q_new, bc_state, ops);
end

function opts = default_solver_options_legendre(opts)
    if nargin < 1 || isempty(opts)
        opts = struct();
    end

    if ~isfield(opts, 'newton_rel_tol') || isempty(opts.newton_rel_tol)
        opts.newton_rel_tol = 1e-10;
    end

    if ~isfield(opts, 'newton_abs_tol') || isempty(opts.newton_abs_tol)
        opts.newton_abs_tol = 1e-12;
    end

    if ~isfield(opts, 'gmres_tol') || isempty(opts.gmres_tol)
        opts.gmres_tol = 1e-10;
    end

    if ~isfield(opts, 'gmres_restart')
        opts.gmres_restart = [];
    end

    if ~isfield(opts, 'gmres_max_outer') || isempty(opts.gmres_max_outer)
        opts.gmres_max_outer = 100;
    end

    if ~isfield(opts, 'gmres_max_iter')
        opts.gmres_max_iter = [];
    end

    if ~isfield(opts, 'verbose') || isempty(opts.verbose)
        opts.verbose = false;
    end

    if ~isfield(opts, 'compute_closure_eigs') || isempty(opts.compute_closure_eigs)
        opts.compute_closure_eigs = false;
    end

    if ~isfield(opts, 'return_closure_blocks') || isempty(opts.return_closure_blocks)
        opts.return_closure_blocks = false;
    end

    if ~isfield(opts, 'use_parallel_closure') || isempty(opts.use_parallel_closure)
        opts.use_parallel_closure = 'auto';
    end

    if ~isfield(opts, 'parallel_threshold') || isempty(opts.parallel_threshold)
        opts.parallel_threshold = 512;
    end

    if ~isfield(opts, 'auto_start_parallel_pool') || isempty(opts.auto_start_parallel_pool)
        opts.auto_start_parallel_pool = false;
    end

    if ~isfield(opts, 'parallel_pool_kind') || isempty(opts.parallel_pool_kind)
        opts.parallel_pool_kind = 'threads';
    end
end

function Re = residual_legendre(q_new, q_old, b_right, bc_state, boundary_rows, ops, ...
        c21, c22, c24, dt, M, m4P, Q4, rhos, eta)
    % Interior residual: left(q^{n+1}; q^n) - right(q^n).
    % Boundary residual: q^{n+1} - g(t_{n+1}).
    bl = b_left_vec_legendre(q_new, q_old, ops, c21, c22, c24, dt, M, m4P, Q4, rhos, eta);
    Re = bl - b_right;
    Re(boundary_rows) = q_new(boundary_rows) - bc_state(boundary_rows);
end

function z = block_preconditioner_legendre(be, M_inv, q_index, v_index, boundary_rows, rhos)
    % Approximate inverse of the dominant local mobility/mass block.
    % This preserves the mathematical block structure:
    %   Q block      : M^{-1}
    %   velocity    : rho^{-1} I
    %   Dirichlet   : I
    z = be;
    z(q_index) = BE_block5_matvec(M_inv, be(q_index));
    z(v_index) = be(v_index) / rhos;
    z(boundary_rows) = be(boundary_rows);
end

function [M, M_inv, m4P, Q4, a_now, M_eig, M_inv_eig] = build_closure_matrices_legendre( ...
        mesh_eigenvalues, mesh_eigenvector, a_i, iter_time, n, solver_opts)
    % Build pointwise fourth-order closure tensors from the local Q spectrum.
    % For each grid point k, M4tensor_Q returns the same 5-by-5 matrices as
    % the original sparse implementation. The only change is storage:
    % columns M_vals(:,k) are reshaped into blocks(:,:,k).
    N = n * n;
    block_count = 25;

    M_vals = zeros(block_count, N);
    M_inv_vals = zeros(block_count, N);
    m4P_vals = zeros(block_count, N);
    Q4_vals = zeros(block_count, N);
    if solver_opts.compute_closure_eigs
        M_eig_vals = zeros(5, N);
        M_inv_eig_vals = zeros(5, N);
    else
        M_eig_vals = NaN(5, N);
        M_inv_eig_vals = NaN(5, N);
    end
    a_now_vec = cell(N, 1);

    if should_use_parallel_legendre(N, solver_opts)
        parfor k = 1:N
            [M_temp, M_inv_temp, m4P_temp, Q4_temp, a_temp] = M4tensor_Q( ...
                mesh_eigenvalues{k}, mesh_eigenvector{k}, a_i{k}, iter_time);
            M_vals(:, k) = M_temp(:);
            M_inv_vals(:, k) = M_inv_temp(:);
            m4P_vals(:, k) = m4P_temp(:);
            Q4_vals(:, k) = Q4_temp(:);
            if solver_opts.compute_closure_eigs
                M_eig_vals(:, k) = eig(M_temp);
                M_inv_eig_vals(:, k) = eig(M_inv_temp);
            end
            a_now_vec{k} = a_temp;
        end
    else
        for k = 1:N
            [M_temp, M_inv_temp, m4P_temp, Q4_temp, a_temp] = M4tensor_Q( ...
                mesh_eigenvalues{k}, mesh_eigenvector{k}, a_i{k}, iter_time);
            M_vals(:, k) = M_temp(:);
            M_inv_vals(:, k) = M_inv_temp(:);
            m4P_vals(:, k) = m4P_temp(:);
            Q4_vals(:, k) = Q4_temp(:);
            if solver_opts.compute_closure_eigs
                M_eig_vals(:, k) = eig(M_temp);
                M_inv_eig_vals(:, k) = eig(M_inv_temp);
            end
            a_now_vec{k} = a_temp;
        end
    end

    M = BE_block5_create(M_vals, n, 'M');
    M_inv = BE_block5_create(M_inv_vals, n, 'M_inv');
    m4P = BE_block5_create(m4P_vals, n, 'm4P');
    Q4 = BE_block5_create(Q4_vals, n, 'Q4');
    M_eig = M_eig_vals(:).';
    M_inv_eig = M_inv_eig_vals(:).';
    a_now = reshape(a_now_vec, n, n);
end

function tf = should_use_parallel_legendre(N, opts)
    persistent checked can_parallel

    mode = opts.use_parallel_closure;
    if ischar(mode) || isstring(mode)
        mode = lower(char(mode));
    end

    if islogical(mode) && ~mode
        tf = false;
        return;
    end
    if (ischar(mode) || isstring(mode)) && strcmp(mode, 'false')
        tf = false;
        return;
    end
    if (ischar(mode) || isstring(mode)) && strcmp(mode, 'auto') && N < opts.parallel_threshold
        tf = false;
        return;
    end

    if isempty(checked)
        checked = true;
        can_parallel = false;

        if exist('OCTAVE_VERSION', 'builtin')
            tf = false;
            return;
        end

        try
            can_parallel = license('test', 'Distrib_Computing_Toolbox') == 1;

            if can_parallel
                pool = gcp('nocreate');

                if isempty(pool) && opts.auto_start_parallel_pool
                    if strcmpi(opts.parallel_pool_kind, 'threads')
                        try
                            parpool('threads');
                        catch
                            parpool('local');
                        end
                    else
                        parpool(opts.parallel_pool_kind);
                    end
                end
                can_parallel = ~isempty(gcp('nocreate'));
            end
        catch
            can_parallel = false;
        end
    end

    tf = can_parallel;
end


function [x, flag, relres, iter] = run_gmres_legendre(A_fun, b, opts, maxiter_number, P_fun)
    if isempty(opts.gmres_max_iter)
        maxiter = maxiter_number;
    else
        maxiter = min(maxiter_number, opts.gmres_max_iter);
    end

    if isempty(opts.gmres_restart)
        [x, flag, relres, iter] = gmres(A_fun, b, [], opts.gmres_tol, maxiter, P_fun);
    else
        [x, flag, relres, iter] = gmres(A_fun, b, opts.gmres_restart, opts.gmres_tol, opts.gmres_max_outer, P_fun);
    end
end

function it = gmres_iteration_count_legendre(iter)
    if isempty(iter)
        it = 0;
    elseif numel(iter) == 1
        it = iter(end);
    else
        it = iter(1) * iter(2);
    end
end
