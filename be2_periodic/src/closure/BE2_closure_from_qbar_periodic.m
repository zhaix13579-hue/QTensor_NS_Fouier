function closure = BE2_closure_from_qbar_periodic(qbar, params, opts)
%BE2_CLOSURE_FROM_QBAR_PERIODIC Build closure blocks from projected qbar.
%   qbar must be Ny-by-Nx-by-5.  This routine first projects qbar into
%   Q_epsilon and uses only the projected field for closure/mobility blocks.
%   It does not modify or return an overwritten qbar for the PDE state.
    if nargin < 2 || isempty(params)
        params = struct(); %#ok<NASGU>
    else
        params = BE2_default_params(params); %#ok<NASGU>
    end
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);

    if ndims(qbar) ~= 3 || size(qbar, 3) ~= 5
        error('BE2_closure_from_qbar_periodic:InvalidQbar', 'qbar must be Ny-by-Nx-by-5.');
    end

    if opts.use_closure_parfor
        [closure, ~] = BE2_closure_solve_from_q_parfor_prototype(qbar, opts);
        return;
    end

    [qbar_proj, proj_info] = BE2_project_Qfield_qepsilon(qbar, opts.epsilon_projection);
    Qfield = BE2_q5_to_Qmat(qbar_proj);

    Ny = size(qbar, 1);
    Nx = size(qbar, 2);
    Npts = Ny * Nx;

    M_blocks = NaN(Ny, Nx, 5, 5);
    M_inv_blocks = NaN(Ny, Nx, 5, 5);
    N_blocks = NaN(Ny, Nx, 5, 5);
    M4_blocks = NaN(Ny, Nx, 5, 5);

    min_eig_M_vals = NaN(Npts, 1);
    min_eig_M_inv_vals = NaN(Npts, 1);
    cond_M_vals = NaN(Npts, 1);
    failed = false(Npts, 1);
    failure_messages = strings(Npts, 1);
    point_infos = cell(Npts, 1);

    k = 0;
    for j = 1:Ny
        for i = 1:Nx
            k = k + 1;
            Qloc = squeeze(Qfield(j, i, :, :));
            try
                [Mloc, M_inv_loc, Nloc, M4loc, point_info] = BE2_closure_single_Qmat(Qloc, opts);
                M_blocks(j, i, :, :) = reshape(Mloc, 1, 1, 5, 5);
                M_inv_blocks(j, i, :, :) = reshape(M_inv_loc, 1, 1, 5, 5);
                N_blocks(j, i, :, :) = reshape(Nloc, 1, 1, 5, 5);
                M4_blocks(j, i, :, :) = reshape(M4loc, 1, 1, 5, 5);
                min_eig_M_vals(k) = point_info.min_eig_M;
                min_eig_M_inv_vals(k) = point_info.min_eig_M_inv;
                cond_M_vals(k) = point_info.cond_M;
                point_infos{k} = point_info;
            catch err
                failed(k) = true;
                failure_messages(k) = string(err.message);
                point_infos{k} = struct('distance_to_lower', NaN, ...
                    'distance_to_upper', NaN);
            end
        end
    end

    num_failed = sum(failed);
    if num_failed > 0 && opts.closure_fail_on_error
        first = find(failed, 1, 'first');
        error('BE2_closure_from_qbar_periodic:ClosureFailed', ...
            'closure failed at %d/%d points; first failure: %s', ...
            num_failed, Npts, failure_messages(first));
    end

    finite_M = min_eig_M_vals(isfinite(min_eig_M_vals));
    finite_M_inv = min_eig_M_inv_vals(isfinite(min_eig_M_inv_vals));
    finite_cond = cond_M_vals(isfinite(cond_M_vals));

    closure_info = struct();
    closure_info.num_points = Npts;
    closure_info.num_failed = num_failed;
    closure_info.max_projection_correction = proj_info.max_correction_inf;
    closure_info.projection_count = proj_info.projection_count;
    closure_info.region_counts = proj_info.region_counts;
    closure_info.min_eig_M = min_or_nan(finite_M);
    closure_info.min_eig_M_inv = min_or_nan(finite_M_inv);
    closure_info.max_cond_M = max_or_nan(finite_cond);
    closure_info.failed = failed;
    closure_info.failure_messages = failure_messages;
    bfgs_diag = BE2_closure_diagnostics(point_infos);
    closure_info.max_closure_iter = bfgs_diag.max_closure_iter;
    closure_info.max_closure_grad_norm = bfgs_diag.max_closure_grad_norm;
    closure_info.closure_failure_count = bfgs_diag.closure_failure_count;
    closure_info.closure_reset_count = bfgs_diag.closure_reset_count;
    closure_info.closure_line_search_failure_count = bfgs_diag.closure_line_search_failure_count;
    closure_info.closure_invalid_direction_count = bfgs_diag.closure_invalid_direction_count;
    closure_info.min_distance_to_lower = bfgs_diag.min_distance_to_lower;
    closure_info.min_distance_to_upper = bfgs_diag.min_distance_to_upper;
    if opts.closure_diagnostics
        closure_info.min_eig_M_values = reshape(min_eig_M_vals, Ny, Nx);
        closure_info.min_eig_M_inv_values = reshape(min_eig_M_inv_vals, Ny, Nx);
        closure_info.cond_M_values = reshape(cond_M_vals, Ny, Nx);
        closure_info.point_infos = reshape(point_infos, Ny, Nx);
    end

    closure = struct();
    closure.M = M_blocks;
    closure.M_inv = M_inv_blocks;
    closure.N = N_blocks;
    closure.M4 = M4_blocks;
    closure.m4P = N_blocks;
    closure.B = N_blocks;
    closure.Q4 = M4_blocks;
    closure.qbar_proj = qbar_proj;
    closure.proj_info = proj_info;
    closure.closure_info = closure_info;
end

function value = min_or_nan(x)
    if isempty(x)
        value = NaN;
    else
        value = min(x(:));
    end
end

function value = max_or_nan(x)
    if isempty(x)
        value = NaN;
    else
        value = max(x(:));
    end
end
