function [deltaU, lin_info] = BE2_gmres_solve_jvp_correction(op, R_base, opts)
%BE2_GMRES_SOLVE_JVP_CORRECTION Solve one matrix-free linear correction.
%   Solves J*deltaU = -R_base with MATLAB gmres using the analytic operator
%   stored in op.apply.  This routine is a single linear correction helper,
%   not a nonlinear Newton driver.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    validate_inputs(op, R_base);
    prof = BE2_periodic_profile_context(opts);

    rhs = -R_base(:);
    t_gmres = tic;
    [deltaU, flag, relres, iter, resvec] = gmres( ...
        op.apply, rhs, opts.gmres_restart, opts.gmres_tol, opts.gmres_maxit);
    gmres_elapsed = toc(t_gmres);
    BE2_periodic_profile_accumulator(prof, 'metadata', ...
        struct('gmres_solve_time', gmres_elapsed, ...
        'gmres_iterations', iteration_count(iter)));
    deltaU = deltaU(:);

    linres = BE2_apply_jvp_operator_periodic(op, deltaU) + R_base(:);
    initial_norm = norm(R_base(:), 2);
    final_norm = norm(linres(:), 2);

    lin_info = struct();
    lin_info.flag = flag;
    lin_info.relres = relres;
    lin_info.iter = iter;
    lin_info.resvec = resvec;
    lin_info.initial_linear_residual_norm = initial_norm;
    lin_info.final_linear_residual_norm = final_norm;
    lin_info.linear_residual_reduction_ratio = final_norm / max(initial_norm, eps);
    lin_info.deltaU_norm = norm(deltaU(:), 2);
    lin_info.used_analytic_jvp = true;
end

function n = iteration_count(iter)
    if isempty(iter)
        n = NaN;
    else
        n = sum(double(iter(:)));
    end
end

function validate_inputs(op, R_base)
    if ~isstruct(op) || ~isfield(op, 'apply') || ~isa(op.apply, 'function_handle')
        error('BE2_gmres_solve_jvp_correction:InvalidOperator', ...
            'op must contain an apply function handle.');
    end
    if ~isfield(op, 'size') || numel(op.size) ~= 2
        error('BE2_gmres_solve_jvp_correction:InvalidOperatorSize', ...
            'op.size must be a two-entry vector.');
    end
    if ~isvector(R_base) || numel(R_base) ~= op.size(1)
        error('BE2_gmres_solve_jvp_correction:InvalidResidual', ...
            'R_base must be a vector of length op.size(1).');
    end
end
