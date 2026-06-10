function [U_trial, proposal_info] = BE2_newton_proposal_once( ...
    U_base, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts)
%BE2_NEWTON_PROPOSAL_ONCE Compute one damped Newton correction proposal.
%   This routine builds the frozen-context analytic JVP operator, solves one
%   linear correction, and applies a proposal line search.  It intentionally
%   performs no nonlinear outer iteration.
    if nargin < 8 || isempty(params)
        params = struct();
    end
    if nargin < 9 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(U_base, q_cur, q_prev, v_cur, v_prev, p_cur, ops);
    prof = BE2_periodic_profile_context(opts);

    U_base = U_base(:);
    op = BE2_make_jvp_operator_periodic( ...
        U_base, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
    R_base = op.R_base(:);
    base_norm = norm(R_base(:), 2);

    [deltaU, lin_info] = BE2_gmres_solve_jvp_correction(op, R_base, opts);
    [U_trial, alpha, ls_info] = BE2_line_search_newton_proposal( ...
        U_base, deltaU, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);

    if ls_info.accepted
        resfun = @(U) BE2_residual_coupled_second_order_periodic( ...
            U, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
        resfun = BE2_profiled_residual_evaluator_wrapper(resfun, prof, opts);
        R_trial = resfun(U_trial);
        trial_norm = norm(R_trial(:), 2);
    else
        trial_norm = ls_info.trial_residual_norm;
    end

    proposal_info = struct();
    proposal_info.lin_info = lin_info;
    proposal_info.ls_info = ls_info;
    proposal_info.base_residual_norm = base_norm;
    proposal_info.trial_residual_norm = trial_norm;
    proposal_info.residual_reduction_ratio = trial_norm / max(base_norm, eps);
    proposal_info.accepted = ls_info.accepted;
    proposal_info.deltaU_norm = norm(deltaU(:), 2);
    proposal_info.alpha = alpha;
    proposal_info.used_analytic_jvp = lin_info.used_analytic_jvp;
    proposal_info.operator_R_base_norm = op.R_base_norm;
    proposal_info.linear_residual_reduction_ratio = lin_info.linear_residual_reduction_ratio;
    proposal_info.projection_count = op.ctx.proj_info.projection_count;
    proposal_info.max_projection_correction = op.ctx.proj_info.max_correction_inf;
end

function validate_inputs(U_base, q_cur, q_prev, v_cur, v_prev, p_cur, ops)
    if ~isvector(U_base) || numel(U_base) ~= 8 * ops.Nx * ops.Ny
        error('BE2_newton_proposal_once:InvalidUBase', ...
            'U_base must have length 8*Nx*Ny.');
    end
    if ndims(q_cur) ~= 3 || ~isequal(size(q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_newton_proposal_once:InvalidQCur', 'q_cur must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(q_prev), size(q_cur))
        error('BE2_newton_proposal_once:InvalidQPrev', 'q_prev must match q_cur.');
    end
    if ndims(v_cur) ~= 3 || ~isequal(size(v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_newton_proposal_once:InvalidVCur', 'v_cur must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(v_prev), size(v_cur))
        error('BE2_newton_proposal_once:InvalidVPrev', 'v_prev must match v_cur.');
    end
    if ~ismatrix(p_cur) || ~isequal(size(p_cur), [ops.Ny, ops.Nx])
        error('BE2_newton_proposal_once:InvalidPressure', 'p_cur must be Ny-by-Nx.');
    end
end
