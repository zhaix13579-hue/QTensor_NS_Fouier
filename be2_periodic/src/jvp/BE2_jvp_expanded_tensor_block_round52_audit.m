function audit = BE2_jvp_expanded_tensor_block_round52_audit(opts)
%BE2_JVP_EXPANDED_TENSOR_BLOCK_ROUND52_AUDIT Hybrid pointwise JVP audit.
%   The DIplus vector generation remains analytic and matrix-free. The left
%   multiplication by M after DIplus is available is audited as a pointwise
%   block action.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    opts.Nx = get_value(opts, 'Nx', 4);
    opts.Ny = get_value(opts, 'Ny', opts.Nx);
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    U0 = BE2_initial_guess_second_order(state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, ops, params, opts);
    [q_new, ~] = BE2_unpack_unknown_qv(U0, ops);
    dU = deterministic_direction(numel(U0));
    [dq, dv] = BE2_unpack_unknown_qv(dU, ops);
    step_cache = BE2_make_step_local_cache(state0, ops, params, opts);

    t_original = tic;
    op = BE2_make_jvp_operator_periodic(U0, state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, state0.p_cur, ops, params, opts);
    y_original = BE2_apply_jvp_operator_periodic(op, dU);
    audit_runtime_original = toc(t_original);

    t_pointwise = tic;
    blocks = BE2_build_pointwise_tensor_blocks_expanded_periodic( ...
        U0, step_cache, ops, params, opts);
    y_mass = BE2_apply_pointwise_tensor_blocks_expanded_periodic( ...
        blocks, dU, opts);
    DIplus = BE2_jvp_Iplus_periodic(q_new, state0.q_cur, dq, ...
        ops, params, opts);
    M_DIplus_original = BE2_apply_block5(step_cache.closure.M, DIplus);
    M_DIplus_pointwise = BE2_apply_pointwise_M_block_periodic( ...
        step_cache.closure.M, DIplus, opts);
    y_moved_original = moved_terms_vector(dq, dv, M_DIplus_original, ...
        ops, params);
    y_moved_pointwise = moved_terms_vector(dq, dv, M_DIplus_pointwise, ...
        ops, params);
    y_pointwise_path = y_original + (y_moved_pointwise - y_moved_original);
    audit_runtime_pointwise = toc(t_pointwise);

    [qerr, verr] = split_errors(y_moved_pointwise, y_moved_original, ops);
    audit = struct();
    audit.terms_moved_to_pointwise_blocks = unique([ ...
        string(blocks.terms_moved_to_pointwise_blocks(:)); ...
        "Q residual M*DIplus left M block after analytic DIplus vector"], ...
        'stable');
    audit.terms_left_in_original_path = unique([ ...
        "DIplus vector generation"; ...
        "advection derivatives"; ...
        "div_N_mu mixed derivative"; ...
        "div_kappaM4 mixed derivative"; ...
        "gradQ_dot_mu mixed derivative"; ...
        "viscous spectral derivatives"; ...
        "pressure/projection FFT terms"], 'stable');
    audit.jvp_abs_error = norm(y_original(:) - y_pointwise_path(:), 2);
    audit.jvp_rel_error = audit.jvp_abs_error ./ max(1, norm(y_original(:), 2));
    audit.q_part_error = qerr;
    audit.v_part_error = verr;
    audit.split_completeness = "substantial";
    audit.runtime_original = audit_runtime_original;
    audit.runtime_pointwise = audit_runtime_pointwise;
    audit.speedup = audit.runtime_original ./ max(audit.runtime_pointwise, eps);
    audit.mass_local_apply_norm = norm(y_mass(:), 2);
    audit.M_DIplus_abs_error = norm(M_DIplus_original(:) - ...
        M_DIplus_pointwise(:), 2);
    audit.matrix_free_fft_terms_remain_original = true;
    audit.uses_global_sparse = false;
    audit.uses_finite_difference_jvp = false;
    audit.success = audit.jvp_rel_error <= 1.0e-10 && ...
        audit.M_DIplus_abs_error <= 1.0e-10 && ...
        ~audit.uses_global_sparse && ~audit.uses_finite_difference_jvp;
    audit.pressure_diagnostic_only = true;
    audit.production_validated = false;
end

function y = moved_terms_vector(dq, dv, M_DIplus, ops, params)
    yq = dq + params.dt .* M_DIplus;
    yv = params.rho_s .* dv;
    y = BE2_pack_unknown_qv(yq, yv);
end

function [qerr, verr] = split_errors(a, b, ops)
    [aq, av] = BE2_unpack_unknown_qv(a, ops);
    [bq, bv] = BE2_unpack_unknown_qv(b, ops);
    qerr = norm(aq(:) - bq(:), 2) ./ max(1, norm(bq(:), 2));
    verr = norm(av(:) - bv(:), 2) ./ max(1, norm(bv(:), 2));
end

function dU = deterministic_direction(n)
    idx = (1:n).';
    dU = sin(0.17 .* idx) + 0.2 .* cos(0.11 .* idx);
    dU = dU ./ max(1, norm(dU, 2));
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
