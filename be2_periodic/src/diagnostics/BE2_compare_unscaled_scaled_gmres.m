function cmp = BE2_compare_unscaled_scaled_gmres(op, opts)
%BE2_COMPARE_UNSCALED_SCALED_GMRES Compare GMRES diagnostics with q/v scaling.
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    validate_operator(op);

    [delta_unscaled, info_unscaled] = BE2_gmres_solve_jvp_correction(op, op.R_base, opts);

    scales = BE2_estimate_qv_block_scales(op, opts);
    scaled_op = BE2_make_scaled_jvp_operator_diagnostic(op, scales, opts);
    scaled_rhs = scaled_op.to_scaled_rhs(-op.R_base);
    [y, flag, relres, iter, resvec] = gmres( ...
        scaled_op.apply, scaled_rhs, opts.gmres_restart, opts.gmres_tol, opts.gmres_maxit);
    y = y(:);
    delta_scaled = scaled_op.from_scaled_solution(y);

    linres_unscaled = BE2_apply_jvp_operator_periodic(op, delta_unscaled) + op.R_base(:);
    linres_scaled_original = BE2_apply_jvp_operator_periodic(op, delta_scaled) + op.R_base(:);
    linres_scaled_system = scaled_op.apply(y) - scaled_rhs(:);
    base_norm = norm(op.R_base(:), 2);
    scaled_rhs_norm = norm(scaled_rhs(:), 2);

    cmp = struct();
    cmp.unscaled = struct();
    cmp.unscaled.flag = info_unscaled.flag;
    cmp.unscaled.relres = info_unscaled.relres;
    cmp.unscaled.iter = info_unscaled.iter;
    cmp.unscaled.resvec = info_unscaled.resvec;
    cmp.unscaled.explicit_linear_residual_ratio = norm(linres_unscaled(:), 2) / max(base_norm, eps);
    cmp.unscaled.deltaU_norm = norm(delta_unscaled(:), 2);

    cmp.scaled = struct();
    cmp.scaled.flag = flag;
    cmp.scaled.relres = relres;
    cmp.scaled.iter = iter;
    cmp.scaled.resvec = resvec;
    cmp.scaled.explicit_linear_residual_ratio = norm(linres_scaled_original(:), 2) / max(base_norm, eps);
    cmp.scaled.scaled_system_residual_ratio = norm(linres_scaled_system(:), 2) / max(scaled_rhs_norm, eps);
    cmp.scaled.deltaU_norm = norm(delta_scaled(:), 2);
    cmp.scaled.y_norm = norm(y(:), 2);

    cmp.scaling = scales;
    cmp.scaling.valid = scales.valid;
    cmp.q_margin = q_margin_from_op(op);
    cmp.has_naninf = has_nonfinite(cmp);
    cmp.recommendation = recommendation(cmp);
end

function m = q_margin_from_op(op)
    [q_base, ~] = BE2_unpack_unknown_qv(op.U_base_vec, op.ops);
    m = BE2_q_margin_diagnostics(q_base, op.opts);
end

function tf = has_nonfinite(cmp)
    vals = [cmp.unscaled.relres; cmp.unscaled.explicit_linear_residual_ratio; ...
        cmp.unscaled.deltaU_norm; cmp.scaled.relres; ...
        cmp.scaled.explicit_linear_residual_ratio; ...
        cmp.scaled.scaled_system_residual_ratio; cmp.scaled.deltaU_norm; ...
        cmp.scaled.y_norm; cmp.scaling.q_scale; cmp.scaling.v_scale; ...
        cmp.scaling.res_q_scale; cmp.scaling.res_v_scale];
    tf = any(~isfinite(vals));
end

function rec = recommendation(cmp)
    if ~cmp.scaling.valid
        rec = 'invalid_scaling';
        return;
    end
    u = cmp.unscaled.explicit_linear_residual_ratio;
    s = cmp.scaled.explicit_linear_residual_ratio;
    if s < u
        rec = 'scaled_improved';
    elseif s <= 10 * max(u, eps)
        rec = 'scaled_comparable';
    else
        rec = 'scaled_worse';
    end
end

function validate_operator(op)
    if ~isstruct(op) || ~isfield(op, 'apply') || ~isa(op.apply, 'function_handle')
        error('BE2_compare_unscaled_scaled_gmres:InvalidOperator', ...
            'op must contain an apply function handle.');
    end
    required = {'R_base', 'U_base_vec', 'ops', 'opts'};
    for k = 1:numel(required)
        if ~isfield(op, required{k})
            error('BE2_compare_unscaled_scaled_gmres:MissingOperatorField', ...
                'op missing field %s.', required{k});
        end
    end
end
