function audit = BE2_closure_strict_mode_audit(opts)
%BE2_CLOSURE_STRICT_MODE_AUDIT Check strict_test stays diagnostic-only.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    prod_opts = BE2_default_options(opts);
    prod_opts.closure_mode = "production";
    strict_opts = BE2_default_options(opts);
    strict_opts.closure_mode = "strict_test";
    strict_opts.closure_fail_on_error = false;

    Q = sample_Q();
    [~, prod_info] = BE2_closure_solve_from_q(Q, prod_opts);
    [~, strict_info] = BE2_closure_solve_from_q(Q, strict_opts);
    prod_bopts = BE2_closure_bfgs_options(prod_opts);
    strict_bopts = BE2_closure_bfgs_options(strict_opts);

    audit = struct();
    audit.production_tol = prod_bopts.tol;
    audit.strict_tol = strict_bopts.tol;
    audit.production_max_iteration = prod_bopts.max_iteration;
    audit.strict_max_iteration = strict_bopts.max_iteration;
    audit.production_default_mode = prod_bopts.closure_mode;
    audit.strict_mode = strict_bopts.closure_mode;
    audit.production_grad_norm = prod_info.bfgs.grad_norm_final;
    audit.strict_grad_norm = strict_info.bfgs.grad_norm_final;
    audit.production_iter = prod_info.bfgs.iter;
    audit.strict_iter = strict_info.bfgs.iter;
    audit.production_success = prod_info.bfgs.success;
    audit.strict_success = strict_info.bfgs.success;
    audit.strict_status = strict_info.bfgs.status;
    audit.strict_reason = strict_info.bfgs.reason;
    audit.strict_improves_or_matches = ...
        strict_info.bfgs.grad_norm_final <= prod_info.bfgs.grad_norm_final + 1.0e-12;
    audit.strict_test_only = strict_bopts.strict_test_only && ~prod_bopts.strict_test_only;
end

function Q = sample_Q()
    lambda = [0.12; -0.04; -0.08];
    Q = diag(lambda);
    Q = 0.5 * (Q + Q.');
    Q = Q - trace(Q) / 3 * eye(3);
end
