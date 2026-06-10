function audit = BE2_closure_pointwise_compare_audit(opts)
%BE2_CLOSURE_POINTWISE_COMPARE_AUDIT Compare BE2 closure with MATLAB path.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    opts.closure_mode = opt_value(opts, 'closure_mode', "production");
    opts.closure_fail_on_error = true;

    cases = deterministic_q_cases();
    n = numel(cases);
    rel_a = zeros(n, 1);
    rel_M = zeros(n, 1);
    rel_M_inv = zeros(n, 1);
    rel_m4P = zeros(n, 1);
    rel_Q4 = zeros(n, 1);
    objective_values = zeros(n, 1);
    final_grad_norms = zeros(n, 1);
    iter_counts = zeros(n, 1);

    for k = 1:n
        Q = cases(k).Q;
        [closure, info] = BE2_closure_solve_from_q(Q, opts);
        lambda = closure.eigenvalues(:);
        V = closure.eigenvectors;
        [M_ref, M_inv_ref, m4P_ref, Q4_ref, a_ref] = ...
            M4tensor_Q(diag(lambda), V, zeros(3, 1), 1);

        rel_a(k) = rel_l2(closure.a, a_ref);
        rel_M(k) = rel_l2(closure.M, M_ref);
        rel_M_inv(k) = rel_l2(closure.M_inv, M_inv_ref);
        rel_m4P(k) = rel_l2(closure.m4P, m4P_ref);
        rel_Q4(k) = rel_l2(closure.Q4, Q4_ref);
        objective_values(k) = closure.objective_value;
        final_grad_norms(k) = info.bfgs.grad_norm_final;
        iter_counts(k) = info.bfgs.iter;
    end

    block_rel = max([rel_M, rel_M_inv, rel_m4P, rel_Q4], [], 2);
    smoke_tol = opt_value(opts, 'closure_compare_smoke_tol', 1.0e-7);
    strict_tol = opt_value(opts, 'closure_compare_strict_tol', 1.0e-10);

    audit = struct();
    audit.case_names = string({cases.name});
    audit.case_count = n;
    audit.rel_a = rel_a;
    audit.rel_M = rel_M;
    audit.rel_M_inv = rel_M_inv;
    audit.rel_m4P = rel_m4P;
    audit.rel_Q4 = rel_Q4;
    audit.max_closure_block_rel_l2 = max(block_rel);
    audit.smoke_tol = smoke_tol;
    audit.strict_tol = strict_tol;
    audit.smoke_pass = audit.max_closure_block_rel_l2 <= smoke_tol;
    audit.strict_pass = audit.max_closure_block_rel_l2 <= strict_tol;
    audit.objective_values = objective_values;
    audit.final_grad_norms = final_grad_norms;
    audit.max_final_grad_norm = max(final_grad_norms);
    audit.iter_counts = iter_counts;
    audit.max_iter = max(iter_counts);
    audit.method = 'BE2 wrapper compared against MATLAB M4tensor_Q using same quasi_entropy4 path';
end

function cases = deterministic_q_cases()
    R = rotation_matrix(0.31, -0.27, 0.19);
    lambdas = { ...
        [0.006; -0.002; -0.004], ...
        [0.040; -0.018; -0.022], ...
        [0.050; 0.010; -0.060], ...
        [0.220; -0.080; -0.140], ...
        [0.550; -0.240; -0.310]};
    names = {'near_isotropic', 'small_uniaxial', 'biaxial_small', ...
        'moderate_admissible', 'near_boundary_admissible'};
    cases = repmat(struct('name', '', 'Q', zeros(3)), 1, numel(names));
    for k = 1:numel(names)
        Q = R * diag(lambdas{k}) * R.';
        Q = 0.5 * (Q + Q.');
        Q = Q - trace(Q) / 3 * eye(3);
        cases(k).name = names{k};
        cases(k).Q = Q;
    end
end

function R = rotation_matrix(ax, ay, az)
    Rx = [1, 0, 0; 0, cos(ax), -sin(ax); 0, sin(ax), cos(ax)];
    Ry = [cos(ay), 0, sin(ay); 0, 1, 0; -sin(ay), 0, cos(ay)];
    Rz = [cos(az), -sin(az), 0; sin(az), cos(az), 0; 0, 0, 1];
    R = Rz * Ry * Rx;
end

function value = rel_l2(a, b)
    value = norm(a(:) - b(:), 2) / max(1.0, norm(b(:), 2));
end

function value = opt_value(opts, name, default_value)
    if isfield(opts, name) && ~isempty(opts.(name))
        value = opts.(name);
    else
        value = default_value;
    end
end
