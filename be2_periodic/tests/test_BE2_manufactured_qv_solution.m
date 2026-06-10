function diag = test_BE2_manufactured_qv_solution()
%TEST_BE2_MANUFACTURED_QV_SOLUTION Exact field sanity checks.
    [ops, params, opts] = setup_case();
    exact = BE2_manufactured_qv_solution(0.37, ops, params, opts);
    if ~isequal(size(exact.q), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(exact.v), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(exact.p), [ops.Ny, ops.Nx])
        error('test_BE2_manufactured_qv_solution:BadShape', ...
            'manufactured exact fields have incorrect shape.');
    end
    if any(~isfinite(exact.q(:))) || any(~isfinite(exact.v(:))) || ...
            any(~isfinite(exact.p(:)))
        error('test_BE2_manufactured_qv_solution:NonFinite', ...
            'manufactured fields contain NaN/Inf.');
    end
    if ~exact.q_margin.is_admissible || exact.q_margin.min_distance_to_lower < 0.25
        error('test_BE2_manufactured_qv_solution:BadQMargin', ...
            'manufactured q is not safely admissible.');
    end
    if exact.div_v_l2 > 1.0e-12
        error('test_BE2_manufactured_qv_solution:BadDivergence', ...
            'manufactured velocity should be divergence-free to roundoff.');
    end
    if abs(exact.pressure_mean) > 1.0e-12
        error('test_BE2_manufactured_qv_solution:PressureMean', ...
            'manufactured pressure should be zero mean.');
    end

    diag = struct();
    diag.q_min_lambda = exact.q_margin.min_lambda;
    diag.q_max_lambda = exact.q_margin.max_lambda;
    diag.q_distance_to_lower = exact.q_margin.min_distance_to_lower;
    diag.q_distance_to_upper = exact.q_margin.min_distance_to_upper;
    diag.div_v_l2 = exact.div_v_l2;
    diag.pressure_mean = exact.pressure_mean;
end

function [ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(8, 8, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 5.0e-4, 'rho_s', 1.1));
    opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'q_boundary_warning_margin', 1.0e-3));
end

