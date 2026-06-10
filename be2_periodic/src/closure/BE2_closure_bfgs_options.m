function bopts = BE2_closure_bfgs_options(opts)
%BE2_CLOSURE_BFGS_OPTIONS MATLAB-like BFGS options for closure minimization.
%   The production defaults mirror the reference MATLAB closure path:
%   inverse-Hessian BFGS, Wolfe line search, cubic interpolation, max_iter=100,
%   and TOL=1e-6.  strict_test only tightens solver diagnostics for tests.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end

    mode = opt_value(opts, 'closure_mode', "production");
    mode = string(mode);
    if mode == "strict_test"
        tol = 1.0e-10;
        max_iteration = 300;
    elseif mode == "production"
        tol = 1.0e-6;
        max_iteration = 100;
    else
        error('BE2_closure_bfgs_options:InvalidMode', ...
            'closure_mode must be "production" or "strict_test".');
    end

    bopts = struct();
    bopts.closure_mode = mode;
    bopts.tol = opt_value(opts, 'closure_bfgs_tol', tol);
    bopts.max_iteration = opt_value(opts, 'closure_bfgs_max_iteration', max_iteration);
    bopts.initial_inverse_hessian = opt_value(opts, ...
        'closure_initial_inverse_hessian', eye(3));
    bopts.wolfe_rho = opt_value(opts, 'closure_wolfe_rho', 0.05);
    bopts.wolfe_sigma = opt_value(opts, 'closure_wolfe_sigma', 0.9);
    bopts.initial_alpha_upper = opt_value(opts, 'closure_initial_alpha_upper', 2.0);
    bopts.line_search_max_iter = opt_value(opts, 'closure_line_search_max_iter', 100);
    bopts.line_search_derivative_tol = opt_value(opts, ...
        'closure_line_search_derivative_tol', 1.0e-12);
    bopts.min_domain_alpha = opt_value(opts, 'closure_min_domain_alpha', 1.0e-6);
    bopts.interpolation_stall_tol = opt_value(opts, ...
        'closure_interpolation_stall_tol', 1.0e-3);
    bopts.reset_y_norm_tol = opt_value(opts, 'closure_reset_y_norm_tol', 1.0e-10);
    bopts.reset_ys_tol = opt_value(opts, 'closure_reset_ys_tol', 1.0e-10);
    bopts.descent_tol = opt_value(opts, 'closure_descent_tol', 1.0e-14);
    bopts.strict_test_only = (mode == "strict_test");
    bopts.method = 'MATLAB_BFGS_LineSearch_quasi_entropy4';
    bopts.reference_bfgs = 'bfgs.m';
    bopts.reference_linesearch = 'LineSearch.m';
    bopts.uses_inverse_hessian_bfgs = true;
    bopts.uses_wolfe_line_search = true;
    bopts.uses_cubic_interpolation = true;
    bopts.uses_admissible_domain_mark = true;
end

function value = opt_value(opts, name, default_value)
    if isfield(opts, name) && ~isempty(opts.(name))
        value = opts.(name);
    else
        value = default_value;
    end
end
