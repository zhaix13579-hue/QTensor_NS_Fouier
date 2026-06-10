function diag = test_BE2_closure_bfgs_options()
%TEST_BE2_CLOSURE_BFGS_OPTIONS Verify closure BFGS option policy.
    prod = BE2_closure_bfgs_options(struct());
    strict = BE2_closure_bfgs_options(struct('closure_mode', "strict_test"));

    required = {'closure_mode', 'tol', 'max_iteration', ...
        'initial_inverse_hessian', 'wolfe_rho', 'wolfe_sigma', ...
        'initial_alpha_upper', 'reset_y_norm_tol', 'reset_ys_tol', ...
        'uses_inverse_hessian_bfgs', 'uses_wolfe_line_search', ...
        'uses_cubic_interpolation', 'uses_admissible_domain_mark'};
    for k = 1:numel(required)
        if ~isfield(prod, required{k})
            error('test_BE2_closure_bfgs_options:MissingField', ...
                'production options missing %s.', required{k});
        end
    end
    if prod.closure_mode ~= "production" || strict.closure_mode ~= "strict_test"
        error('test_BE2_closure_bfgs_options:BadMode', 'closure modes are wrong.');
    end
    if prod.tol ~= 1.0e-6 || prod.max_iteration ~= 100
        error('test_BE2_closure_bfgs_options:BadProductionDefaults', ...
            'production defaults no longer match MATLAB reference.');
    end
    if strict.tol >= prod.tol || strict.max_iteration <= prod.max_iteration
        error('test_BE2_closure_bfgs_options:BadStrictDefaults', ...
            'strict_test should tighten tolerance and raise iteration cap.');
    end
    if ~(prod.uses_inverse_hessian_bfgs && prod.uses_wolfe_line_search && ...
            prod.uses_cubic_interpolation && prod.uses_admissible_domain_mark)
        error('test_BE2_closure_bfgs_options:MissingMethodFlag', ...
            'method flags should preserve MATLAB BFGS LineSearch policy.');
    end

    diag = struct();
    diag.production_tol = prod.tol;
    diag.production_max_iteration = prod.max_iteration;
    diag.strict_tol = strict.tol;
    diag.strict_max_iteration = strict.max_iteration;
    diag.wolfe_rho = prod.wolfe_rho;
    diag.wolfe_sigma = prod.wolfe_sigma;
end
