function diag = test_BE2_startup_parameter_compatibility_audit()
%TEST_BE2_STARTUP_PARAMETER_COMPATIBILITY_AUDIT Normalized FFT startup warning.
    ok_params = BE2_default_params();
    ok_audit = BE2_startup_parameter_compatibility_audit(ok_params, struct());
    bad_params = BE2_default_params(struct('c', 0.7, 'zeta', 0.8, ...
        'I22', 0.9, 'm0', 1.2));
    bad_audit = BE2_startup_parameter_compatibility_audit(bad_params, struct());

    if ~ok_audit.is_reference_compatible || ~isempty(ok_audit.warning)
        error('test_BE2_startup_parameter_compatibility_audit:UnexpectedWarning', ...
            'default normalized parameters should pass without warning.');
    end
    if bad_audit.is_reference_compatible || isempty(bad_audit.warning) || ...
            numel(bad_audit.warning_fields) < 4
        error('test_BE2_startup_parameter_compatibility_audit:MissingWarning', ...
            'non-normalized parameters should produce a warning.');
    end
    formula_diag = test_BE2_scaling_diagnostics_no_formula_change();
    if formula_diag.residual_mutation_inf ~= 0 || formula_diag.jvp_mutation_inf ~= 0
        error('test_BE2_startup_parameter_compatibility_audit:FormulaChanged', ...
            'parameter audit must not affect residual/JVP formulas.');
    end

    diag = struct();
    diag.default_reference_compatible = ok_audit.is_reference_compatible;
    diag.changed_reference_compatible = bad_audit.is_reference_compatible;
    diag.warning_field_count = numel(bad_audit.warning_fields);
    diag.residual_mutation_inf = formula_diag.residual_mutation_inf;
    diag.jvp_mutation_inf = formula_diag.jvp_mutation_inf;
end
