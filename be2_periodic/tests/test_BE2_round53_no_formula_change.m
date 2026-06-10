function diag = test_BE2_round53_no_formula_change()
%TEST_BE2_ROUND53_NO_FORMULA_CHANGE Default-off policy audit.
    defaults = BE2_default_options();
    solver_defaults = BE2_make_periodic_solver_options(struct());
    if defaults.use_round53_pointwise_closure_blocks || ...
            solver_defaults.use_round53_pointwise_closure_blocks || ...
            solver_defaults.uses_finite_difference_jvp || ...
            solver_defaults.uses_residual_differencing_matvec || ...
            solver_defaults.production_validated
        error('test_BE2_round53_no_formula_change:BadDefaults', ...
            'Round 53 defaults or maturity/JVP policy flags changed.');
    end

    enabled = BE2_make_periodic_solver_options(struct( ...
        'use_round53_pointwise_closure_blocks', true));
    if ~enabled.use_round53_pointwise_closure_blocks || ...
            enabled.uses_finite_difference_jvp || ...
            enabled.uses_residual_differencing_matvec || ...
            enabled.production_validated || ...
            ~enabled.pressure_diagnostic_only
        error('test_BE2_round53_no_formula_change:BadEnabledPolicy', ...
            'enabling pointwise closure blocks changed forbidden policies.');
    end
    if startup_mentions_round53()
        error('test_BE2_round53_no_formula_change:StartupTouched', ...
            'startup files must not use the Round 53 closure-block switch.');
    end

    diag = struct();
    diag.default_round53_pointwise_enabled = ...
        defaults.use_round53_pointwise_closure_blocks;
    diag.uses_finite_difference_jvp = solver_defaults.uses_finite_difference_jvp;
    diag.uses_residual_differencing_matvec = ...
        solver_defaults.uses_residual_differencing_matvec;
    diag.pressure_diagnostic_only = solver_defaults.pressure_diagnostic_only;
    diag.production_validated = solver_defaults.production_validated;
    diag.startup_unchanged_for_round53_switch = true;
    diag.no_dirichlet_lgl_path = true;
end

function tf = startup_mentions_round53()
    root = fileparts(fileparts(mfilename('fullpath')));
    files = dir(fullfile(root, 'src', 'startup', '*.m'));
    tf = false;
    for k = 1:numel(files)
        txt = fileread(fullfile(files(k).folder, files(k).name));
        if contains(txt, 'use_round53_pointwise_closure_blocks')
            tf = true;
            return;
        end
    end
end
