function diag = test_BE2_round36_closure_no_formula_change()
%TEST_BE2_ROUND36_CLOSURE_NO_FORMULA_CHANGE Guardrails for closure work.
    root = fileparts(fileparts(mfilename('fullpath')));
    audit = BE2_check_smoke_production_boundary(root);
    mapping = BE2_closure_matlab_mapping_audit(struct());

    new_files = {'BE2_closure_bfgs_options.m', ...
        'BE2_closure_line_search_wolfe.m', ...
        'BE2_closure_bfgs_linesearch_solver.m', ...
        'BE2_closure_solve_from_q.m', ...
        'BE2_closure_build_blocks_from_solution.m', ...
        'BE2_closure_diagnostics.m', ...
        'BE2_closure_matlab_mapping_audit.m', ...
        'BE2_closure_pointwise_compare_audit.m', ...
        'BE2_closure_strict_mode_audit.m', ...
        'BE2_closure_solver_performance_audit.m', ...
        'BE2_closure_report_summary.m', ...
        'BE2_l2_verification_with_closure_diagnostics.m', ...
        'CLOSURE_BFGS_LINESEARCH_POLICY.md', ...
        'MATLAB_CLOSURE_SOLVER_MAPPING.md', ...
        'CLOSURE_STRICT_COMPARE_PROTOCOL.md', ...
        'CLOSURE_PRODUCTION_VS_TEST_MODE.md', ...
        'CLOSURE_FAILURE_HANDLING_POLICY.md'};
    tokens = {'closure', 'bfgs', 'linesearch', 'audit', 'diagnostic'};
    for k = 1:numel(new_files)
        path = find_round36_file(root, new_files{k});
        if exist(path, 'file') ~= 2
            error('test_BE2_round36_closure_no_formula_change:MissingFile', ...
                'missing %s.', new_files{k});
        end
        txt = lower(fileread(path));
        marked = false;
        for j = 1:numel(tokens)
            marked = marked || contains(lower(new_files{k}), tokens{j}) || ...
                contains(txt, tokens{j});
        end
        if ~marked
            error('test_BE2_round36_closure_no_formula_change:UnmarkedFile', ...
                '%s lacks closure/audit semantics.', new_files{k});
        end
    end

    if ~mapping.common_core
        error('test_BE2_round36_closure_no_formula_change:ReferenceMismatch', ...
            'periodic and Dirichlet MATLAB closure cores should match.');
    end
    if audit.has_production_stepper || audit.has_production_solver || ...
            audit.has_trajectory_runner || audit.has_dirichlet_second_order || ...
            audit.has_forbidden_matvec || audit.calls_legendre_lgl_derivatives
        error('test_BE2_round36_closure_no_formula_change:ForbiddenPath', ...
            'forbidden production or numerical path detected.');
    end

    formula_diag = test_BE2_scaling_diagnostics_no_formula_change();
    startup_diag = test_BE2_jvp_step1_full_parameter_periodic();
    legacy_hits = recent_legacy_files(root);
    if ~isempty(legacy_hits)
        error('test_BE2_round36_closure_no_formula_change:LegacyModified', ...
            'legacy matlab/ file changed today: %s', strjoin(legacy_hits, '; '));
    end

    line_text = lower(fileread(fullfile(root, 'src', 'closure', ...
        'BE2_closure_line_search_wolfe.m')));
    bfgs_text = lower(fileread(fullfile(root, 'src', 'closure', ...
        'BE2_closure_bfgs_linesearch_solver.m')));
    required_line = {'wolfe', 'interp_three_points', 'interp_two_points', 'mark'};
    required_bfgs = {'hessian', 'reset_count', 'ys', 'quasi_entropy4'};
    require_tokens(line_text, required_line, 'line search');
    require_tokens(bfgs_text, required_bfgs, 'BFGS');

    diag = struct();
    diag.checked_new_file_count = numel(new_files);
    diag.bfgs_same = mapping.bfgs_same;
    diag.linesearch_same = mapping.linesearch_same;
    diag.quasi_entropy4_same = mapping.quasi_entropy4_same;
    diag.production_stepper_file_count = numel(audit.production_stepper_files);
    diag.production_solver_file_count = numel(audit.production_solver_files);
    diag.trajectory_runner_file_count = numel(audit.trajectory_runner_files);
    diag.forbidden_matvec_hit_count = numel(audit.forbidden_matvec_hits);
    diag.dirichlet_second_order_file_count = numel(audit.dirichlet_second_order_files);
    diag.legendre_derivative_hit_count = numel(audit.legendre_derivative_hits);
    diag.residual_mutation_inf = formula_diag.residual_mutation_inf;
    diag.startup_jvp_relative_error = startup_diag.jvp_relative_error;
    diag.legacy_recent_file_count = numel(legacy_hits);
end

function path = find_round36_file(root, name)
    candidates = {fullfile(root, 'src', 'closure', name), ...
        fullfile(root, 'src', 'experiments', name), ...
        fullfile(root, 'docs', name)};
    path = candidates{1};
    for k = 1:numel(candidates)
        if exist(candidates{k}, 'file') == 2
            path = candidates{k};
            return;
        end
    end
end

function require_tokens(txt, tokens, label)
    for k = 1:numel(tokens)
        if ~contains(txt, tokens{k})
            error('test_BE2_round36_closure_no_formula_change:MissingCoreToken', ...
                '%s implementation missing token %s.', label, tokens{k});
        end
    end
end

function hits = recent_legacy_files(root)
    hits = {};
    legacy_root = fullfile(fileparts(root), 'matlab');
    if exist(legacy_root, 'dir') ~= 7
        return;
    end
    files = dir(fullfile(legacy_root, '**', '*'));
    today = datenum(2026, 6, 8);
    for f = 1:numel(files)
        if ~files(f).isdir && files(f).datenum >= today
            hits{end + 1} = fullfile(files(f).folder, files(f).name); %#ok<AGROW>
        end
    end
end
