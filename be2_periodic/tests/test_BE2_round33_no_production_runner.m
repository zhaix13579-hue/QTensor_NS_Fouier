function diag = test_BE2_round33_no_production_runner()
%TEST_BE2_ROUND33_NO_PRODUCTION_RUNNER Guardrails for full-parameter startup.
    root = fileparts(fileparts(mfilename('fullpath')));
    audit = BE2_check_smoke_production_boundary(root);
    new_files = {'BE2_residual_step1_full_parameter_periodic.m', ...
        'BE2_jvp_step1_full_parameter_periodic.m', ...
        'BE2_step1_full_parameter_startup_periodic.m', ...
        'BE2_make_history_from_full_parameter_startup.m', ...
        'BE2_full_parameter_startup_one_step_L2_audit.m', ...
        'BE2_compare_startup_L2_consistency.m', ...
        'BE2_ntime_doubling_with_full_parameter_startup.m', ...
        'BE2_round33_report_summary.m'};
    tokens = {'startup', 'audit', 'experiment', 'smoke', 'step1', ...
        'summary', 'consistency'};
    for k = 1:numel(new_files)
        path = find_new_file(root, new_files{k});
        if exist(path, 'file') ~= 2
            error('test_BE2_round33_no_production_runner:MissingFile', ...
                'missing %s.', new_files{k});
        end
        txt = lower(fileread(path));
        name = lower(new_files{k});
        marked = false;
        for j = 1:numel(tokens)
            marked = marked || contains(name, tokens{j}) || contains(txt, tokens{j});
        end
        if ~marked || contains(txt, 'production-grade validation complete')
            error('test_BE2_round33_no_production_runner:UnmarkedFile', ...
                '%s lacks non-production startup/experiment semantics.', new_files{k});
        end
    end
    if audit.has_production_stepper || audit.has_production_solver || ...
            audit.has_trajectory_runner || audit.has_dirichlet_second_order || ...
            audit.has_forbidden_matvec || audit.calls_legendre_lgl_derivatives
        error('test_BE2_round33_no_production_runner:ForbiddenPath', ...
            'forbidden production or numerical path detected.');
    end
    formula_diag = test_BE2_scaling_diagnostics_no_formula_change();
    legacy_hits = recent_legacy_files(root);
    if ~isempty(legacy_hits)
        error('test_BE2_round33_no_production_runner:LegacyModified', ...
            'legacy matlab/ file changed today: %s', strjoin(legacy_hits, '; '));
    end

    diag = struct();
    diag.checked_new_file_count = numel(new_files);
    diag.production_stepper_file_count = numel(audit.production_stepper_files);
    diag.production_solver_file_count = numel(audit.production_solver_files);
    diag.trajectory_runner_file_count = numel(audit.trajectory_runner_files);
    diag.forbidden_matvec_hit_count = numel(audit.forbidden_matvec_hits);
    diag.dirichlet_second_order_file_count = numel(audit.dirichlet_second_order_files);
    diag.legendre_derivative_hit_count = numel(audit.legendre_derivative_hits);
    diag.residual_mutation_inf = formula_diag.residual_mutation_inf;
    diag.jvp_mutation_inf = formula_diag.jvp_mutation_inf;
    diag.legacy_recent_file_count = numel(legacy_hits);
end

function path = find_new_file(root, name)
    candidates = {fullfile(root, 'src', 'startup', name), ...
        fullfile(root, 'src', 'experiments', name)};
    path = candidates{1};
    for k = 1:numel(candidates)
        if exist(candidates{k}, 'file') == 2
            path = candidates{k};
            return;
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
