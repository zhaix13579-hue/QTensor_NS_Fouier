function diag = test_BE2_round26_no_production_runner()
%TEST_BE2_ROUND26_NO_PRODUCTION_RUNNER Guardrails for continuous forcing.
    root = fileparts(fileparts(mfilename('fullpath')));
    audit = BE2_check_smoke_production_boundary(root);
    new_files = {'BE2_manufactured_qv_time_derivatives.m', ...
        'BE2_continuous_forcing_simplified_model.m', ...
        'BE2_residual_coupled_continuous_forced_experiment.m', ...
        'BE2_make_continuous_forced_jvp_operator_experiment.m', ...
        'BE2_newton_smoke_solve_continuous_forced_experiment.m', ...
        'BE2_step2_continuous_forced_manufactured_smoke.m', ...
        'BE2_continuous_forced_accuracy_experiment.m', ...
        'BE2_continuous_forced_report_summary.m'};
    tokens = {'continuous', 'forced', 'manufactured', 'experiment', 'smoke', 'summary'};
    for k = 1:numel(new_files)
        path = fullfile(root, 'src', 'experiments', new_files{k});
        txt = lower(fileread(path));
        name = lower(new_files{k});
        marked = false;
        for j = 1:numel(tokens)
            marked = marked || contains(name, tokens{j}) || contains(txt, tokens{j});
        end
        if ~marked
            error('test_BE2_round26_no_production_runner:UnmarkedHelper', ...
                '%s lacks experiment/non-production naming.', new_files{k});
        end
    end
    if audit.has_production_stepper || audit.has_production_solver || ...
            audit.has_trajectory_runner || audit.has_dirichlet_second_order || ...
            audit.has_forbidden_matvec || audit.calls_legendre_lgl_derivatives
        error('test_BE2_round26_no_production_runner:ForbiddenPath', ...
            'forbidden production or numerical path detected.');
    end
    formula_diag = test_BE2_scaling_diagnostics_no_formula_change();
    legacy_hits = recent_legacy_files(root);
    if ~isempty(legacy_hits)
        error('test_BE2_round26_no_production_runner:LegacyModified', ...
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

