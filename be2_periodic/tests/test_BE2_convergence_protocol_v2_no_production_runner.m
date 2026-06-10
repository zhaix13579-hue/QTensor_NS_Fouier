function diag = test_BE2_convergence_protocol_v2_no_production_runner()
%TEST_BE2_CONVERGENCE_PROTOCOL_V2_NO_PRODUCTION_RUNNER Guardrail audit.
    root = fileparts(fileparts(mfilename('fullpath')));
    audit = BE2_check_smoke_production_boundary(root);

    startup_file = fullfile(root, 'src', 'experiments', ...
        'BE2_step1_startup_newton_smoke.m');
    trajectory_file = fullfile(root, 'src', 'experiments', ...
        'BE2_run_short_newton_smoke_trajectory.m');
    if exist(startup_file, 'file') ~= 2 || ...
            ~(contains(lower(startup_file), 'startup') || contains(lower(startup_file), 'smoke'))
        error('test_BE2_convergence_protocol_v2_no_production_runner:BadStartupName', ...
            'startup helper must be marked startup or smoke.');
    end
    if exist(trajectory_file, 'file') ~= 2 || ...
            ~(contains(lower(trajectory_file), 'short') || contains(lower(trajectory_file), 'smoke') || ...
            contains(lower(trajectory_file), 'experiment') || contains(lower(trajectory_file), 'convergence'))
        error('test_BE2_convergence_protocol_v2_no_production_runner:BadTrajectoryName', ...
            'trajectory helper must be marked short/smoke/experiment/convergence.');
    end
    if audit.has_production_stepper || audit.has_production_solver || ...
            audit.has_trajectory_runner || audit.has_dirichlet_second_order
        error('test_BE2_convergence_protocol_v2_no_production_runner:ForbiddenProduction', ...
            'production stepper/solver/runner or Dirichlet/LGL path detected.');
    end
    if audit.has_forbidden_matvec || audit.calls_legendre_lgl_derivatives
        error('test_BE2_convergence_protocol_v2_no_production_runner:ForbiddenNumerics', ...
            'forbidden matvec or Legendre/LGL derivative path detected.');
    end

    formula_diag = test_BE2_scaling_diagnostics_no_formula_change();
    legacy_hits = recent_legacy_files(root);
    if ~isempty(legacy_hits)
        error('test_BE2_convergence_protocol_v2_no_production_runner:LegacyModified', ...
            'legacy matlab/ file changed today: %s', strjoin(legacy_hits, '; '));
    end

    diag = struct();
    diag.smoke_trajectory_helper_count = numel(audit.smoke_trajectory_helper_files);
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
