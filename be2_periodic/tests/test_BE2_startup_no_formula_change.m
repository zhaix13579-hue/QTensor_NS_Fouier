function diag = test_BE2_startup_no_formula_change()
%TEST_BE2_STARTUP_NO_FORMULA_CHANGE Guardrails for Round 28 startup work.
    root = fileparts(fileparts(mfilename('fullpath')));
    audit = BE2_check_smoke_production_boundary(root);

    startup_files = {'BE2_step1_startup_periodic.m', ...
        'BE2_residual_step1_periodic.m', ...
        'BE2_jvp_step1_periodic.m', ...
        'BE2_project_velocity_first_order.m', ...
        'BE2_make_startup_history_from_step1.m'};
    for k = 1:numel(startup_files)
        path = fullfile(root, 'src', 'startup', startup_files{k});
        if exist(path, 'file') ~= 2
            error('test_BE2_startup_no_formula_change:MissingStartupFile', ...
                'missing %s.', startup_files{k});
        end
        name = lower(startup_files{k});
        txt = lower(fileread(path));
        if ~(contains(name, 'startup') || contains(name, 'step1') || ...
                contains(txt, 'startup-only') || contains(txt, 'startup only'))
            error('test_BE2_startup_no_formula_change:UnmarkedStartupFile', ...
                '%s is not clearly marked as startup/step1.', startup_files{k});
        end
    end

    startup_hits = scan_startup_for_forbidden(root);
    if ~isempty(startup_hits)
        error('test_BE2_startup_no_formula_change:ForbiddenStartupPattern', ...
            'forbidden startup pattern found: %s', strjoin(startup_hits, '; '));
    end
    if audit.has_production_stepper || audit.has_production_solver || ...
            audit.has_trajectory_runner || audit.has_dirichlet_second_order || ...
            audit.has_forbidden_matvec || audit.calls_legendre_lgl_derivatives
        error('test_BE2_startup_no_formula_change:ForbiddenProjectPath', ...
            'forbidden production or numerical path detected.');
    end

    formula_diag = test_BE2_scaling_diagnostics_no_formula_change();
    legacy_hits = recent_legacy_files(root);
    if ~isempty(legacy_hits)
        error('test_BE2_startup_no_formula_change:LegacyModified', ...
            'legacy matlab/ file changed today: %s', strjoin(legacy_hits, '; '));
    end

    diag = struct();
    diag.startup_file_count = numel(startup_files);
    diag.production_stepper_file_count = numel(audit.production_stepper_files);
    diag.production_solver_file_count = numel(audit.production_solver_files);
    diag.trajectory_runner_file_count = numel(audit.trajectory_runner_files);
    diag.dirichlet_second_order_file_count = numel(audit.dirichlet_second_order_files);
    diag.forbidden_matvec_hit_count = numel(audit.forbidden_matvec_hits) + numel(startup_hits);
    diag.legendre_derivative_hit_count = numel(audit.legendre_derivative_hits);
    diag.residual_mutation_inf = formula_diag.residual_mutation_inf;
    diag.jvp_mutation_inf = formula_diag.jvp_mutation_inf;
    diag.legacy_recent_file_count = numel(legacy_hits);
    diag.fft_reference_path_exists = exist(fullfile(fileparts(root), 'fft'), 'dir') == 7;
end

function hits = scan_startup_for_forbidden(root)
    patterns = {'centered_directional_difference', 'central difference', ...
        'center difference', 'finite difference', 'finite-difference', ...
        'R_plus', 'R_minus', 'Jfd'};
    hits = {};
    files = dir(fullfile(root, 'src', 'startup', '*.m'));
    for f = 1:numel(files)
        path = fullfile(files(f).folder, files(f).name);
        txt = fileread(path);
        for p = 1:numel(patterns)
            if contains(txt, patterns{p})
                hits{end + 1} = sprintf('%s :: %s', path, patterns{p}); %#ok<AGROW>
            end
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
