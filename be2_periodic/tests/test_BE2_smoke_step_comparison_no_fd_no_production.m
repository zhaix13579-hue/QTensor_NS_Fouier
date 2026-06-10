function diag = test_BE2_smoke_step_comparison_no_fd_no_production()
%TEST_BE2_SMOKE_STEP_COMPARISON_NO_FD_NO_PRODUCTION Round 17 guardrail audit.
    root = fileparts(fileparts(mfilename('fullpath')));
    production_dirs = {'src/diagnostics', 'src/jvp', 'src/residual', 'src/solver'};
    forbidden_patterns = {'centered_directional_difference', 'central difference', ...
        'center difference', 'finite difference', 'finite-difference', ...
        'R_plus', 'R_minus', 'Jfd'};

    hits = scan_dirs(root, production_dirs, forbidden_patterns);
    forbidden_files = { ...
        fullfile(root, 'src', 'solver', 'BE2_step2_newton.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_run_newton_trajectory.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_time_integrator.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_newton_gmres_solve.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_run_trajectory.m')};
    forbidden_file_hits = existing_files(forbidden_files);
    legendre_hits = scan_dirs(root, {'src'}, {'BE_legendre_derivatives', 'BE_legendre_operators'});

    cmp_path = fullfile(root, 'src', 'diagnostics', ...
        'BE2_compare_picard_newton_step_diagnostics.m');
    cmp_txt = fileread(cmp_path);
    if ~contains(cmp_txt, 'BE2_step2_picard_smoke') || ...
            ~contains(cmp_txt, 'BE2_step2_newton_smoke')
        error('test_BE2_smoke_step_comparison_no_fd_no_production:BadComparisonPath', ...
            'comparison diagnostic must call the two smoke steppers.');
    end
    if contains(cmp_txt, 'BE2_residual_coupled_second_order_periodic') || ...
            contains(cmp_txt, 'BE2_jvp_residual_coupled_second_order_periodic')
        error('test_BE2_smoke_step_comparison_no_fd_no_production:FormulaPath', ...
            'comparison diagnostic should not reimplement residual or JVP formulas.');
    end

    newton_txt = fileread(fullfile(root, 'src', 'solver', 'BE2_step2_newton_smoke.m'));
    correction_txt = fileread(fullfile(root, 'src', 'solver', ...
        'BE2_gmres_solve_jvp_correction.m'));
    if ~contains(lower(newton_txt), 'smoke') || ...
            ~contains(correction_txt, 'op.apply')
        error('test_BE2_smoke_step_comparison_no_fd_no_production:AnalyticJVPPath', ...
            'Newton smoke step must remain smoke-only and use analytic op.apply.');
    end

    legacy_hits = recent_legacy_files(root);
    if ~isempty(hits)
        error('test_BE2_smoke_step_comparison_no_fd_no_production:ForbiddenPattern', ...
            'forbidden numerical matvec pattern found: %s', strjoin(hits, '; '));
    end
    if ~isempty(forbidden_file_hits)
        error('test_BE2_smoke_step_comparison_no_fd_no_production:ForbiddenFile', ...
            'forbidden production stepper/trajectory file found: %s', strjoin(forbidden_file_hits, '; '));
    end
    if ~isempty(legendre_hits)
        error('test_BE2_smoke_step_comparison_no_fd_no_production:LegendreDerivative', ...
            'forbidden Legendre/LGL derivative call found: %s', strjoin(legendre_hits, '; '));
    end
    if ~isempty(legacy_hits)
        error('test_BE2_smoke_step_comparison_no_fd_no_production:LegacyModified', ...
            'legacy matlab/ file changed today: %s', strjoin(legacy_hits, '; '));
    end

    diag = struct();
    diag.forbidden_pattern_hit_count = numel(hits);
    diag.forbidden_file_count = numel(forbidden_file_hits);
    diag.legendre_derivative_hit_count = numel(legendre_hits);
    diag.legacy_recent_file_count = numel(legacy_hits);
    diag.comparison_calls_picard_smoke = contains(cmp_txt, 'BE2_step2_picard_smoke');
    diag.comparison_calls_newton_smoke = contains(cmp_txt, 'BE2_step2_newton_smoke');
    diag.gmres_uses_op_apply = contains(correction_txt, 'op.apply');
end

function hits = scan_dirs(root, dirs, patterns)
    hits = {};
    for d = 1:numel(dirs)
        files = dir(fullfile(root, dirs{d}, '**', '*.m'));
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
end

function hits = existing_files(files)
    hits = {};
    for f = 1:numel(files)
        if exist(files{f}, 'file') == 2
            hits{end + 1} = files{f}; %#ok<AGROW>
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
