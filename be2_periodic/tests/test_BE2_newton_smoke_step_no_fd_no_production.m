function diag = test_BE2_newton_smoke_step_no_fd_no_production()
%TEST_BE2_NEWTON_SMOKE_STEP_NO_FD_NO_PRODUCTION Audit smoke-step guardrails.
    root = fileparts(fileparts(mfilename('fullpath')));
    production_dirs = {'src/diagnostics', 'src/jvp', 'src/residual', 'src/solver'};
    forbidden_patterns = {'centered_directional_difference', 'central difference', ...
        'center difference', 'finite difference', 'finite-difference', ...
        'R_plus', 'R_minus', 'Jfd'};

    hits = {};
    for d = 1:numel(production_dirs)
        files = dir(fullfile(root, production_dirs{d}, '*.m'));
        for f = 1:numel(files)
            path = fullfile(files(f).folder, files(f).name);
            txt = fileread(path);
            for p = 1:numel(forbidden_patterns)
                if contains(txt, forbidden_patterns{p})
                    hits{end + 1} = sprintf('%s :: %s', path, forbidden_patterns{p}); %#ok<AGROW>
                end
            end
        end
    end

    smoke_path = fullfile(root, 'src', 'solver', 'BE2_step2_newton_smoke.m');
    smoke_txt = fileread(smoke_path);
    if ~contains(lower(smoke_txt), 'smoke') || ...
            ~contains(smoke_txt, 'BE2_newton_smoke_solve') || ...
            ~contains(smoke_txt, 'BE2_project_velocity_second_order')
        error('test_BE2_newton_smoke_step_no_fd_no_production:BadSmokeStepper', ...
            'Newton smoke stepper must be marked smoke and use solve-then-project flow.');
    end

    correction_txt = fileread(fullfile(root, 'src', 'solver', ...
        'BE2_gmres_solve_jvp_correction.m'));
    if ~contains(correction_txt, 'gmres(') || ~contains(correction_txt, 'op.apply')
        error('test_BE2_newton_smoke_step_no_fd_no_production:BadGMRESPath', ...
            'GMRES correction wrapper must use analytic op.apply.');
    end

    forbidden_files = { ...
        fullfile(root, 'src', 'solver', 'BE2_step2_newton.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_run_newton_trajectory.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_time_integrator.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_newton_gmres_solve.m')};
    forbidden_file_hits = {};
    for f = 1:numel(forbidden_files)
        if exist(forbidden_files{f}, 'file') == 2
            forbidden_file_hits{end + 1} = forbidden_files{f}; %#ok<AGROW>
        end
    end

    legendre_hits = scan_src_for(root, {'BE_legendre_derivatives', 'BE_legendre_operators'});
    if ~isempty(hits)
        error('test_BE2_newton_smoke_step_no_fd_no_production:ForbiddenPattern', ...
            'forbidden numerical matvec pattern found: %s', strjoin(hits, '; '));
    end
    if ~isempty(forbidden_file_hits)
        error('test_BE2_newton_smoke_step_no_fd_no_production:ForbiddenFile', ...
            'forbidden production stepper file found: %s', strjoin(forbidden_file_hits, '; '));
    end
    if ~isempty(legendre_hits)
        error('test_BE2_newton_smoke_step_no_fd_no_production:LegendreDerivative', ...
            'forbidden Legendre/LGL derivative call found: %s', strjoin(legendre_hits, '; '));
    end

    diag = struct();
    diag.forbidden_pattern_hit_count = numel(hits);
    diag.forbidden_file_count = numel(forbidden_file_hits);
    diag.legendre_derivative_hit_count = numel(legendre_hits);
    diag.smoke_stepper_marked_smoke = contains(lower(smoke_txt), 'smoke');
    diag.gmres_uses_op_apply = contains(correction_txt, 'gmres(') && contains(correction_txt, 'op.apply');
end

function hits = scan_src_for(root, patterns)
    hits = {};
    files = dir(fullfile(root, 'src', '**', '*.m'));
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
