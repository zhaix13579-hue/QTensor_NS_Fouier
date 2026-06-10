function diag = test_BE2_newton_diagnostics_no_fd_or_stepper()
%TEST_BE2_NEWTON_DIAGNOSTICS_NO_FD_OR_STEPPER Audit Round 14 guardrails.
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

    forbidden_files = { ...
        fullfile(root, 'src', 'solver', 'BE2_newton_gmres_solve.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_step2_newton.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_run_newton_trajectory.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_run_trajectory.m')};
    forbidden_file_hits = {};
    for f = 1:numel(forbidden_files)
        if exist(forbidden_files{f}, 'file') == 2
            forbidden_file_hits{end + 1} = forbidden_files{f}; %#ok<AGROW>
        end
    end

    scaling_txt = fileread(fullfile(root, 'src', 'diagnostics', ...
        'BE2_operator_scaling_diagnostics.m'));
    if ~contains(scaling_txt, 'BE2_apply_jvp_operator_periodic')
        error('test_BE2_newton_diagnostics_no_fd_or_stepper:ScalingPath', ...
            'operator scaling diagnostics should call the analytic operator wrapper.');
    end
    if ~isempty(hits)
        error('test_BE2_newton_diagnostics_no_fd_or_stepper:ForbiddenPattern', ...
            'forbidden numerical matvec pattern found: %s', strjoin(hits, '; '));
    end
    if ~isempty(forbidden_file_hits)
        error('test_BE2_newton_diagnostics_no_fd_or_stepper:ForbiddenFile', ...
            'forbidden production stepper/trajectory file found: %s', strjoin(forbidden_file_hits, '; '));
    end

    diag = struct();
    diag.forbidden_pattern_hit_count = numel(hits);
    diag.forbidden_file_count = numel(forbidden_file_hits);
    diag.scaling_uses_analytic_operator = contains(scaling_txt, 'BE2_apply_jvp_operator_periodic');
end
