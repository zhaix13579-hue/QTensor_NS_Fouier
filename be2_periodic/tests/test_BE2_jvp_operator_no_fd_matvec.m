function diag = test_BE2_jvp_operator_no_fd_matvec()
%TEST_BE2_JVP_OPERATOR_NO_FD_MATVEC Audit matrix-free operator uses analytic JVP.
    root = fileparts(fileparts(mfilename('fullpath')));
    production_files = { ...
        fullfile(root, 'src', 'jvp', 'BE2_make_jvp_operator_periodic.m'), ...
        fullfile(root, 'src', 'jvp', 'BE2_apply_jvp_operator_periodic.m')};
    forbidden_patterns = {'centered_directional_difference', 'central difference', ...
        'center difference', 'finite difference', 'finite-difference', ...
        'R_plus', 'R_minus', 'Jfd'};

    hits = {};
    for f = 1:numel(production_files)
        txt = fileread(production_files{f});
        for p = 1:numel(forbidden_patterns)
            if contains(txt, forbidden_patterns{p})
                hits{end + 1} = sprintf('%s :: %s', production_files{f}, forbidden_patterns{p}); %#ok<AGROW>
            end
        end
    end

    jvp_files = dir(fullfile(root, 'src', 'jvp', '*.m'));
    for f = 1:numel(jvp_files)
        path = fullfile(jvp_files(f).folder, jvp_files(f).name);
        txt = fileread(path);
        for p = 1:numel(forbidden_patterns)
            if contains(txt, forbidden_patterns{p})
                hits{end + 1} = sprintf('%s :: %s', path, forbidden_patterns{p}); %#ok<AGROW>
            end
        end
    end

    solver_files = dir(fullfile(root, 'src', 'solver', '*.m'));
    solver_hits = {};
    forbidden_solver_files = {'BE2_newton_gmres_solve.m', 'BE2_newton_solve.m', ...
        'BE2_newton_driver.m', 'BE2_step2_newton.m', ...
        'BE2_run_newton_trajectory.m', 'BE2_gmres_driver.m'};
    for f = 1:numel(solver_files)
        name = lower(solver_files(f).name);
        for p = 1:numel(forbidden_solver_files)
            if strcmp(name, lower(forbidden_solver_files{p}))
                solver_hits{end + 1} = solver_files(f).name; %#ok<AGROW>
            end
        end
    end

    if ~isempty(hits)
        error('test_BE2_jvp_operator_no_fd_matvec:ForbiddenFD', ...
            'forbidden numerical-differencing pattern in JVP operator path: %s', strjoin(hits, '; '));
    end
    if ~isempty(solver_hits)
        error('test_BE2_jvp_operator_no_fd_matvec:ForbiddenSolver', ...
            'forbidden Newton/GMRES driver files found: %s', strjoin(solver_hits, '; '));
    end

    diag = struct();
    diag.jvp_forbidden_hit_count = numel(hits);
    diag.forbidden_solver_file_count = numel(solver_hits);
end
