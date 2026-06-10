function diag = test_BE2_newton_proposal_no_fd_matvec()
%TEST_BE2_NEWTON_PROPOSAL_NO_FD_MATVEC Audit Round 12 proposal matvec path.
    root = fileparts(fileparts(mfilename('fullpath')));
    production_files = { ...
        fullfile(root, 'src', 'solver', 'BE2_gmres_solve_jvp_correction.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_newton_proposal_once.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_line_search_newton_proposal.m'), ...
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

    correction_txt = fileread(production_files{1});
    proposal_txt = fileread(production_files{2});
    if ~contains(correction_txt, 'gmres(') || ~contains(correction_txt, 'op.apply')
        error('test_BE2_newton_proposal_no_fd_matvec:MissingAnalyticOp', ...
            'GMRES correction wrapper must call gmres with op.apply.');
    end
    if ~contains(proposal_txt, 'BE2_make_jvp_operator_periodic') || ...
            ~contains(proposal_txt, 'BE2_gmres_solve_jvp_correction')
        error('test_BE2_newton_proposal_no_fd_matvec:MissingOperatorPath', ...
            'Newton proposal must use the analytic JVP operator and GMRES wrapper.');
    end

    solver_files = dir(fullfile(root, 'src', 'solver', '*.m'));
    forbidden_solver_hits = {};
    forbidden_solver_files = {'BE2_newton_gmres_solve.m', 'BE2_newton_solve.m', ...
        'BE2_newton_driver.m', 'BE2_step2_newton.m', ...
        'BE2_run_newton_trajectory.m', 'BE2_gmres_driver.m'};
    for f = 1:numel(solver_files)
        name = lower(solver_files(f).name);
        for p = 1:numel(forbidden_solver_files)
            if strcmp(name, lower(forbidden_solver_files{p}))
                forbidden_solver_hits{end + 1} = solver_files(f).name; %#ok<AGROW>
            end
        end
    end

    if ~isempty(hits)
        error('test_BE2_newton_proposal_no_fd_matvec:ForbiddenPattern', ...
            'forbidden numerical matvec pattern found: %s', strjoin(hits, '; '));
    end
    if ~isempty(forbidden_solver_hits)
        error('test_BE2_newton_proposal_no_fd_matvec:ForbiddenSolver', ...
            'forbidden Newton/GMRES driver file found: %s', strjoin(forbidden_solver_hits, '; '));
    end

    diag = struct();
    diag.forbidden_pattern_hit_count = numel(hits);
    diag.forbidden_solver_file_count = numel(forbidden_solver_hits);
    diag.gmres_uses_op_apply = contains(correction_txt, 'gmres(') && contains(correction_txt, 'op.apply');
    diag.proposal_uses_jvp_operator = contains(proposal_txt, 'BE2_make_jvp_operator_periodic');
end
