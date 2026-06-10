function diag = test_BE2_newton_smoke_no_fd_matvec()
%TEST_BE2_NEWTON_SMOKE_NO_FD_MATVEC Audit Round 13 smoke solver path.
    root = fileparts(fileparts(mfilename('fullpath')));
    production_files = { ...
        fullfile(root, 'src', 'solver', 'BE2_newton_smoke_solve.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_newton_proposal_once.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_gmres_solve_jvp_correction.m'), ...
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

    smoke_txt = fileread(production_files{1});
    correction_txt = fileread(production_files{3});
    if ~contains(smoke_txt, 'BE2_newton_proposal_once')
        error('test_BE2_newton_smoke_no_fd_matvec:MissingProposalCall', ...
            'smoke solver must reuse the one-shot proposal.');
    end
    if ~contains(correction_txt, 'gmres(') || ~contains(correction_txt, 'op.apply')
        error('test_BE2_newton_smoke_no_fd_matvec:MissingAnalyticOperator', ...
            'GMRES correction wrapper must call gmres with op.apply.');
    end

    forbidden_files = { ...
        fullfile(root, 'src', 'solver', 'BE2_newton_gmres_solve.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_step2_newton.m'), ...
        fullfile(root, 'src', 'solver', 'BE2_run_newton_trajectory.m')};
    forbidden_file_hits = {};
    for f = 1:numel(forbidden_files)
        if exist(forbidden_files{f}, 'file') == 2
            forbidden_file_hits{end + 1} = forbidden_files{f}; %#ok<AGROW>
        end
    end

    if ~isempty(hits)
        error('test_BE2_newton_smoke_no_fd_matvec:ForbiddenPattern', ...
            'forbidden numerical matvec pattern found: %s', strjoin(hits, '; '));
    end
    if ~isempty(forbidden_file_hits)
        error('test_BE2_newton_smoke_no_fd_matvec:ForbiddenFile', ...
            'forbidden production driver file found: %s', strjoin(forbidden_file_hits, '; '));
    end

    diag = struct();
    diag.forbidden_pattern_hit_count = numel(hits);
    diag.forbidden_file_count = numel(forbidden_file_hits);
    diag.smoke_uses_one_shot_proposal = contains(smoke_txt, 'BE2_newton_proposal_once');
    diag.gmres_uses_op_apply = contains(correction_txt, 'gmres(') && contains(correction_txt, 'op.apply');
end
