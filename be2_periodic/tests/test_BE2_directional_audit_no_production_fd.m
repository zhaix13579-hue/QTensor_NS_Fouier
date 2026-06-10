function diag = test_BE2_directional_audit_no_production_fd()
%TEST_BE2_DIRECTIONAL_AUDIT_NO_PRODUCTION_FD Ensure FD audit is not production.
    root = fileparts(fileparts(mfilename('fullpath')));
    production_dirs = {'src/solver', 'src/residual', 'src/diagnostics'};
    forbidden_patterns = {'centered_directional_difference', 'finite difference matvec', ...
        'finite-difference matvec', 'finite difference JVP', 'finite-difference JVP', ...
        'Jfd', 'R_plus', 'R_minus'};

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
    if ~isempty(hits)
        error('test_BE2_directional_audit_no_production_fd:ForbiddenProductionFD', ...
            'forbidden production finite-difference/JVP audit patterns found: %s', strjoin(hits, '; '));
    end

    util_path = fullfile(root, 'src', 'utils', 'BE2_make_directional_audit_case.m');
    test_path = fullfile(root, 'tests', 'test_BE2_coupled_directional_audit_fixture.m');
    util_txt = fileread(util_path);
    test_txt = fileread(test_path);
    if ~contains(util_txt, 'centered_directional_difference') || ~contains(test_txt, 'centered_directional_difference')
        error('test_BE2_directional_audit_no_production_fd:MissingAuditFD', ...
            'directional centered difference should appear only in fixture utility and test.');
    end

    diag = struct();
    diag.production_forbidden_hit_count = numel(hits);
    diag.utility_contains_centered_difference = contains(util_txt, 'centered_directional_difference');
    diag.test_contains_centered_difference = contains(test_txt, 'centered_directional_difference');
end
