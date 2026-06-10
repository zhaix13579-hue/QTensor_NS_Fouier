function diag = test_BE2_jvp_no_production_fd()
%TEST_BE2_JVP_NO_PRODUCTION_FD Ensure production JVP has no numerical differencing.
    root = fileparts(fileparts(mfilename('fullpath')));
    production_dirs = {'src/jvp', 'src/residual', 'src/solver'};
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
    if ~isempty(hits)
        error('test_BE2_jvp_no_production_fd:ForbiddenProductionFD', ...
            'forbidden production numerical-differencing pattern found: %s', strjoin(hits, '; '));
    end

    util_path = fullfile(root, 'src', 'utils', 'BE2_make_directional_audit_case.m');
    test_path = fullfile(root, 'tests', 'test_BE2_jvp_coupled_frozen_context.m');
    util_txt = fileread(util_path);
    test_txt = fileread(test_path);
    if ~contains(util_txt, 'centered_directional_difference') || ~contains(test_txt, 'centered_directional_difference')
        error('test_BE2_jvp_no_production_fd:MissingAuditPattern', ...
            'directional audit differencing should remain only in utils/tests.');
    end

    diag = struct();
    diag.production_forbidden_hit_count = numel(hits);
    diag.utility_contains_audit_difference = contains(util_txt, 'centered_directional_difference');
    diag.test_contains_audit_difference = contains(test_txt, 'centered_directional_difference');
end
