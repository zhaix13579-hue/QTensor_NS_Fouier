function audit = BE2_check_smoke_production_boundary(root)
%BE2_CHECK_SMOKE_PRODUCTION_BOUNDARY Audit smoke-only and future-production boundaries.
    if nargin < 1 || isempty(root)
        root = default_root();
    end
    root = normalize_root(root);

    smoke_functions = {'BE2_picard_smoke_solve', 'BE2_step2_picard_smoke', ...
        'BE2_newton_smoke_solve', 'BE2_step2_newton_smoke'};
    smoke_files = cell(size(smoke_functions));
    smoke_file_exists = false(size(smoke_functions));
    smoke_name_ok = false(size(smoke_functions));
    smoke_text_ok = false(size(smoke_functions));
    for k = 1:numel(smoke_functions)
        smoke_files{k} = find_src_file(root, [smoke_functions{k} '.m']);
        smoke_file_exists(k) = ~isempty(smoke_files{k});
        smoke_name_ok(k) = contains(smoke_functions{k}, 'smoke');
        if smoke_file_exists(k)
            smoke_text_ok(k) = contains(lower(fileread(smoke_files{k})), 'smoke');
        end
    end

    production_stepper_files = find_named_files(root, { ...
        'BE2_step2_newton.m', 'BE2_step2_newton_periodic.m', ...
        'BE2_time_integrator.m'});
    production_solver_files = find_named_files(root, { ...
        'BE2_newton_gmres_solve.m', 'BE2_newton_gmres_solve_periodic.m'});
    trajectory_runner_files = find_named_files(root, { ...
        'BE2_run_newton_trajectory.m', 'BE2_run_trajectory.m', ...
        'BE2_run_periodic_second_order_case.m'});
    trajectory_named_files = find_files_by_name_token(root, 'trajectory');
    smoke_trajectory_helper_files = filter_smoke_experiment_files(trajectory_named_files);
    trajectory_runner_files = unique([trajectory_runner_files(:); ...
        filter_production_named_files(trajectory_named_files)]);
    dirichlet_second_order_files = unique([ ...
        find_files_by_name_token(root, 'dirichlet'); ...
        find_files_by_name_token(root, 'lgl')]);

    forbidden_patterns = forbidden_matvec_patterns();
    scan_dirs = {'src/diagnostics', 'src/experiments', 'src/jvp', ...
        'src/residual', 'src/solver'};
    forbidden_matvec_hits = scan_text(root, scan_dirs, forbidden_patterns);
    legendre_hits = scan_text(root, {'src'}, legendre_patterns());

    audit = struct();
    audit.root = root;
    audit.smoke_functions = smoke_functions;
    audit.smoke_files = smoke_files;
    audit.smoke_file_exists = smoke_file_exists;
    audit.smoke_name_ok = smoke_name_ok;
    audit.smoke_text_ok = smoke_text_ok;
    audit.all_smoke_functions_present = all(smoke_file_exists);
    audit.all_smoke_functions_named = all(smoke_name_ok);
    audit.all_smoke_functions_marked = all(smoke_text_ok);
    audit.production_stepper_files = production_stepper_files(:);
    audit.production_solver_files = production_solver_files(:);
    audit.trajectory_runner_files = trajectory_runner_files(:);
    audit.smoke_trajectory_helper_files = smoke_trajectory_helper_files(:);
    audit.dirichlet_second_order_files = dirichlet_second_order_files(:);
    audit.forbidden_matvec_hits = forbidden_matvec_hits(:);
    audit.legendre_derivative_hits = legendre_hits(:);
    audit.has_production_stepper = ~isempty(production_stepper_files);
    audit.has_production_solver = ~isempty(production_solver_files);
    audit.has_trajectory_runner = ~isempty(trajectory_runner_files);
    audit.has_dirichlet_second_order = ~isempty(dirichlet_second_order_files);
    audit.has_forbidden_matvec = ~isempty(forbidden_matvec_hits);
    audit.calls_legendre_lgl_derivatives = ~isempty(legendre_hits);
    audit.passed = audit.all_smoke_functions_present && ...
        audit.all_smoke_functions_named && audit.all_smoke_functions_marked && ...
        ~audit.has_production_stepper && ~audit.has_production_solver && ...
        ~audit.has_trajectory_runner && ~audit.has_dirichlet_second_order && ...
        ~audit.has_forbidden_matvec && ~audit.calls_legendre_lgl_derivatives;
end

function root = default_root()
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
end

function root = normalize_root(root)
    root = char(root);
    if exist(fullfile(root, 'src'), 'dir') ~= 7 && ...
            exist(fullfile(root, 'be2_periodic', 'src'), 'dir') == 7
        root = fullfile(root, 'be2_periodic');
    end
end

function path = find_src_file(root, filename)
    files = dir(fullfile(root, 'src', '**', filename));
    if isempty(files)
        path = '';
    else
        path = fullfile(files(1).folder, files(1).name);
    end
end

function paths = find_named_files(root, names)
    paths = {};
    for k = 1:numel(names)
        files = dir(fullfile(root, 'src', '**', names{k}));
        for f = 1:numel(files)
            paths{end + 1, 1} = fullfile(files(f).folder, files(f).name); %#ok<AGROW>
        end
    end
end

function paths = find_files_by_name_token(root, token)
    paths = {};
    files = dir(fullfile(root, 'src', '**', '*.m'));
    for f = 1:numel(files)
        name = lower(files(f).name);
        if contains(name, lower(token))
            paths{end + 1, 1} = fullfile(files(f).folder, files(f).name); %#ok<AGROW>
        end
    end
end

function paths = filter_production_named_files(paths_in)
    paths = {};
    for k = 1:numel(paths_in)
        name = lower(fileparts_name(paths_in{k}));
        if ~(contains(name, 'short') || contains(name, 'smoke') || ...
                contains(name, 'experiment'))
            paths{end + 1, 1} = paths_in{k}; %#ok<AGROW>
        end
    end
end

function paths = filter_smoke_experiment_files(paths_in)
    paths = {};
    for k = 1:numel(paths_in)
        name = lower(fileparts_name(paths_in{k}));
        if contains(name, 'short') || contains(name, 'smoke') || ...
                contains(name, 'experiment')
            paths{end + 1, 1} = paths_in{k}; %#ok<AGROW>
        end
    end
end

function name = fileparts_name(path)
    [~, name, ext] = fileparts(path);
    name = [name ext];
end

function patterns = forbidden_matvec_patterns()
    patterns = { ...
        ['centered' '_' 'directional' '_' 'difference'], ...
        ['central' ' ' 'difference'], ...
        ['center' ' ' 'difference'], ...
        ['finite' ' ' 'difference'], ...
        ['finite' '-' 'difference'], ...
        ['R' '_' 'plus'], ...
        ['R' '_' 'minus'], ...
        ['J' 'fd']};
end

function patterns = legendre_patterns()
    patterns = { ...
        ['BE' '_' 'legendre' '_' 'derivatives'], ...
        ['BE' '_' 'legendre' '_' 'operators']};
end

function hits = scan_text(root, dirs, patterns)
    hits = {};
    for d = 1:numel(dirs)
        files = dir(fullfile(root, dirs{d}, '**', '*.m'));
        for f = 1:numel(files)
            path = fullfile(files(f).folder, files(f).name);
            txt = fileread(path);
            for p = 1:numel(patterns)
                if contains(txt, patterns{p})
                    hits{end + 1, 1} = sprintf('%s :: %s', path, patterns{p}); %#ok<AGROW>
                end
            end
        end
    end
end
