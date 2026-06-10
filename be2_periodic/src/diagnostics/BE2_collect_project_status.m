function status = BE2_collect_project_status(root)
%BE2_COLLECT_PROJECT_STATUS Collect high-level BE2 periodic project status.
    if nargin < 1 || isempty(root)
        root = default_root();
    end
    root = normalize_root(root);

    audit = BE2_check_smoke_production_boundary(root);
    tests = dir(fullfile(root, 'tests', 'test_BE2_*.m'));

    status = struct();
    status.root = root;
    status.num_tests = numel(tests);
    status.has_residual_fixtures = has_file(root, 'tests/fixtures/BE2_residual_regression_case_v1.mat') && ...
        has_file(root, 'tests/fixtures/BE2_residual_projection_stress_case_v1.mat');
    status.has_jvp_fixtures = has_file(root, 'tests/fixtures/BE2_coupled_directional_audit_case_v1.mat');
    status.has_newton_smoke_stepper = has_file(root, 'src/solver/BE2_step2_newton_smoke.m');
    status.has_production_stepper = audit.has_production_stepper;
    status.has_trajectory_runner = audit.has_trajectory_runner;
    status.has_dirichlet_second_order = audit.has_dirichlet_second_order;
    status.no_fd_audit_passed = ~audit.has_forbidden_matvec;
    status.no_legacy_modification_claim = ~has_recent_legacy_files(root);
    status.module_maturity_summary = module_maturity_summary();
    status.boundary_audit_passed = audit.passed;
    status.audit = audit;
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

function tf = has_file(root, relpath)
    tf = exist(fullfile(root, relpath), 'file') == 2;
end

function tf = has_recent_legacy_files(root)
    tf = false;
    legacy_root = fullfile(fileparts(root), 'matlab');
    if exist(legacy_root, 'dir') ~= 7
        return;
    end
    files = dir(fullfile(legacy_root, '**', '*'));
    today = floor(now);
    for k = 1:numel(files)
        if ~files(k).isdir && files(k).datenum >= today
            tf = true;
            return;
        end
    end
end

function summary = module_maturity_summary()
    summary = struct();
    summary.level0_experimental = {'scaling diagnostics', 'production API drafts'};
    summary.level1_smoke_tested = {'Picard smoke solver', ...
        'Picard smoke stepper', 'Newton proposal once', ...
        'Newton smoke solver', 'Newton smoke stepper', ...
        'Newton/Picard smoke step fixtures'};
    summary.level2_regression_tested = {'residual fixtures', ...
        'Iplus and Iplus JVP', 'Q residual', 'momentum residual', ...
        'coupled residual'};
    summary.level3_solver_ready = {'periodic Fourier operators', ...
        'Radau quadrature', 'Q-epsilon qbar projection', ...
        'q-field admissibility line search', 'chemistry wrappers', ...
        'closure/mobility wrapper', 'frozen-context analytic coupled JVP', ...
        'matrix-free JVP operator'};
    summary.level4_production_candidate = {};
    summary.not_implemented = {'Dirichlet/LGL second-order version', ...
        'production trajectory runner', 'production stepper'};
    summary.level0_count = numel(summary.level0_experimental);
    summary.level1_count = numel(summary.level1_smoke_tested);
    summary.level2_count = numel(summary.level2_regression_tested);
    summary.level3_count = numel(summary.level3_solver_ready);
    summary.level4_count = numel(summary.level4_production_candidate);
    summary.not_implemented_count = numel(summary.not_implemented);
end
