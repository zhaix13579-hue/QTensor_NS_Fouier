function coverage = BE2_test_coverage_summary(root)
%BE2_TEST_COVERAGE_SUMMARY Categorize current BE2 test files.
    if nargin < 1 || isempty(root)
        root = default_root();
    end
    root = normalize_root(root);

    files = dir(fullfile(root, 'tests', 'test_BE2_*.m'));
    names = sort({files.name});

    coverage = struct();
    coverage.root = root;
    coverage.num_tests = numel(names);
    coverage.test_files = names(:);
    coverage.categories = struct();
    coverage.categories.fourier = classify(names, {'periodic_derivatives', ...
        'periodic_poisson', 'pressure_gradient', 'div_'});
    coverage.categories.projection = classify(names, {'projection', 'project_'});
    coverage.categories.quadrature = classify(names, {'radau', 'Iplus'});
    coverage.categories.admissibility = classify(names, {'admissibility', ...
        'q_margin', 'line_search', 'qepsilon'});
    coverage.categories.closure = classify(names, {'closure', 'qbar'});
    coverage.categories.chemistry = classify(names, {'mu_', 'Dmu', 'c24'});
    coverage.categories.residual = classify(names, {'residual'});
    coverage.categories.jvp = classify(names, {'jvp', 'directional_audit'});
    coverage.categories.solver = classify(names, {'picard', 'newton', 'gmres', ...
        'step2', 'short_run'});
    coverage.categories.diagnostics = classify(names, {'diagnostics', ...
        'monitor', 'scaling', 'summary', 'comparison'});
    coverage.categories.state_shape = classify(names, {'shape', 'pack', ...
        'unpack', 'state'});
    coverage.categories.no_fd_audit = classify(names, {'no_fd', ...
        'no_production', 'no_formula_change', 'unchanged'});

    cats = fieldnames(coverage.categories);
    counts = struct();
    all_present = true;
    for k = 1:numel(cats)
        counts.(cats{k}) = numel(coverage.categories.(cats{k}));
        all_present = all_present && counts.(cats{k}) > 0;
    end
    coverage.category_counts = counts;
    coverage.all_categories_present = all_present;
end

function root = default_root()
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
end

function root = normalize_root(root)
    root = char(root);
    if exist(fullfile(root, 'tests'), 'dir') ~= 7 && ...
            exist(fullfile(root, 'be2_periodic', 'tests'), 'dir') == 7
        root = fullfile(root, 'be2_periodic');
    end
end

function matches = classify(names, tokens)
    matches = {};
    for k = 1:numel(names)
        low = lower(names{k});
        for t = 1:numel(tokens)
            if contains(low, lower(tokens{t}))
                matches{end + 1, 1} = names{k}; %#ok<AGROW>
                break;
            end
        end
    end
end
