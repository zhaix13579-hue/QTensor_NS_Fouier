function diag = test_BE2_velocity_truncation_audit_no_formula_change()
%TEST_BE2_VELOCITY_TRUNCATION_AUDIT_NO_FORMULA_CHANGE Guardrail audit.
    root = fileparts(fileparts(mfilename('fullpath')));
    doc_files = {'VELOCITY_TRUNCATION_ERROR_AUDIT.md', ...
        'MOMENTUM_RESIDUAL_COEFFICIENT_AUDIT.md', ...
        'PRESSURE_PROJECTION_ORDER_AUDIT.md', ...
        'TEX_TO_CODE_MOMENTUM_MAP.md'};
    missing_docs = {};
    for k = 1:numel(doc_files)
        path = fullfile(root, 'docs', doc_files{k});
        if exist(path, 'file') ~= 2
            missing_docs{end + 1} = doc_files{k}; %#ok<AGROW>
        end
    end
    if ~isempty(missing_docs)
        error('test_BE2_velocity_truncation_audit_no_formula_change:MissingDoc', ...
            'missing audit docs: %s', strjoin(missing_docs, '; '));
    end

    tex_path = fullfile(fileparts(root), 'main.tex');
    tex = fileread(tex_path);
    tex_required = {'rho_s \frac{\tilde{v}^{n+1} - v^{n}}{\delta t}', ...
        '\frac{\nabla p^{n+1} - \nabla p^{n}}{2}', ...
        '\tilde{v}^{n+\frac{1}{2}} = \frac{\tilde{v}^{n+1} + v^{n}}{2}', ...
        '\frac{3 v^{n} - v^{n-1}}{2}'};
    for k = 1:numel(tex_required)
        if ~contains(tex, tex_required{k})
            error('test_BE2_velocity_truncation_audit_no_formula_change:MissingTexPattern', ...
                'main.tex does not contain expected second-order pattern.');
        end
    end

    audit = BE2_check_smoke_production_boundary(root);
    if audit.has_production_stepper || audit.has_production_solver || ...
            audit.has_trajectory_runner || audit.has_dirichlet_second_order || ...
            audit.has_forbidden_matvec || audit.calls_legendre_lgl_derivatives
        error('test_BE2_velocity_truncation_audit_no_formula_change:ForbiddenPath', ...
            'forbidden production or numerical path detected.');
    end
    formula_diag = test_BE2_scaling_diagnostics_no_formula_change();
    legacy_hits = recent_legacy_files(root);
    if ~isempty(legacy_hits)
        error('test_BE2_velocity_truncation_audit_no_formula_change:LegacyModified', ...
            'legacy matlab/ file changed today: %s', strjoin(legacy_hits, '; '));
    end

    diag = struct();
    diag.audit_doc_count = numel(doc_files);
    diag.tex_required_pattern_count = numel(tex_required);
    diag.production_stepper_file_count = numel(audit.production_stepper_files);
    diag.production_solver_file_count = numel(audit.production_solver_files);
    diag.trajectory_runner_file_count = numel(audit.trajectory_runner_files);
    diag.forbidden_matvec_hit_count = numel(audit.forbidden_matvec_hits);
    diag.dirichlet_second_order_file_count = numel(audit.dirichlet_second_order_files);
    diag.legendre_derivative_hit_count = numel(audit.legendre_derivative_hits);
    diag.residual_mutation_inf = formula_diag.residual_mutation_inf;
    diag.jvp_mutation_inf = formula_diag.jvp_mutation_inf;
    diag.legacy_recent_file_count = numel(legacy_hits);
end

function hits = recent_legacy_files(root)
    hits = {};
    legacy_root = fullfile(fileparts(root), 'matlab');
    if exist(legacy_root, 'dir') ~= 7
        return;
    end
    files = dir(fullfile(legacy_root, '**', '*'));
    today = datenum(2026, 6, 8);
    for f = 1:numel(files)
        if ~files(f).isdir && files(f).datenum >= today
            hits{end + 1} = fullfile(files(f).folder, files(f).name); %#ok<AGROW>
        end
    end
end
