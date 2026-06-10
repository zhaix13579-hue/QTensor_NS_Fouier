function summary = BE2_round48_performance_preconditioner_report(opts)
%BE2_ROUND48_PERFORMANCE_PRECONDITIONER_REPORT Generate Round 48 artifacts.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    raw.Nx = get_value(raw, 'Nx', 16);
    raw.Ny = get_value(raw, 'Ny', raw.Nx);
    raw.num_steps = get_value(raw, 'num_steps', 2);
    raw.initial_case = get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.export_dir = get_value(raw, 'export_dir', default_export_dir());
    raw.save_lightweight = get_value(raw, 'save_lightweight', false);
    raw.enable_preconditioner_smoke = get_value(raw, ...
        'enable_preconditioner_smoke', false);

    out_dir = fullfile(raw.export_dir, 'round48');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end

    timing = BE2_detailed_step_timing_audit(raw);
    closure = BE2_closure_m4tensor_parallel_audit(struct('Nx', ...
        min(raw.Nx, 8), 'Ny', min(raw.Ny, 8), ...
        'initial_case', raw.initial_case));
    pointwise = BE2_pointwise_tensor_jvp_audit(struct('include_locations', true));
    sparse_audit = BE2_matrix_free_vs_sparse_jvp_audit(struct('Nx', ...
        min(raw.Nx, 8), 'Ny', min(raw.Ny, 8), ...
        'initial_case', raw.initial_case, 'run_timing', true));
    pdesign = BE2_newton_gmres_preconditioner_design(raw);
    prec = BE2_preconditioner_smoke_prototype([], [], [], raw);
    redundant = BE2_redundant_computation_audit(raw);
    redundant_summary = BE2_redundant_computation_report_summary( ...
        redundant, raw);

    paths = struct();
    paths.detailed_step_timing = fullfile(out_dir, ...
        'detailed_step_timing_audit.md');
    paths.closure_parallel = fullfile(out_dir, ...
        'closure_parallel_audit.md');
    paths.pointwise_jvp = fullfile(out_dir, ...
        'pointwise_tensor_jvp_audit.md');
    paths.matrix_free_vs_sparse = fullfile(out_dir, ...
        'matrix_free_vs_sparse_jvp_audit.md');
    paths.preconditioner_design = fullfile(out_dir, ...
        'preconditioner_design_notes.md');
    paths.preconditioner_smoke = fullfile(out_dir, ...
        'preconditioner_smoke_summary.md');
    paths.redundant_computation = fullfile(out_dir, ...
        'redundant_computation_audit.md');
    paths.memory_for_time = fullfile(out_dir, ...
        'memory_for_time_cache_strategy.md');
    paths.periodic_summary = fullfile(raw.export_dir, ...
        'periodic_solver_round48_summary.md');
    paths.mat = fullfile(raw.export_dir, 'round48_results.mat');

    write_timing(paths.detailed_step_timing, timing);
    write_closure(paths.closure_parallel, closure);
    write_pointwise(paths.pointwise_jvp, pointwise);
    write_sparse(paths.matrix_free_vs_sparse, sparse_audit);
    write_preconditioner_design(paths.preconditioner_design, pdesign);
    write_preconditioner_smoke(paths.preconditioner_smoke, prec);
    write_redundant(paths.redundant_computation, redundant);
    write_memory_strategy(paths.memory_for_time, redundant, pdesign);
    write_periodic_summary(paths.periodic_summary, timing, closure, ...
        pointwise, sparse_audit, pdesign, prec, redundant_summary);

    save(paths.mat, 'timing', 'closure', 'pointwise', 'sparse_audit', ...
        'pdesign', 'prec', 'redundant', 'redundant_summary');

    summary = struct();
    summary.status = ...
        "performance_structure_audited_production_candidate_workflow";
    summary.description = ...
        "periodic BE2 solver is a medium-grid-bounded, passively-profiled, performance-structure-audited production-candidate workflow";
    summary.production_validated = false;
    summary.pressure_diagnostic_only = true;
    summary.timing = timing;
    summary.closure_parallel_audit = closure;
    summary.pointwise_tensor_jvp_audit = pointwise;
    summary.matrix_free_vs_sparse_jvp_audit = sparse_audit;
    summary.preconditioner_design = pdesign;
    summary.preconditioner_smoke = prec;
    summary.redundant_computation_audit = redundant;
    summary.redundant_computation_summary = redundant_summary;
    summary.paths = paths;
end

function write_timing(path, timing)
    fid = open_file(path);
    c = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 48 Detailed Step Timing Audit\n\n');
    fprintf(fid, 'Profiling is passive and diagnostic only.\n\n');
    fields = {'total_runtime', 'runtime_per_step', 'startup_time', ...
        'closure_total_time', 'closure_pointwise_bfgs_time', ...
        'closure_m4tensor_time', 'closure_block_assembly_time', ...
        'residual_total_time', 'residual_fft_derivative_time', ...
        'residual_pointwise_tensor_time', 'jvp_total_time', ...
        'jvp_fft_derivative_time', 'jvp_pointwise_tensor_time', ...
        'jvp_pack_unpack_time', 'gmres_total_time', ...
        'gmres_matvec_count', 'newton_total_time', 'projection_time', ...
        'diagnostics_time', 'export_time'};
    write_field_table(fid, timing, fields, timing.field_status);
    fprintf(fid, '\n## Hotspot Rank\n\n');
    write_string_list(fid, timing.hotspot_rank);
end

function write_closure(path, closure)
    fid = open_file(path);
    c = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 48 Closure M4tensor Parallel Audit\n\n');
    fprintf(fid, '- `is_pointwise_independent`: %d\n', ...
        closure.is_pointwise_independent);
    fprintf(fid, '- `parallelizable_by_grid_point`: %d\n', ...
        closure.parallelizable_by_grid_point);
    fprintf(fid, '- `parfor_default_enabled`: %d\n', ...
        closure.parfor_default_enabled);
    fprintf(fid, '- `recommended_parallel_strategy`: %s\n', ...
        char(closure.recommended_parallel_strategy));
    fprintf(fid, '- `serial_parallel_rel_error`: %.16g\n\n', ...
        closure.serial_parallel_rel_error);
    fprintf(fid, '## Closure Path\n\n');
    write_string_list(fid, closure.closure_path);
    fprintf(fid, '\n## Risks\n\n');
    write_string_list(fid, closure.shared_state_risks);
    fprintf(fid, '\n## Replay Error\n\n');
    write_struct_scalars(fid, closure.err);
end

function write_pointwise(path, pointwise)
    fid = open_file(path);
    c = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 48 Pointwise Tensor JVP Audit\n\n');
    fprintf(fid, '- `can_apply_pointwise_without_sparse`: %d\n', ...
        pointwise.can_apply_pointwise_without_sparse);
    fprintf(fid, '- `requires_fft`: %d\n', pointwise.requires_fft);
    fprintf(fid, '- `current_sparse_assembly_detected`: %d\n', ...
        pointwise.current_sparse_assembly_detected);
    fprintf(fid, '- `matrix_free_recommendation`: %s\n\n', ...
        char(pointwise.matrix_free_recommendation));
    fprintf(fid, '## Pointwise Terms\n\n');
    write_string_list(fid, pointwise.pointwise_terms);
    fprintf(fid, '\n## Spectral Terms\n\n');
    write_string_list(fid, pointwise.spectral_terms);
    fprintf(fid, '\n## Mixed Terms\n\n');
    write_string_list(fid, pointwise.mixed_terms);
end

function write_sparse(path, sparse_audit)
    fid = open_file(path);
    c = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 48 Matrix-Free Vs Global Sparse JVP Audit\n\n');
    fields = {'production_jvp_is_matrix_free', ...
        'sparse_construction_time', 'sparse_memory_estimate', ...
        'sparse_matvec_time', 'matrix_free_apply_time', ...
        'matrix_free_problem_size', 'recommendation', ...
        'secondary_recommendation'};
    write_simple_fields(fid, sparse_audit, fields);
    fprintf(fid, '\n## Global Sparse JVP Paths\n\n');
    if isempty(sparse_audit.global_sparse_jvp_paths)
        fprintf(fid, '- none detected in production JVP/residual files\n');
    else
        write_string_list(fid, sparse_audit.global_sparse_jvp_paths);
    end
end

function write_preconditioner_design(path, pdesign)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 48 Newton GMRES Preconditioner Design\n\n');
    fprintf(fid, '- `recommended_first_prototype`: %s\n', ...
        char(pdesign.recommended_first_prototype));
    fprintf(fid, '- `preconditioner_default_enabled`: %d\n', ...
        pdesign.preconditioner_default_enabled);
    fprintf(fid, '- `approximate_preconditioner_only`: %d\n\n', ...
        pdesign.approximate_preconditioner_only);
    fprintf(fid, '## Block Structure\n\n');
    write_string_list(fid, pdesign.block_structure);
    fprintf(fid, '\n## Candidates\n\n');
    for k = 1:numel(pdesign.preconditioner_candidates)
        candidate = pdesign.preconditioner_candidates(k);
        fprintf(fid, '- `%s`: %s\n', char(candidate.name), ...
            char(candidate.description));
    end
    fprintf(fid, '\n## Setup Apply Reuse Strategy\n\n');
    write_reuse_strategy(fid, pdesign.setup_apply_reuse_strategy);
end

function write_preconditioner_smoke(path, prec)
    fid = open_file(path);
    c = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 48 Preconditioner Smoke Summary\n\n');
    fields = {'type', 'is_default_off', 'uses_exact_jvp', ...
        'uses_approximate_inverse', 'respects_pressure_projection', ...
        'setup_time', 'apply_time', 'gmres_iterations_without_prec', ...
        'gmres_iterations_with_prec', 'residual_norm_without_prec', ...
        'residual_norm_with_prec', 'conclusion'};
    write_simple_fields(fid, prec, fields);
end

function write_redundant(path, redundant)
    fid = open_file(path);
    c = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 48 Redundant Computation Audit\n\n');
    fprintf(fid, '| item | location | frequency | dependency | scope | recommendation | risk |\n');
    fprintf(fid, '| --- | --- | --- | --- | --- | --- | --- |\n');
    for k = 1:numel(redundant.items)
        item = redundant.items(k);
        fprintf(fid, '| %s | %s | %s | %s | %s | %s | %s |\n', ...
            char(item.item_name), char(item.location), ...
            char(item.current_recompute_frequency), ...
            char(item.dependency_level), char(item.cache_scope), ...
            char(item.recommendation), char(item.risk));
    end
end

function write_memory_strategy(path, redundant, pdesign)
    fid = open_file(path);
    c = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 48 Memory For Time Cache Strategy\n\n');
    fprintf(fid, 'Memory is treated as available; compute time is the bottleneck.\n\n');
    fprintf(fid, '## Priority Candidates\n\n');
    write_string_list(fid, redundant.memory_for_time_priority);
    fprintf(fid, '\n## Step Local Cache Candidates\n\n');
    write_string_list(fid, redundant.step_local_cache_design.candidates);
    fprintf(fid, '\n## Newton Local Cache Candidates\n\n');
    write_string_list(fid, redundant.newton_local_cache_design.candidates);
    fprintf(fid, '\n## Preconditioner Reuse Strategy\n\n');
    write_reuse_strategy(fid, pdesign.setup_apply_reuse_strategy);
end

function write_periodic_summary(path, timing, closure, pointwise, sparse_audit, ...
        pdesign, prec, redundant_summary)
    fid = open_file(path);
    c = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Round 48 Summary\n\n');
    fprintf(fid, 'The periodic BE2 solver is a medium-grid-bounded, ');
    fprintf(fid, 'passively-profiled, performance-structure-audited ');
    fprintf(fid, 'production-candidate workflow.\n\n');
    fprintf(fid, 'It is not fully production-validated.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n');
    fprintf(fid, '- `timing_success`: %d\n', timing.success);
    fprintf(fid, '- `closure_pointwise_independent`: %d\n', ...
        closure.is_pointwise_independent);
    fprintf(fid, '- `matrix_free_recommendation`: %s\n', ...
        char(pointwise.matrix_free_recommendation));
    fprintf(fid, '- `sparse_recommendation`: %s\n', ...
        char(sparse_audit.recommendation));
    fprintf(fid, '- `recommended_preconditioner`: %s\n', ...
        char(pdesign.recommended_first_prototype));
    fprintf(fid, '- `preconditioner_smoke_conclusion`: %s\n', ...
        char(prec.conclusion));
    fprintf(fid, '- `redundant_computation_conclusion`: %s\n', ...
        char(redundant_summary.conclusion));
end

function write_field_table(fid, s, fields, status)
    fprintf(fid, '| field | value | field_status |\n');
    fprintf(fid, '| --- | --- | --- |\n');
    for k = 1:numel(fields)
        name = fields{k};
        fprintf(fid, '| `%s` | %s | %s |\n', name, value_to_text(s.(name)), ...
            char(status.(name)));
    end
end

function write_simple_fields(fid, s, fields)
    for k = 1:numel(fields)
        name = fields{k};
        fprintf(fid, '- `%s`: %s\n', name, value_to_text(s.(name)));
    end
end

function write_struct_scalars(fid, s)
    names = fieldnames(s);
    for k = 1:numel(names)
        fprintf(fid, '- `%s`: %s\n', names{k}, value_to_text(s.(names{k})));
    end
end

function write_string_list(fid, values)
    values = string(values);
    for k = 1:numel(values)
        fprintf(fid, '- %s\n', char(values(k)));
    end
end

function write_reuse_strategy(fid, s)
    names = fieldnames(s);
    for k = 1:numel(names)
        fprintf(fid, '- `%s`: %s\n', names{k}, ...
            strjoin(cellstr(string(s.(names{k}))), ', '));
    end
end

function text = value_to_text(value)
    if isstring(value) || ischar(value)
        text = char(string(value));
    elseif islogical(value)
        text = sprintf('%d', value);
    elseif isnumeric(value)
        if isscalar(value)
            text = sprintf('%.16g', value);
        else
            text = mat2str(value);
        end
    else
        text = '<struct>';
    end
end

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_round48_performance_preconditioner_report:OpenFailed', ...
            'could not open %s.', path);
    end
end

function out = default_export_dir()
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    out = fullfile(root, 'reports');
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
