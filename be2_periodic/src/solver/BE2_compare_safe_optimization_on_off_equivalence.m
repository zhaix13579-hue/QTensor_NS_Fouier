function eq = BE2_compare_safe_optimization_on_off_equivalence(opts)
%BE2_COMPARE_SAFE_OPTIMIZATION_ON_OFF_EQUIVALENCE Round 47 equivalence.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    raw.Nx = get_value(raw, 'Nx', 4);
    raw.Ny = get_value(raw, 'Ny', raw.Nx);
    raw.num_steps = get_value(raw, 'num_steps', 3);
    raw.T = [];
    raw.initial_case = get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.save_lightweight = false;
    raw.save_restart_history = true;
    raw.profile_runtime = false;
    raw.profile_fine_grained = false;

    off_opts = disable_safe_flags(raw);
    [off_result, off_info] = BE2_run_periodic_case(off_opts);

    on_opts = BE2_enable_safe_performance_prototype(raw);
    on_opts.use_safe_performance_prototype = true;
    on_opts.diagnostic_sampling_stride = get_value(raw, ...
        'diagnostic_sampling_stride', 2);
    [on_result, on_info] = BE2_run_periodic_case(on_opts);

    q_l2 = l2diff(on_result.final_state.q_cur, off_result.final_state.q_cur);
    v_l2 = l2diff(on_result.final_state.v_cur, off_result.final_state.v_cur);
    combined_qv_l2 = sqrt(q_l2.^2 + v_l2.^2);
    p_zero_mean_l2 = l2diff(zero_mean(on_result.final_state.p_cur), ...
        zero_mean(off_result.final_state.p_cur));

    tol = get_value(raw, 'equivalence_tol', 1.0e-12);
    eq = struct();
    eq.Nx = raw.Nx;
    eq.Ny = raw.Ny;
    eq.num_steps = raw.num_steps;
    eq.q_l2 = q_l2;
    eq.v_l2 = v_l2;
    eq.combined_qv_l2 = combined_qv_l2;
    eq.p_zero_mean_l2 = p_zero_mean_l2;
    eq.tolerance = tol;
    eq.off_success = logical(off_info.success);
    eq.on_success = logical(on_info.success);
    eq.success = eq.off_success && eq.on_success && q_l2 <= tol && ...
        v_l2 <= tol && combined_qv_l2 <= tol;
    if eq.success
        eq.reason = "safe_optimization_on_off_equivalent";
    else
        eq.reason = "safe_optimization_on_off_difference_exceeded";
    end
    defaults = BE2_default_options();
    eq.default_use_safe_performance_prototype = ...
        defaults.use_safe_performance_prototype;
    eq.default_use_constant_spectral_cache = ...
        defaults.use_constant_spectral_cache;
    eq.default_use_shape_only_buffers = defaults.use_shape_only_buffers;
    eq.default_use_batch_export = defaults.use_batch_export;
    eq.pressure_diagnostic_only = true;
    eq.production_validated = false;
    eq.summary_path = write_equivalence_report(eq, raw);
end

function opts = disable_safe_flags(opts)
    opts.use_safe_performance_prototype = false;
    opts.use_safe_cache = false;
    opts.use_preallocation_buffers = false;
    opts.use_constant_spectral_cache = false;
    opts.use_shape_only_buffers = false;
    opts.use_batch_export = false;
    opts.profile_jvp_component_terms = false;
    opts.diagnostic_sampling_stride = 1;
end

function path = write_equivalence_report(eq, opts)
    export_dir = get_value(opts, 'export_dir', default_export_dir());
    out_dir = fullfile(export_dir, 'round47');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    path = fullfile(out_dir, 'safe_optimization_equivalence.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_compare_safe_optimization_on_off_equivalence:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 47 Safe Optimization On/Off Equivalence\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, 'All safe performance flags are default-off.\n\n');
    fields = {'Nx', 'Ny', 'num_steps', 'success', 'reason', 'q_l2', ...
        'v_l2', 'combined_qv_l2', 'p_zero_mean_l2', 'tolerance', ...
        'default_use_safe_performance_prototype', ...
        'default_use_constant_spectral_cache', ...
        'default_use_shape_only_buffers', 'default_use_batch_export', ...
        'pressure_diagnostic_only', 'production_validated'};
    write_fields(fid, eq, fields);
end

function value = l2diff(a, b)
    d = double(a) - double(b);
    value = sqrt(mean(d(:).^2));
end

function p = zero_mean(p)
    p = p - mean(p(:));
end

function write_fields(fid, s, fields)
    for k = 1:numel(fields)
        fprintf(fid, '- `%s`: %s\n', fields{k}, ...
            value_text(get_field(s, fields{k}, [])));
    end
end

function out = default_export_dir()
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    out = fullfile(root, 'reports');
end

function out = value_text(value)
    if isnumeric(value) || islogical(value)
        if isscalar(value)
            out = sprintf('%.16g', double(value));
        else
            out = mat2str(value, 8);
        end
    elseif isstring(value) || ischar(value)
        out = char(value);
    else
        out = '';
    end
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
