function eq = BE2_compare_cache_on_off_equivalence(opts)
%BE2_COMPARE_CACHE_ON_OFF_EQUIVALENCE Compare default path with cache path.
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

    off_opts = raw;
    off_opts.use_safe_cache = false;
    off_opts.use_preallocation_buffers = false;
    [off_result, off_info] = BE2_run_periodic_case(off_opts);

    on_opts = raw;
    on_opts.use_safe_cache = true;
    on_opts.use_preallocation_buffers = true;
    [on_result, on_info] = BE2_run_periodic_case(on_opts);

    q_l2 = l2diff(on_result.final_state.q_cur, off_result.final_state.q_cur);
    v_l2 = l2diff(on_result.final_state.v_cur, off_result.final_state.v_cur);
    combined_qv_l2 = sqrt(q_l2.^2 + v_l2.^2);
    p_zero_mean_l2 = l2diff(zero_mean(on_result.final_state.p_cur), ...
        zero_mean(off_result.final_state.p_cur));

    tol = get_value(raw, 'equivalence_tol', 1.0e-12);
    eq = struct();
    eq.q_l2 = q_l2;
    eq.v_l2 = v_l2;
    eq.combined_qv_l2 = combined_qv_l2;
    eq.p_zero_mean_l2 = p_zero_mean_l2;
    eq.success = logical(off_info.success) && logical(on_info.success) && ...
        q_l2 <= tol && v_l2 <= tol && combined_qv_l2 <= tol;
    if eq.success
        eq.reason = "cache_on_off_equivalent";
    else
        eq.reason = "cache_on_off_difference_exceeded";
    end
    eq.off_success = logical(off_info.success);
    eq.on_success = logical(on_info.success);
    eq.Nx = raw.Nx;
    eq.Ny = raw.Ny;
    eq.num_steps = raw.num_steps;
    eq.tolerance = tol;
    eq.use_safe_cache_default = BE2_default_options().use_safe_cache;
    eq.use_preallocation_buffers_default = ...
        BE2_default_options().use_preallocation_buffers;
    eq.pressure_diagnostic_only = true;
    eq.production_validated = false;
    eq.summary_path = write_equivalence_report(eq, raw);
end

function path = write_equivalence_report(eq, opts)
    export_dir = get_value(opts, 'export_dir', default_export_dir());
    out_dir = fullfile(export_dir, 'round46');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    path = fullfile(out_dir, 'cache_on_off_equivalence.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_compare_cache_on_off_equivalence:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 46 Cache On/Off Equivalence\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, 'The cache/preallocation prototype is default-off.\n\n');
    fields = {'Nx', 'Ny', 'num_steps', 'success', 'reason', 'q_l2', ...
        'v_l2', 'combined_qv_l2', 'p_zero_mean_l2', 'tolerance', ...
        'use_safe_cache_default', 'use_preallocation_buffers_default', ...
        'pressure_diagnostic_only', 'production_validated'};
    for k = 1:numel(fields)
        fprintf(fid, '- `%s`: %s\n', fields{k}, ...
            value_text(get_field(eq, fields{k}, [])));
    end
end

function value = l2diff(a, b)
    d = double(a) - double(b);
    value = sqrt(mean(d(:).^2));
end

function p = zero_mean(p)
    p = p - mean(p(:));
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
