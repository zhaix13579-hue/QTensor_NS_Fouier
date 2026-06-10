function profile = BE2_make_selective_performance_profile(stats, pbench, opts)
%BE2_MAKE_SELECTIVE_PERFORMANCE_PROFILE Select Round 50 opt-in profile.
    if nargin < 1 || isempty(stats)
        stats = struct();
    end
    if nargin < 2 || isempty(pbench)
        pbench = struct();
    end
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    step_ok = get_value(stats, 'equivalence_pass_rate', 0) >= 1 && ...
        get_value(stats, 'speedup_mean', 0) >= 1.2;
    parfor_ok = isstruct(pbench) && isfield(pbench, 'recommendation') && ...
        string(pbench.recommendation) == "recommend_for_long_runs";

    profile = struct();
    if step_ok && parfor_ok
        profile.name = "step_local_cache_plus_closure_parfor";
        profile.flags = ["step_local_closure_cache", ...
            "step_local_derivative_cache", "closure_parfor"];
        profile.reason = "step_local_cache_stable_and_real_parfor_beneficial";
    elseif step_ok
        profile.name = "step_local_cache_only";
        profile.flags = ["step_local_closure_cache", ...
            "step_local_derivative_cache"];
        profile.reason = "step_local_cache_stable_speedup_closure_parfor_experimental";
    else
        profile.name = "experimental_all_flags";
        profile.flags = strings(0, 1);
        profile.reason = "no_selective_profile_recommended_keep_experimental";
    end
    profile.is_default = false;
    profile.is_opt_in = true;
    profile.recommends_all_safe_flags = false;
    profile.experimental_flags_not_recommended = ["newton_local_jvp_cache", ...
        "pointwise_tensor_block_jvp", "gmres_shape_buffers", ...
        "combined_safe_flags"];
    profile.production_validated = false;
    profile.pressure_diagnostic_only = true;
    profile.summary_path = write_report(profile, opts);
end

function path = write_report(profile, opts)
    out_dir = fullfile(get_value(opts, 'export_dir', default_export_dir()), ...
        'round50');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    path = fullfile(out_dir, 'selective_performance_profile.md');
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 50 选择性性能 profile\n\n');
    fprintf(fid, '本轮不推荐 `all_safe_flags_on`，只推荐通过等价性和 bounded benchmark 的 opt-in profile。\n\n');
    fprintf(fid, '- `profile.name`: %s\n', char(profile.name));
    fprintf(fid, '- `profile.flags`: %s\n', char(join_flags(profile.flags)));
    fprintf(fid, '- `profile.is_default`: %.16g\n', double(profile.is_default));
    fprintf(fid, '- `profile.is_opt_in`: %.16g\n', double(profile.is_opt_in));
    fprintf(fid, '- `profile.reason`: %s\n', char(profile.reason));
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n');
end

function text = join_flags(flags)
    flags = string(flags);
    flags = flags(strlength(flags) > 0);
    if isempty(flags)
        text = "none";
    else
        text = string(strjoin(cellstr(flags(:).'), '+'));
    end
end

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_make_selective_performance_profile:OpenFailed', ...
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
