function audit = BE2_step_local_cache_hardening_audit(opts)
%BE2_STEP_LOCAL_CACHE_HARDENING_AUDIT Audit step-local cache safety.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    opts.Nx = get_value(opts, 'Nx', 4);
    opts.Ny = get_value(opts, 'Ny', opts.Nx);
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);

    cache = BE2_make_step_local_cache(state0, ops, params, opts);
    reused = BE2_update_step_local_cache(cache, state0, ops, params, opts);
    qbar_expected = BE2_compute_qbar(state0.q_cur, state0.q_prev, opts);

    state_q = perturb_state_q(state0);
    rebuilt_q = BE2_update_step_local_cache(cache, state_q, ops, params, opts);
    params_dt = params;
    params_dt.dt = params.dt .* 1.125;
    rebuilt_dt = BE2_update_step_local_cache(cache, state0, ops, params_dt, opts);
    params_eta = params;
    params_eta.eta = params.eta .* 1.125;
    rebuilt_param = BE2_update_step_local_cache(cache, state0, ops, ...
        params_eta, opts);
    [state_g, ops_g, params_g] = make_grid_variant(opts);
    rebuilt_grid = BE2_update_step_local_cache(cache, state_g, ops_g, ...
        params_g, opts);
    invalid = BE2_invalidate_step_local_cache(cache, "step_completed");

    U0 = BE2_initial_guess_second_order(state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, ops, params, opts);
    jcache0 = BE2_make_newton_local_jvp_cache(U0, cache, ops, params, opts);
    jcache1 = BE2_make_newton_local_jvp_cache(U0 + 1.0e-8, cache, ops, ...
        params, opts);

    audit = struct();
    audit.cache_valid_initial = cache.valid;
    audit.cache_reuse_same_dependency = reused.reused;
    audit.qbar_cached_error = max(abs(cache.qbar(:) - qbar_expected(:)));
    audit.qbar_cached_correct = audit.qbar_cached_error <= 10 * eps;
    audit.closure_blocks_cached = isfield(cache.closure, 'M') && ...
        isfield(cache.closure, 'M_inv') && isfield(cache.closure, 'm4P') && ...
        isfield(cache.closure, 'B') && isfield(cache.closure, 'Q4');
    audit.residual_context_cached = isfield(cache, 'ctx') && ...
        isfield(cache.ctx, 'qbar_raw') && isfield(cache.ctx, 'closure');
    audit.qbar_derivatives_cached = isfield(cache, 'qbar_derivatives') && ...
        isfield(cache.qbar_derivatives, 'dx') && ...
        isfield(cache.qbar_derivatives, 'dy');
    audit.old_state_derivatives_cached = isfield(cache, ...
        'old_state_derivatives') && ...
        isfield(cache.old_state_derivatives, 'q_cur_dx') && ...
        isfield(cache.old_state_derivatives, 'v_cur_dx');
    audit.dependency_hash_exists = strlength(cache.dependency_hash) > 0;
    audit.invalidate_on_qbar_change = ~rebuilt_q.reused && ...
        string(rebuilt_q.dependency_hash) ~= string(cache.dependency_hash);
    audit.invalidate_on_dt_change = ~rebuilt_dt.reused && ...
        string(rebuilt_dt.dependency_hash) ~= string(cache.dependency_hash);
    audit.invalidate_on_param_change = ~rebuilt_param.reused && ...
        string(rebuilt_param.dependency_hash) ~= string(cache.dependency_hash);
    audit.invalidate_on_grid_change = ~rebuilt_grid.reused && ...
        string(rebuilt_grid.dependency_hash) ~= string(cache.dependency_hash);
    audit.invalidate_on_step_change = ~invalid.valid;
    audit.no_line_search_stale_cache = ~isfield(cache, ...
        'cached_line_search_residual') && ~isfield(cache, ...
        'line_search_candidate');
    audit.no_newton_stale_cache = string(jcache0.dependency_hash) ~= ...
        string(jcache1.dependency_hash) && isempty(jcache0.cached_jvp_result);
    checks = [audit.cache_valid_initial, audit.cache_reuse_same_dependency, ...
        audit.qbar_cached_correct, audit.closure_blocks_cached, ...
        audit.residual_context_cached, audit.qbar_derivatives_cached, ...
        audit.old_state_derivatives_cached, audit.dependency_hash_exists, ...
        audit.invalidate_on_qbar_change, audit.invalidate_on_dt_change, ...
        audit.invalidate_on_param_change, audit.invalidate_on_grid_change, ...
        audit.invalidate_on_step_change, audit.no_line_search_stale_cache, ...
        audit.no_newton_stale_cache];
    audit.success = all(logical(checks));
    audit.reason = reason_from_checks(audit);
    audit.conclusion = conclusion_from_audit(audit);
    audit.pressure_diagnostic_only = true;
    audit.production_validated = false;
    audit.summary_path = write_report(audit, opts);
end

function state = perturb_state_q(state)
    state.q_cur(:, :, 1) = state.q_cur(:, :, 1) + 1.0e-8;
end

function [state, ops, params] = make_grid_variant(opts)
    opts2 = opts;
    opts2.Nx = opts.Nx + 2;
    opts2.Ny = opts.Ny + 2;
    ops = BE2_periodic_operators(opts2.Nx, opts2.Ny, opts2.Lx, opts2.Ly);
    params = BE2_periodic_params_from_options(opts2);
    state = BE2_make_periodic_initial_state(ops, params, opts2);
end

function reason = reason_from_checks(audit)
    if ~audit.dependency_hash_exists || ~audit.invalidate_on_qbar_change || ...
            ~audit.invalidate_on_dt_change || ...
            ~audit.invalidate_on_param_change || ...
            ~audit.invalidate_on_grid_change
        reason = "dependency_hash_incomplete";
    elseif ~audit.no_line_search_stale_cache || ~audit.no_newton_stale_cache
        reason = "stale_cache_risk_detected";
    elseif audit.success
        reason = "step_local_cache_hardened";
    else
        reason = "unresolved";
    end
end

function conclusion = conclusion_from_audit(audit)
    legal = ["step_local_cache_hardened", "stale_cache_risk_detected", ...
        "dependency_hash_incomplete", "unresolved"];
    conclusion = string(audit.reason);
    if ~any(conclusion == legal)
        conclusion = "unresolved";
    end
end

function path = write_report(audit, opts)
    out_dir = fullfile(get_value(opts, 'export_dir', default_export_dir()), ...
        'round50');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    path = fullfile(out_dir, 'step_local_cache_hardening_audit.md');
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 50 step-local cache 加固审计\n\n');
    fprintf(fid, '本审计只检查缓存依赖和失效机制，不改变数值公式。\n\n');
    fields = {'cache_valid_initial', 'cache_reuse_same_dependency', ...
        'qbar_cached_error', 'qbar_cached_correct', ...
        'closure_blocks_cached', 'residual_context_cached', ...
        'qbar_derivatives_cached', 'old_state_derivatives_cached', ...
        'dependency_hash_exists', 'invalidate_on_qbar_change', ...
        'invalidate_on_dt_change', 'invalidate_on_param_change', ...
        'invalidate_on_grid_change', 'invalidate_on_step_change', ...
        'no_line_search_stale_cache', 'no_newton_stale_cache', ...
        'success', 'reason', 'conclusion', 'pressure_diagnostic_only', ...
        'production_validated'};
    write_fields(fid, audit, fields);
end

function write_fields(fid, s, fields)
    for k = 1:numel(fields)
        fprintf(fid, '- `%s`: %s\n', fields{k}, ...
            value_text(get_value(s, fields{k}, [])));
    end
end

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_step_local_cache_hardening_audit:OpenFailed', ...
            'could not open %s.', path);
    end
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
