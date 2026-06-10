function [state_start, startup_info] = BE2_apply_startup_policy(state0, ops, params, opts)
%BE2_APPLY_STARTUP_POLICY Apply experiment-layer startup policy.
%   Supported policies:
%     fft_first_order_startup  - Round 28 FFT periodic first-order startup
%     full_parameter_first_order_startup - startup with full BE2 coefficients
%     legacy_smoke_startup     - old smoke first-step helper
%     first_order_startup      - legacy alias kept for compatibility
%     constant_history         - no startup step; use q^0/v^0 as history
    if nargin < 3 || isempty(params)
        params = struct();
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    policy = char(get_option(opts, 'startup_policy', 'fft_first_order_startup'));

    switch policy
        case 'fft_first_order_startup'
            [state_start, startup_info] = BE2_step1_startup_periodic(state0, ops, params, opts);
            startup_info.policy = policy;
            startup_info.source = 'fft_first_order_startup';
            startup_info.startup_dt_consumed = params.dt;
            startup_info.success = is_success(startup_info);
            audit = BE2_startup_parameter_compatibility_audit(params, opts);
            startup_info.parameter_compatibility_audit = audit;
            startup_info.parameter_warning = audit.warning;

        case 'full_parameter_first_order_startup'
            [state_start, startup_info] = BE2_step1_full_parameter_startup_periodic( ...
                state0, ops, params, opts);
            startup_info.policy = 'full_parameter_first_order_startup';
            startup_info.source = 'full_parameter_first_order_startup';
            startup_info.startup_dt_consumed = params.dt;
            startup_info.success = is_success(startup_info);
            startup_info.parameter_compatibility_audit = full_parameter_audit(params);
            startup_info.parameter_warning = '';

        case {'legacy_smoke_startup', 'first_order_startup'}
            [state_start, startup_info] = BE2_make_first_order_startup_state(state0, ops, params, opts);
            startup_info.policy = policy;
            startup_info.source = char(startup_info_source(policy));
            startup_info.startup_dt_consumed = params.dt;
            startup_info.used_first_order_projection = false;
            startup_info.used_analytic_jvp = get_nested_logical(startup_info, ...
                {'step_info', 'used_analytic_jvp'}, true);
            startup_info.parameter_warning = '';
            startup_info.success = is_success(startup_info);

        case 'constant_history'
            [state_start, startup_info] = constant_history_start(state0, ops, opts);

        otherwise
            error('BE2_apply_startup_policy:UnknownPolicy', ...
                'unknown startup_policy "%s".', policy);
    end
    state_start.startup_policy = policy;
end

function audit = full_parameter_audit(params)
    audit = struct();
    audit.source = 'full_parameter_first_order_startup_parameter_audit';
    audit.values = struct('c', params.c, 'zeta', params.zeta, ...
        'I22', params.I22, 'm0', params.m0);
    audit.is_reference_compatible = true;
    audit.warning = '';
    audit.warning_fields = {};
    audit.note = 'full-parameter startup uses explicit full BE2 coefficients';
end

function [state_start, info] = constant_history_start(state0, ops, opts)
    q0 = state0.q_cur;
    v0 = state0.v_cur;
    p0 = state0.p_cur;
    margin = BE2_q_margin_diagnostics(q0, opts);
    div0 = BE2_periodic_divergence(v0, ops);
    state_start = struct();
    state_start.q_prev = q0;
    state_start.q_cur = q0;
    state_start.v_prev = v0;
    state_start.v_cur = v0;
    state_start.p_cur = p0;
    state_start.t_cur = get_field(state0, 't_cur', 0.0);
    state_start.step = get_field(state0, 'step', 0);

    info = struct();
    info.policy = 'constant_history';
    info.source = 'constant_history';
    info.success = margin.is_admissible && all(isfinite(div0(:)));
    info.reason = 'constant_history_no_startup_step';
    info.startup_dt_consumed = 0.0;
    info.initial_residual_norm = 0.0;
    info.final_residual_norm = 0.0;
    info.relative_residual = 0.0;
    info.residual_reduction_ratio = 0.0;
    info.q_admissible = margin.is_admissible;
    info.q_margin = margin;
    info.div_before_projection = norm(div0(:), 2);
    info.div_after_projection = norm(div0(:), 2);
    info.pressure_mean = mean(p0(:));
    info.used_first_order_projection = false;
    info.used_analytic_jvp = false;
    info.parameter_warning = '';
end

function tf = is_success(info)
    if isfield(info, 'success') && ~isempty(info.success)
        tf = logical(info.success);
    elseif isfield(info, 'converged') && ~isempty(info.converged)
        tf = logical(info.converged);
    else
        tf = isfield(info, 'q_admissible') && info.q_admissible && ...
            isfield(info, 'final_residual_norm') && isfinite(info.final_residual_norm);
    end
end

function source = startup_info_source(policy)
    if strcmp(policy, 'legacy_smoke_startup')
        source = "legacy_smoke_startup";
    else
        source = "first_order_startup";
    end
end

function value = get_nested_logical(s, names, fallback)
    value = fallback;
    cur = s;
    for k = 1:numel(names)
        if ~isstruct(cur) || ~isfield(cur, names{k})
            return;
        end
        cur = cur.(names{k});
    end
    if islogical(cur) || isnumeric(cur)
        value = logical(cur);
    end
end

function value = get_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end
