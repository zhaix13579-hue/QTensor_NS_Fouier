function cmp = BE2_compare_vtilde_vprojected_errors(run_coarse, run_ref, ops, params, opts)
%BE2_COMPARE_VTILDE_VPROJECTED_ERRORS Diagnostics for projection effect.
    if nargin < 4 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    states = extract_states(run_coarse);
    ref = extract_single_state(run_ref);
    n = numel(states);

    cmp = struct();
    cmp.vtilde_l2 = NaN(1, n);
    cmp.vprojected_l2 = NaN(1, n);
    cmp.projection_correction_l2 = NaN(1, n);
    cmp.projection_correction_norm = NaN(1, n);
    cmp.div_vtilde_l2 = NaN(1, n);
    cmp.div_vprojected_l2 = NaN(1, n);
    cmp.div_vtilde_linf = NaN(1, n);
    cmp.div_vprojected_linf = NaN(1, n);

    ref_correction = ref.v_cur - ref.v_tilde_new;
    for k = 1:n
        st = states{k};
        validate_state(st, ops);
        cmp.vtilde_l2(k) = rms_norm(st.v_tilde_new - ref.v_tilde_new);
        cmp.vprojected_l2(k) = rms_norm(st.v_cur - ref.v_cur);
        correction = st.v_cur - st.v_tilde_new;
        cmp.projection_correction_l2(k) = rms_norm(correction - ref_correction);
        cmp.projection_correction_norm(k) = rms_norm(correction);
        div_tilde = BE2_periodic_divergence(st.v_tilde_new, ops);
        div_proj = BE2_periodic_divergence(st.v_cur, ops);
        cmp.div_vtilde_l2(k) = rms_norm(div_tilde);
        cmp.div_vprojected_l2(k) = rms_norm(div_proj);
        cmp.div_vtilde_linf(k) = max(abs(div_tilde(:)));
        cmp.div_vprojected_linf(k) = max(abs(div_proj(:)));
    end

    dt_list = get_dt_list(opts, n);
    cmp.vtilde_order = estimate_order(cmp.vtilde_l2, dt_list);
    cmp.vprojected_order = estimate_order(cmp.vprojected_l2, dt_list);
    cmp.projection_correction_order = estimate_order(cmp.projection_correction_l2, dt_list);
    cmp.projection_reduces_divergence = all(cmp.div_vprojected_l2 <= ...
        cmp.div_vtilde_l2 + 1.0e-14);
end

function states = extract_states(input)
    if iscell(input)
        states = cell(size(input));
        for k = 1:numel(input)
            states{k} = extract_single_state(input{k});
        end
    elseif isstruct(input) && isfield(input, 'final_states')
        states = extract_states(input.final_states);
    else
        states = {extract_single_state(input)};
    end
end

function state = extract_single_state(input)
    if isstruct(input) && isfield(input, 'final_state')
        state = input.final_state;
    else
        state = input;
    end
end

function validate_state(s, ops)
    if ~isfield(s, 'v_tilde_new') || ~isfield(s, 'v_cur') || ...
            ~isequal(size(s.v_tilde_new), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(s.v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_compare_vtilde_vprojected_errors:BadState', ...
            'states must contain v_tilde_new and v_cur with velocity shape.');
    end
end

function dt_list = get_dt_list(opts, n)
    dt_list = [];
    if isfield(opts, 'dt_list') && ~isempty(opts.dt_list)
        dt_list = opts.dt_list(:).';
    elseif isfield(opts, 'convergence_dt_list') && ~isempty(opts.convergence_dt_list)
        dt_list = opts.convergence_dt_list(:).';
    end
    if numel(dt_list) < n
        dt_list = NaN(1, n);
    else
        dt_list = dt_list(1:n);
    end
end

function order = estimate_order(values, dt_list)
    if numel(values) < 2 || numel(dt_list) < numel(values) || any(~isfinite(dt_list))
        order = NaN;
        return;
    end
    s = struct('value', values);
    orders = BE2_estimate_temporal_order(s, dt_list);
    order = orders.value;
end

function n = rms_norm(x)
    n = sqrt(mean(x(:).^2));
end
