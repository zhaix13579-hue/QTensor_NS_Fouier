function DIplus_h = BE2_Iplus_radau_periodic_jvp(h, aux, ops, params, opts)
%BE2_IPLUS_RADAU_PERIODIC_JVP Analytic JVP of Radau I_plus in q_new.
%   DIplus_h = BE2_IPLUS_RADAU_PERIODIC_JVP(h, aux, ops, params, opts)
%   computes
%
%       D I_plus[h] = sum_r w_r * s_r * Dmu_plus(Q_r)[h],
%       Q_r = s_r*q_new + (1-s_r)*q_old.
%
%   aux must be the structure returned by BE2_Iplus_radau_periodic and must
%   contain Radau nodes, weights, and q_stages.  No finite-difference
%   approximation is used.
    if nargin < 4 || isempty(params)
        params = struct();
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);

    required = {'s', 'w', 'q_stages'};
    for k = 1:numel(required)
        if ~isfield(aux, required{k})
            error('BE2_Iplus_radau_periodic_jvp:InvalidAux', 'aux.%s is required.', required{k});
        end
    end

    s = aux.s(:);
    w = aux.w(:);
    if numel(s) ~= numel(w)
        error('BE2_Iplus_radau_periodic_jvp:InvalidAux', 'aux.s and aux.w must have the same length.');
    end

    dmu_fun = @BE2_Dmu_plus_jvp;
    if isfield(opts, 'Dmu_plus_jvp_handle') && ~isempty(opts.Dmu_plus_jvp_handle)
        if ~isa(opts.Dmu_plus_jvp_handle, 'function_handle')
            error('BE2_Iplus_radau_periodic_jvp:InvalidDmuHandle', 'opts.Dmu_plus_jvp_handle must be a function handle.');
        end
        dmu_fun = opts.Dmu_plus_jvp_handle;
    end

    DIplus_h = zeros(size(h));
    for r = 1:numel(s)
        q_stage = get_stage(aux.q_stages, r);
        Dmu_stage = dmu_fun(q_stage, h, ops, params, opts);
        DIplus_h = DIplus_h + w(r) .* s(r) .* Dmu_stage;
    end
end

function q_stage = get_stage(q_stages, r)
    if ndims(q_stages) == 4
        q_stage = q_stages(:, :, :, r);
    else
        q_stage = q_stages(:, r);
    end
end
