function [Iplus, aux] = BE2_Iplus_radau_periodic(q_new, q_old, ops, params, opts)
%BE2_IPLUS_RADAU_PERIODIC Radau average of mu_plus along a q segment.
%   [Iplus, aux] = BE2_IPLUS_RADAU_PERIODIC(q_new, q_old, ops, params, opts)
%   computes
%
%       I_plus(q_new,q_old) = int_0^1 mu_plus(s*q_new+(1-s)*q_old) ds
%
%   using the right Gauss-Radau rule returned by BE2_radau01_rule.  The
%   default opts.radau_nq is 5 and the node set includes s=1.
%
%   q_new and q_old must have identical shape: either Ny-by-Nx-by-5 fields
%   or interleaved packed vectors q(1:5:end)=q1(:), ..., q(5:5:end)=q5(:).
%   Iplus has the same shape as q_new.
    if nargin < 4 || isempty(params)
        params = struct();
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);

    if ~isequal(size(q_new), size(q_old))
        error('BE2_Iplus_radau_periodic:SizeMismatch', 'q_new and q_old must have identical size.');
    end

    [s, w] = BE2_radau01_rule(opts.radau_nq);
    s = s(:);
    w = w(:);

    mu_fun = @BE2_mu_plus;
    if isfield(opts, 'mu_plus_handle') && ~isempty(opts.mu_plus_handle)
        if ~isa(opts.mu_plus_handle, 'function_handle')
            error('BE2_Iplus_radau_periodic:InvalidMuHandle', 'opts.mu_plus_handle must be a function handle.');
        end
        mu_fun = opts.mu_plus_handle;
    end

    nq = numel(s);
    Iplus = zeros(size(q_new));
    [q_stages, mu_stages] = allocate_stage_storage(q_new, nq);

    for r = 1:nq
        q_stage = s(r) .* q_new + (1 - s(r)) .* q_old;
        mu_stage = mu_fun(q_stage, ops, params, opts);
        Iplus = Iplus + w(r) .* mu_stage;
        q_stages = store_stage(q_stages, q_stage, r);
        mu_stages = store_stage(mu_stages, mu_stage, r);
    end

    aux = struct();
    aux.s = s;
    aux.w = w;
    aux.radau_nq = nq;
    aux.q_stages = q_stages;
    aux.mu_stages = mu_stages;
    aux.stage_shape = stage_shape_name(q_new);
    aux.formula = 'sum_r w_r * mu_plus(s_r*q_new+(1-s_r)*q_old)';
end

function [q_stages, mu_stages] = allocate_stage_storage(q, nq)
    if ndims(q) == 3
        q_stages = zeros([size(q), nq]);
        mu_stages = zeros([size(q), nq]);
    else
        q_stages = zeros(numel(q), nq);
        mu_stages = zeros(numel(q), nq);
    end
end

function stages = store_stage(stages, value, r)
    if ndims(value) == 3
        stages(:, :, :, r) = value;
    else
        stages(:, r) = value(:);
    end
end

function name = stage_shape_name(q)
    if ndims(q) == 3
        name = 'Ny-by-Nx-by-5-by-nq';
    else
        name = '5*Nx*Ny-by-nq packed columns';
    end
end
