function DIplus = BE2_jvp_Iplus_periodic(q_new, q_cur, dq_new, ops, params, opts)
%BE2_JVP_IPLUS_PERIODIC Analytic frozen-old-state JVP of Iplus in q_new.
%   DIplus = D Iplus(q_new,q_cur)[dq_new].  This wrapper builds the Radau
%   stage auxiliary data and delegates to the analytic Round 02 Radau JVP.
    if nargin < 5 || isempty(params)
        params = struct();
    end
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_q(q_new, ops, 'q_new');
    validate_q(q_cur, ops, 'q_cur');
    validate_q(dq_new, ops, 'dq_new');

    [~, aux] = BE2_Iplus_radau_periodic(q_new, q_cur, ops, params, opts);
    DIplus = BE2_Iplus_radau_periodic_jvp(dq_new, aux, ops, params, opts);
end

function validate_q(q, ops, name)
    if ndims(q) ~= 3 || ~isequal(size(q), [ops.Ny, ops.Nx, 5])
        error('BE2_jvp_Iplus_periodic:InvalidQ', '%s must be Ny-by-Nx-by-5.', name);
    end
end
