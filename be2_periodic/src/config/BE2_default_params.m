function params = BE2_default_params(params)
%BE2_DEFAULT_PARAMS Default physical parameters used by BE2 periodic tools.
    if nargin < 1 || isempty(params)
        params = struct();
    end

    params = set_default(params, 'rho_s', 1.0);
    params = set_default(params, 'eta', 1.0);
    params = set_default(params, 'c', 1.0);
    params = set_default(params, 'zeta', 1.0);
    params = set_default(params, 'I22', 1.0);
    params = set_default(params, 'm0', 1.0);
    params = set_default(params, 'dt', 1.0e-3);

    params = set_default(params, 'c02', 20.0);
    params = set_default(params, 'c21', 0.16);
    params = set_default(params, 'c22', 0.20);
    params = set_default(params, 'c24', 0.05);
end

function s = set_default(s, name, value)
    if ~isfield(s, name) || isempty(s.(name))
        s.(name) = value;
    end
end
