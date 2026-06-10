function params = BE2_periodic_params_from_options(opts)
%BE2_PERIODIC_PARAMS_FROM_OPTIONS Build physical parameters from run options.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    params = struct('dt', get_value(opts, 'dt', 1.0e-3));
    names = {'rho_s', 'eta', 'c', 'zeta', 'I22', 'm0', ...
        'c02', 'c21', 'c22', 'c24'};
    for k = 1:numel(names)
        name = names{k};
        if isfield(opts, name) && ~isempty(opts.(name))
            params.(name) = opts.(name);
        end
    end
    params = BE2_default_params(params);
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
