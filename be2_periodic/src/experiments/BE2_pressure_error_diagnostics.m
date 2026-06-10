function perr = BE2_pressure_error_diagnostics(p_num, p_ref, ops, params, opts)
%BE2_PRESSURE_ERROR_DIAGNOSTICS Gauge-aware pressure error diagnostics.
    if nargin < 4 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    if ~isequal(size(p_num), [ops.Ny, ops.Nx]) || ~isequal(size(p_ref), [ops.Ny, ops.Nx])
        error('BE2_pressure_error_diagnostics:BadShape', ...
            'pressure fields must be Ny-by-Nx.');
    end

    mean_num = mean(p_num(:));
    mean_ref = mean(p_ref(:));
    raw = p_num - p_ref;
    zm = (p_num - mean_num) - (p_ref - mean_ref);
    [gx, gy] = BE2_periodic_gradient(zm, ops);
    grad_err = cat(3, gx, gy);
    warning_threshold = get_option(opts, 'pressure_error_warning_threshold', 1.0e3);

    perr = struct();
    perr.raw_l2 = rms_norm(raw);
    perr.zero_mean_l2 = rms_norm(zm);
    perr.gradient_l2 = rms_norm(grad_err);
    perr.raw_linf = max(abs(raw(:)));
    perr.zero_mean_linf = max(abs(zm(:)));
    perr.gradient_linf = max(abs(grad_err(:)));
    perr.mean_num = mean_num;
    perr.mean_ref = mean_ref;
    perr.gauge_shift = mean_num - mean_ref;
    perr.warning = perr.zero_mean_l2 > warning_threshold || ...
        perr.gradient_l2 > warning_threshold;
    perr.warnings = {};
    if perr.warning
        perr.warnings{1, 1} = 'large_pressure_error_diagnostic';
    end
end

function n = rms_norm(x)
    n = sqrt(mean(x(:).^2));
end

function value = get_option(opts, name, fallback)
    value = fallback;
    if isfield(opts, name) && ~isempty(opts.(name))
        value = opts.(name);
    end
end
