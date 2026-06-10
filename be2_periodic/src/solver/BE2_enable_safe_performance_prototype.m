function opts = BE2_enable_safe_performance_prototype(opts, varargin)
%BE2_ENABLE_SAFE_PERFORMANCE_PROTOTYPE Enable default-off safe prototype flags.
%   This helper only toggles the Round 47 allow-list.  It does not change
%   tolerances, solver formulas, startup, closure, or projection policy.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    if isscalar(varargin) && (isstring(varargin{1}) || iscellstr(varargin{1}))
        selected = string(varargin{1});
    else
        selected = string(varargin);
    end
    if isempty(selected)
        selected = ["constant_spectral_cache", "shape_only_buffers", ...
            "batch_export", "diagnostic_sampling", "jvp_component_terms"];
    end

    opts.use_safe_performance_prototype = true;
    opts.safe_performance_selected_flags = selected;
    for k = 1:numel(selected)
        switch selected(k)
            case "constant_spectral_cache"
                opts.use_constant_spectral_cache = true;
                opts.use_safe_cache = true;
            case "shape_only_buffers"
                opts.use_shape_only_buffers = true;
                opts.use_preallocation_buffers = true;
            case "batch_export"
                opts.use_batch_export = true;
            case "diagnostic_sampling"
                opts.diagnostic_sampling_stride = max(1, ...
                    round(double(opts.diagnostic_sampling_stride)));
            case "jvp_component_terms"
                opts.profile_jvp_component_terms = true;
            otherwise
                error('BE2_enable_safe_performance_prototype:BadFlag', ...
                    'unknown safe prototype flag %s.', selected(k));
        end
    end

    opts.production_validated = false;
    opts.pressure_diagnostic_only = true;
    opts.uses_finite_difference_jvp = false;
    opts.uses_residual_differencing_matvec = false;
end
