function opts = BE2_enable_round49_performance_prototype(opts, varargin)
%BE2_ENABLE_ROUND49_PERFORMANCE_PROTOTYPE Enable opt-in Round 49 flags.
%   This only toggles allow-listed performance prototypes. It does not
%   change formulas, tolerances, startup, closure BFGS/LineSearch, or
%   pressure projection policy.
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
        selected = ["closure_parfor", "step_local_closure_cache", ...
            "step_local_derivative_cache", "newton_local_jvp_cache", ...
            "pointwise_tensor_block_jvp", "gmres_shape_buffers"];
    end

    opts.use_round49_performance_prototype = true;
    opts.round49_selected_flags = selected(:);
    for k = 1:numel(selected)
        switch selected(k)
            case "closure_parfor"
                opts.use_closure_parfor = true;
                if strlength(string(opts.closure_parallel_backend)) == 0
                    opts.closure_parallel_backend = "parfor";
                elseif string(opts.closure_parallel_backend) == "serial"
                    opts.closure_parallel_backend = "parfor";
                end
            case "step_local_closure_cache"
                opts.use_step_local_closure_cache = true;
            case "step_local_derivative_cache"
                opts.use_step_local_derivative_cache = true;
            case "newton_local_jvp_cache"
                opts.use_newton_local_jvp_cache = true;
            case "pointwise_tensor_block_jvp"
                opts.use_pointwise_tensor_block_jvp = true;
                opts.use_newton_local_jvp_cache = true;
            case "gmres_shape_buffers"
                opts.use_gmres_shape_buffers = true;
                opts.use_shape_only_buffers = true;
                opts.use_preallocation_buffers = true;
            otherwise
                error('BE2_enable_round49_performance_prototype:BadFlag', ...
                    'unknown Round 49 performance flag %s.', selected(k));
        end
    end

    opts.production_validated = false;
    opts.pressure_diagnostic_only = true;
    opts.uses_finite_difference_jvp = false;
    opts.uses_residual_differencing_matvec = false;
end
