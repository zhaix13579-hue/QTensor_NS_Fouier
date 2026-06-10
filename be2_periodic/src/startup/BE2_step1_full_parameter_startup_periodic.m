function [state1, startup_info] = BE2_step1_full_parameter_startup_periodic(state0, ops, params, opts)
%BE2_STEP1_FULL_PARAMETER_STARTUP_PERIODIC Startup-only full-parameter step.
%   This wrapper runs the shared step-1 Newton path with the full-parameter
%   first-order startup residual and the first-order pressure projection.
    if nargin < 3 || isempty(params)
        params = struct();
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    opts.step1_startup_formula = 'full_parameter_first_order';
    [state1, startup_info] = BE2_step1_startup_periodic(state0, ops, params, opts);
    startup_info.source = 'full_parameter_first_order_startup';
    startup_info.policy = 'full_parameter_first_order_startup';
    startup_info.parameter_warning = '';
    if isfield(startup_info, 'q_margin') && ...
            isfield(startup_info.q_margin, 'min_distance_to_lower')
        startup_info.q_distance_to_lower = startup_info.q_margin.min_distance_to_lower;
    end
end
