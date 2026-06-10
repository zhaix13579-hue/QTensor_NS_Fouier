function [history, startup_info] = BE2_make_history_from_full_parameter_startup(state0, ops, params, opts)
%BE2_MAKE_HISTORY_FROM_FULL_PARAMETER_STARTUP Build step-1 history from startup.
%   Thin startup-only adapter; not a trajectory runner or second-order stepper.
    if nargin < 3 || isempty(params)
        params = struct();
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    [history, startup_info] = BE2_step1_full_parameter_startup_periodic( ...
        state0, ops, params, opts);
end
