function [state1, startup_info] = BE2_make_first_order_startup_state(state0, ops, params, opts)
%BE2_MAKE_FIRST_ORDER_STARTUP_STATE Build BE2 history using smoke startup.
    if nargin < 3 || isempty(params)
        params = struct();
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    [state1, startup_info] = BE2_step1_startup_newton_smoke(state0, ops, params, opts);
end
