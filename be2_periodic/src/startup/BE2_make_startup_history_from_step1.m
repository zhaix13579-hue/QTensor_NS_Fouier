function [history, startup_info] = BE2_make_startup_history_from_step1(state0, ops, params, opts)
%BE2_MAKE_STARTUP_HISTORY_FROM_STEP1 Build BE2 second-order history by step 1.
%   This helper is a thin startup adapter around BE2_step1_startup_periodic.
%   Its output has q_prev/q_cur/v_prev/v_cur/p_cur fields ready for the
%   second-order smoke stepper.
    if nargin < 3 || isempty(params)
        params = struct();
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    [history, startup_info] = BE2_step1_startup_periodic(state0, ops, params, opts);
    history.startup_source = 'fft_first_order_startup';
end
