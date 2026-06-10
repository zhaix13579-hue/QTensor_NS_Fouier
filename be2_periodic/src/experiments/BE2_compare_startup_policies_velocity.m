function cmp = BE2_compare_startup_policies_velocity(opts)
%BE2_COMPARE_STARTUP_POLICIES_VELOCITY Compare smoke startup choices.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    if ~isfield(opts, 'startup_policy_list')
        opts.startup_policy_list = {'constant_history', 'first_order_startup', ...
            'fft_first_order_startup'};
    end
    cmp = BE2_compare_startup_policies_convergence(opts);
    if numel(cmp.v_last_orders) >= 2
        cmp.v_order_difference = max(cmp.v_last_orders) - min(cmp.v_last_orders);
    else
        cmp.v_order_difference = NaN;
    end
end
