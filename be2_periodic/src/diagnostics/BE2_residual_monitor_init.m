function mon = BE2_residual_monitor_init(opts)
%BE2_RESIDUAL_MONITOR_INIT Initialize a solver-independent residual monitor.
%   The monitor records residual and diagnostic scalars only.  It does not
%   modify residuals, states, or solver updates.
    if nargin < 1 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end

    mon = struct();
    mon.iterations = [];
    mon.residual_norms = [];
    mon.relative_residuals = [];
    mon.RQ_norms = [];
    mon.Rv_norms = [];
    mon.alpha_history = [];
    mon.projection_count_history = [];
    mon.max_projection_correction_history = [];
    mon.q_min_lambda_history = [];
    mon.q_max_lambda_history = [];
    mon.q_min_distance_to_lower_history = [];
    mon.q_min_distance_to_upper_history = [];
    mon.q_num_violations_history = [];
    mon.div_before_projection_history = [];
    mon.div_after_projection_history = [];
    mon.nonfinite_residual_history = [];
    mon.reason = '';
    mon.converged = false;
end
