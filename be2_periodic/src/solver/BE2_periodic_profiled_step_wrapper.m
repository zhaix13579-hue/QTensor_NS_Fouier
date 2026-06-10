function [state_new, step_info] = BE2_periodic_profiled_step_wrapper( ...
        state_old, ops, params, opts)
%BE2_PERIODIC_PROFILED_STEP_WRAPPER Time the verified second-order step.
%   This wrapper does not reimplement residual, JVP, closure, Newton, GMRES,
%   or projection logic.  It calls BE2_step_periodic_second_order directly.
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    timer = BE2_periodic_runtime_timer(opts);
    timer = BE2_periodic_runtime_timer(timer, 'start', 'step_total');
    timer = BE2_periodic_runtime_timer(timer, 'start', 'inner_solver_total');
    [state_new, step_info] = BE2_step_periodic_second_order( ...
        state_old, ops, params, opts);
    timer = BE2_periodic_runtime_timer(timer, 'stop', 'inner_solver_total');
    timer = BE2_periodic_runtime_timer(timer, 'stop', 'step_total');
    timer = BE2_periodic_runtime_timer(timer, 'finalize');

    timing = timer.elapsed;
    timing.step_total = max(timing.step_total, get_field(step_info, ...
        'runtime', NaN));
    timing.inner_solver_total = timing.step_total;
    step_info.timing = timing;
    step_info.timing_fraction = get_field(timer, 'fractions', struct());
    step_info.profiling_note = ...
        "outer wrapper timing only; fine closure/GMRES split not separated";
    step_info.profile_runtime = opts.profile_runtime;
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
