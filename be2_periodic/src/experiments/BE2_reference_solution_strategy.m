function strategy = BE2_reference_solution_strategy(dt_list, T, opts)
%BE2_REFERENCE_SOLUTION_STRATEGY Build short smoke reference time-step plan.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    dt_list = dt_list(:).';
    if isempty(dt_list) || any(~isfinite(dt_list)) || any(dt_list <= 0)
        error('BE2_reference_solution_strategy:BadDtList', ...
            'dt_list must contain positive finite values.');
    end
    if ~isfinite(T) || T <= 0
        error('BE2_reference_solution_strategy:BadT', 'T must be positive.');
    end

    dt_ref = get_option(opts, 'convergence_dt_ref', min(dt_list) / 2);
    all_dt = [dt_list, dt_ref];
    step_counts = zeros(size(all_dt));
    for k = 1:numel(all_dt)
        step_counts(k) = integer_steps(T, all_dt(k));
    end

    reference_is_extra_fine = dt_ref < min(dt_list);
    strategy = struct();
    strategy.dt_list = dt_list;
    strategy.T = T;
    strategy.dt_ref = dt_ref;
    strategy.all_dt = all_dt;
    strategy.step_counts = step_counts;
    strategy.comparison_step_counts = step_counts(1:numel(dt_list));
    strategy.reference_step_count = step_counts(end);
    strategy.reference_is_extra_fine = reference_is_extra_fine;
    if reference_is_extra_fine
        strategy.reference_quality = 'stronger_smoke_reference';
    else
        strategy.reference_quality = 'weak';
    end
    strategy.is_informative = true;
    strategy.warnings = {};
end

function steps = integer_steps(T, dt)
    steps = round(T / dt);
    if steps < 1 || abs(steps * dt - T) > 1.0e-12 * max(1, T)
        error('BE2_reference_solution_strategy:DtDoesNotDivideT', ...
            'each comparison and reference dt must divide T.');
    end
end

function value = get_option(opts, name, fallback)
    value = fallback;
    if isstruct(opts) && isfield(opts, name) && ~isempty(opts.(name))
        value = opts.(name);
    end
end
