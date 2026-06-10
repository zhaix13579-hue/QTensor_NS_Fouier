function profile = BE2_periodic_runtime_profile_summary(result_or_suite, opts)
%BE2_PERIODIC_RUNTIME_PROFILE_SUMMARY Summarize timing and solver diagnostics.
    if nargin < 1 || isempty(result_or_suite)
        result_or_suite = struct();
    end
    if nargin < 2 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end

    if isstruct(result_or_suite) && isfield(result_or_suite, 'history')
        profile = profile_from_history(result_or_suite);
    elseif isstruct(result_or_suite) && isfield(result_or_suite, 'cases')
        profile = profile_from_suite(result_or_suite);
    else
        profile = empty_profile();
    end
    profile.pressure_diagnostic_only = true;
end

function profile = profile_from_history(result)
    history = result.history;
    run_info = struct();
    if isfield(result, 'summary') && isfield(result.summary, 'run_info')
        run_info = result.summary.run_info;
    end
    runtimes = values_from_history(history, 'runtime');
    total_runtime = get_field(run_info, 'runtime_total', sum_finite(runtimes));
    if ~isfinite(total_runtime)
        total_runtime = sum_finite(runtimes);
    end
    steps = max(1, get_field(run_info, 'num_steps_completed', ...
        max_finite(values_from_history(history, 'step'))));

    profile = empty_profile();
    profile.total_runtime = total_runtime;
    profile.runtime_per_step = total_runtime / steps;
    profile.max_runtime_step = max_finite(runtimes);
    profile.mean_newton_iterations = mean_finite(values_from_history(history, ...
        'newton_iterations'));
    profile.max_newton_iterations = max_finite(values_from_history(history, ...
        'newton_iterations'));
    profile.mean_gmres_iterations = mean_finite(values_from_history(history, ...
        'gmres_iterations'));
    profile.max_gmres_iterations = max_finite(values_from_history(history, ...
        'gmres_iterations'));
    profile.mean_closure_iter = mean_finite(values_from_history(history, ...
        'closure_max_iter'));
    profile.max_closure_iter = get_field(run_info, 'max_closure_iter', ...
        max_finite(values_from_history(history, 'closure_max_iter')));
    profile.max_closure_grad_norm = get_field(run_info, ...
        'max_closure_grad_norm', max_finite(values_from_history(history, ...
        'closure_max_grad_norm')));
    profile.closure_failure_count = get_field(run_info, ...
        'closure_failure_count', sum_finite(values_from_history(history, ...
        'closure_failure_count')));
    profile.newton_failure_count = get_field(run_info, ...
        'newton_failure_count', 0);
end

function profile = profile_from_suite(suite)
    cases = suite.cases;
    profile = empty_profile();
    profile.total_runtime = get_field(suite, 'runtime_total', ...
        sum_finite(case_values(cases, 'runtime_total')));
    steps = sum_finite(case_values(cases, 'num_steps'));
    profile.runtime_per_step = profile.total_runtime / max(1, steps);
    case_runtimes = case_values(cases, 'runtime_total');
    case_steps = max(1, case_values(cases, 'num_steps'));
    profile.max_runtime_step = max_finite(case_runtimes ./ case_steps);
    profile.mean_newton_iterations = mean_finite(case_values(cases, ...
        'mean_newton_iterations'));
    profile.max_newton_iterations = max_finite(case_values(cases, ...
        'max_newton_iterations'));
    profile.mean_gmres_iterations = mean_finite(case_values(cases, ...
        'mean_gmres_iterations'));
    profile.max_gmres_iterations = max_finite(case_values(cases, ...
        'max_gmres_iterations'));
    profile.mean_closure_iter = mean_finite(case_values(cases, ...
        'max_closure_iter'));
    profile.max_closure_iter = max_finite(case_values(cases, ...
        'max_closure_iter'));
    profile.max_closure_grad_norm = max_finite(case_values(cases, ...
        'max_closure_grad_norm'));
    profile.closure_failure_count = sum_finite(case_values(cases, ...
        'closure_failure_count'));
    profile.newton_failure_count = sum_finite(case_values(cases, ...
        'newton_failure_count'));
end

function profile = empty_profile()
    profile = struct();
    profile.total_runtime = NaN;
    profile.runtime_per_step = NaN;
    profile.max_runtime_step = NaN;
    profile.mean_newton_iterations = NaN;
    profile.max_newton_iterations = NaN;
    profile.mean_gmres_iterations = NaN;
    profile.max_gmres_iterations = NaN;
    profile.mean_closure_iter = NaN;
    profile.max_closure_iter = NaN;
    profile.max_closure_grad_norm = NaN;
    profile.closure_failure_count = NaN;
    profile.newton_failure_count = NaN;
end

function values = values_from_history(history, name)
    if isempty(history) || ~isstruct(history) || ~isfield(history, name)
        values = [];
        return;
    end
    values = [history.(name)];
    values = values(isfinite(values));
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function value = sum_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = 0; else, value = sum(x); end
end

function value = mean_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = NaN; else, value = mean(x); end
end

function value = max_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = NaN; else, value = max(x); end
end

function values = case_values(cases, name)
    if isempty(cases) || ~isstruct(cases) || ~isfield(cases, name)
        values = NaN;
        return;
    end
    values = [cases.(name)];
end
