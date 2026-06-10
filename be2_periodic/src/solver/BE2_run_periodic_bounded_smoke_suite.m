function suite = BE2_run_periodic_bounded_smoke_suite(opts)
%BE2_RUN_PERIODIC_BOUNDED_SMOKE_SUITE Run bounded production-candidate cases.
    t_total = tic;
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    base_opts = BE2_make_periodic_solver_options(opts);
    cases = default_cases();
    case_reports = repmat(empty_case_report(), numel(cases), 1);

    for k = 1:numel(cases)
        case_opts = base_opts;
        case_opts.Nx = cases(k).Nx;
        case_opts.Ny = cases(k).Ny;
        case_opts.num_steps = cases(k).num_steps;
        case_opts.T = case_opts.num_steps * case_opts.dt;
        case_opts.initial_case = cases(k).initial_case;
        case_opts.save_lightweight = false;
        [result, run_info] = BE2_run_periodic_case(case_opts);
        check = BE2_check_periodic_solver_diagnostic_thresholds( ...
            result, run_info, case_opts);
        case_reports(k).name = cases(k).name;
        case_reports(k).Nx = cases(k).Nx;
        case_reports(k).Ny = cases(k).Ny;
        case_reports(k).num_steps = cases(k).num_steps;
        case_reports(k).initial_case = cases(k).initial_case;
        case_reports(k).success = run_info.success;
        case_reports(k).reason = string(run_info.reason);
        case_reports(k).threshold_pass = check.pass;
        case_reports(k).final_state_finite = final_state_finite(result);
        case_reports(k).max_div_after_projection = run_info.max_div_after_projection;
        case_reports(k).min_q_margin = run_info.min_q_margin;
        case_reports(k).max_closure_iter = run_info.max_closure_iter;
        case_reports(k).max_closure_grad_norm = run_info.max_closure_grad_norm;
        case_reports(k).closure_failure_count = run_info.closure_failure_count;
        case_reports(k).newton_failure_count = run_info.newton_failure_count;
        case_reports(k).runtime_total = run_info.runtime_total;
        case_reports(k).mean_newton_iterations = ...
            mean_history_field(result.history, 'newton_iterations');
        case_reports(k).max_newton_iterations = ...
            max_history_field(result.history, 'newton_iterations');
        case_reports(k).mean_gmres_iterations = ...
            mean_history_field(result.history, 'gmres_iterations');
        case_reports(k).max_gmres_iterations = ...
            max_history_field(result.history, 'gmres_iterations');
        case_reports(k).max_residual_reduction_ratio = ...
            run_info.max_residual_reduction_ratio;
        case_reports(k).fail_reasons = check.fail_reasons;
        case_reports(k).warnings = check.warnings;
    end

    suite = struct();
    suite.cases = case_reports;
    suite.success_flags = [case_reports.success];
    suite.reasons = string({case_reports.reason});
    suite.max_div_after_projection = max_finite([case_reports.max_div_after_projection]);
    suite.min_q_margin = min_finite([case_reports.min_q_margin]);
    suite.max_closure_iter = max_finite([case_reports.max_closure_iter]);
    suite.max_closure_grad_norm = max_finite([case_reports.max_closure_grad_norm]);
    suite.closure_failure_count = sum_finite([case_reports.closure_failure_count]);
    suite.newton_failure_count = sum_finite([case_reports.newton_failure_count]);
    suite.mean_newton_iterations = ...
        mean_finite([case_reports.mean_newton_iterations]);
    suite.max_newton_iterations = max_finite([case_reports.max_newton_iterations]);
    suite.mean_gmres_iterations = mean_finite([case_reports.mean_gmres_iterations]);
    suite.max_gmres_iterations = max_finite([case_reports.max_gmres_iterations]);
    suite.max_residual_reduction_ratio = ...
        max_finite([case_reports.max_residual_reduction_ratio]);
    suite.final_state_finite = [case_reports.final_state_finite];
    suite.runtime_total = toc(t_total);
    suite.conclusion = choose_conclusion(case_reports);
    suite.production_validated = false;
    suite.pressure_diagnostic_only = true;
    suite.report_path = write_suite_report(suite, base_opts);
end

function cases = default_cases()
    cases = struct();
    cases(1).name = "case_A_n4_near_isotropic";
    cases(1).Nx = 4;
    cases(1).Ny = 4;
    cases(1).num_steps = 4;
    cases(1).initial_case = "case_01_near_isotropic_smooth";
    cases(2).name = "case_B_n8_mixed";
    cases(2).Nx = 8;
    cases(2).Ny = 8;
    cases(2).num_steps = 4;
    cases(2).initial_case = "case_03_mixed_qv_smooth";
    cases(3).name = "case_C_n8_velocity_vortex";
    cases(3).Nx = 8;
    cases(3).Ny = 8;
    cases(3).num_steps = 4;
    cases(3).initial_case = "case_02_velocity_vortex_smooth";
end

function s = empty_case_report()
    s = struct('name', "", 'Nx', NaN, 'Ny', NaN, 'num_steps', NaN, ...
        'initial_case', "", 'success', false, 'reason', "", ...
        'threshold_pass', false, 'final_state_finite', false, ...
        'max_div_after_projection', NaN, 'min_q_margin', NaN, ...
        'max_closure_iter', NaN, 'max_closure_grad_norm', NaN, ...
        'closure_failure_count', NaN, 'newton_failure_count', NaN, ...
        'runtime_total', NaN, 'mean_newton_iterations', NaN, ...
        'max_newton_iterations', NaN, 'mean_gmres_iterations', NaN, ...
        'max_gmres_iterations', NaN, ...
        'max_residual_reduction_ratio', NaN, 'fail_reasons', {{}}, ...
        'warnings', {{}});
end

function conclusion = choose_conclusion(case_reports)
    all_reasons = {};
    for k = 1:numel(case_reports)
        all_reasons = [all_reasons; case_reports(k).fail_reasons(:)]; %#ok<AGROW>
    end
    if all([case_reports.success]) && all([case_reports.threshold_pass]) && ...
            all([case_reports.final_state_finite])
        conclusion = "bounded_periodic_smoke_passed";
    elseif any(strcmp(all_reasons, 'closure_failure_detected'))
        conclusion = "closure_failure_detected";
    elseif any(strcmp(all_reasons, 'newton_failure_detected'))
        conclusion = "newton_failure_detected";
    elseif any(strcmp(all_reasons, 'projection_threshold_exceeded'))
        conclusion = "projection_threshold_exceeded";
    elseif any(strcmp(all_reasons, 'q_margin_threshold_exceeded'))
        conclusion = "q_margin_threshold_exceeded";
    elseif ~all([case_reports.success]) || ~all([case_reports.threshold_pass])
        conclusion = "bounded_periodic_smoke_failed";
    else
        conclusion = "unresolved";
    end
end

function tf = final_state_finite(result)
    tf = isstruct(result) && isfield(result, 'final_state') && ...
        isfield(result.final_state, 'q_cur') && ...
        all(isfinite(result.final_state.q_cur(:))) && ...
        all(isfinite(result.final_state.v_cur(:))) && ...
        all(isfinite(result.final_state.p_cur(:)));
end

function value = max_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = NaN; else, value = max(x); end
end

function value = min_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = NaN; else, value = min(x); end
end

function value = sum_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = 0; else, value = sum(x); end
end

function value = mean_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = NaN; else, value = mean(x); end
end

function value = mean_history_field(history, name)
    values = history_values(history, name);
    if isempty(values), value = NaN; else, value = mean(values); end
end

function value = max_history_field(history, name)
    values = history_values(history, name);
    if isempty(values), value = NaN; else, value = max(values); end
end

function values = history_values(history, name)
    if isempty(history) || ~isstruct(history) || ~isfield(history, name)
        values = [];
        return;
    end
    values = [history.(name)];
    values = values(isfinite(values));
end

function path = write_suite_report(suite, opts)
    if exist(opts.export_dir, 'dir') ~= 7
        mkdir(opts.export_dir);
    end
    path = fullfile(opts.export_dir, 'periodic_solver_bounded_smoke_round38.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_run_periodic_bounded_smoke_suite:OpenFailed', ...
            'could not open %s for writing.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Bounded Smoke Round 38\n\n');
    fprintf(fid, 'Status: bounded production-candidate periodic BE2 solver workflow.\n\n');
    fprintf(fid, 'This is not a fully production-validated solver.\n\n');
    fprintf(fid, '- `conclusion`: %s\n', char(suite.conclusion));
    fprintf(fid, '- `max_div_after_projection`: %.16g\n', ...
        suite.max_div_after_projection);
    fprintf(fid, '- `min_q_margin`: %.16g\n', suite.min_q_margin);
    fprintf(fid, '- `max_closure_iter`: %.16g\n', suite.max_closure_iter);
    fprintf(fid, '- `max_closure_grad_norm`: %.16g\n', ...
        suite.max_closure_grad_norm);
    fprintf(fid, '- `closure_failure_count`: %.16g\n', ...
        suite.closure_failure_count);
    fprintf(fid, '- `newton_failure_count`: %.16g\n\n', ...
        suite.newton_failure_count);
    fprintf(fid, '| case | Nx | Ny | steps | initial_case | success | threshold_pass | min_q_margin | max_div_after_projection |\n');
    fprintf(fid, '| --- | --- | --- | --- | --- | --- | --- | --- | --- |\n');
    for k = 1:numel(suite.cases)
        c = suite.cases(k);
        fprintf(fid, '| %s | %d | %d | %d | %s | %d | %d | %.8g | %.8g |\n', ...
            char(c.name), c.Nx, c.Ny, c.num_steps, char(c.initial_case), ...
            c.success, c.threshold_pass, c.min_q_margin, ...
            c.max_div_after_projection);
    end
end
