function [alpha, info] = BE2_closure_line_search_wolfe(phi, dif, mark, opts)
%BE2_CLOSURE_LINE_SEARCH_WOLFE MATLAB LineSearch.m compatible Wolfe search.
%   Keeps the reference Wolfe conditions and three-/two-point cubic
%   interpolation cases.  Extra checks only reject non-finite or inadmissible
%   candidates and fall back to bracket midpoints when interpolation breaks.
    if nargin < 4 || isempty(opts)
        opts = BE2_closure_bfgs_options(struct());
    elseif ~isfield(opts, 'wolfe_rho')
        opts = BE2_closure_bfgs_options(opts);
    end

    rho = opts.wolfe_rho;
    sigma = opts.wolfe_sigma;
    a0 = 0;
    a2 = opts.initial_alpha_upper;

    info = init_info();
    if ~is_admissible(mark, a0)
        alpha = 0;
        info.failure = true;
        info.reason = 'initial_alpha_not_admissible';
        return;
    end

    while ~is_admissible(mark, a2)
        info.domain_halving_count = info.domain_halving_count + 1;
        if a2 < opts.min_domain_alpha
            alpha = 0;
            info.failure = true;
            info.reason = 'no_positive_admissible_initial_bracket';
            return;
        end
        a2 = a2 / 2;
    end

    a1 = (a0 + a2) / 2;
    alpha = a1;

    [phi0, ok0] = safe_phi(phi, a0);
    [phi1, ok1] = safe_phi(phi, a1);
    [phi2, ok2] = safe_phi(phi, a2);
    [dif0, dok0] = safe_dif(dif, a0);
    [dif1, dok1] = safe_dif(dif, a1);
    [dif2, dok2] = safe_dif(dif, a2);
    info.phi0 = phi0;
    info.dif0 = dif0;

    if ~(ok0 && ok1 && ok2 && dok0 && dok1 && dok2)
        alpha = 0;
        info.failure = true;
        info.reason = 'nonfinite_initial_line_search_value';
        return;
    end
    if dif0 >= 0
        alpha = 0;
        info.failure = true;
        info.reason = 'initial_direction_not_descent';
        return;
    end

    if wolfe_ok(a1, rho, sigma, phi1, phi0, dif1, dif0, mark, a0)
        alpha = a1;
        info.reason = 'initial_midpoint_satisfies_wolfe';
        info.wolfe_satisfied = true;
        return;
    end

    Flag = choose_case(a0, a1, a2, phi0, phi1, phi2, dif0, dif2);
    if Flag == -1
        Flag = 1;
        info.protective_fallback_count = info.protective_fallback_count + 1;
    end

    num = 0;
    while num < opts.line_search_max_iter
        [difa_current, dok_current] = safe_dif(dif, alpha);
        if dok_current && abs(difa_current) <= opts.line_search_derivative_tol
            break;
        end

        switch Flag
            case 0
                break;
            case 1
                [alpha_candidate, interp_ok] = interp_three_points(a0, a1, a2, ...
                    phi0, phi1, phi2, dif0, dif1, 0);
                info.three_point_cubic_count = info.three_point_cubic_count + 1;
                if ~interp_ok || abs(alpha_candidate - a1) < opts.interpolation_stall_tol
                    [alpha_candidate, interp_ok] = interp_three_points(a0, a1, a2, ...
                        phi0, phi1, phi2, dif0, dif1, 1);
                    info.three_point_cubic_count = info.three_point_cubic_count + 1;
                end
                alpha_candidate = protect_candidate(alpha_candidate, a0, a2, mark);
                if ~interp_ok
                    info.protective_fallback_count = info.protective_fallback_count + 1;
                end
                [phia, difa, eval_ok] = evaluate_line(phi, dif, mark, alpha_candidate);
                if ~eval_ok
                    alpha_candidate = midpoint_admissible(a0, a2, mark);
                    [phia, difa, eval_ok] = evaluate_line(phi, dif, mark, alpha_candidate);
                    info.protective_fallback_count = info.protective_fallback_count + 1;
                end
                if ~eval_ok
                    alpha = 0;
                    info.failure = true;
                    info.reason = 'case1_no_finite_admissible_candidate';
                    return;
                end
                alpha = alpha_candidate;
                if wolfe_ok(alpha, rho, sigma, phia, phi0, difa, dif0, mark, a0)
                    Flag = 0;
                elseif alpha < a1
                    if phia > phi1
                        a0 = alpha; phi0 = phia; dif0 = difa;
                    else
                        a2 = a1; phi2 = phi1; dif2 = dif1;
                        a1 = alpha; phi1 = phia; dif1 = difa;
                    end
                else
                    if phia > phi1
                        a2 = alpha; phi2 = phia; dif2 = difa;
                    else
                        a0 = a1; phi0 = phi1; dif0 = dif1;
                        a1 = alpha; phi1 = phia; dif1 = difa;
                    end
                end

            case {2, 3}
                [alpha_candidate, interp_ok] = interp_two_points(a0, a2, ...
                    phi0, phi2, dif0, dif2);
                info.two_point_cubic_count = info.two_point_cubic_count + 1;
                alpha_candidate = protect_candidate(alpha_candidate, a0, a2, mark);
                if ~interp_ok
                    info.protective_fallback_count = info.protective_fallback_count + 1;
                end
                [phi1, dif1, eval_ok] = evaluate_line(phi, dif, mark, alpha_candidate);
                if ~eval_ok
                    alpha_candidate = midpoint_admissible(a0, a2, mark);
                    [phi1, dif1, eval_ok] = evaluate_line(phi, dif, mark, alpha_candidate);
                    info.protective_fallback_count = info.protective_fallback_count + 1;
                end
                if ~eval_ok
                    alpha = 0;
                    info.failure = true;
                    info.reason = 'case23_no_finite_admissible_candidate';
                    return;
                end
                a1 = alpha_candidate;
                alpha = a1;
                if wolfe_ok(a1, rho, sigma, phi1, phi0, dif1, dif0, mark, a0)
                    Flag = 0;
                elseif phi1 < phi0 && phi1 < phi2
                    Flag = 1;
                elseif Flag == 3 && dif1 > 0
                    a2 = a1; phi2 = phi1; dif2 = dif1;
                    Flag = 3;
                elseif Flag == 3
                    a0 = a1; phi0 = phi1; dif0 = dif1;
                    Flag = 2;
                else
                    Flag = 2;
                end

            case 4
                a1 = a2; phi1 = phi2; dif1 = dif2;
                a2 = a2 * 2;
                while ~is_admissible(mark, a2)
                    a2 = (a1 + a2) / 2;
                    info.domain_halving_count = info.domain_halving_count + 1;
                    if abs(a2 - a1) < opts.min_domain_alpha
                        alpha = a1;
                        break;
                    end
                end
                [phi2, dif2, eval_ok] = evaluate_line(phi, dif, mark, a2);
                if ~eval_ok
                    alpha = 0;
                    info.failure = true;
                    info.reason = 'case4_no_finite_admissible_candidate';
                    return;
                end
                alpha = a2;
                if wolfe_ok(a2, rho, sigma, phi2, phi0, dif2, dif0, mark, a0)
                    Flag = 0;
                elseif phi1 < phi2 && phi1 < phi0
                    Flag = 1;
                elseif dif2 > 0
                    Flag = 2;
                else
                    Flag = 4;
                end
        end

        num = num + 1;
        info.iterations = num;
        if Flag == 0
            info.wolfe_satisfied = true;
            info.reason = 'wolfe_satisfied';
            return;
        end
    end

    if wolfe_ok(alpha, rho, sigma, phi(alpha), phi0, dif(alpha), dif0, mark, a0)
        info.wolfe_satisfied = true;
        info.reason = 'wolfe_satisfied_at_exit';
    else
        [~, ~, eval_ok] = evaluate_line(phi, dif, mark, alpha);
        if eval_ok && alpha > 0
            info.final_alpha = alpha;
            info.reason = 'line_search_iteration_limit_reference_return';
            return;
        end
        alpha = 0;
        info.failure = true;
        info.reason = 'line_search_iteration_limit';
    end
end

function info = init_info()
    info = struct();
    info.iterations = 0;
    info.domain_halving_count = 0;
    info.three_point_cubic_count = 0;
    info.two_point_cubic_count = 0;
    info.protective_fallback_count = 0;
    info.wolfe_satisfied = false;
    info.failure = false;
    info.reason = 'not_started';
    info.phi0 = NaN;
    info.dif0 = NaN;
    info.final_alpha = NaN;
end

function Flag = choose_case(a0, a1, a2, phi0, phi1, phi2, dif0, dif2)
    if a0 < a1 && a1 < a2 && phi0 > phi1 && phi2 > phi1
        Flag = 1;
    elseif a0 < a2 && phi0 < phi2 && dif0 < 0
        Flag = 2;
    elseif a0 < a2 && phi0 > phi2 && dif0 < 0 && dif2 > 0
        Flag = 3;
    elseif a0 < a2 && phi0 > phi2 && dif0 < 0 && dif2 < 0
        Flag = 4;
    else
        Flag = -1;
    end
end

function ok = wolfe_ok(a, rho, sigma, phia, phi0, difa, dif0, mark, a0)
    ok = isfinite(phia) && isfinite(phi0) && isfinite(difa) && isfinite(dif0) && ...
        is_admissible(mark, a) && phia - phi0 <= rho * (a - a0) * dif0 && ...
        difa >= sigma * dif0;
end

function [phia, difa, ok] = evaluate_line(phi, dif, mark, a)
    ok = isfinite(a) && a > 0 && is_admissible(mark, a);
    if ~ok
        phia = Inf;
        difa = Inf;
        return;
    end
    [phia, pok] = safe_phi(phi, a);
    [difa, dok] = safe_dif(dif, a);
    ok = pok && dok;
end

function [value, ok] = safe_phi(phi, a)
    try
        value = phi(a);
        value = double(value);
        ok = isscalar(value) && isfinite(value);
    catch
        value = Inf;
        ok = false;
    end
end

function [value, ok] = safe_dif(dif, a)
    try
        value = dif(a);
        value = double(value);
        ok = isscalar(value) && isfinite(value);
    catch
        value = Inf;
        ok = false;
    end
end

function ok = is_admissible(mark, a)
    try
        value = mark(a);
        ok = isscalar(value) && logical(value);
    catch
        ok = false;
    end
end

function alpha = protect_candidate(alpha, lo, hi, mark)
    if ~(isfinite(alpha) && alpha > lo && alpha < hi && is_admissible(mark, alpha))
        alpha = midpoint_admissible(lo, hi, mark);
    end
end

function alpha = midpoint_admissible(lo, hi, mark)
    alpha = 0.5 * (lo + hi);
    for k = 1:40
        if alpha > 0 && is_admissible(mark, alpha)
            return;
        end
        hi = alpha;
        alpha = 0.5 * (lo + hi);
    end
    alpha = 0;
end

function [alpha_min, ok] = interp_three_points(alpha_0, alpha_1, alpha_2, ...
        varphi_0, varphi_1, varphi_2, diff_0, diff_1, Tab)
    if Tab == 0
        A = [alpha_0^3, alpha_0^2, alpha_0, 1; ...
             alpha_1^3, alpha_1^2, alpha_1, 1; ...
             alpha_2^3, alpha_2^2, alpha_2, 1; ...
             3*alpha_0^2, 2*alpha_0, 1, 0];
        rhs = [varphi_0; varphi_1; varphi_2; diff_0];
    else
        A = [alpha_0^3, alpha_0^2, alpha_0, 1; ...
             alpha_1^3, alpha_1^2, alpha_1, 1; ...
             alpha_2^3, alpha_2^2, alpha_2, 1; ...
             3*alpha_1^2, 2*alpha_1, 1, 0];
        rhs = [varphi_0; varphi_1; varphi_2; diff_1];
    end
    [alpha_min, ok] = cubic_stationary_point(A, rhs);
end

function [alpha_min, ok] = interp_two_points(alpha_0, alpha_2, ...
        varphi_0, varphi_2, diff_0, diff_2)
    A = [alpha_0^3, alpha_0^2, alpha_0, 1; ...
         alpha_2^3, alpha_2^2, alpha_2, 1; ...
         3*alpha_0^2, 2*alpha_0, 1, 0; ...
         3*alpha_2^2, 2*alpha_2, 1, 0];
    rhs = [varphi_0; varphi_2; diff_0; diff_2];
    [alpha_min, ok] = cubic_stationary_point(A, rhs);
end

function [alpha_min, ok] = cubic_stationary_point(A, rhs)
    ok = true;
    if rcond(A) < 1.0e-14
        ok = false;
        alpha_min = NaN;
        return;
    end
    vec_par = A \ rhs;
    aa = vec_par(1);
    bb = vec_par(2);
    cc = vec_par(3);
    disc = bb^2 - 3 * aa * cc;
    if ~(isfinite(aa) && isfinite(bb) && isfinite(cc)) || aa == 0 || disc < 0
        ok = false;
        alpha_min = NaN;
    else
        alpha_min = (-bb + sqrt(disc)) / (3 * aa);
        ok = isfinite(alpha_min);
    end
end
