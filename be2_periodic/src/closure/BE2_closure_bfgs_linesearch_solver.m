function [a, info] = BE2_closure_bfgs_linesearch_solver(a0, s, b, opts)
%BE2_CLOSURE_BFGS_LINESEARCH_SOLVER MATLAB-like closure BFGS solver.
%   Solves the quasi-entropy closure variables with inverse-Hessian BFGS and
%   the MATLAB Wolfe/cubic LineSearch path.  Diagnostics are additive and do
%   not alter the default mathematical closure route.
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    bopts = BE2_closure_bfgs_options(opts);

    a = a0(:);
    n = numel(a);
    Hessian = bopts.initial_inverse_hessian;
    if ~isequal(size(Hessian), [n, n])
        Hessian = eye(n);
    end
    Hessian = 0.5 * (Hessian + Hessian.');

    info = init_bfgs_info(a, bopts);
    [xi, grad_qe, marks] = quasi_entropy4(a, s, b);
    info.objective_initial = xi;
    info.initial_valid = marks == 1 && all(isfinite(grad_qe(:))) && isfinite(xi);
    if ~info.initial_valid
        info.reason = 'initial_point_invalid';
        info.status = "failed";
        info.line_search_failure = false;
        return;
    end
    grad_qe = grad_qe(:);
    info.grad_norm_initial = norm(grad_qe);
    info.grad_norm_final = info.grad_norm_initial;

    k = 0;
    while info.grad_norm_final > bopts.tol && k < bopts.max_iteration
        dir = -Hessian * grad_qe;
        if ~all(isfinite(dir(:))) || grad_qe' * dir >= -bopts.descent_tol * max(1, norm(grad_qe) * norm(dir))
            Hessian = eye(n);
            dir = -grad_qe;
            info.invalid_direction_count = info.invalid_direction_count + 1;
        end
        if grad_qe' * dir >= 0 || ~all(isfinite(dir(:)))
            info.reason = 'direction_not_descent_after_reset';
            info.status = "failed";
            break;
        end

        phi = @(alpha) phi_fun(alpha, a, s, b, dir);
        phi_diff = @(alpha) phi_diff_fun(alpha, a, s, b, dir);
        mark = @(alpha) mark_fun(alpha, a, s, b, dir);
        [alpha, ls_info] = BE2_closure_line_search_wolfe(phi, phi_diff, mark, bopts);
        info.line_search_iterations = info.line_search_iterations + ls_info.iterations;
        info.line_search_info{end + 1} = ls_info; %#ok<AGROW>

        if ls_info.failure || alpha <= 0 || ~isfinite(alpha)
            info.line_search_failure = true;
            info.reason = ['line_search_failure:' char(ls_info.reason)];
            info.status = "failed";
            break;
        end

        s_dir = alpha * dir;
        a_new = a + s_dir;
        [xi_new, grad_new, mark_new] = quasi_entropy4(a_new, s, b);
        if mark_new == 0 || ~isfinite(xi_new) || any(~isfinite(grad_new(:)))
            info.reason = 'accepted_point_invalid';
            info.status = "failed";
            break;
        end
        grad_new = grad_new(:);
        y = grad_new - grad_qe;
        ys = y' * s_dir;
        if norm(y) < bopts.reset_y_norm_tol || ys <= bopts.reset_ys_tol
            Hessian = eye(n);
            info.reset_count = info.reset_count + 1;
        else
            Hessian = Hessian + ...
                (1 + (y' * Hessian * y) / ys) * (s_dir * s_dir') / ys - ...
                (s_dir * y' * Hessian + Hessian * y * s_dir') / ys;
            Hessian = 0.5 * (Hessian + Hessian.');
        end

        a = a_new;
        xi = xi_new;
        grad_qe = grad_new;
        k = k + 1;
        info.accepted_alpha_history(end + 1, 1) = alpha; %#ok<AGROW>
        info.grad_norm_history(end + 1, 1) = norm(grad_qe); %#ok<AGROW>
        info.objective_history(end + 1, 1) = xi; %#ok<AGROW>
        info.grad_norm_final = norm(grad_qe);
        info.objective_final = xi;
    end

    info.iter = k;
    [xi_final, grad_final, final_mark] = quasi_entropy4(a, s, b);
    info.final_valid = final_mark == 1 && isfinite(xi_final) && all(isfinite(grad_final(:)));
    if info.final_valid
        info.grad_norm_final = norm(grad_final(:));
        info.objective_final = xi_final;
    end
    if info.status ~= "failed"
        if info.final_valid && info.grad_norm_final <= bopts.tol
            info.status = "converged";
            info.reason = 'gradient_tolerance_met';
        else
            info.status = "failed";
            info.reason = 'max_iteration_reached';
        end
    end
    info.success = info.status == "converged";
end

function info = init_bfgs_info(a0, bopts)
    info = struct();
    info.method = bopts.method;
    info.closure_mode = bopts.closure_mode;
    info.iter = 0;
    info.max_iteration = bopts.max_iteration;
    info.tol = bopts.tol;
    info.grad_norm_initial = NaN;
    info.grad_norm_final = NaN;
    info.objective_initial = NaN;
    info.objective_final = NaN;
    info.objective_history = [];
    info.line_search_iterations = 0;
    info.accepted_alpha_history = zeros(0, 1);
    info.grad_norm_history = zeros(0, 1);
    info.reset_count = 0;
    info.invalid_direction_count = 0;
    info.line_search_failure = false;
    info.initial_valid = false;
    info.final_valid = false;
    info.reason = 'not_started';
    info.status = "not_started";
    info.success = false;
    info.a0 = a0(:);
    info.line_search_info = {};
end

function phi = phi_fun(alpha, a, s, b, dir)
    [phi, ~, ~] = quasi_entropy4(a + alpha * dir, s, b);
end

function phi_diff = phi_diff_fun(alpha, a, s, b, dir)
    [~, grad_diff, ~] = quasi_entropy4(a + alpha * dir, s, b);
    phi_diff = grad_diff(:)' * dir(:);
end

function mark = mark_fun(alpha, a, s, b, dir)
    [~, ~, mark] = quasi_entropy4(a + alpha * dir, s, b);
end
