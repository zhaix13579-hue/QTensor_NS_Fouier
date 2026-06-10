function [closure, info] = BE2_closure_solve_from_q(q, opts)
%BE2_CLOSURE_SOLVE_FROM_Q Solve one pointwise closure from Q or q5.
%   Production path: admissibility check, MATLAB initial a0, inverse-Hessian
%   BFGS, Wolfe/cubic line search, then MATLAB M4tensor_Q block algebra.
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    prof = BE2_periodic_profile_context(opts);

    Q = normalize_input_q(q);
    [V, D] = eig(Q);
    [lambda, order] = sort(diag(D), 'descend');
    V = V(:, order);
    lambda = lambda - mean(lambda);

    info = struct();
    info.status = "not_started";
    info.failure_reason = '';
    info.q_admissible = all(lambda > -1/3) && all(lambda < 2/3);
    info.distance_to_lower = min(lambda + 1/3);
    info.distance_to_upper = min(2/3 - lambda);
    info.lambda = lambda(:);
    info.eigenvectors = V;

    if ~info.q_admissible
        info.status = "failed";
        info.failure_reason = 'q_not_admissible';
        if opts.closure_fail_on_error
            error('BE2_closure_solve_from_q:QNotAdmissible', ...
                'Q eigenvalues outside (-1/3, 2/3): [% .16e % .16e % .16e].', ...
                lambda(1), lambda(2), lambda(3));
        end
        closure = failed_closure(info);
        return;
    end

    s = 3/2 * lambda(1);
    b = 1/2 * (lambda(2) - lambda(3));
    a0 = initial_a(lambda, s, b, opts);
    bfgs_fun = @() BE2_closure_bfgs_linesearch_solver(a0, s, b, opts);
    [a, bfgs_info] = BE2_periodic_timed_function_call(bfgs_fun, prof, ...
        'closure_pointwise_bfgs');
    BE2_periodic_profile_accumulator(prof, 'metadata', ...
        struct('closure_bfgs_iter', bfgs_info.iter, ...
        'closure_reset_count', bfgs_info.reset_count, ...
        'closure_line_search_failure_count', double(bfgs_info.line_search_failure), ...
        'closure_failure_count', double(~bfgs_info.success)));
    info.bfgs = bfgs_info;
    info.status = bfgs_info.status;
    if ~bfgs_info.success
        info.failure_reason = bfgs_info.reason;
        if opts.closure_fail_on_error
            error('BE2_closure_solve_from_q:BFGSFailed', ...
                'closure BFGS failed: %s', bfgs_info.reason);
        end
        closure = failed_closure(info);
        return;
    end

    [blocks, geom] = BE2_closure_build_blocks_from_solution(a, lambda, V);
    closure = struct();
    closure.a = a(:);
    closure.M = blocks.M;
    closure.M_inv = blocks.M_inv;
    closure.m4P = blocks.m4P;
    closure.Q4 = blocks.Q4;
    closure.B = blocks.B;
    closure.eigenvalues = lambda(:);
    closure.eigenvectors = V;
    closure.q_admissible = true;
    closure.distance_to_lower = info.distance_to_lower;
    closure.distance_to_upper = info.distance_to_upper;
    closure.s = geom.s;
    closure.b = geom.b;
    closure.objective_value = bfgs_info.objective_final;
    closure.grad_norm = bfgs_info.grad_norm_final;
    info.failure_reason = '';
end

function Q = normalize_input_q(q)
    if isequal(size(q), [3, 3])
        Q = q;
    elseif isvector(q) && numel(q) == 5
        Q = BE2_q5_to_Qmat(q(:));
    else
        error('BE2_closure_solve_from_q:InvalidInput', ...
            'input must be a 3-by-3 Q matrix or a 5-vector.');
    end
    Q = 0.5 * (Q + Q.');
    Q = Q - trace(Q) / 3 * eye(3);
end

function a0 = initial_a(lambda, s, b, opts)
    if isfield(opts, 'closure_warm_start_a') && ~isempty(opts.closure_warm_start_a)
        candidate = opts.closure_warm_start_a(:);
        if numel(candidate) == 3
            [~, ~, mark] = quasi_entropy4(candidate, s, b);
            if mark == 1
                a0 = candidate;
                return;
            end
        end
    end
    theta = lambda(:) + 1/3;
    min_theta = min(theta);
    a0 = [theta(1) + theta(3) - min_theta; ...
          theta(2) + theta(3) - min_theta; ...
          2 * theta(3) - min_theta];
end

function closure = failed_closure(info)
    closure = struct();
    closure.a = NaN(3, 1);
    closure.M = NaN(5, 5);
    closure.M_inv = NaN(5, 5);
    closure.m4P = NaN(5, 5);
    closure.Q4 = NaN(5, 5);
    closure.B = NaN(5, 5);
    closure.eigenvalues = info.lambda(:);
    closure.eigenvectors = info.eigenvectors;
    closure.q_admissible = info.q_admissible;
    closure.distance_to_lower = info.distance_to_lower;
    closure.distance_to_upper = info.distance_to_upper;
end
