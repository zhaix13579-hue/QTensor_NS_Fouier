function [M, M_inv, N, M4, info] = BE2_closure_single_Qmat(Q, opts)
%BE2_CLOSURE_SINGLE_QMAT Build one local closure/mobility block.
%   Q must be a 3-by-3 symmetric traceless matrix inside the admissible
%   eigenvalue interval.  The returned M, M_inv, N, and M4 are 5-by-5 local
%   blocks.  N is the fourth-moment block called m4P in the legacy MATLAB
%   implementation.
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    prof = BE2_periodic_profile_context(opts);
    if ~isequal(size(Q), [3, 3])
        error('BE2_closure_single_Qmat:InvalidQ', 'Q must be 3-by-3.');
    end

    Q = 0.5 * (Q + Q.');
    Q = Q - trace(Q) / 3 * eye(3);

    [point_closure, solve_info] = BE2_closure_solve_from_q(Q, opts);
    [V, D] = eig(Q);
    [lambda, order] = sort(diag(D), 'descend');
    V = V(:, order);
    D = diag(lambda);
    block_fun = @() M4tensor_Q(D, V, zeros(3, 1), 1);
    [M, M_inv, N, M4, a_now] = BE2_periodic_timed_function_call( ...
        block_fun, prof, 'closure_block_assembly');

    info = struct();
    info.failed = solve_info.status ~= "converged";
    info.message = solve_info.failure_reason;
    info.lambda_Q = lambda(:);
    info.a = a_now(:);
    info.bfgs = solve_info.bfgs;
    info.status = solve_info.status;
    info.failure_reason = solve_info.failure_reason;
    info.distance_to_lower = point_closure.distance_to_lower;
    info.distance_to_upper = point_closure.distance_to_upper;
    info.min_eig_M = min(real(eig(0.5 * (M + M.'))));
    info.min_eig_M_inv = min(real(eig(0.5 * (M_inv + M_inv.'))));
    info.cond_M = cond(M);
end
