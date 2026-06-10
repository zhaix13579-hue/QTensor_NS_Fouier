function [lambda_min, lambda_max, all_eigs] = BE_q_eigenvalue_range(qv, n)
    % Return the minimum and maximum eigenvalues of the Q-tensor field.
    %
    % qv is the interleaved 8-component state [q1,...,q5,v1,v2,v3].
    % The physically admissible interval is (-1/3, 2/3).

    N = n * n;
    if numel(qv) ~= 8 * N
        error('BE_q_eigenvalue_range:SizeMismatch', ...
            'qv must have length 8*n*n.');
    end

    all_eigs = zeros(3, N);

    for k = 1:N
        q1 = qv(8*k - 7);
        q2 = qv(8*k - 6);
        q3 = qv(8*k - 5);
        q4 = qv(8*k - 4);
        q5 = qv(8*k - 3);

        Q = [ 2*q1/3,       q3/2,          q4/2; ...
              q3/2,         q2 - q1/3,     q5/2; ...
              q4/2,         q5/2,         -q2 - q1/3 ];

        all_eigs(:, k) = eig(Q);
    end

    lambda_min = min(all_eigs(:));
    lambda_max = max(all_eigs(:));
end
