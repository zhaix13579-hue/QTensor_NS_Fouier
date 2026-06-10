function A = BE_block5_create(vals, n, name)
    % Create a structured 5-by-5 block diagonal operator.
    %
    % In the Q-tensor equations, the closure tensors M, M_inv, m4P and Q4
    % act only on the five Q-basis coefficients at the same collocation
    % point. Mathematically they have the block diagonal form
    %
    %     A = diag(A_1, A_2, ..., A_N),   A_k in R^(5 x 5).
    %
    % Storing the full 5N-by-5N sparse matrix is unnecessary for matvecs.
    % This structure stores the same operator as blocks(:,:,k) = A_k.
    %
    % vals(:, k) stores the k-th 5-by-5 block in MATLAB column-major order,
    % matching sparse(block_rows(:), block_cols(:), vals(:), ...).

    if nargin < 3
        name = '';
    end

    N = n * n;

    if ~isequal(size(vals), [25, N])
        error('BE_block5_create:InvalidSize', ...
            'vals must have size 25-by-n*n.');
    end

    persistent next_id

    if isempty(next_id)
        next_id = 0;
    end

    next_id = next_id + 1;

    A = struct();
    A.format = 'block5';
    A.name = name;
    A.id = next_id;
    A.n = n;
    A.N = N;
    A.blocks = reshape(vals, 5, 5, N);
end
