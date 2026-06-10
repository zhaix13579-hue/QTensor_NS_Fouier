function [blocks, geom] = BE2_closure_build_blocks_from_solution(a, eigenvalues, eigenvectors)
%BE2_CLOSURE_BUILD_BLOCKS_FROM_SOLUTION Build closure blocks from BFGS result.
%   This is the post-BFGS block algebra used by MATLAB M4tensor_Q.  It does
%   not solve the minimization problem and does not change PDE formulas.
    a = a(:);
    if numel(a) ~= 3
        error('BE2_closure_build_blocks_from_solution:InvalidA', 'a must have length 3.');
    end
    if isvector(eigenvalues)
        lambda = eigenvalues(:);
    else
        lambda = diag(eigenvalues);
    end
    if numel(lambda) ~= 3 || ~isequal(size(eigenvectors), [3, 3])
        error('BE2_closure_build_blocks_from_solution:InvalidEigenData', ...
            'expected three eigenvalues and a 3-by-3 eigenvector matrix.');
    end

    n1 = eigenvectors(:, 1);
    n2 = eigenvectors(:, 2);
    n3 = eigenvectors(:, 3);
    lambda_1 = lambda(1);
    lambda_2 = lambda(2);
    lambda_3 = lambda(3);
    s = 3/2 * lambda_1;
    b = 1/2 * (lambda_2 - lambda_3);

    V = zeros(5, 5);
    V(1, 1) = n1(1)^2 - 1/3;
    V(1, 2) = n1(2)^2 - n1(3)^2;
    V(1, 3) = n1(1) * n1(2);
    V(1, 4) = n1(1) * n1(3);
    V(1, 5) = n1(2) * n1(3);

    V(2, 1) = n2(1)^2 - n3(1)^2;
    V(2, 2) = n2(2)^2 - n2(3)^2 - n3(2)^2 + n3(3)^2;
    V(2, 3) = n2(1) * n2(2) - n3(1) * n3(2);
    V(2, 4) = n2(1) * n2(3) - n3(1) * n3(3);
    V(2, 5) = n2(2) * n2(3) - n3(2) * n3(3);

    V(3, 1) = n1(1) * n2(1);
    V(3, 2) = n1(2) * n2(2) - n1(3) * n2(3);
    V(3, 3) = 1/2 * (n1(1) * n2(2) + n1(2) * n2(1));
    V(3, 4) = 1/2 * (n1(1) * n2(3) + n1(3) * n2(1));
    V(3, 5) = 1/2 * (n1(2) * n2(3) + n1(3) * n2(2));

    V(4, 1) = n1(1) * n3(1);
    V(4, 2) = n1(2) * n3(2) - n1(3) * n3(3);
    V(4, 3) = 1/2 * (n1(1) * n3(2) + n1(2) * n3(1));
    V(4, 4) = 1/2 * (n1(1) * n3(3) + n1(3) * n3(1));
    V(4, 5) = 1/2 * (n1(2) * n3(3) + n1(3) * n3(2));

    V(5, 1) = n2(1) * n3(1);
    V(5, 2) = n2(2) * n3(2) - n2(3) * n3(3);
    V(5, 3) = 1/2 * (n2(1) * n3(2) + n2(2) * n3(1));
    V(5, 4) = 1/2 * (n2(1) * n3(3) + n2(3) * n3(1));
    V(5, 5) = 1/2 * (n2(2) * n3(3) + n2(3) * n3(2));

    V(:, 1) = V(:, 1) * 3/2;
    V(:, 2) = V(:, 2) * 1/2;
    V(:, 3) = V(:, 3) * 2;
    V(:, 4) = V(:, 4) * 2;
    V(:, 5) = V(:, 5) * 2;

    [X1, X2, X3, X4, X5, X6] = BE_closure_basis_matrices();
    Q4 = V' * (a(1) * X4 + a(2) * X5 + a(3) * X6) * V;
    m4P = 1/15 * X1 + 2 * Q4;
    M = V' * (-2/15 * X1 - 4/7 * (s * X2 + b * X3)) * V - 4 * Q4;
    M = 0.5 * (M + M.');
    M_inv = inv(M);
    M_inv = 0.5 * (M_inv + M_inv.');

    blocks = struct();
    blocks.M = M;
    blocks.M_inv = M_inv;
    blocks.m4P = m4P;
    blocks.Q4 = Q4;
    blocks.B = m4P;

    geom = struct();
    geom.V = V;
    geom.s = s;
    geom.b = b;
    geom.lambda = lambda(:);
    geom.eigenvectors = eigenvectors;
end
