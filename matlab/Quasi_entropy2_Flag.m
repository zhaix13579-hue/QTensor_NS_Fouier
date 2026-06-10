function Label_PD = Quasi_entropy2_Flag(q, n)
%==========================================================================
% Fast admissibility test for the quasi-entropy domain.
%
% The original version assembled two 3N-by-3N sparse block diagonal matrices
% and called chol.  This version uses Sylvester's criterion pointwise for
% the two 3-by-3 symmetric matrices
%
%     A = Q + I/3,       B = I/3 - Q/2.
%
% It is mathematically equivalent to the Cholesky test for positive
% definiteness, but avoids sparse-matrix assembly inside the Newton line
% search.
%==========================================================================
    N = n * n;

    if numel(q) == 8 * N
        q1 = q(1:8:end); q2 = q(2:8:end);
        q3 = q(3:8:end); q4 = q(4:8:end);
        q5 = q(5:8:end);
    elseif numel(q) == 5 * N
        q1 = q(1:5:end); q2 = q(2:5:end);
        q3 = q(3:5:end); q4 = q(4:5:end);
        q5 = q(5:5:end);
    else
        error('Quasi_entropy2_Flag:InvalidLength', ...
            'q must have length 5*n*n or 8*n*n.');
    end

    % A = Q + I/3.
    A11 = 2/3*q1 + 1/3;
    A12 = 1/2*q3;
    A13 = 1/2*q4;
    A22 = -1/3*q1 + q2 + 1/3;
    A23 = 1/2*q5;
    A33 = -1/3*q1 - q2 + 1/3;

    A_minor2 = A11 .* A22 - A12.^2;
    A_det = A11 .* A22 .* A33 + 2*A12.*A13.*A23 ...
        - A11.*A23.^2 - A22.*A13.^2 - A33.*A12.^2;

    % B = I/3 - Q/2.
    B11 = 1/3 - 1/3*q1;
    B12 = -1/4*q3;
    B13 = -1/4*q4;
    B22 = 1/3 + 1/6*q1 - 1/2*q2;
    B23 = -1/4*q5;
    B33 = 1/3 + 1/6*q1 + 1/2*q2;

    B_minor2 = B11 .* B22 - B12.^2;
    B_det = B11 .* B22 .* B33 + 2*B12.*B13.*B23 ...
        - B11.*B23.^2 - B22.*B13.^2 - B33.*B12.^2;

    % A small tolerance prevents accepting candidates numerically sitting on
    % the singular boundary of the entropy domain.
    tol = 100 * eps;
    Label_PD = all(A11 > tol & A_minor2 > tol & A_det > tol ...
                 & B11 > tol & B_minor2 > tol & B_det > tol);
end
