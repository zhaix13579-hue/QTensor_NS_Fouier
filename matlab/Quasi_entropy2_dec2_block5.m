function xi_dec2 = Quasi_entropy2_dec2_block5(q)
%==========================================================================
% Optimized version of Quasi_entropy2_dec2
%
% Main optimization:
%   Build the final matrix directly as a sparse block-diagonal matrix
%   with 5x5 dense blocks, instead of first allocating huge dense matrices
%   xi_dec2_l and xi_dec2_r and converting to sparse at the end.
%==========================================================================

    nq = length(q);
    m = nq / 5;

    % components
    q1 = q(1:5:end); 
    q2 = q(2:5:end);
    q3 = q(3:5:end); 
    q4 = q(4:5:end);
    q5 = q(5:5:end);

    % ---------------------------------------------------------------------
    % Q+I/3 related terms
    % ---------------------------------------------------------------------
    Q1_11 = 2/3 * q1 + 1/3;
    Q1_22 = -1/3 * q1 + q2 + 1/3;
    Q1_33 = -1/3 * q1 - q2 + 1/3;

    % ---------------------------------------------------------------------
    % I/3-Q/2 related terms
    % ---------------------------------------------------------------------
    Q2_11 = 1/3 - 1/3 * q1;
    Q2_22 = 1/3 + 1/6 * q1 - 1/2 * q2;
    Q2_33 = 1/3 + 1/6 * q1 + 1/2 * q2;

    det_Q_1 = Q1_11 .* Q1_22 .* Q1_33 ...
        + 1/4 * q3 .* q4 .* q5 ...
        - 1/4 * q4.^2 .* Q1_22 ...
        - 1/4 * q3.^2 .* Q1_33 ...
        - 1/4 * q5.^2 .* Q1_11;

    det_Q_2 = Q2_11 .* Q2_22 .* Q2_33 ...
        - 1/32 * q3 .* q4 .* q5 ...
        - 1/16 * q4.^2 .* Q2_22 ...
        - 1/16 * q3.^2 .* Q2_33 ...
        - 1/16 * q5.^2 .* Q2_11;

    det_Q_1_inv = 1 ./ det_Q_1;
    det_Q_2_inv = 1 ./ det_Q_2;

    % ---------------------------------------------------------------------
    % first derivatives
    % ---------------------------------------------------------------------
    xi_dec1_l_1 = (2/3 * Q1_22 .* Q1_33 - 1/3 * Q1_11 .* Q1_33 - 1/3 * Q1_11 .* Q1_22 ...
        + 1/12 * q4.^2 + 1/12 * q3.^2 - 1/6 * q5.^2) ./ det_Q_1;
    xi_dec1_l_2 = (Q1_11 .* Q1_33 - Q1_11 .* Q1_22 - 1/4 * q4.^2 + 1/4 * q3.^2) ./ det_Q_1;
    xi_dec1_l_3 = (1/4 * q4 .* q5 - 1/2 * q3 .* Q1_33) ./ det_Q_1;
    xi_dec1_l_4 = (1/4 * q3 .* q5 - 1/2 * q4 .* Q1_22) ./ det_Q_1;
    xi_dec1_l_5 = (1/4 * q3 .* q4 - 1/2 * q5 .* Q1_11) ./ det_Q_1;

    xi_dec1_r_1 = (-1/3 * Q2_22 .* Q2_33 + 1/6 * Q2_11 .* Q2_22 + 1/6 * Q2_11 .* Q2_33 ...
        + 1/48 * q5.^2 - 1/96 * q4.^2 - 1/96 * q3.^2) ./ det_Q_2;
    xi_dec1_r_2 = (-1/2 * Q2_11 .* Q2_33 + 1/2 * Q2_11 .* Q2_22 + 1/32 * q4.^2 - 1/32 * q3.^2) ./ det_Q_2;
    xi_dec1_r_3 = (-1/32 * q4 .* q5 - 1/8 * q3 .* Q2_33) ./ det_Q_2;
    xi_dec1_r_4 = (-1/32 * q3 .* q5 - 1/8 * q4 .* Q2_22) ./ det_Q_2;
    xi_dec1_r_5 = (-1/32 * q3 .* q4 - 1/8 * q5 .* Q2_11) ./ det_Q_2;

    % ---------------------------------------------------------------------
    % build 5x5 block entries for each grid point
    % final block = -L - 2R
    % ---------------------------------------------------------------------
    b11 = -(-xi_dec1_l_1.^2 + (4/9 * q1 - 2/9) .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_1.^2 - 1/18 * (q1 + 1) .* det_Q_2_inv);

    b12 = -(-xi_dec1_l_1 .* xi_dec1_l_2 - 4/3 * q2 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_1 .* xi_dec1_r_2 + 1/6 * q2 .* det_Q_2_inv);

    b13 = -(-xi_dec1_l_1 .* xi_dec1_l_3 + 1/6 * q3 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_1 .* xi_dec1_r_3 - 1/48 * q3 .* det_Q_2_inv);

    b14 = -(-xi_dec1_l_1 .* xi_dec1_l_4 + 1/6 * q4 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_1 .* xi_dec1_r_4 - 1/48 * q4 .* det_Q_2_inv);

    b15 = -(-xi_dec1_l_1 .* xi_dec1_l_5 - 1/3 * q5 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_1 .* xi_dec1_r_5 + 1/24 * q5 .* det_Q_2_inv);

    b21 = -(-xi_dec1_l_2 .* xi_dec1_l_1 - 4/3 * q2 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_2 .* xi_dec1_r_1 + 1/6 * q2 .* det_Q_2_inv);

    b22 = -(-xi_dec1_l_2.^2 - 2 * Q1_11 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_2.^2 - 1/2 * Q2_11 .* det_Q_2_inv);

    b23 = -(-xi_dec1_l_2 .* xi_dec1_l_3 + 1/2 * q3 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_2 .* xi_dec1_r_3 - 1/16 * q3 .* det_Q_2_inv);

    b24 = -(-xi_dec1_l_2 .* xi_dec1_l_4 - 1/2 * q4 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_2 .* xi_dec1_r_4 + 1/16 * q4 .* det_Q_2_inv);

    b25 = -(-xi_dec1_l_2 .* xi_dec1_l_5) ...
          - 2 * (-xi_dec1_r_2 .* xi_dec1_r_5);

    b31 = -(-xi_dec1_l_3 .* xi_dec1_l_1 + 1/6 * q3 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_3 .* xi_dec1_r_1 - 1/48 * q3 .* det_Q_2_inv);

    b32 = -(-xi_dec1_l_3 .* xi_dec1_l_2 + 1/2 * q3 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_3 .* xi_dec1_r_2 - 1/16 * q3 .* det_Q_2_inv);

    b33 = -(-xi_dec1_l_3.^2 - 1/2 * Q1_33 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_3.^2 - 1/8 * Q2_33 .* det_Q_2_inv);

    b34 = -(-xi_dec1_l_3 .* xi_dec1_l_4 + 1/4 * q5 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_3 .* xi_dec1_r_4 - 1/32 * q5 .* det_Q_2_inv);

    b35 = -(-xi_dec1_l_3 .* xi_dec1_l_5 + 1/4 * q4 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_3 .* xi_dec1_r_5 - 1/32 * q4 .* det_Q_2_inv);

    b41 = -(-xi_dec1_l_4 .* xi_dec1_l_1 + 1/6 * q4 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_4 .* xi_dec1_r_1 - 1/48 * q4 .* det_Q_2_inv);

    b42 = -(-xi_dec1_l_4 .* xi_dec1_l_2 - 1/2 * q4 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_4 .* xi_dec1_r_2 + 1/16 * q4 .* det_Q_2_inv);

    b43 = -(-xi_dec1_l_4 .* xi_dec1_l_3 + 1/4 * q5 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_4 .* xi_dec1_r_3 - 1/32 * q5 .* det_Q_2_inv);

    b44 = -(-xi_dec1_l_4.^2 - 1/2 * Q1_22 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_4.^2 - 1/8 * Q2_22 .* det_Q_2_inv);

    b45 = -(-xi_dec1_l_4 .* xi_dec1_l_5 + 1/4 * q3 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_4 .* xi_dec1_r_5 - 1/32 * q3 .* det_Q_2_inv);

    b51 = -(-xi_dec1_l_5 .* xi_dec1_l_1 - 1/3 * q5 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_5 .* xi_dec1_r_1 + 1/24 * q5 .* det_Q_2_inv);

    b52 = -(-xi_dec1_l_5 .* xi_dec1_l_2) ...
          - 2 * (-xi_dec1_r_5 .* xi_dec1_r_2);

    b53 = -(-xi_dec1_l_5 .* xi_dec1_l_3 + 1/4 * q4 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_5 .* xi_dec1_r_3 - 1/32 * q4 .* det_Q_2_inv);

    b54 = -(-xi_dec1_l_5 .* xi_dec1_l_4 + 1/4 * q3 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_5 .* xi_dec1_r_4 - 1/32 * q3 .* det_Q_2_inv);

    b55 = -(-xi_dec1_l_5.^2 - 1/2 * Q1_11 .* det_Q_1_inv) ...
          - 2 * (-xi_dec1_r_5.^2 - 1/8 * Q2_11 .* det_Q_2_inv);


    % ---------------------------------------------------------------------
    % block5 assembly
    % Each point contributes one dense 5x5 block.  Returning the block5
    % structure avoids assembling a 5N-by-5N sparse matrix in every Newton
    % step.  Multiplication is done by BE_block5_matvec.
    % ---------------------------------------------------------------------
    n = round(sqrt(m));
    if n * n ~= m
        error('Quasi_entropy2_dec2_block5:NonSquareGrid', ...
            'The block5 Hessian requires m=n*n grid points.');
    end

    blocks = zeros(5, 5, m);
    blocks(1,1,:) = reshape(b11, 1, 1, []); blocks(1,2,:) = reshape(b12, 1, 1, []); blocks(1,3,:) = reshape(b13, 1, 1, []); blocks(1,4,:) = reshape(b14, 1, 1, []); blocks(1,5,:) = reshape(b15, 1, 1, []);
    blocks(2,1,:) = reshape(b21, 1, 1, []); blocks(2,2,:) = reshape(b22, 1, 1, []); blocks(2,3,:) = reshape(b23, 1, 1, []); blocks(2,4,:) = reshape(b24, 1, 1, []); blocks(2,5,:) = reshape(b25, 1, 1, []);
    blocks(3,1,:) = reshape(b31, 1, 1, []); blocks(3,2,:) = reshape(b32, 1, 1, []); blocks(3,3,:) = reshape(b33, 1, 1, []); blocks(3,4,:) = reshape(b34, 1, 1, []); blocks(3,5,:) = reshape(b35, 1, 1, []);
    blocks(4,1,:) = reshape(b41, 1, 1, []); blocks(4,2,:) = reshape(b42, 1, 1, []); blocks(4,3,:) = reshape(b43, 1, 1, []); blocks(4,4,:) = reshape(b44, 1, 1, []); blocks(4,5,:) = reshape(b45, 1, 1, []);
    blocks(5,1,:) = reshape(b51, 1, 1, []); blocks(5,2,:) = reshape(b52, 1, 1, []); blocks(5,3,:) = reshape(b53, 1, 1, []); blocks(5,4,:) = reshape(b54, 1, 1, []); blocks(5,5,:) = reshape(b55, 1, 1, []);

    xi_dec2 = BE_block5_create(reshape(blocks, 25, m), n, 'Xi2 Hessian block5');
end
