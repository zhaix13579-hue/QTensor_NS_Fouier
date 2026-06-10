function y = BE_block5_matvec(A, x)
    % Multiply a pointwise 5-by-5 block diagonal operator by a 5N vector.
    %
    % If x is stored as [x_1; x_2; ...; x_N] with x_k in R^5, this computes
    %
    %     y_k = A_k x_k,    k = 1,...,N,
    %
    % and then returns y in the original interleaved 5N-vector ordering.
    % The fallback branch keeps compatibility with older sparse inputs.

    if isstruct(A) && isfield(A, 'format') && strcmp(A.format, 'block5')
        if numel(x) ~= 5 * A.N
            error('BE_block5_matvec:InvalidVectorLength', ...
                'x must have length 5*n*n for this block operator.');
        end

        X = reshape(x, 5, A.N);
        Y = zeros(5, A.N);

        for row = 1:5
            Y(row, :) = reshape(A.blocks(row, 1, :), 1, []) .* X(1, :) ...
                + reshape(A.blocks(row, 2, :), 1, []) .* X(2, :) ...
                + reshape(A.blocks(row, 3, :), 1, []) .* X(3, :) ...
                + reshape(A.blocks(row, 4, :), 1, []) .* X(4, :) ...
                + reshape(A.blocks(row, 5, :), 1, []) .* X(5, :);
        end

        y = Y(:);
    else
        y = A * x;
    end
end
