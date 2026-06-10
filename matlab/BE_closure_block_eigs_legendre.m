function stats = BE_closure_block_eigs_legendre(M_blocks, M_inv_blocks)
%BE_CLOSURE_BLOCK_EIGS_LEGENDRE  Post-process eigs from saved closure blocks.
%
% Inputs are 5-by-5-by-N arrays saved in step diag fields M_blocks and
% M_inv_blocks. Eigenvalues are returned as 5-by-N arrays.

    validate_blocks(M_blocks, 'M_blocks');
    validate_blocks(M_inv_blocks, 'M_inv_blocks');
    if size(M_blocks, 3) ~= size(M_inv_blocks, 3)
        error('BE_closure_block_eigs_legendre:SizeMismatch', ...
            'M_blocks and M_inv_blocks must have the same number of blocks.');
    end

    N = size(M_blocks, 3);
    M_eig = zeros(5, N);
    M_inv_eig = zeros(5, N);

    for k = 1:N
        M_eig(:, k) = eig(M_blocks(:, :, k));
        M_inv_eig(:, k) = eig(M_inv_blocks(:, :, k));
    end

    stats = struct();
    stats.M_eig = M_eig;
    stats.M_inv_eig = M_inv_eig;
    stats.Max_M_eig = max(M_eig(:));
    stats.Min_M_eig = min(M_eig(:));
    stats.Max_M_inv_eig = max(M_inv_eig(:));
    stats.Min_M_inv_eig = min(M_inv_eig(:));
end

function validate_blocks(blocks, name)
    if ~isnumeric(blocks) || ndims(blocks) ~= 3 || size(blocks, 1) ~= 5 || size(blocks, 2) ~= 5
        error('BE_closure_block_eigs_legendre:InvalidBlocks', ...
            '%s must be a 5-by-5-by-N numeric array.', name);
    end
end
