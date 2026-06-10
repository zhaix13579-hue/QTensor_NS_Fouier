function y = BE2_apply_block5(blocks, x)
%BE2_APPLY_BLOCK5 Apply pointwise 5-by-5 blocks to a q-field or q-vector.
%   blocks is normally Ny-by-Nx-by-5-by-5, as returned by
%   BE2_closure_from_qbar_periodic.  x may be Ny-by-Nx-by-5 or a packed
%   q-only vector with grid-major interleaved five-component ordering.
    if isstruct(blocks)
        if isfield(blocks, 'blocks')
            blocks = blocks.blocks;
        else
            error('BE2_apply_block5:InvalidBlocks', 'block struct must contain a blocks field.');
        end
    end
    if ~isnumeric(blocks) || ndims(blocks) ~= 4 || size(blocks, 3) ~= 5 || size(blocks, 4) ~= 5
        error('BE2_apply_block5:InvalidBlocks', 'blocks must be Ny-by-Nx-by-5-by-5.');
    end

    Ny = size(blocks, 1);
    Nx = size(blocks, 2);
    vector_input = isvector(x);
    row_input = isrow(x);
    if vector_input
        q = BE2_unpack_qfield(x, Nx, Ny);
    elseif ndims(x) == 3 && isequal(size(x), [Ny, Nx, 5])
        q = x;
    else
        error('BE2_apply_block5:InvalidX', 'x must be Ny-by-Nx-by-5 or a packed q-only vector.');
    end

    yfield = zeros(Ny, Nx, 5);
    for row = 1:5
        acc = zeros(Ny, Nx);
        for col = 1:5
            acc = acc + blocks(:, :, row, col) .* q(:, :, col);
        end
        yfield(:, :, row) = acc;
    end

    if vector_input
        y = BE2_pack_qfield(yfield);
        if row_input
            y = y.';
        end
    else
        y = yfield;
    end
end
