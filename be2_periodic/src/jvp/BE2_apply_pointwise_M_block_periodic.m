function y = BE2_apply_pointwise_M_block_periodic(M, w, opts)
%BE2_APPLY_POINTWISE_M_BLOCK_PERIODIC Apply M_i*w_i at each grid point.
%   The vector w may have been produced by any analytic differential path.
%   Once w is available on the physical grid, multiplication by the spatial
%   block-diagonal M tensor is a pointwise 5-by-5 action.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    [blocks, Nx, Ny] = normalize_blocks(M, opts);
    [wfield, input_kind, row_input] = normalize_w(w, Nx, Ny, opts);
    mode = string(get_value(opts, 'pointwise_apply_mode', "vectorized"));
    if mode == "loop"
        yfield = apply_loop(blocks, wfield);
    else
        yfield = apply_vectorized(blocks, wfield);
    end
    y = restore_output(yfield, input_kind, row_input);
end

function yfield = apply_vectorized(blocks, wfield)
    Ny = size(blocks, 1);
    Nx = size(blocks, 2);
    yfield = zeros(Ny, Nx, 5);
    for row = 1:5
        acc = zeros(Ny, Nx);
        for col = 1:5
            acc = acc + blocks(:, :, row, col) .* wfield(:, :, col);
        end
        yfield(:, :, row) = acc;
    end
end

function yfield = apply_loop(blocks, wfield)
    Ny = size(blocks, 1);
    Nx = size(blocks, 2);
    yfield = zeros(Ny, Nx, 5);
    for j = 1:Ny
        for i = 1:Nx
            Mloc = squeeze(blocks(j, i, :, :));
            wloc = squeeze(wfield(j, i, :));
            yfield(j, i, :) = reshape(Mloc * wloc, 1, 1, 5);
        end
    end
end

function [blocks, Nx, Ny] = normalize_blocks(M, opts)
    if isstruct(M)
        if isfield(M, 'blocks')
            M = M.blocks;
        else
            error('BE2_apply_pointwise_M_block_periodic:InvalidBlocks', ...
                'M struct must contain a blocks field.');
        end
    end
    if ~isnumeric(M) || ndims(M) ~= 4
        error('BE2_apply_pointwise_M_block_periodic:InvalidBlocks', ...
            'M must be a numeric 4-D pointwise tensor.');
    end
    layout = string(get_value(opts, 'M_block_layout', "auto"));
    if layout == "component_first"
        if size(M, 1) ~= 5 || size(M, 2) ~= 5
            error('BE2_apply_pointwise_M_block_periodic:InvalidBlocks', ...
                'component_first M must be 5-by-5-by-Nx-by-Ny.');
        end
        blocks = permute(M, [4, 3, 1, 2]);
    elseif layout == "grid_first"
        blocks = M;
    elseif size(M, 3) == 5 && size(M, 4) == 5
        blocks = M;
    elseif size(M, 1) == 5 && size(M, 2) == 5
        blocks = permute(M, [4, 3, 1, 2]);
    else
        error('BE2_apply_pointwise_M_block_periodic:InvalidBlocks', ...
            'M must be Ny-by-Nx-by-5-by-5 or 5-by-5-by-Nx-by-Ny.');
    end
    if size(blocks, 3) ~= 5 || size(blocks, 4) ~= 5
        error('BE2_apply_pointwise_M_block_periodic:InvalidBlocks', ...
            'normalized M must be Ny-by-Nx-by-5-by-5.');
    end
    Ny = size(blocks, 1);
    Nx = size(blocks, 2);
end

function [wfield, input_kind, row_input] = normalize_w(w, Nx, Ny, opts)
    input_kind = "grid_first";
    row_input = isrow(w);
    if isvector(w)
        if numel(w) ~= 5 * Nx * Ny
            error('BE2_apply_pointwise_M_block_periodic:InvalidVector', ...
                'packed w must have length 5*Nx*Ny.');
        end
        wfield = BE2_unpack_qfield(w, Nx, Ny);
        input_kind = "packed";
        return;
    end
    layout = string(get_value(opts, 'w_layout', "auto"));
    if layout == "component_first"
        if ~isequal(size(w), [5, Nx, Ny])
            error('BE2_apply_pointwise_M_block_periodic:InvalidField', ...
                'component_first w must be 5-by-Nx-by-Ny.');
        end
        wfield = permute(w, [3, 2, 1]);
        input_kind = "component_first";
    elseif ndims(w) == 3 && isequal(size(w), [Ny, Nx, 5])
        wfield = w;
    elseif ndims(w) == 3 && isequal(size(w), [5, Nx, Ny])
        wfield = permute(w, [3, 2, 1]);
        input_kind = "component_first";
    else
        error('BE2_apply_pointwise_M_block_periodic:InvalidField', ...
            'w must be Ny-by-Nx-by-5, 5-by-Nx-by-Ny, or packed q-vector.');
    end
end

function y = restore_output(yfield, input_kind, row_input)
    if input_kind == "packed"
        y = BE2_pack_qfield(yfield);
        if row_input
            y = y.';
        end
    elseif input_kind == "component_first"
        y = permute(yfield, [3, 2, 1]);
    else
        y = yfield;
    end
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
