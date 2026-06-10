function y_local = BE2_apply_pointwise_tensor_blocks_periodic(blocks, dU, opts)
%BE2_APPLY_POINTWISE_TENSOR_BLOCKS_PERIODIC Apply local pointwise blocks.
    if nargin < 3 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    validate_blocks(blocks);
    ops = struct('Nx', blocks.Nx, 'Ny', blocks.Ny);
    [dq, dv] = BE2_unpack_unknown_qv(dU, ops);
    yq = zeros(blocks.Ny, blocks.Nx, 5);
    yv = zeros(blocks.Ny, blocks.Nx, 3);
    for row = 1:5
        acc = zeros(blocks.Ny, blocks.Nx);
        for col = 1:5
            acc = acc + blocks.Aqq(:, :, row, col) .* dq(:, :, col);
        end
        for col = 1:3
            acc = acc + blocks.Aqv(:, :, row, col) .* dv(:, :, col);
        end
        yq(:, :, row) = acc;
    end
    for row = 1:3
        acc = zeros(blocks.Ny, blocks.Nx);
        for col = 1:5
            acc = acc + blocks.Avq(:, :, row, col) .* dq(:, :, col);
        end
        for col = 1:3
            acc = acc + blocks.Avv(:, :, row, col) .* dv(:, :, col);
        end
        yv(:, :, row) = acc;
    end
    y_local = BE2_pack_unknown_qv(yq, yv);
end

function validate_blocks(blocks)
    required = {'Aqq', 'Aqv', 'Avq', 'Avv', 'Nx', 'Ny'};
    for k = 1:numel(required)
        if ~isstruct(blocks) || ~isfield(blocks, required{k})
            error('BE2_apply_pointwise_tensor_blocks_periodic:MissingField', ...
                'blocks.%s is required.', required{k});
        end
    end
    if ~isequal(size(blocks.Aqq), [blocks.Ny, blocks.Nx, 5, 5]) || ...
            ~isequal(size(blocks.Aqv), [blocks.Ny, blocks.Nx, 5, 3]) || ...
            ~isequal(size(blocks.Avq), [blocks.Ny, blocks.Nx, 3, 5]) || ...
            ~isequal(size(blocks.Avv), [blocks.Ny, blocks.Nx, 3, 3])
        error('BE2_apply_pointwise_tensor_blocks_periodic:BadSize', ...
            'pointwise block sizes are inconsistent with Nx/Ny.');
    end
end
