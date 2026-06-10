function y_local = BE2_apply_pointwise_tensor_blocks_expanded_periodic( ...
        blocks, dU, opts)
%BE2_APPLY_POINTWISE_TENSOR_BLOCKS_EXPANDED_PERIODIC Apply local blocks.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    validate_blocks(blocks, dU);
    mode = string(get_value(opts, 'pointwise_apply_mode', "vectorized"));
    if mode == "loop"
        y_local = apply_loop(blocks, dU);
    else
        y_local = apply_vectorized(blocks, dU);
    end
end

function y = apply_vectorized(blocks, dU)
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
    y = BE2_pack_unknown_qv(yq, yv);
end

function y = apply_loop(blocks, dU)
    ops = struct('Nx', blocks.Nx, 'Ny', blocks.Ny);
    [dq, dv] = BE2_unpack_unknown_qv(dU, ops);
    yq = zeros(blocks.Ny, blocks.Nx, 5);
    yv = zeros(blocks.Ny, blocks.Nx, 3);
    for j = 1:blocks.Ny
        for i = 1:blocks.Nx
            qloc = squeeze(dq(j, i, :));
            vloc = squeeze(dv(j, i, :));
            qout = squeeze(blocks.Aqq(j, i, :, :)) * qloc + ...
                squeeze(blocks.Aqv(j, i, :, :)) * vloc;
            vout = squeeze(blocks.Avq(j, i, :, :)) * qloc + ...
                squeeze(blocks.Avv(j, i, :, :)) * vloc;
            yq(j, i, :) = reshape(qout, 1, 1, 5);
            yv(j, i, :) = reshape(vout, 1, 1, 3);
        end
    end
    y = BE2_pack_unknown_qv(yq, yv);
end

function validate_blocks(blocks, dU)
    required = {'Aqq', 'Aqv', 'Avq', 'Avv', 'Nx', 'Ny'};
    for k = 1:numel(required)
        if ~isstruct(blocks) || ~isfield(blocks, required{k})
            error('BE2_apply_pointwise_tensor_blocks_expanded_periodic:MissingField', ...
                'blocks.%s is required.', required{k});
        end
    end
    if ~isequal(size(blocks.Aqq), [blocks.Ny, blocks.Nx, 5, 5]) || ...
            ~isequal(size(blocks.Aqv), [blocks.Ny, blocks.Nx, 5, 3]) || ...
            ~isequal(size(blocks.Avq), [blocks.Ny, blocks.Nx, 3, 5]) || ...
            ~isequal(size(blocks.Avv), [blocks.Ny, blocks.Nx, 3, 3])
        error('BE2_apply_pointwise_tensor_blocks_expanded_periodic:BadSize', ...
            'pointwise block sizes are inconsistent with Nx/Ny.');
    end
    if ~isvector(dU) || numel(dU) ~= 8 * blocks.Nx * blocks.Ny
        error('BE2_apply_pointwise_tensor_blocks_expanded_periodic:BadDirection', ...
            'dU must have length 8*Nx*Ny.');
    end
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
