function y = BE2_apply_pointwise_closure_block_periodic(A, x, opts)
%BE2_APPLY_POINTWISE_CLOSURE_BLOCK_PERIODIC Apply local closure blocks.
%   A may be Ny-by-Nx-by-Nout-by-Nin, Nout-by-Nin-by-Nx-by-Ny, or one
%   Nout-by-Nin local block. The operation is y_i = A_i*x_i at each grid
%   point. No global sparse or dense operator is formed.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end

    [blocks, meta] = normalize_operator(A, opts);
    [xfield, input_kind, row_input] = normalize_input(x, meta, opts);
    mode = string(get_value(opts, 'pointwise_apply_mode', "vectorized"));
    if mode == "loop"
        yfield = apply_loop(blocks, xfield);
    else
        yfield = apply_vectorized(blocks, xfield);
    end
    y = restore_output(yfield, input_kind, row_input);
end

function yfield = apply_vectorized(blocks, xfield)
    Ny = size(blocks, 1);
    Nx = size(blocks, 2);
    nout = size(blocks, 3);
    nin = size(blocks, 4);
    yfield = zeros(Ny, Nx, nout);
    for row = 1:nout
        acc = zeros(Ny, Nx);
        for col = 1:nin
            acc = acc + blocks(:, :, row, col) .* xfield(:, :, col);
        end
        yfield(:, :, row) = acc;
    end
end

function yfield = apply_loop(blocks, xfield)
    Ny = size(blocks, 1);
    Nx = size(blocks, 2);
    nout = size(blocks, 3);
    yfield = zeros(Ny, Nx, nout);
    for j = 1:Ny
        for i = 1:Nx
            Aloc = squeeze(blocks(j, i, :, :));
            xloc = squeeze(xfield(j, i, :));
            yfield(j, i, :) = reshape(Aloc * xloc, 1, 1, nout);
        end
    end
end

function [blocks, meta] = normalize_operator(A, opts)
    if isstruct(A)
        if isfield(A, 'blocks')
            A = A.blocks;
        elseif isfield(A, 'local_blocks')
            A = A.local_blocks;
        elseif isfield(A, 'values')
            A = A.values;
        else
            error('BE2_apply_pointwise_closure_block_periodic:InvalidBlocks', ...
                'A struct must contain blocks, local_blocks, or values.');
        end
    end
    if ~isnumeric(A) || isempty(A)
        error('BE2_apply_pointwise_closure_block_periodic:InvalidBlocks', ...
            'A must be a nonempty numeric local block array.');
    end

    if ismatrix(A)
        blocks = reshape(A, 1, 1, size(A, 1), size(A, 2));
        layout = "single_local_block";
    elseif ndims(A) == 4
        layout = string(get_value(opts, 'closure_block_layout', ...
            get_value(opts, 'pointwise_block_layout', ...
            get_value(opts, 'M_block_layout', "auto"))));
        if layout == "component_first"
            blocks = permute(A, [4, 3, 1, 2]);
        elseif layout == "grid_first"
            blocks = A;
        elseif looks_component_first(A)
            blocks = permute(A, [4, 3, 1, 2]);
            layout = "component_first";
        elseif looks_grid_first(A)
            blocks = A;
            layout = "grid_first";
        else
            error('BE2_apply_pointwise_closure_block_periodic:InvalidBlocks', ...
                ['A must be Ny-by-Nx-by-Nout-by-Nin or ', ...
                 'Nout-by-Nin-by-Nx-by-Ny.']);
        end
    else
        error('BE2_apply_pointwise_closure_block_periodic:InvalidBlocks', ...
            'A must be a numeric 2-D local block or 4-D pointwise block array.');
    end

    if size(blocks, 3) < 1 || size(blocks, 4) < 1
        error('BE2_apply_pointwise_closure_block_periodic:InvalidBlocks', ...
            'normalized local dimensions must be positive.');
    end
    meta = struct();
    meta.Ny = size(blocks, 1);
    meta.Nx = size(blocks, 2);
    meta.local_dim_out = size(blocks, 3);
    meta.local_dim_in = size(blocks, 4);
    meta.layout = layout;
end

function tf = looks_grid_first(A)
    trailing_local = size(A, 3) <= 16 && size(A, 4) <= 16;
    first_grid = size(A, 1) > 16 || size(A, 2) > 16 || ...
        ~(size(A, 1) == 5 && size(A, 2) == 5);
    tf = trailing_local && first_grid;
end

function tf = looks_component_first(A)
    first_local = size(A, 1) <= 16 && size(A, 2) <= 16;
    trailing_grid = size(A, 3) > 16 || size(A, 4) > 16 || ...
        ~(size(A, 3) == 5 && size(A, 4) == 5);
    tf = first_local && trailing_grid && size(A, 1) == 5 && size(A, 2) == 5;
end

function [xfield, input_kind, row_input] = normalize_input(x, meta, opts)
    input_kind = "grid_first";
    row_input = isrow(x);
    nin = meta.local_dim_in;
    if isvector(x)
        if numel(x) ~= nin * meta.Nx * meta.Ny
            error('BE2_apply_pointwise_closure_block_periodic:InvalidVector', ...
                'packed x must have length local_dim_in*Nx*Ny.');
        end
        xfield = unpack_local_field(x, meta.Nx, meta.Ny, nin);
        input_kind = "packed";
        return;
    end

    layout = string(get_value(opts, 'x_layout', get_value(opts, 'w_layout', "auto")));
    if layout == "component_first"
        expected = [nin, meta.Nx, meta.Ny];
        if ndims(x) ~= 3 || ~isequal(size(x), expected)
            error('BE2_apply_pointwise_closure_block_periodic:InvalidField', ...
                'component_first x must be local_dim_in-by-Nx-by-Ny.');
        end
        xfield = permute(x, [3, 2, 1]);
        input_kind = "component_first";
    elseif layout == "grid_first"
        expected = [meta.Ny, meta.Nx, nin];
        if ndims(x) ~= 3 || ~isequal(size(x), expected)
            error('BE2_apply_pointwise_closure_block_periodic:InvalidField', ...
                'grid_first x must be Ny-by-Nx-by-local_dim_in.');
        end
        xfield = x;
    elseif ndims(x) == 3 && isequal(size(x), [meta.Ny, meta.Nx, nin])
        xfield = x;
    elseif ndims(x) == 3 && isequal(size(x), [nin, meta.Nx, meta.Ny])
        xfield = permute(x, [3, 2, 1]);
        input_kind = "component_first";
    else
        error('BE2_apply_pointwise_closure_block_periodic:InvalidField', ...
            ['x must be Ny-by-Nx-by-local_dim_in, ', ...
             'local_dim_in-by-Nx-by-Ny, or a packed local vector.']);
    end
end

function y = restore_output(yfield, input_kind, row_input)
    if input_kind == "packed"
        y = pack_local_field(yfield);
        if row_input
            y = y.';
        end
    elseif input_kind == "component_first"
        y = permute(yfield, [3, 2, 1]);
    else
        y = yfield;
    end
end

function field = unpack_local_field(vec, Nx, Ny, ncomp)
    cols = reshape(vec(:), ncomp, []).';
    field = reshape(cols, Ny, Nx, ncomp);
end

function vec = pack_local_field(field)
    cols = reshape(field, [], size(field, 3));
    vec = reshape(cols.', [], 1);
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
