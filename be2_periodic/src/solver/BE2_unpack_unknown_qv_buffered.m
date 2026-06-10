function [q, v] = BE2_unpack_unknown_qv_buffered(Uvec, shape_info, buffer, opts)
%BE2_UNPACK_UNKNOWN_QV_BUFFERED Shape-only buffered unpack prototype.
    if nargin < 3 || isempty(buffer)
        buffer = struct();
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    [Nx, Ny] = grid_size_from_shape(shape_info);
    expected = 8 * Nx * Ny;
    if numel(Uvec) ~= expected
        error('BE2_unpack_unknown_qv_buffered:SizeMismatch', ...
            'Uvec must have length 8*Nx*Ny.');
    end

    if isfield(buffer, 'q') && ~isempty(buffer.q)
        if ~isequal(size(buffer.q), [Ny, Nx, 5])
            error('BE2_unpack_unknown_qv_buffered:BadQBufferSize', ...
                'buffer.q has incompatible size.');
        end
        q = buffer.q;
        q(:) = 0;
    else
        q = zeros(Ny, Nx, 5);
    end
    if isfield(buffer, 'v') && ~isempty(buffer.v)
        if ~isequal(size(buffer.v), [Ny, Nx, 3])
            error('BE2_unpack_unknown_qv_buffered:BadVBufferSize', ...
                'buffer.v has incompatible size.');
        end
        v = buffer.v;
        v(:) = 0;
    else
        v = zeros(Ny, Nx, 3);
    end

    u = Uvec(:);
    for comp = 1:5
        q(:, :, comp) = reshape(u(comp:8:end), Ny, Nx);
    end
    for comp = 1:3
        v(:, :, comp) = reshape(u(5 + comp:8:end), Ny, Nx);
    end
    if ~opts.use_shape_only_buffers
        [q, v] = BE2_unpack_unknown_qv(Uvec, Nx, Ny);
    end
end

function [Nx, Ny] = grid_size_from_shape(shape_info)
    if isstruct(shape_info)
        if isfield(shape_info, 'Nx') && isfield(shape_info, 'Ny')
            Nx = shape_info.Nx;
            Ny = shape_info.Ny;
        elseif isfield(shape_info, 'q_size')
            Ny = shape_info.q_size(1);
            Nx = shape_info.q_size(2);
        else
            error('BE2_unpack_unknown_qv_buffered:MissingGrid', ...
                'shape_info must contain Nx/Ny or q_size.');
        end
    elseif isnumeric(shape_info) && numel(shape_info) >= 2
        Nx = shape_info(1);
        Ny = shape_info(2);
    else
        error('BE2_unpack_unknown_qv_buffered:MissingGrid', ...
            'shape_info must provide grid size.');
    end
end
