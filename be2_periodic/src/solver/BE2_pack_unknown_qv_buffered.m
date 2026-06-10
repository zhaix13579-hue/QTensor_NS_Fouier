function Uvec = BE2_pack_unknown_qv_buffered(q, v, buffer, opts)
%BE2_PACK_UNKNOWN_QV_BUFFERED Shape-only buffered pack prototype.
    if nargin < 3 || isempty(buffer)
        buffer = struct();
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    validate_qv(q, v);
    expected = 8 * size(q, 1) * size(q, 2);
    if isfield(buffer, 'unknown') && ~isempty(buffer.unknown)
        if numel(buffer.unknown) ~= expected
            error('BE2_pack_unknown_qv_buffered:BadBufferSize', ...
                'buffer.unknown has incompatible length.');
        end
        Uvec = buffer.unknown;
        Uvec(:) = 0;
    else
        Uvec = zeros(expected, 1);
    end

    for comp = 1:5
        page = q(:, :, comp);
        Uvec(comp:8:end) = page(:);
    end
    for comp = 1:3
        page = v(:, :, comp);
        Uvec(5 + comp:8:end) = page(:);
    end
    if ~opts.use_shape_only_buffers
        Uvec = BE2_pack_unknown_qv(q, v);
    end
end

function validate_qv(q, v)
    if ndims(q) ~= 3 || size(q, 3) ~= 5
        error('BE2_pack_unknown_qv_buffered:InvalidQ', ...
            'q must be Ny-by-Nx-by-5.');
    end
    if ndims(v) ~= 3 || size(v, 3) ~= 3
        error('BE2_pack_unknown_qv_buffered:InvalidV', ...
            'v must be Ny-by-Nx-by-3.');
    end
    if size(q, 1) ~= size(v, 1) || size(q, 2) ~= size(v, 2)
        error('BE2_pack_unknown_qv_buffered:SizeMismatch', ...
            'q and v grid sizes must match.');
    end
end
