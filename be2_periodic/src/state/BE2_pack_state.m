function state = BE2_pack_state(q, v)
%BE2_PACK_STATE Pack Ny-by-Nx-by-5 Q and Ny-by-Nx-by-3 velocity fields.
    if ndims(q) ~= 3 || size(q, 3) ~= 5
        error('BE2_pack_state:InvalidQ', 'q must be Ny-by-Nx-by-5.');
    end
    if ndims(v) ~= 3 || size(v, 3) ~= 3
        error('BE2_pack_state:InvalidV', 'v must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(q, 1), size(v, 1)) || ~isequal(size(q, 2), size(v, 2))
        error('BE2_pack_state:SizeMismatch', 'q and v grid sizes must match.');
    end

    Ny = size(q, 1);
    Nx = size(q, 2);
    N = Ny * Nx;
    state = zeros(8*N, 1);

    for comp = 1:5
        tmp = q(:, :, comp);
        state(comp:8:end) = tmp(:);
    end
    for comp = 1:3
        tmp = v(:, :, comp);
        state(5 + comp:8:end) = tmp(:);
    end
end

