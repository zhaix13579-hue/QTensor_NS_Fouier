function [q, v] = BE2_unpack_state(state, Nx, Ny)
%BE2_UNPACK_STATE Unpack interleaved state into Q and velocity fields.
    if nargin == 2 && isstruct(Nx)
        ops = Nx;
        Nx = ops.Nx;
        Ny = ops.Ny;
    elseif nargin < 3
        error('BE2_unpack_state:MissingGrid', 'provide Nx and Ny or an ops struct.');
    end

    N = Nx * Ny;
    if numel(state) ~= 8*N
        error('BE2_unpack_state:SizeMismatch', 'state must have length 8*Nx*Ny.');
    end

    q = zeros(Ny, Nx, 5);
    v = zeros(Ny, Nx, 3);

    for comp = 1:5
        q(:, :, comp) = reshape(state(comp:8:end), Ny, Nx);
    end
    for comp = 1:3
        v(:, :, comp) = reshape(state(5 + comp:8:end), Ny, Nx);
    end
end

