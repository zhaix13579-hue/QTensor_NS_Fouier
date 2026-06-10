function [q, v] = BE2_unpack_unknown_qv(Uvec, Nx, Ny)
%BE2_UNPACK_UNKNOWN_QV Unpack coupled unknown U = [q_new, v_tilde_new].
%   Uvec must have grid-major interleaved order:
%       Uvec(1:8:end) = q1(:), ..., Uvec(5:8:end) = q5(:),
%       Uvec(6:8:end) = v1(:), ..., Uvec(8:8:end) = v3(:).
%   The grid can be supplied as Nx,Ny or as an ops struct.
    if nargin == 2 && isstruct(Nx)
        ops = Nx;
        Nx = ops.Nx;
        Ny = ops.Ny;
    elseif nargin < 3
        error('BE2_unpack_unknown_qv:MissingGrid', 'provide Nx and Ny or an ops struct.');
    end

    N = Nx * Ny;
    if numel(Uvec) ~= 8 * N
        error('BE2_unpack_unknown_qv:SizeMismatch', 'Uvec must have length 8*Nx*Ny.');
    end

    u = Uvec(:);
    q = zeros(Ny, Nx, 5);
    v = zeros(Ny, Nx, 3);

    for comp = 1:5
        q(:, :, comp) = reshape(u(comp:8:end), Ny, Nx);
    end
    for comp = 1:3
        v(:, :, comp) = reshape(u(5 + comp:8:end), Ny, Nx);
    end
end
