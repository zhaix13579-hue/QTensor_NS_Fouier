function q = BE2_unpack_qfield(qvec, Nx, Ny)
%BE2_UNPACK_QFIELD Unpack interleaved q-only vector to Ny-by-Nx-by-5.
%   qvec must use grid-major interleaved five-component ordering:
%       qvec(1:5:end) = q1(:), ..., qvec(5:5:end) = q5(:).
%   The grid can be supplied as Nx,Ny or as an ops struct.
    if nargin == 2 && isstruct(Nx)
        ops = Nx;
        Nx = ops.Nx;
        Ny = ops.Ny;
    elseif nargin < 3
        error('BE2_unpack_qfield:MissingGrid', 'provide Nx and Ny or an ops struct.');
    end

    N = Nx * Ny;
    if numel(qvec) ~= 5 * N
        error('BE2_unpack_qfield:SizeMismatch', 'qvec must have length 5*Nx*Ny.');
    end

    cols = reshape(qvec(:), 5, []).';
    q = reshape(cols, Ny, Nx, 5);
end
