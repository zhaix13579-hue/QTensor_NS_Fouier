function Uvec = BE2_pack_unknown_qv(q, v)
%BE2_PACK_UNKNOWN_QV Pack coupled unknown U = [q_new, v_tilde_new].
%   q is Ny-by-Nx-by-5 and v is Ny-by-Nx-by-3.  The packed vector uses
%   grid-major interleaved order at each point:
%       [q1,q2,q3,q4,q5,v1,v2,v3].
    if ndims(q) ~= 3 || size(q, 3) ~= 5
        error('BE2_pack_unknown_qv:InvalidQ', 'q must be Ny-by-Nx-by-5.');
    end
    if ndims(v) ~= 3 || size(v, 3) ~= 3
        error('BE2_pack_unknown_qv:InvalidV', 'v must be Ny-by-Nx-by-3.');
    end
    if size(q, 1) ~= size(v, 1) || size(q, 2) ~= size(v, 2)
        error('BE2_pack_unknown_qv:SizeMismatch', 'q and v grid sizes must match.');
    end

    Ny = size(q, 1);
    Nx = size(q, 2);
    N = Ny * Nx;
    Uvec = zeros(8 * N, 1);

    for comp = 1:5
        page = q(:, :, comp);
        Uvec(comp:8:end) = page(:);
    end
    for comp = 1:3
        page = v(:, :, comp);
        Uvec(5 + comp:8:end) = page(:);
    end
end
