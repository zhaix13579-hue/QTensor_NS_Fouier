function qvec = BE2_pack_qfield(q)
%BE2_PACK_QFIELD Pack a Ny-by-Nx-by-5 q-field into interleaved q-only form.
%   qvec has grid-major interleaved ordering:
%       qvec(1:5:end) = q1(:), ..., qvec(5:5:end) = q5(:).
    if ndims(q) ~= 3 || size(q, 3) ~= 5
        error('BE2_pack_qfield:InvalidQ', 'q must be Ny-by-Nx-by-5.');
    end

    cols = reshape(q, [], 5);
    qvec = reshape(cols.', [], 1);
end
