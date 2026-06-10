function qv = BE_pack_state_legendre(Q, V)
%BE_PACK_STATE_LEGENDRE  Pack n-by-n Q and velocity fields into state vector.
    [n1, n2, depthQ] = size(Q);
    if depthQ ~= 5
        error('BE_pack_state_legendre:InvalidQ', 'Q must be n-by-n-by-5.');
    end
    if ~isequal(size(V), [n1, n2, 3])
        error('BE_pack_state_legendre:InvalidV', 'V must be n-by-n-by-3.');
    end

    qv = zeros(8 * n1 * n2, 1);
    for comp = 1:5
        tmp = Q(:, :, comp);
        qv(comp:8:end) = tmp(:);
    end
    for comp = 1:3
        tmp = V(:, :, comp);
        qv(5 + comp:8:end) = tmp(:);
    end
end
