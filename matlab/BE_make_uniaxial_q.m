function Q = BE_make_uniaxial_q(s, n1, n2, n3)
%BE_MAKE_UNIAXIAL_Q  Pack uniaxial Q coefficients from scalar order/director.
    if isscalar(s)
        s = s + zeros(size(n1));
    end
    if isscalar(n1)
        n1 = n1 + zeros(size(s));
    end
    if isscalar(n2)
        n2 = n2 + zeros(size(s));
    end
    if isscalar(n3)
        n3 = n3 + zeros(size(s));
    end

    normn = sqrt(n1 .^ 2 + n2 .^ 2 + n3 .^ 2);
    if any(normn(:) <= 0)
        error('BE_make_uniaxial_q:ZeroDirector', 'Director norm must be positive.');
    end

    n1 = n1 ./ normn;
    n2 = n2 ./ normn;
    n3 = n3 ./ normn;

    Q11 = s .* (n1 .^ 2 - 1 / 3);
    Q12 = s .* (n1 .* n2);
    Q13 = s .* (n1 .* n3);
    Q22 = s .* (n2 .^ 2 - 1 / 3);
    Q23 = s .* (n2 .* n3);

    Q = zeros([size(s), 5]);
    Q(:, :, 1) = 3 / 2 * Q11;
    Q(:, :, 2) = Q22 + 1 / 3 * Q(:, :, 1);
    Q(:, :, 3) = 2 * Q12;
    Q(:, :, 4) = 2 * Q13;
    Q(:, :, 5) = 2 * Q23;
end
