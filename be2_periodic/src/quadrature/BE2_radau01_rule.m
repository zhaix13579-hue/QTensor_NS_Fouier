function [s, w] = BE2_radau01_rule(nq)
%BE2_RADAU01_RULE Right Gauss-Radau rule on [0,1].
    if nargin < 1 || isempty(nq)
        nq = 5;
    end
    if nq < 1 || nq ~= floor(nq)
        error('BE2_radau01_rule:InvalidNq', 'nq must be a positive integer.');
    end

    if nq == 1
        s = 1;
        w = 1;
        return;
    end

    Pn = legendre_coeff_desc(nq);
    Pm = legendre_coeff_desc(nq - 1);
    Pm = pad_left(Pm, numel(Pn));
    poly = Pn - Pm;
    r = roots(poly);
    r = real(r(abs(imag(r)) < 1.0e-10));
    r = sort(r(:));
    interior = r(r < 1 - 1.0e-9);
    if numel(interior) < nq - 1
        error('BE2_radau01_rule:RootFailure', 'failed to compute Radau nodes.');
    end
    interior = interior(1:nq-1);

    x = [interior; 1];
    s = 0.5 * (x + 1);
    s = sort(s);
    s(end) = 1;

    w = lagrange_weights_01(s);
    w = w / sum(w);
end

function c = legendre_coeff_desc(n)
    if n == 0
        c = 1;
        return;
    elseif n == 1
        c = [1, 0];
        return;
    end

    Pkm1 = 1;
    Pk = [1, 0];
    for k = 1:n-1
        xPk = [Pk, 0];
        Pkm1_pad = pad_left(Pkm1, numel(xPk));
        Pkp1 = ((2*k + 1) * xPk - k * Pkm1_pad) / (k + 1);
        Pkm1 = Pk;
        Pk = Pkp1;
    end
    c = Pk;
end

function out = pad_left(c, n)
    out = zeros(1, n);
    out(n - numel(c) + 1:end) = c;
end

function w = lagrange_weights_01(nodes)
    m = numel(nodes);
    w = zeros(m, 1);
    for i = 1:m
        other = nodes;
        other(i) = [];
        denom = prod(nodes(i) - other);
        coeff = poly_from_roots_desc(other) / denom;
        deg = numel(coeff) - 1;
        integ = 0;
        for k = 1:numel(coeff)
            power = deg - (k - 1);
            integ = integ + coeff(k) / (power + 1);
        end
        w(i) = integ;
    end
end

function coeff = poly_from_roots_desc(r)
    coeff = 1;
    for j = 1:numel(r)
        coeff = conv(coeff, [1, -r(j)]);
    end
end
