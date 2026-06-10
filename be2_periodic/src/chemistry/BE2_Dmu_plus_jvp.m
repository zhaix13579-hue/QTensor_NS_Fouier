function Dmu_h = BE2_Dmu_plus_jvp(q, h, ops, params, opts)
%BE2_DMU_PLUS_JVP Analytic directional derivative of BE2_mu_plus.
%   Dmu_h = BE2_DMU_PLUS_JVP(q, h, ops, params, opts) evaluates
%
%       D BE2_mu_plus(q)[h]
%
%   for q-only five-component fields.  q and h may be Ny-by-Nx-by-5 fields
%   or interleaved packed vectors with component ordering q(1:5:end)=q1(:),
%   ..., q(5:5:end)=q5(:).  The result follows h's shape convention.
%
%   This is an analytic product-rule implementation migrated from the
%   Partial_mu block in matlab/Jacobi_G_legendre.m.  No finite-difference
%   approximation is used in this production path.
    if nargin < 4 || isempty(params)
        params = struct();
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);

    c21 = params.c21;
    c22 = params.c22;
    c24 = params.c24;
    if opts.debug_c24_zero
        c24 = 0;
    end

    [Q, ~] = q_to_field(q, ops, 'q');
    [H, h_shape] = q_to_field(h, ops, 'h');

    [Qx, Qy, Qxx, Qxy, Qyy] = q_derivatives(Q, ops);
    [Hx, Hy, Hxx, Hxy, Hyy] = q_derivatives(H, ops);

    qv = reshape(Q, [], 5);
    hv = reshape(H, [], 5);
    qx = reshape(Qx, [], 5); qy = reshape(Qy, [], 5);
    qxx = reshape(Qxx, [], 5); qxy = reshape(Qxy, [], 5); qyy = reshape(Qyy, [], 5);
    hx = reshape(Hx, [], 5); hy = reshape(Hy, [], 5);
    hxx = reshape(Hxx, [], 5); hxy = reshape(Hxy, [], 5); hyy = reshape(Hyy, [], 5);

    qvec = field_to_vec(Q);
    hvec = field_to_vec(H);
    xiw = entropy_hessian_jvp(qvec, hvec);
    D = reshape(xiw, 5, []).';

    basis = [2/3, 2, 1/2, 1/2, 1/2];
    lap_q = qxx + qyy;
    lap_h = hxx + hyy;

    Sx = zeros(size(qv, 1), 1);
    Sy = zeros(size(qv, 1), 1);
    Sxy = zeros(size(qv, 1), 1);
    dSx = zeros(size(qv, 1), 1);
    dSy = zeros(size(qv, 1), 1);
    dSxy = zeros(size(qv, 1), 1);
    for comp = 1:5
        Sx = Sx + basis(comp) .* qx(:, comp) .* qx(:, comp);
        Sy = Sy + basis(comp) .* qy(:, comp) .* qy(:, comp);
        Sxy = Sxy + basis(comp) .* qx(:, comp) .* qy(:, comp);
        dSx = dSx + 2 * basis(comp) .* qx(:, comp) .* hx(:, comp);
        dSy = dSy + 2 * basis(comp) .* qy(:, comp) .* hy(:, comp);
        dSxy = dSxy + basis(comp) .* (hx(:, comp) .* qy(:, comp) + qx(:, comp) .* hy(:, comp));
    end
    S = Sx + Sy;
    dS = dSx + dSy;

    for comp = 1:5
        D(:, comp) = D(:, comp) ...
            - basis(comp) * (c21 + 1/3 * c24) .* lap_h(:, comp) ...
            - c22 .* c22_linear_jvp(comp, hxx, hxy, hyy) ...
            - basis(comp) * c24 .* A_jvp(comp, qv, qx, qy, qxx, qxy, qyy, hv, hx, hy, hxx, hxy, hyy) ...
            + c24 .* c24_gradient_jvp(comp, dSx, dSy, dSxy) ...
            + basis(comp) * c24 .* hv(:, comp) ...
            - basis(comp) * c24 .* (lap_h(:, comp) .* S + lap_q(:, comp) .* dS) ...
            - 2 * basis(comp) * c24 .* B_jvp(comp, basis, qx, qy, qxx, qxy, qyy, hx, hy, hxx, hxy, hyy);
    end

    Dmu_h = vec_to_like(reshape(D.', [], 1), ops, h_shape);
end

function term = c22_linear_jvp(comp, hxx, hxy, hyy)
    switch comp
        case 1
            term = 4/9 .* hxx(:, 1) + 1/9 .* hyy(:, 1) - 1/3 .* hyy(:, 2) + 1/6 .* hxy(:, 3);
        case 2
            term = -1/3 .* hyy(:, 1) + hyy(:, 2) + 1/2 .* hxy(:, 3);
        case 3
            term = 1/6 .* hxy(:, 1) + 1/2 .* hxy(:, 2) + 1/4 .* hxx(:, 3) + 1/4 .* hyy(:, 3);
        case 4
            term = 1/4 .* hxx(:, 4) + 1/4 .* hxy(:, 5);
        case 5
            term = 1/4 .* hxy(:, 4) + 1/4 .* hyy(:, 5);
        otherwise
            error('BE2_Dmu_plus_jvp:InvalidComponent', 'component must be 1..5.');
    end
end

function term = c24_gradient_jvp(comp, dSx, dSy, dSxy)
    switch comp
        case 1
            term = 1/3 .* dSx - 1/6 .* dSy;
        case 2
            term = 1/2 .* dSy;
        case 3
            term = 1/2 .* dSxy;
        otherwise
            term = zeros(size(dSx));
    end
end

function dA = A_jvp(comp, q, qx, qy, qxx, qxy, qyy, h, hx, hy, hxx, hxy, hyy)
    dA = 2/3 .* (hx(:, 1) .* qx(:, comp) + qx(:, 1) .* hx(:, comp)) ...
        - 1/3 .* (hy(:, 1) .* qy(:, comp) + qy(:, 1) .* hy(:, comp)) ...
        + 2/3 .* (h(:, 1) .* qxx(:, comp) + q(:, 1) .* hxx(:, comp)) ...
        - 1/3 .* (h(:, 1) .* qyy(:, comp) + q(:, 1) .* hyy(:, comp)) ...
        + 1/2 .* (hx(:, 3) .* qy(:, comp) + qx(:, 3) .* hy(:, comp)) ...
        + 1/2 .* (hy(:, 3) .* qx(:, comp) + qy(:, 3) .* hx(:, comp)) ...
        + hy(:, 2) .* qy(:, comp) + qy(:, 2) .* hy(:, comp) ...
        + h(:, 2) .* qyy(:, comp) + q(:, 2) .* hyy(:, comp) ...
        + h(:, 3) .* qxy(:, comp) + q(:, 3) .* hxy(:, comp);
end

function dB = B_jvp(comp, basis, qx, qy, qxx, qxy, qyy, hx, hy, hxx, hxy, hyy)
    dB = zeros(size(qx, 1), 1);
    for other = 1:5
        dB = dB + basis(other) .* G_jvp(comp, other, qx, qy, qxx, qxy, qyy, hx, hy, hxx, hxy, hyy);
    end
end

function dG = G_jvp(a, b, qx, qy, qxx, qxy, qyy, hx, hy, hxx, hxy, hyy)
    dG = hx(:, a) .* qx(:, b) .* qxx(:, b) ...
        + qx(:, a) .* hx(:, b) .* qxx(:, b) ...
        + qx(:, a) .* qx(:, b) .* hxx(:, b) ...
        + hx(:, a) .* qy(:, b) .* qxy(:, b) ...
        + qx(:, a) .* hy(:, b) .* qxy(:, b) ...
        + qx(:, a) .* qy(:, b) .* hxy(:, b) ...
        + hy(:, a) .* qx(:, b) .* qxy(:, b) ...
        + qy(:, a) .* hx(:, b) .* qxy(:, b) ...
        + qy(:, a) .* qx(:, b) .* hxy(:, b) ...
        + hy(:, a) .* qy(:, b) .* qyy(:, b) ...
        + qy(:, a) .* hy(:, b) .* qyy(:, b) ...
        + qy(:, a) .* qy(:, b) .* hyy(:, b);
end

function xiw = entropy_hessian_jvp(q, h)
    if numel(q) ~= numel(h) || mod(numel(q), 5) ~= 0
        error('BE2_Dmu_plus_jvp:EntropySizeMismatch', 'q and h must be same-length 5-component packed vectors.');
    end
    xiw = Quasi_entropy2_dec2(q(:)) * h(:);
end

function [Q, shape] = q_to_field(q, ops, name)
    npts = ops.Nx * ops.Ny;
    if isvector(q)
        if numel(q) ~= 5 * npts
            error('BE2_Dmu_plus_jvp:SizeMismatch', 'packed %s must have length 5*Nx*Ny.', name);
        end
        cols = zeros(npts, 5);
        qcol = q(:);
        for comp = 1:5
            cols(:, comp) = qcol(comp:5:end);
        end
        Q = reshape(cols, ops.Ny, ops.Nx, 5);
        shape = struct('kind', 'vector', 'is_row', isrow(q));
    elseif ndims(q) == 3 && isequal(size(q), [ops.Ny, ops.Nx, 5])
        Q = q;
        shape = struct('kind', 'field', 'is_row', false);
    else
        error('BE2_Dmu_plus_jvp:SizeMismatch', '%s must be Ny-by-Nx-by-5 or a 5*Nx*Ny packed vector.', name);
    end
end

function [Qx, Qy, Qxx, Qxy, Qyy] = q_derivatives(Q, ops)
    [Qx, Qy] = BE2_periodic_derivatives(Q, ops);
    [Qxx, Qxy] = BE2_periodic_derivatives(Qx, ops);
    [~, Qyy] = BE2_periodic_derivatives(Qy, ops);
end

function qvec = field_to_vec(Q)
    cols = reshape(Q, [], 5);
    qvec = reshape(cols.', [], 1);
end

function out = vec_to_like(qvec, ops, shape)
    cols = reshape(qvec, 5, []).';
    F = reshape(cols, ops.Ny, ops.Nx, 5);
    if strcmp(shape.kind, 'field')
        out = F;
    else
        out = qvec;
        if shape.is_row
            out = out.';
        end
    end
end
