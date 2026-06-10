function gQmu = BE2_gradQ_dot_mu_periodic(q, mu, ops, params, opts)
%BE2_GRADQ_DOT_MU_PERIODIC Compute the weighted grad(Q) · mu momentum term.
%   q and mu are Ny-by-Nx-by-5.  The contraction uses the Frobenius weights
%   induced by the five-component Q basis:
%       Lambda = [2/3, 2, 1/2, 1/2, 1/2].
%   Thus component i is sum_alpha Lambda_alpha * partial_i(q_alpha) * mu_alpha.
    if nargin < 4 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 5 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    validate_qfield(q, ops, 'q');
    validate_qfield(mu, ops, 'mu');

    lambda = reshape([2/3, 2, 1/2, 1/2, 1/2], 1, 1, 5);
    [qx, qy] = BE2_periodic_derivatives(q, ops);

    gQmu = zeros(ops.Ny, ops.Nx, 3);
    gQmu(:, :, 1) = sum(lambda .* qx .* mu, 3);
    gQmu(:, :, 2) = sum(lambda .* qy .* mu, 3);
end

function validate_qfield(q, ops, name)
    if ndims(q) ~= 3 || ~isequal(size(q), [ops.Ny, ops.Nx, 5])
        error('BE2_gradQ_dot_mu_periodic:InvalidQField', ...
            '%s must be Ny-by-Nx-by-5.', name);
    end
end
