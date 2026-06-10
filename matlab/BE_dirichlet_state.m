function state = BE_dirichlet_state(ops, bc, t)
    % Evaluate general, possibly nonhomogeneous, Dirichlet data on all nodes.
    %
    % The returned vector is a full 8-component state on every collocation
    % node. Boundary enforcement is done later by selecting only boundary
    % rows. Keeping a full state here avoids separate code paths for each
    % component and guarantees that Q and velocity use the same boundary mask.

    n = ops.n;
    N = n * n;

    Q = bc.q(ops.X, ops.Y, t);
    V = bc.v(ops.X, ops.Y, t);

    validate_field(Q, n, 5, 'bc.q');
    validate_field(V, n, 3, 'bc.v');

    state = zeros(8 * N, 1);

    for comp = 1:5
        temp = Q(:, :, comp);
        state(comp:8:end) = temp(:);
    end

    for comp = 1:3
        temp = V(:, :, comp);
        state(5 + comp:8:end) = temp(:);
    end
end

function validate_field(F, n, depth, name)
    if ~isnumeric(F) || ~isequal(size(F), [n, n, depth])
        error('%s must return an n-by-n-by-%d numeric array.', name, depth);
    end
end
