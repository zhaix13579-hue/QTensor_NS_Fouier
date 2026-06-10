function q = BE_apply_dirichlet_state(q, bc_state, ops, comps)
    % Replace boundary components by the prescribed Dirichlet values.
    %
    % In the nonlinear residual, these components are constrained through
    % rows q_i - g_i(t) = 0. During line search and after pressure correction
    % we reapply the same values so iterates stay on the affine Dirichlet
    % constraint manifold.

    if nargin < 4 || isempty(comps)
        comps = 1:8;
    end

    rows = BE_state_boundary_indices(ops, comps);
    q(rows) = bc_state(rows);
end
