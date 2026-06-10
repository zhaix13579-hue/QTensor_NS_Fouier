function rows = BE_state_boundary_indices(ops_or_n, comps)
    % Return state-vector row indices located on the physical boundary.
    %
    % State ordering at node r is [q1,q2,q3,q4,q5,v1,v2,v3].

    if isstruct(ops_or_n)
        n = ops_or_n.n;
        boundary_nodes = ops_or_n.boundary_nodes;
    else
        n = ops_or_n;
        boundary_mask = false(n, n);
        boundary_mask(1, :) = true;
        boundary_mask(end, :) = true;
        boundary_mask(:, 1) = true;
        boundary_mask(:, end) = true;
        boundary_nodes = find(boundary_mask(:));
    end

    if nargin < 2 || isempty(comps)
        comps = 1:8;
    end

    rows = zeros(numel(comps) * numel(boundary_nodes), 1);

    for k = 1:numel(comps)
        rows(k:numel(comps):end) = comps(k) + 8 * (boundary_nodes - 1);
    end
end
