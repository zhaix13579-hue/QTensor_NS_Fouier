function [mesh_eigenvalue, mesh_eigenvector] = BE_eigenframe_from_state(qv, n)
%BE_EIGENFRAME_FROM_STATE  Fast eigenvalue/eigenvector extraction for Q.
%
% This replaces calls of the form
%     [Q2tensor, mesh_eigenvalue, mesh_eigenvector] = Eigenvector(qv,n)
% when Q2tensor is not used.  It avoids allocating an n-by-n cell array of
% full Q tensors and constructs each 3-by-3 matrix directly from the five
% Q-coefficients.
    N = n * n;
    if numel(qv) ~= 8 * N
        error('BE_eigenframe_from_state:SizeMismatch', ...
            'qv must have length 8*n*n.');
    end

    mesh_eigenvalue = cell(n, n);
    mesh_eigenvector = cell(n, n);

    for k = 1:N
        q1 = qv(8*k - 7);
        q2 = qv(8*k - 6);
        q3 = qv(8*k - 5);
        q4 = qv(8*k - 4);
        q5 = qv(8*k - 3);

        Q = [ 2*q1/3,       q3/2,          q4/2; ...
              q3/2,         q2 - q1/3,     q5/2; ...
              q4/2,         q5/2,         -q2 - q1/3 ];

        [eig_vec, eig_val] = eig(Q);
        [eig_diag, order] = sort(diag(eig_val), 'descend');
        mesh_eigenvector{k} = eig_vec(:, order);
        mesh_eigenvalue{k} = diag(eig_diag);
    end
end
