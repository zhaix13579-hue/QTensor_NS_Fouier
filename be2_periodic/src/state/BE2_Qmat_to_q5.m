function q = BE2_Qmat_to_q5(Q)
%BE2_QMAT_TO_Q5 Convert symmetric traceless Q matrices to five components.
%   Q can be 3-by-3 or an array whose last two dimensions are 3-by-3.
    if ismatrix(Q) && isequal(size(Q), [3, 3])
        q1 = 3/2 * Q(1, 1);
        q = [ q1; ...
              Q(2, 2) + 1/3*q1; ...
              2*Q(1, 2); ...
              2*Q(1, 3); ...
              2*Q(2, 3) ];
        return;
    end

    nd = ndims(Q);
    sz = size(Q);
    if nd < 3 || sz(end-1) ~= 3 || sz(end) ~= 3
        error('BE2_Qmat_to_q5:InvalidField', 'last two dimensions of Q must be 3-by-3.');
    end

    prefix = sz(1:end-2);
    q = zeros([prefix, 5]);

    Q11 = pick_mat(Q, 1, 1);
    Q12 = pick_mat(Q, 1, 2);
    Q13 = pick_mat(Q, 1, 3);
    Q22 = pick_mat(Q, 2, 2);
    Q23 = pick_mat(Q, 2, 3);

    q1 = 3/2 * Q11;
    q = put_last(q, 1, q1);
    q = put_last(q, 2, Q22 + 1/3*q1);
    q = put_last(q, 3, 2*Q12);
    q = put_last(q, 4, 2*Q13);
    q = put_last(q, 5, 2*Q23);
end

function x = pick_mat(A, i, j)
    subs = repmat({':'}, 1, ndims(A));
    subs{end-1} = i;
    subs{end} = j;
    x = A(subs{:});
end

function A = put_last(A, k, value)
    subs = repmat({':'}, 1, ndims(A));
    subs{end} = k;
    A(subs{:}) = value;
end

