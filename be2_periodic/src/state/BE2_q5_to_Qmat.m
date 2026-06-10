function Q = BE2_q5_to_Qmat(q)
%BE2_Q5_TO_QMAT Convert five Q components to symmetric traceless matrices.
%   q can be a 5-vector or an array whose last dimension has length 5.
%   A field Ny-by-Nx-by-5 returns Ny-by-Nx-by-3-by-3.
    if isvector(q)
        if numel(q) ~= 5
            error('BE2_q5_to_Qmat:InvalidVector', 'q vector must have length 5.');
        end
        q = q(:);
        Q = [ 2/3*q(1),       1/2*q(3),          1/2*q(4); ...
              1/2*q(3),       q(2) - 1/3*q(1),  1/2*q(5); ...
              1/2*q(4),       1/2*q(5),        -q(2) - 1/3*q(1) ];
        return;
    end

    nd = ndims(q);
    sz = size(q);
    if sz(end) ~= 5
        error('BE2_q5_to_Qmat:InvalidField', 'last dimension of q must have length 5.');
    end

    prefix = sz(1:end-1);
    Q = zeros([prefix, 3, 3]);

    q1 = pick_last(q, 1);
    q2 = pick_last(q, 2);
    q3 = pick_last(q, 3);
    q4 = pick_last(q, 4);
    q5 = pick_last(q, 5);

    Q = put_mat(Q, 1, 1,  2/3*q1);
    Q = put_mat(Q, 1, 2,  1/2*q3);
    Q = put_mat(Q, 1, 3,  1/2*q4);
    Q = put_mat(Q, 2, 1,  1/2*q3);
    Q = put_mat(Q, 2, 2,  q2 - 1/3*q1);
    Q = put_mat(Q, 2, 3,  1/2*q5);
    Q = put_mat(Q, 3, 1,  1/2*q4);
    Q = put_mat(Q, 3, 2,  1/2*q5);
    Q = put_mat(Q, 3, 3, -q2 - 1/3*q1);

    if nd < 2
        Q = reshape(Q, [prefix, 3, 3]);
    end
end

function x = pick_last(a, k)
    subs = repmat({':'}, 1, ndims(a));
    subs{end} = k;
    x = a(subs{:});
end

function A = put_mat(A, i, j, value)
    subs = repmat({':'}, 1, ndims(A));
    subs{end-1} = i;
    subs{end} = j;
    A(subs{:}) = value;
end

