function dump_local_closure_tests(outdir)
%DUMP_LOCAL_CLOSURE_TESTS Generate deterministic MATLAB local-closure data.
%
% The output is plain text so the C++ regression test does not need MAT/HDF5
% dependencies. Each row contains:
%   q1..q5, a1..a3, M row-major, M_inv row-major, m4P row-major, Q4 row-major.

if nargin < 1
    outdir = fullfile('tests', 'data');
end
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

rng(1);
num = 20;
path = fullfile(outdir, 'local_closure_reference.txt');
fid = fopen(path, 'w');
assert(fid > 0, 'cannot open %s', path);
cleanup = onCleanup(@() fclose(fid));

fprintf(fid, '%d\n', num);
for k = 1:num
    A = randn(3);
    A = 0.5*(A+A');
    A = A - trace(A)/3*eye(3);
    lam = eig(A);
    scale = 0.15 / max(abs(lam));
    Q = scale*A;

    q1 = 3/2*Q(1,1);
    q2 = Q(2,2) + q1/3;
    q3 = 2*Q(1,2);
    q4 = 2*Q(1,3);
    q5 = 2*Q(2,3);

    [eig_vec, eig_val] = eig(Q);
    [eig_diag, order] = sort(diag(eig_val), 'descend');
    eig_vec = eig_vec(:, order);
    eig_val = diag(eig_diag);

    [M, M_inv, m4P, Q4, a_now] = M4tensor_Q(eig_val, eig_vec, zeros(3,1), 1);

    fprintf(fid, '%.17e %.17e %.17e %.17e %.17e ', q1, q2, q3, q4, q5);
    fprintf(fid, '%.17e %.17e %.17e ', a_now(1), a_now(2), a_now(3));
    write_matrix_row_major(fid, M);
    write_matrix_row_major(fid, M_inv);
    write_matrix_row_major(fid, m4P);
    write_matrix_row_major(fid, Q4);
    fprintf(fid, '\n');
end

fprintf('wrote %s\n', path);
end

function write_matrix_row_major(fid, A)
for i = 1:5
    for j = 1:5
        fprintf(fid, '%.17e ', A(i,j));
    end
end
end
