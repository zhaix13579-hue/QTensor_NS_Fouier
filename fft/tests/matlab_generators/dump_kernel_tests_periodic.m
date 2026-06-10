function dump_kernel_tests_periodic(outdir)
%DUMP_KERNEL_TESTS_PERIODIC Dump periodic nu_plus/nu_minus reference data.
%
% The file is plain text and uses C++ row-major grid ordering for all vectors
% written to disk. MATLAB computations are still performed in the native
% column-major layout expected by nu_plus.m and nu_minus.m.

if nargin < 1
    outdir = fullfile('tests', 'data');
end
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

rng(1);
n = 4;
Length = 2*pi;
dt = 1e-3;
c02 = 13.111739244;
c21 = 1.6e-3;
c22 = 2.0e-3;
c24 = 1.5e-3;
rhos = 1.0;
eta = 1.0;

x = -Length/2 + (0:n-1)/n*Length;
[X, Y] = meshgrid(x, x);

q1_old = 0.15 + 0.02*sin(X).*cos(Y);
q2_old = 0.01*cos(2*X);
q3_old = 0.02*sin(Y);
q4_old = 0.01*cos(X+Y);
q5_old = 0.015*sin(X-Y);
v1_old = 0.05*sin(Y);
v2_old = 0.05*cos(X);
v3_old = 0.01*sin(X+Y);

q1_new = q1_old + 1.0e-3*cos(X-2*Y);
q2_new = q2_old + 8.0e-4*sin(X+Y);
q3_new = q3_old + 7.0e-4*cos(2*X-Y);
q4_new = q4_old + 6.0e-4*sin(X-2*Y);
q5_new = q5_old + 5.0e-4*cos(X+2*Y);
v1_new = v1_old + 2.0e-4*cos(X);
v2_new = v2_old + 2.0e-4*sin(Y);
v3_new = v3_old;

qv_old_col = interleaved_col_major({q1_old,q2_old,q3_old,q4_old,q5_old,v1_old,v2_old,v3_old});
qv_new_col = interleaved_col_major({q1_new,q2_new,q3_new,q4_new,q5_new,v1_new,v2_new,v3_new});
q5_new_col = interleaved_col_major({q1_new,q2_new,q3_new,q4_new,q5_new});

nu_p = nu_plus(q5_new_col, n, Length, c21, c22, c24);
nu_m = nu_minus(qv_old_col, n, Length, c02, c24);

[~, mesh_eigval, mesh_eigvec] = Eigenvector(qv_old_col, n);
M_blocks = zeros(25, n*n);
m4P_blocks = zeros(25, n*n);
Q4_blocks = zeros(25, n*n);
for k = 1:n*n
    [M, ~, m4P, Q4, ~] = M4tensor_Q(mesh_eigval{k}, mesh_eigvec{k}, zeros(3,1), 1);
    M_blocks(:, k) = row_major_matrix(M);
    m4P_blocks(:, k) = row_major_matrix(m4P);
    Q4_blocks(:, k) = row_major_matrix(Q4);
end

path = fullfile(outdir, 'kernel_periodic_n4_seed1.txt');
fid = fopen(path, 'w');
assert(fid > 0, 'cannot open %s', path);
cleanup = onCleanup(@() fclose(fid));

fprintf(fid, 'BE_KERNEL_TEST_V1\n');
fprintf(fid, 'case periodic_n4_seed1\n');
fprintf(fid, 'n %d\n', n);
fprintf(fid, 'components 8\n');
fprintf(fid, 'Length %.17e\n', Length);
fprintf(fid, 'dt %.17e\n', dt);
fprintf(fid, 'params %.17e %.17e %.17e %.17e %.17e %.17e\n', c02, c21, c22, c24, rhos, eta);

write_named_vector(fid, 'qv_old', interleaved_row_major({q1_old,q2_old,q3_old,q4_old,q5_old,v1_old,v2_old,v3_old}));
write_named_vector(fid, 'qv_new', interleaved_row_major({q1_new,q2_new,q3_new,q4_new,q5_new,v1_new,v2_new,v3_new}));
write_named_vector(fid, 'M_blocks', blocks_col_to_row_major(M_blocks, n));
write_named_vector(fid, 'm4P_blocks', blocks_col_to_row_major(m4P_blocks, n));
write_named_vector(fid, 'Q4_blocks', blocks_col_to_row_major(Q4_blocks, n));
write_named_vector(fid, 'nu_plus', interleaved5_reference_row_major(nu_p, n));
write_named_vector(fid, 'nu_minus', interleaved5_reference_row_major(nu_m, n));

fprintf('wrote %s\n', path);
end

function v = interleaved_col_major(fields)
n = numel(fields{1});
components = numel(fields);
v = zeros(components*n, 1);
for a = 1:components
    v(a:components:end) = fields{a}(:);
end
end

function v = interleaved_row_major(fields)
n = numel(fields{1});
components = numel(fields);
v = zeros(components*n, 1);
for a = 1:components
    A = fields{a}.';
    v(a:components:end) = A(:);
end
end

function v = interleaved5_reference_row_major(ref, n)
fields = cell(1,5);
for a = 1:5
    A = zeros(n,n);
    A(:) = ref(a:5:end);
    fields{a} = A;
end
v = interleaved_row_major(fields);
end

function v = row_major_matrix(A)
B = A.';
v = B(:);
end

function v = blocks_col_to_row_major(blocks, n)
v = zeros(numel(blocks), 1);
pos = 1;
for y = 1:n
    for x = 1:n
        k = y + (x-1)*n;
        v(pos:pos+24) = blocks(:, k);
        pos = pos + 25;
    end
end
end

function write_named_vector(fid, name, v)
fprintf(fid, '%s\n', name);
fprintf(fid, '%.17e ', v);
fprintf(fid, '\n');
end
