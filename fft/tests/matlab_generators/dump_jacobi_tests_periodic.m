function dump_jacobi_tests_periodic(outdir)
%DUMP_JACOBI_TESTS_PERIODIC Dump periodic analytic Jacobi_G action.

if nargin < 1
    outdir = fullfile('tests', 'data');
end
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

n = 4;
Length = 2*pi;
dt = 1e-3;
c02 = 13.111739244;
c21 = 1.6e-3;
c22 = 2.0e-3;
c24 = 1.5e-3;
rhos = 1.0;
eta = 1.0;

[X, Y] = meshgrid((0:n-1)*Length/n, (0:n-1)*Length/n);

q1_old = 0.120 + 0.009*sin(X).*cos(Y);
q2_old = 0.006*cos(X - Y);
q3_old = 0.007*sin(Y) + 0.003*cos(X + Y);
q4_old = 0.005*cos(X - Y);
q5_old = 0.004*sin(X + Y);
v1_old = 0.024*sin(Y) + 0.006*cos(X + Y);
v2_old = 0.019*cos(X) - 0.005*sin(X - Y);
v3_old = 0.005*sin(X + Y);

q1_new = q1_old + 1.5e-4*cos(X-Y);
q2_new = q2_old + 1.2e-4*sin(X+Y);
q3_new = q3_old + 1.0e-4*cos(2*X-Y);
q4_new = q4_old + 0.9e-4*sin(X-Y);
q5_new = q5_old + 0.8e-4*cos(X+2*Y);
v1_new = v1_old + 1.2e-3*sin(2*X-Y);
v2_new = v2_old + 1.0e-3*cos(X+2*Y);
v3_new = v3_old + 0.8e-3*cos(2*X-Y);

w1 = 0.011*cos(X+Y);
w2 = 0.009*sin(X-Y);
w3 = 0.010*cos(2*X+Y);
w4 = 0.008*sin(2*X-Y);
w5 = 0.007*cos(X-2*Y);
wv1 = 0.013*sin(X) + 0.004*cos(Y);
wv2 = 0.012*cos(Y) - 0.003*sin(X+Y);
wv3 = 0.006*sin(X-Y);
p = 0.010*sin(X+Y) + 0.003*cos(X-Y);

q_old_col = interleaved_col_major({q1_old,q2_old,q3_old,q4_old,q5_old,v1_old,v2_old,v3_old});
q_new_col = interleaved_col_major({q1_new,q2_new,q3_new,q4_new,q5_new,v1_new,v2_new,v3_new});
w_col = interleaved_col_major({w1,w2,w3,w4,w5,wv1,wv2,wv3});

[~, mesh_eigval, mesh_eigvec] = Eigenvector(q_old_col, n);
N = n*n;
M_vals = zeros(25, N);
m4P_vals = zeros(25, N);
Q4_vals = zeros(25, N);
for k = 1:N
    [M, ~, m4P, Q4, ~] = M4tensor_Q(mesh_eigval{k}, mesh_eigvec{k}, zeros(3,1), 1);
    M_vals(:, k) = M(:);
    m4P_vals(:, k) = m4P(:);
    Q4_vals(:, k) = Q4(:);
end
M_block = BE_block5_create(M_vals, n, 'M_stage_p10_jacobi');
m4P_block = BE_block5_create(m4P_vals, n, 'm4P_stage_p10_jacobi');
Q4_block = BE_block5_create(Q4_vals, n, 'Q4_stage_p10_jacobi');

b_left = b_left_vec(q_new_col, q_old_col, n, Length, c21, c22, c24, dt, M_block, m4P_block, Q4_block, rhos, eta);
b_right = b_right_vec(q_old_col, p(:), n, Length, M_block, c02, c24, dt, m4P_block, rhos);
residual_base = b_left - b_right;
jacobi_g_w = Jacobi_G(w_col, q_new_col, q_old_col, Length, c21, c22, c24, rhos, n, M_block, m4P_block, Q4_block, dt, eta);

path = fullfile(outdir, 'jacobi_periodic_n4_seed9.txt');
fid = fopen(path, 'w');
assert(fid > 0, 'cannot open %s', path);
cleanup = onCleanup(@() fclose(fid));

fprintf(fid, 'BE_JACOBI_PERIODIC_TEST_V1\n');
fprintf(fid, 'case periodic_jacobi_n4_seed9\n');
fprintf(fid, 'n %d\n', n);
fprintf(fid, 'components 8\n');
fprintf(fid, 'Length %.17e\n', Length);
fprintf(fid, 'dt %.17e\n', dt);
fprintf(fid, 'params %.17e %.17e %.17e %.17e %.17e %.17e\n', c02, c21, c22, c24, rhos, eta);

write_section(fid, 'q_old', interleaved_row_major({q1_old,q2_old,q3_old,q4_old,q5_old,v1_old,v2_old,v3_old}));
write_section(fid, 'q_new', interleaved_row_major({q1_new,q2_new,q3_new,q4_new,q5_new,v1_new,v2_new,v3_new}));
write_section(fid, 'p', field_col_to_row_major(p(:), n));
write_section(fid, 'w', interleaved_row_major({w1,w2,w3,w4,w5,wv1,wv2,wv3}));
write_section(fid, 'M_blocks', blocks_col_to_row_major(M_vals, n));
write_section(fid, 'm4P_blocks', blocks_col_to_row_major(m4P_vals, n));
write_section(fid, 'Q4_blocks', blocks_col_to_row_major(Q4_vals, n));
write_section(fid, 'residual_base', interleaved8_reference_row_major(residual_base, n));
write_section(fid, 'jacobi_g_w', interleaved8_reference_row_major(jacobi_g_w, n));

fprintf('wrote %s\n', path);
fprintf('jacobi_g_w norm %.16e\n', norm(jacobi_g_w, 2));
end

function v = interleaved_col_major(fields)
nvalues = numel(fields{1});
components = numel(fields);
v = zeros(components*nvalues, 1);
for a = 1:components
    v(a:components:end) = fields{a}(:);
end
end

function v = interleaved_row_major(fields)
nvalues = numel(fields{1});
components = numel(fields);
v = zeros(components*nvalues, 1);
for a = 1:components
    A = fields{a}.';
    v(a:components:end) = A(:);
end
end

function v = interleaved8_reference_row_major(ref, n)
fields = cell(1,8);
for a = 1:8
    A = zeros(n,n);
    A(:) = ref(a:8:end);
    fields{a} = A;
end
v = interleaved_row_major(fields);
end

function v = blocks_col_to_row_major(blocks, n)
v = zeros(numel(blocks), 1);
pos = 1;
for y = 1:n
    for x = 1:n
        k = y + (x-1)*n;
        A = reshape(blocks(:, k), 5, 5);
        B = A.';
        v(pos:pos+24) = B(:);
        pos = pos + 25;
    end
end
end

function v = field_col_to_row_major(field, n)
A = zeros(n,n);
A(:) = field;
B = A.';
v = B(:);
end

function write_section(fid, name, v)
fprintf(fid, 'section %s\n', name);
for i = 1:numel(v)
    if i > 1
        fprintf(fid, ' ');
    end
    fprintf(fid, '%.17e', v(i));
end
fprintf(fid, '\n');
end
