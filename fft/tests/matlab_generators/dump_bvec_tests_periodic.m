function dump_bvec_tests_periodic(outdir)
%DUMP_BVEC_TESTS_PERIODIC Dump periodic b_left/b_right assembled vectors.

if nargin < 1
    outdir = fullfile('tests', 'data');
end
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

rng(5);
n = 8;
Length = 2*pi;
dt = 1e-3;
c02 = 13.111739244;
c21 = 1.6e-3;
c22 = 2.0e-3;
c24 = 1.5e-3;
rhos = 1.0;
eta = 1.0;

[X, Y] = meshgrid((0:n-1)*Length/n, (0:n-1)*Length/n);

q1_old = 0.15 + 0.013*sin(X).*cos(Y);
q2_old = 0.009*cos(2*X + Y);
q3_old = 0.010*sin(Y) + 0.004*cos(X-Y);
q4_old = 0.009*cos(X+Y);
q5_old = 0.007*sin(X-2*Y);
v1_old = 0.034*sin(Y) + 0.008*cos(X+Y);
v2_old = 0.027*cos(X) - 0.009*sin(X-Y);
v3_old = 0.008*sin(X+Y);

q1_new = q1_old + 2.1e-4*cos(X-Y);
q2_new = q2_old + 1.8e-4*sin(X+2*Y);
q3_new = q3_old + 1.6e-4*cos(2*X-Y);
q4_new = q4_old + 1.3e-4*sin(X+Y);
q5_new = q5_old + 1.0e-4*cos(X-2*Y);
v1_new = 0.040*sin(Y) + 0.011*cos(X+Y) + 0.003*sin(2*X-Y);
v2_new = 0.030*cos(X) - 0.010*sin(X-Y) + 0.0025*cos(X+2*Y);
v3_new = 0.010*sin(X+Y) + 0.0016*cos(2*X-Y);
p = 0.012*sin(X+Y) + 0.004*cos(2*X-Y);

qv_old_col = interleaved_col_major({q1_old,q2_old,q3_old,q4_old,q5_old,v1_old,v2_old,v3_old});
qv_new_col = interleaved_col_major({q1_new,q2_new,q3_new,q4_new,q5_new,v1_new,v2_new,v3_new});
q5_new_col = interleaved_col_major({q1_new,q2_new,q3_new,q4_new,q5_new});

[~, mesh_eigval, mesh_eigvec] = Eigenvector(qv_old_col, n);
M_vals = zeros(25, n*n);
m4P_vals = zeros(25, n*n);
Q4_vals = zeros(25, n*n);
for k = 1:n*n
    [M, ~, m4P, Q4, ~] = M4tensor_Q(mesh_eigval{k}, mesh_eigvec{k}, zeros(3,1), 1);
    M_vals(:, k) = M(:);
    m4P_vals(:, k) = m4P(:);
    Q4_vals(:, k) = Q4(:);
end
M_block = BE_block5_create(M_vals, n, 'M_stage_p6_bvec');
m4P_block = BE_block5_create(m4P_vals, n, 'm4P_stage_p6_bvec');
Q4_block = BE_block5_create(Q4_vals, n, 'Q4_stage_p6_bvec');

nu_p = nu_plus(q5_new_col, n, Length, c21, c22, c24);
nu_m = nu_minus(qv_old_col, n, Length, c02, c24);
kappa_projection = computeKappaTNProjection(qv_new_col, qv_old_col, m4P_block, n, Length);
div_n_mu_s_plus = computeDivNMuS(qv_old_col, nu_p, m4P_block, n, Length);
div_n_mu_s_minus = computeDivNMuS(qv_old_col, nu_m, m4P_block, n, Length);
div_kappa_m4 = computeDivKappaM4(qv_new_col, qv_old_col, Q4_block, n, Length);
b_left = b_left_vec(qv_new_col, qv_old_col, n, Length, c21, c22, c24, dt, M_block, m4P_block, Q4_block, rhos, eta);
b_right = b_right_vec(qv_old_col, p(:), n, Length, M_block, c02, c24, dt, m4P_block, rhos);

path = fullfile(outdir, 'bvec_periodic_n8_seed5.txt');
fid = fopen(path, 'w');
assert(fid > 0, 'cannot open %s', path);
cleanup = onCleanup(@() fclose(fid));

fprintf(fid, 'BE_BVEC_PERIODIC_TEST_V1\n');
fprintf(fid, 'case periodic_bvec_n8_seed5\n');
fprintf(fid, 'n %d\n', n);
fprintf(fid, 'components 8\n');
fprintf(fid, 'Length %.17e\n', Length);
fprintf(fid, 'dt %.17e\n', dt);
fprintf(fid, 'params %.17e %.17e %.17e %.17e %.17e %.17e\n', c02, c21, c22, c24, rhos, eta);

write_section(fid, 'q_old', interleaved_row_major({q1_old,q2_old,q3_old,q4_old,q5_old,v1_old,v2_old,v3_old}));
write_section(fid, 'q_new', interleaved_row_major({q1_new,q2_new,q3_new,q4_new,q5_new,v1_new,v2_new,v3_new}));
write_section(fid, 'p', field_col_to_row_major(p(:), n));
write_section(fid, 'M_blocks', blocks_col_to_row_major(M_vals, n));
write_section(fid, 'm4P_blocks', blocks_col_to_row_major(m4P_vals, n));
write_section(fid, 'Q4_blocks', blocks_col_to_row_major(Q4_vals, n));
write_section(fid, 'nu_plus', interleaved5_reference_row_major(nu_p, n));
write_section(fid, 'nu_minus', interleaved5_reference_row_major(nu_m, n));
write_section(fid, 'kappa_t_n_projection', interleaved5_reference_row_major(kappa_projection, n));
write_section(fid, 'div_n_mu_s_plus', interleaved3_reference_row_major(div_n_mu_s_plus, n));
write_section(fid, 'div_n_mu_s_minus', interleaved3_reference_row_major(div_n_mu_s_minus, n));
write_section(fid, 'div_kappa_m4', interleaved3_reference_row_major(div_kappa_m4, n));
write_section(fid, 'b_left', interleaved8_reference_row_major(b_left, n));
write_section(fid, 'b_right', interleaved8_reference_row_major(b_right, n));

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

function v = interleaved3_reference_row_major(ref, n)
fields = cell(1,3);
for a = 1:3
    A = zeros(n,n);
    A(:) = ref(a:3:end);
    fields{a} = A;
end
v = interleaved_row_major(fields);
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
