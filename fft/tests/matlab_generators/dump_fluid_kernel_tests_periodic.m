function dump_fluid_kernel_tests_periodic(outdir)
%DUMP_FLUID_KERNEL_TESTS_PERIODIC Dump periodic computeKappaTNProjection data.

if nargin < 1
    outdir = fullfile('tests', 'data');
end
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

rng(2);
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

q1_old = 0.15 + 0.02*sin(X).*cos(Y);
q2_old = 0.01*cos(2*X);
q3_old = 0.02*sin(Y);
q4_old = 0.01*cos(X+Y);
q5_old = 0.015*sin(X-Y);
v1_old = 0.05*sin(Y) + 0.01*cos(X+Y);
v2_old = 0.05*cos(X) - 0.01*sin(X-Y);
v3_old = 0.01*sin(X+Y);

q1_new = q1_old + 3.0e-4*cos(X-Y);
q2_new = q2_old + 2.0e-4*sin(X+Y);
q3_new = q3_old + 2.0e-4*cos(2*X-Y);
q4_new = q4_old + 1.0e-4*sin(X-2*Y);
q5_new = q5_old + 1.5e-4*cos(X+2*Y);
v1_new = 0.045*sin(Y) + 0.012*cos(X+Y) + 0.004*sin(2*X-Y);
v2_new = 0.048*cos(X) - 0.009*sin(X-Y) + 0.003*cos(X+2*Y);
v3_new = 0.011*sin(X+Y) + 0.002*cos(2*X-Y);

qv_old_col = interleaved_col_major({q1_old,q2_old,q3_old,q4_old,q5_old,v1_old,v2_old,v3_old});
qv_new_col = interleaved_col_major({q1_new,q2_new,q3_new,q4_new,q5_new,v1_new,v2_new,v3_new});

[~, mesh_eigval, mesh_eigvec] = Eigenvector(qv_old_col, n);
M_vals = zeros(25, n*n);
M_inv_vals = zeros(25, n*n);
m4P_vals = zeros(25, n*n);
Q4_vals = zeros(25, n*n);
for k = 1:n*n
    [M, M_inv, m4P, Q4, ~] = M4tensor_Q(mesh_eigval{k}, mesh_eigvec{k}, zeros(3,1), 1);
    M_vals(:, k) = M(:);
    M_inv_vals(:, k) = M_inv(:);
    m4P_vals(:, k) = m4P(:);
    Q4_vals(:, k) = Q4(:);
end
m4P_block = BE_block5_create(m4P_vals, n, 'm4P_stage3');

projection = computeKappaTNProjection(qv_new_col, qv_old_col, m4P_block, n, Length);
kappa = velocity_gradient_row_major(v1_new, v2_new, v3_new, n, Length);

path = fullfile(outdir, 'fluid_kernel_periodic_n4_seed2.txt');
fid = fopen(path, 'w');
assert(fid > 0, 'cannot open %s', path);
cleanup = onCleanup(@() fclose(fid));

fprintf(fid, 'BE_FLUID_KERNEL_TEST_V1\n');
fprintf(fid, 'case periodic_kappa_t_n_projection_n4_seed2\n');
fprintf(fid, 'n %d\n', n);
fprintf(fid, 'components 8\n');
fprintf(fid, 'Length %.17e\n', Length);
fprintf(fid, 'dt %.17e\n', dt);
fprintf(fid, 'params %.17e %.17e %.17e %.17e %.17e %.17e\n', c02, c21, c22, c24, rhos, eta);

write_section(fid, 'qv_old', interleaved_row_major({q1_old,q2_old,q3_old,q4_old,q5_old,v1_old,v2_old,v3_old}));
write_section(fid, 'qv_new', interleaved_row_major({q1_new,q2_new,q3_new,q4_new,q5_new,v1_new,v2_new,v3_new}));
write_section(fid, 'M_blocks', blocks_col_to_row_major(M_vals, n));
write_section(fid, 'M_inv_blocks', blocks_col_to_row_major(M_inv_vals, n));
write_section(fid, 'm4P_blocks', blocks_col_to_row_major(m4P_vals, n));
write_section(fid, 'Q4_blocks', blocks_col_to_row_major(Q4_vals, n));
write_section(fid, 'kappa', kappa);
write_section(fid, 'kappa_t_n_projection', interleaved5_reference_row_major(projection, n));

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

function kappa = velocity_gradient_row_major(v1, v2, v3, n, Length)
turn = 8 * atan(1);
K = [0:(n / 2), (-n / 2 + 1):-1]' * (turn / Length);
[J1, J2] = meshgrid(K, K);
[v1x, v1y] = first_derivatives(v1, J1, J2);
[v2x, v2y] = first_derivatives(v2, J1, J2);
[v3x, v3y] = first_derivatives(v3, J1, J2);
kappa = interleaved_row_major({v1x,v1y,v2x,v2y,v3x,v3y});
end

function [fx, fy] = first_derivatives(f, J1, J2)
F = fft2(f);
fx = real(ifft2(1i .* J1 .* F));
fy = real(ifft2(1i .* J2 .* F));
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
