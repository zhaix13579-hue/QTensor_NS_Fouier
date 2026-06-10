function dump_div_n_mu_s_tests_periodic(outdir)
%DUMP_DIV_N_MU_S_TESTS_PERIODIC Dump periodic computeDivNMuS reference data.

if nargin < 1
    outdir = fullfile('tests', 'data');
end
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

rng(3);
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

q1_old = 0.15 + 0.015*sin(X).*cos(Y);
q2_old = 0.010*cos(2*X + Y);
q3_old = 0.012*sin(Y) + 0.005*cos(X-Y);
q4_old = 0.010*cos(X+Y);
q5_old = 0.008*sin(X-2*Y);
v1_old = 0.04*sin(Y) + 0.01*cos(X+Y);
v2_old = 0.03*cos(X) - 0.01*sin(X-Y);
v3_old = 0.01*sin(X+Y);

q1_new = q1_old + 2.5e-4*cos(X-Y);
q2_new = q2_old + 2.0e-4*sin(X+2*Y);
q3_new = q3_old + 1.8e-4*cos(2*X-Y);
q4_new = q4_old + 1.5e-4*sin(X+Y);
q5_new = q5_old + 1.2e-4*cos(X-2*Y);

qv_old_col = interleaved_col_major({q1_old,q2_old,q3_old,q4_old,q5_old,v1_old,v2_old,v3_old});
q5_new_col = interleaved_col_major({q1_new,q2_new,q3_new,q4_new,q5_new});

nu_p = nu_plus(q5_new_col, n, Length, c21, c22, c24);
nu_m = nu_minus(qv_old_col, n, Length, c02, c24);
mu = nu_p - nu_m;

[~, mesh_eigval, mesh_eigvec] = Eigenvector(qv_old_col, n);
m4P_vals = zeros(25, n*n);
for k = 1:n*n
    [~, ~, m4P, ~, ~] = M4tensor_Q(mesh_eigval{k}, mesh_eigvec{k}, zeros(3,1), 1);
    m4P_vals(:, k) = m4P(:);
end
B_block = BE_block5_create(m4P_vals, n, 'm4P_stage4_div_n_mu_s');

[J1, J2] = fourier_wavenumbers(n, Length);
[qx_fields, qy_fields] = q_derivative_fields(qv_old_col, n, J1, J2);
[mux_fields, muy_fields] = mu_derivative_fields(mu, n, J1, J2);
[~, Bx_fields, By_fields] = BE_block5_fields_fourier(B_block, n, Length);

h = computeDivNMuS(qv_old_col, mu, B_block, n, Length);

path = fullfile(outdir, 'div_n_mu_s_periodic_n8_seed3.txt');
fid = fopen(path, 'w');
assert(fid > 0, 'cannot open %s', path);
cleanup = onCleanup(@() fclose(fid));

fprintf(fid, 'BE_DIV_N_MU_S_TEST_V1\n');
fprintf(fid, 'case periodic_div_n_mu_s_n8_seed3\n');
fprintf(fid, 'n %d\n', n);
fprintf(fid, 'components 8\n');
fprintf(fid, 'Length %.17e\n', Length);
fprintf(fid, 'dt %.17e\n', dt);
fprintf(fid, 'params %.17e %.17e %.17e %.17e %.17e %.17e\n', c02, c21, c22, c24, rhos, eta);

write_section(fid, 'q_old', interleaved_row_major({q1_old,q2_old,q3_old,q4_old,q5_old,v1_old,v2_old,v3_old}));
write_section(fid, 'mu', interleaved5_reference_row_major(mu, n));
write_section(fid, 'B_blocks', blocks_col_to_row_major(m4P_vals, n));
write_section(fid, 'qx', interleaved5_fields_row_major(qx_fields, n));
write_section(fid, 'qy', interleaved5_fields_row_major(qy_fields, n));
write_section(fid, 'mux', interleaved5_fields_row_major(mux_fields, n));
write_section(fid, 'muy', interleaved5_fields_row_major(muy_fields, n));
write_section(fid, 'Bx_blocks', block_fields_to_row_major(Bx_fields, n));
write_section(fid, 'By_blocks', block_fields_to_row_major(By_fields, n));
write_section(fid, 'div_n_mu_s', interleaved3_reference_row_major(h, n));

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

function v = interleaved5_fields_row_major(fields, n)
mat_fields = cell(1,5);
for a = 1:5
    A = zeros(n,n);
    A(:) = fields{a};
    mat_fields{a} = A;
end
v = interleaved_row_major(mat_fields);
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

function v = block_fields_to_row_major(fields, n)
v = zeros(25*n*n, 1);
pos = 1;
for y = 1:n
    for x = 1:n
        k = y + (x-1)*n;
        for row = 1:5
            for col = 1:5
                v(pos) = fields{row, col}(k);
                pos = pos + 1;
            end
        end
    end
end
end

function [J1, J2] = fourier_wavenumbers(n, Length)
turn = 8 * atan(1);
K = [0:(n / 2), (-n / 2 + 1):-1]' * (turn / Length);
[J1, J2] = meshgrid(K, K);
end

function [qx_fields, qy_fields] = q_derivative_fields(q_old, n, J1, J2)
N = n*n;
qx_fields = cell(1,5);
qy_fields = cell(1,5);
for a = 1:5
    q_temp = zeros(n,n);
    q_temp(:) = q_old(a:8:8*N);
    [qx_fields{a}, qy_fields{a}] = first_derivatives(q_temp, J1, J2);
end
end

function [mux_fields, muy_fields] = mu_derivative_fields(mu, n, J1, J2)
N = n*n;
mux_fields = cell(1,5);
muy_fields = cell(1,5);
for a = 1:5
    mu_temp = zeros(n,n);
    mu_temp(:) = mu(a:5:5*N);
    [mux_fields{a}, muy_fields{a}] = first_derivatives(mu_temp, J1, J2);
end
end

function [fx, fy] = first_derivatives(f, J1, J2)
F = fft2(f);
fx = real(ifft2(1i .* J1 .* F));
fy = real(ifft2(1i .* J2 .* F));
fx = fx(:);
fy = fy(:);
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
