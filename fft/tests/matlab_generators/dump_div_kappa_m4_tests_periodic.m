function dump_div_kappa_m4_tests_periodic(outdir)
%DUMP_DIV_KAPPA_M4_TESTS_PERIODIC Dump periodic computeDivKappaM4 data.

if nargin < 1
    outdir = fullfile('tests', 'data');
end
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

rng(4);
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

q1_old = 0.15 + 0.014*sin(X).*cos(Y);
q2_old = 0.009*cos(2*X + Y);
q3_old = 0.011*sin(Y) + 0.004*cos(X-Y);
q4_old = 0.010*cos(X+Y);
q5_old = 0.007*sin(X-2*Y);
v1_old = 0.035*sin(Y) + 0.008*cos(X+Y);
v2_old = 0.028*cos(X) - 0.009*sin(X-Y);
v3_old = 0.009*sin(X+Y);

q1_new = q1_old + 2.0e-4*cos(X-Y);
q2_new = q2_old + 1.7e-4*sin(X+2*Y);
q3_new = q3_old + 1.5e-4*cos(2*X-Y);
q4_new = q4_old + 1.4e-4*sin(X+Y);
q5_new = q5_old + 1.1e-4*cos(X-2*Y);
v1_new = 0.041*sin(Y) + 0.011*cos(X+Y) + 0.003*sin(2*X-Y);
v2_new = 0.031*cos(X) - 0.010*sin(X-Y) + 0.0025*cos(X+2*Y);
v3_new = 0.0105*sin(X+Y) + 0.0017*cos(2*X-Y);

qv_old_col = interleaved_col_major({q1_old,q2_old,q3_old,q4_old,q5_old,v1_old,v2_old,v3_old});
qv_new_col = interleaved_col_major({q1_new,q2_new,q3_new,q4_new,q5_new,v1_new,v2_new,v3_new});

[~, mesh_eigval, mesh_eigvec] = Eigenvector(qv_old_col, n);
Q4_vals = zeros(25, n*n);
for k = 1:n*n
    [~, ~, ~, Q4, ~] = M4tensor_Q(mesh_eigval{k}, mesh_eigvec{k}, zeros(3,1), 1);
    Q4_vals(:, k) = Q4(:);
end
Q4_block = BE_block5_create(Q4_vals, n, 'Q4_stage_p5_div_kappa_m4');

[J1, J2] = fourier_wavenumbers(n, Length);
[qx_fields, qy_fields] = q_derivative_fields(qv_old_col, n, J1, J2);
[vx_fields, vy_fields, vxx_fields, vxy_fields, vyy_fields] = velocity_derivative_fields(qv_new_col, n, J1, J2);
[Bv_fields, Bx_fields, By_fields] = BE_block5_fields_fourier(Q4_block, n, Length);
[GV_terms, Gq_terms, GB_terms] = helper_terms(qv_old_col, qx_fields, qy_fields, ...
    Bv_fields, Bx_fields, By_fields, vx_fields, vy_fields, vxx_fields, vxy_fields, vyy_fields, n);

g = computeDivKappaM4(qv_new_col, qv_old_col, Q4_block, n, Length);

path = fullfile(outdir, 'div_kappa_m4_periodic_n8_seed4.txt');
fid = fopen(path, 'w');
assert(fid > 0, 'cannot open %s', path);
cleanup = onCleanup(@() fclose(fid));

fprintf(fid, 'BE_DIV_KAPPA_M4_TEST_V1\n');
fprintf(fid, 'case periodic_div_kappa_m4_n8_seed4\n');
fprintf(fid, 'n %d\n', n);
fprintf(fid, 'components 8\n');
fprintf(fid, 'Length %.17e\n', Length);
fprintf(fid, 'dt %.17e\n', dt);
fprintf(fid, 'params %.17e %.17e %.17e %.17e %.17e %.17e\n', c02, c21, c22, c24, rhos, eta);

write_section(fid, 'q_old', interleaved_row_major({q1_old,q2_old,q3_old,q4_old,q5_old,v1_old,v2_old,v3_old}));
write_section(fid, 'q_new', interleaved_row_major({q1_new,q2_new,q3_new,q4_new,q5_new,v1_new,v2_new,v3_new}));
write_section(fid, 'Q4_blocks', blocks_col_to_row_major(Q4_vals, n));
write_section(fid, 'qx', interleaved5_fields_row_major(qx_fields, n));
write_section(fid, 'qy', interleaved5_fields_row_major(qy_fields, n));
write_section(fid, 'vx', interleaved3_fields_row_major(vx_fields, n));
write_section(fid, 'vy', interleaved3_fields_row_major(vy_fields, n));
write_section(fid, 'vxx', interleaved3_fields_row_major(vxx_fields, n));
write_section(fid, 'vxy', interleaved3_fields_row_major(vxy_fields, n));
write_section(fid, 'vyy', interleaved3_fields_row_major(vyy_fields, n));
write_section(fid, 'Bx_blocks', block_fields_to_row_major(Bx_fields, n));
write_section(fid, 'By_blocks', block_fields_to_row_major(By_fields, n));
write_section(fid, 'GV_terms', GV_terms);
write_section(fid, 'Gq_terms', Gq_terms);
write_section(fid, 'GB_terms', GB_terms);
write_section(fid, 'div_kappa_m4', interleaved3_reference_row_major(g, n));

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

function v = interleaved3_fields_row_major(fields, n)
mat_fields = cell(1,3);
for a = 1:3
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

function [vx_fields, vy_fields, vxx_fields, vxy_fields, vyy_fields] = velocity_derivative_fields(q_new, n, J1, J2)
N = n*n;
vx_fields = cell(1,3);
vy_fields = cell(1,3);
vxx_fields = cell(1,3);
vxy_fields = cell(1,3);
vyy_fields = cell(1,3);
for a = 1:3
    v_temp = zeros(n,n);
    v_temp(:) = q_new(5+a:8:8*N);
    [vx_fields{a}, vy_fields{a}, vxx_fields{a}, vxy_fields{a}, vyy_fields{a}] = first_second_derivatives(v_temp, J1, J2);
end
end

function [fx, fy] = first_derivatives(f, J1, J2)
F = fft2(f);
fx = real(ifft2(1i .* J1 .* F));
fy = real(ifft2(1i .* J2 .* F));
fx = fx(:);
fy = fy(:);
end

function [fx, fy, fxx, fxy, fyy] = first_second_derivatives(f, J1, J2)
F = fft2(f);
fx = real(ifft2(1i .* J1 .* F));
fy = real(ifft2(1i .* J2 .* F));
fxx = real(ifft2(-(J1 .^ 2) .* F));
fxy = real(ifft2(-(J1 .* J2) .* F));
fyy = real(ifft2(-(J2 .^ 2) .* F));
fx = fx(:);
fy = fy(:);
fxx = fxx(:);
fxy = fxy(:);
fyy = fyy(:);
end

function [GV_terms, Gq_terms, GB_terms] = helper_terms(q_old, qx_fields, qy_fields, ...
        Bv_fields, Bx_fields, By_fields, vx_fields, vy_fields, vxx_fields, vxy_fields, vyy_fields, n)
N = n*n;
qv = cell(1,5);
for a = 1:5
    qv{a} = q_old(a:8:8*N);
end

GV_terms = zeros(2*2*3*N, 1);
pos = 1;
for outer = 1:2
    for inner = 1:2
        for comp = 1:3
            GV_terms(pos:pos+N-1) = field_col_to_row_major( ...
                pick2(outer, inner, vxx_fields{comp}, vxy_fields{comp}, vyy_fields{comp}), n);
            pos = pos + N;
        end
    end
end

Gq_terms = zeros(5*2*2*3*N, 1);
pos = 1;
for a = 1:5
    for outer = 1:2
        for inner = 1:2
            for comp = 1:3
                q_outer = pick1(outer, qx_fields{a}, qy_fields{a});
                v_inner = pick1(inner, vx_fields{comp}, vy_fields{comp});
                v_outer_inner = pick2(outer, inner, vxx_fields{comp}, vxy_fields{comp}, vyy_fields{comp});
                Gq_terms(pos:pos+N-1) = field_col_to_row_major(qv{a} .* v_outer_inner + q_outer .* v_inner, n);
                pos = pos + N;
            end
        end
    end
end

GB_terms = zeros(5*5*2*2*3*N, 1);
pos = 1;
for alpha = 1:5
    for beta = 1:5
        for outer = 1:2
            for inner = 1:2
                for comp = 1:3
                    B_outer = pick1(outer, Bx_fields{alpha,beta}, By_fields{alpha,beta});
                    v_inner = pick1(inner, vx_fields{comp}, vy_fields{comp});
                    v_outer_inner = pick2(outer, inner, vxx_fields{comp}, vxy_fields{comp}, vyy_fields{comp});
                    GB_terms(pos:pos+N-1) = field_col_to_row_major( ...
                        Bv_fields{alpha,beta} .* v_outer_inner + B_outer .* v_inner, n);
                    pos = pos + N;
                end
            end
        end
    end
end
end

function v = field_col_to_row_major(field, n)
A = zeros(n,n);
A(:) = field;
B = A.';
v = B(:);
end

function out = pick1(d, fx, fy)
if d == 1
    out = fx;
else
    out = fy;
end
end

function out = pick2(outer, inner, fxx, fxy, fyy)
if outer == 1 && inner == 1
    out = fxx;
elseif outer == 2 && inner == 2
    out = fyy;
else
    out = fxy;
end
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
