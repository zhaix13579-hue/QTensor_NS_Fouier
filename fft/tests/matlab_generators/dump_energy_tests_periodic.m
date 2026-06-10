function dump_energy_tests_periodic(outdir)
%DUMP_ENERGY_TESTS_PERIODIC Dump periodic TotalEnergy reference data.

if nargin < 1
    outdir = fullfile('tests', 'data');
end
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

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

q1 = 0.130 + 0.011*sin(X).*cos(Y);
q2 = 0.007*cos(2*X + Y);
q3 = 0.008*sin(Y) + 0.003*cos(X-Y);
q4 = 0.006*cos(X+Y);
q5 = 0.005*sin(X-2*Y);
v1 = 0.031*sin(Y) + 0.007*cos(X+Y);
v2 = 0.024*cos(X) - 0.007*sin(X-Y);
v3 = 0.006*sin(X+Y) + 0.002*cos(2*X-Y);

q_col = interleaved_col_major({q1,q2,q3,q4,q5,v1,v2,v3});
[qx_col, qy_col] = periodic_state_first_derivatives(q_col, n, Length);
components = energy_components_periodic(q_col, qx_col, qy_col, n, Length, c02, c21, c22, c24, rhos);
components(7) = TotalEnergy(q_col, qx_col, qy_col, n, Length, c02, c21, c22, c24, rhos);

path = fullfile(outdir, 'energy_periodic_n8_seed8.txt');
fid = fopen(path, 'w');
assert(fid > 0, 'cannot open %s', path);
cleanup = onCleanup(@() fclose(fid));

fprintf(fid, 'BE_ENERGY_PERIODIC_TEST_V1\n');
fprintf(fid, 'case periodic_energy_n8_seed8\n');
fprintf(fid, 'n %d\n', n);
fprintf(fid, 'components 8\n');
fprintf(fid, 'Length %.17e\n', Length);
fprintf(fid, 'dt %.17e\n', dt);
fprintf(fid, 'params %.17e %.17e %.17e %.17e %.17e %.17e\n', c02, c21, c22, c24, rhos, eta);

write_section(fid, 'q', interleaved_row_major({q1,q2,q3,q4,q5,v1,v2,v3}));
write_section(fid, 'qx', interleaved8_reference_row_major(qx_col, n));
write_section(fid, 'qy', interleaved8_reference_row_major(qy_col, n));
write_section(fid, 'energy_components', components);

fprintf('wrote %s\n', path);
fprintf('energy %.16e\n', components(7));
end

function e = energy_components_periodic(qn, qn_x, qn_y, n, Length, c02, c21, c22, c24, rhos)
q1 = qn(1:8:end); q1_x = qn_x(1:8:end); q1_y = qn_y(1:8:end);
q2 = qn(2:8:end); q2_x = qn_x(2:8:end); q2_y = qn_y(2:8:end);
q3 = qn(3:8:end); q3_x = qn_x(3:8:end); q3_y = qn_y(3:8:end);
q4 = qn(4:8:end); q4_x = qn_x(4:8:end); q4_y = qn_y(4:8:end);
q5 = qn(5:8:end); q5_x = qn_x(5:8:end); q5_y = qn_y(5:8:end);
v1 = qn(6:8:end); v2 = qn(7:8:end); v3 = qn(8:8:end);

Gradient_xx = 2/3*q1_x.^2 + 2*q2_x.^2 + 1/2*q3_x.^2 + 1/2*q4_x.^2 + 1/2*q5_x.^2;
Gradient_yy = 2/3*q1_y.^2 + 2*q2_y.^2 + 1/2*q3_y.^2 + 1/2*q4_y.^2 + 1/2*q5_y.^2;
Gradient_xy = 2/3*q1_x.*q1_y + 2*q2_x.*q2_y + 1/2*q3_x.*q3_y + 1/2*q4_x.*q4_y + 1/2*q5_x.*q5_y;
norm_Q = 2/3*q1.^2 + 2*q2.^2 + 1/2*q3.^2 + 1/2*q4.^2 + 1/2*q5.^2;
Xi_2 = Quasi_entropy2(qn);

kinetic = 1/2*rhos*(v1.*v1 + v2.*v2 + v3.*v3);
entropy = Xi_2;
bulk = -1/2*c02*norm_Q;
elastic_c21 = 1/2*c21*(Gradient_xx + Gradient_yy);
elastic_c22 = 1/2*c22*(4/9*q1_x.*q1_x + 1/4*q3_x.*q3_x + 1/4*q4_x.*q4_x + 2/3*q1_x.*q3_y - 1/3*q3_x.*q1_y ...
    + q3_x.*q2_y + 1/2*q4_x.*q5_y + 1/4*q3_y.*q3_y + 1/9*q1_y.*q1_y - 2/3*q1_y.*q2_y + q2_y.*q2_y + 1/4*q5_y.*q5_y);
elastic_c24 = 1/2*c24*(2/3*q1.*Gradient_xx - 1/3*q1.*Gradient_yy + q2.*Gradient_yy + q3.*Gradient_xy);

w = (Length/n)^2;
e = zeros(7,1);
e(1) = w*sum(kinetic);
e(2) = w*sum(entropy);
e(3) = w*sum(bulk);
e(4) = w*sum(elastic_c21);
e(5) = w*sum(elastic_c22);
e(6) = w*sum(elastic_c24);
e(7) = sum(e(1:6));
end

function [qv_x, qv_y] = periodic_state_first_derivatives(qv, n, Length)
F = zeros(n, n, 8);
for comp = 1:8
    F(:, :, comp) = reshape(qv(comp:8:end), n, n);
end
turn = 8*atan(1);
K = [0:(n/2), (-n/2+1):-1]' * (turn/Length);
[J1, J2] = meshgrid(K, K);
F_fft = fft2(F);
Fx = real(ifft2(1i.*J1.*F_fft));
Fy = real(ifft2(1i.*J2.*F_fft));
qv_x = zeros(size(qv));
qv_y = zeros(size(qv));
for comp = 1:8
    tmp = Fx(:, :, comp);
    qv_x(comp:8:end) = tmp(:);
    tmp = Fy(:, :, comp);
    qv_y(comp:8:end) = tmp(:);
end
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
