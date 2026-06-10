function dump_one_step_tests_periodic(outdir)
%DUMP_ONE_STEP_TESTS_PERIODIC Dump a periodic full-residual one-step Newton case.

if nargin < 1
    outdir = fullfile('tests', 'data');
end
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

n = 4;
Length = 2*pi;
dt = 1e-3;
nmax = 8;
newton_rel_tol = 1e-8;
gmres_tol = 1e-10;
c02 = 13.111739244;
c21 = 1.6e-3;
c22 = 2.0e-3;
c24 = 1.5e-3;
rhos = 1.0;
eta = 1.0;
iter_time = 1;

[X, Y] = meshgrid((0:n-1)*Length/n, (0:n-1)*Length/n);

q1_old = 0.110 + 0.008*sin(X).*cos(Y);
q2_old = 0.005*cos(X - Y);
q3_old = 0.006*sin(Y) + 0.003*cos(X + Y);
q4_old = 0.004*cos(X - Y);
q5_old = 0.003*sin(X + Y);
v1_old = 0.026*sin(Y) + 0.006*cos(X + Y);
v2_old = 0.021*cos(X) - 0.005*sin(X - Y);
v3_old = 0.004*sin(X + Y);
p_old = 0.009*sin(X + Y) + 0.003*cos(X - Y);

q_old_col = interleaved_col_major({q1_old,q2_old,q3_old,q4_old,q5_old,v1_old,v2_old,v3_old});

[~, mesh_eigval, mesh_eigvec] = Eigenvector(q_old_col, n);
N = n*n;
a_i = cell(N, 1);
M_vals = zeros(25, N);
M_inv_vals = zeros(25, N);
m4P_vals = zeros(25, N);
Q4_vals = zeros(25, N);
for k = 1:N
    a_i{k} = zeros(3,1);
    [M, M_inv, m4P, Q4, ~] = M4tensor_Q(mesh_eigval{k}, mesh_eigvec{k}, a_i{k}, iter_time);
    M_vals(:, k) = M(:);
    M_inv_vals(:, k) = M_inv(:);
    m4P_vals(:, k) = m4P(:);
    Q4_vals(:, k) = Q4(:);
end

M_block = BE_block5_create(M_vals, n, 'M_stage_p8_one_step');
M_inv_block = BE_block5_create(M_inv_vals, n, 'M_inv_stage_p8_one_step');
m4P_block = BE_block5_create(m4P_vals, n, 'm4P_stage_p8_one_step');
Q4_block = BE_block5_create(Q4_vals, n, 'Q4_stage_p8_one_step');

[q_tilde_col, p_new_col, q_new_col, niter, gmres_iter_total, ...
    residual_initial_col, residual_tilde_col, initial_residual_norm, final_residual_norm] = ...
    run_periodic_reference_step(q_old_col, p_old(:), n, nmax, dt, Length, ...
        c02, c21, c22, c24, M_block, M_inv_block, m4P_block, Q4_block, ...
        rhos, eta, newton_rel_tol, gmres_tol);

path = fullfile(outdir, 'one_step_periodic_n4_seed7.txt');
fid = fopen(path, 'w');
assert(fid > 0, 'cannot open %s', path);
cleanup = onCleanup(@() fclose(fid));

fprintf(fid, 'BE_ONE_STEP_PERIODIC_TEST_V1\n');
fprintf(fid, 'case periodic_one_step_n4_seed7\n');
fprintf(fid, 'n %d\n', n);
fprintf(fid, 'components 8\n');
fprintf(fid, 'Length %.17e\n', Length);
fprintf(fid, 'dt %.17e\n', dt);
fprintf(fid, 'params %.17e %.17e %.17e %.17e %.17e %.17e\n', c02, c21, c22, c24, rhos, eta);
fprintf(fid, 'solver %d %.17e %.17e\n', nmax, newton_rel_tol, gmres_tol);
fprintf(fid, 'matlab_iters %d %d\n', niter, gmres_iter_total);
fprintf(fid, 'residual_norms %.17e %.17e\n', initial_residual_norm, final_residual_norm);

write_section(fid, 'q_old', interleaved_row_major({q1_old,q2_old,q3_old,q4_old,q5_old,v1_old,v2_old,v3_old}));
write_section(fid, 'p_old', field_col_to_row_major(p_old(:), n));
write_section(fid, 'M_blocks', blocks_col_to_row_major(M_vals, n));
write_section(fid, 'M_inv_blocks', blocks_col_to_row_major(M_inv_vals, n));
write_section(fid, 'm4P_blocks', blocks_col_to_row_major(m4P_vals, n));
write_section(fid, 'Q4_blocks', blocks_col_to_row_major(Q4_vals, n));
write_section(fid, 'q_tilde', interleaved8_reference_row_major(q_tilde_col, n));
write_section(fid, 'q_new', interleaved8_reference_row_major(q_new_col, n));
write_section(fid, 'p_new', field_col_to_row_major(p_new_col, n));
write_section(fid, 'residual_initial', interleaved8_reference_row_major(residual_initial_col, n));
write_section(fid, 'residual_tilde', interleaved8_reference_row_major(residual_tilde_col, n));

fprintf('wrote %s\n', path);
fprintf('initial residual %.16e, final residual %.16e, niter %d, gmres_iter_total %d\n', ...
    initial_residual_norm, final_residual_norm, niter, gmres_iter_total);
end

function [q_tilde, p_new, q_new, niter, gmres_iter_total, residual_initial, residual_tilde, n0, nf] = ...
    run_periodic_reference_step(q_old, p_old, n, nmax, dt, Length, c02, c21, c22, c24, ...
        M, M_inv, m4P, Q4, rhos, eta, newton_rel_tol, gmres_tol)

q_new = q_old;
maxiter_number = min(5000, 8*n*n);
[q_index, v_index] = state_indices_local(n);
b_right = b_right_vec(q_old, p_old, n, Length, M, c02, c24, dt, m4P, rhos);

residual_initial = residual_periodic(q_new, q_old, n, Length, c21, c22, c24, dt, M, m4P, Q4, rhos, eta, b_right);
n0 = norm(residual_initial, 2);
nf = n0;
niter = 0;
gmres_iter_total = 0;

if n0 >= newton_rel_tol
    for iter_step = 1:nmax
        niter = iter_step;
        A_fun = @(w) Jacobi_G(w, q_new, q_old, Length, c21, c22, c24, rhos, n, M, m4P, Q4, dt, eta);
        P_fun = @(z) block_preconditioner_local(z, M_inv, q_index, v_index, rhos);
        rhs = residual_periodic(q_new, q_old, n, Length, c21, c22, c24, dt, M, m4P, Q4, rhos, eta, b_right);
        [w_new, flag, ~, gmres_iter] = gmres(A_fun, rhs, [], gmres_tol, maxiter_number, P_fun);
        if flag ~= 0
            warning('dump_one_step_tests_periodic:GMRESNotConverged', 'GMRES flag=%d.', flag);
        end
        gmres_iter_total = gmres_iter_total + gmres_iteration_count_local(gmres_iter);

        alpha = 1;
        while true
            if Quasi_entropy2_Flag(q_new - alpha*w_new, n) == 1
                break;
            end
            alpha = 0.9*alpha;
            if alpha < 1e-12
                error('line search failed to preserve Q admissibility');
            end
        end
        q_new = q_new - alpha*w_new;

        residual_tilde = residual_periodic(q_new, q_old, n, Length, c21, c22, c24, dt, M, m4P, Q4, rhos, eta, b_right);
        nf = norm(residual_tilde, 2);
        if nf/n0 < newton_rel_tol
            break;
        end
    end
end

q_tilde = q_new;
if ~exist('residual_tilde', 'var')
    residual_tilde = residual_initial;
end
[q_new, p_new] = pressure_project_local(q_tilde, p_old, n, Length, dt, rhos);
end

function r = residual_periodic(q_new, q_old, n, Length, c21, c22, c24, dt, M, m4P, Q4, rhos, eta, b_right)
bl = b_left_vec(q_new, q_old, n, Length, c21, c22, c24, dt, M, m4P, Q4, rhos, eta);
r = bl - b_right;
end

function z = block_preconditioner_local(be, M_inv, q_index, v_index, rhos)
z = be;
z(q_index) = BE_block5_matvec(M_inv, be(q_index));
z(v_index) = be(v_index) / rhos;
end

function [q_new, p_new] = pressure_project_local(q_tilde, p_old, n, Length, dt, rhos)
turn = 8*atan(1);
K = [0:(n/2), (-n/2+1):-1]' * (turn/Length);
[J1, J2] = meshgrid(K, K);
K2 = J1.^2 + J2.^2;

v_tilde_1 = zeros(n,n);
v_tilde_2 = zeros(n,n);
v_tilde_3 = zeros(n,n);
v_tilde_1(:) = q_tilde(6:8:end);
v_tilde_2(:) = q_tilde(7:8:end);
v_tilde_3(:) = q_tilde(8:8:end);

v1_fft = fft2(v_tilde_1);
v2_fft = fft2(v_tilde_2);
div_fft = 1i*J1.*v1_fft + 1i*J2.*v2_fft;
phi_fft = zeros(n,n);
idx = (K2 ~= 0);
phi_fft(idx) = -(rhos/dt) * div_fft(idx) ./ K2(idx);
phi_fft(1,1) = 0;
phi = real(ifft2(phi_fft));

p_new = p_old + phi(:);
p_new = p_new - mean(p_new);

phi_fft = fft2(phi);
v_new_1 = v_tilde_1(:) - dt/rhos * reshape(real(ifft2(1i*J1.*phi_fft)), [], 1);
v_new_2 = v_tilde_2(:) - dt/rhos * reshape(real(ifft2(1i*J2.*phi_fft)), [], 1);
v_new_3 = v_tilde_3(:);

q_new = q_tilde;
q_new(6:8:end) = v_new_1;
q_new(7:8:end) = v_new_2;
q_new(8:8:end) = v_new_3;
end

function [q_index, v_index] = state_indices_local(n)
v_l = 8*n*n;
q_index = zeros(5*n*n, 1);
v_index = zeros(3*n*n, 1);
for comp = 1:5
    q_index(comp:5:end) = comp:8:v_l;
end
for comp = 1:3
    v_index(comp:3:end) = 5 + comp:8:v_l;
end
end

function it = gmres_iteration_count_local(iter)
if isempty(iter)
    it = 0;
elseif numel(iter) == 1
    it = iter(end);
else
    it = iter(1) * iter(2);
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
