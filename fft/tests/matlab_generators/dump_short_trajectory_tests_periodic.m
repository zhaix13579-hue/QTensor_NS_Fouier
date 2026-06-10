function dump_short_trajectory_tests_periodic(outdir)
%DUMP_SHORT_TRAJECTORY_TESTS_PERIODIC Dump a short periodic trajectory.

if nargin < 1
    outdir = fullfile('tests', 'data');
end
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

n = 4;
Length = 2*pi;
dt = 1e-3;
steps = 5;
nmax = 8;
newton_rel_tol = 1e-8;
gmres_tol = 1e-10;
c02 = 13.111739244;
c21 = 1.6e-3;
c22 = 2.0e-3;
c24 = 1.5e-3;
rhos = 1.0;
eta = 1.0;

[X, Y] = meshgrid((0:n-1)*Length/n, (0:n-1)*Length/n);

q1 = 0.115 + 0.007*sin(X).*cos(Y);
q2 = 0.005*cos(X - Y);
q3 = 0.006*sin(Y) + 0.0025*cos(X + Y);
q4 = 0.004*cos(X - Y);
q5 = 0.003*sin(X + Y);
v1 = 0.022*sin(Y) + 0.005*cos(X + Y);
v2 = 0.018*cos(X) - 0.004*sin(X - Y);
v3 = 0.004*sin(X + Y);
p = 0.008*sin(X + Y) + 0.0025*cos(X - Y);

q = interleaved_col_major({q1,q2,q3,q4,q5,v1,v2,v3});
p = p(:);

N = n*n;
a_i = cell(N, 1);
for k = 1:N
    a_i{k} = zeros(3,1);
end

q_frames = zeros(8*N*(steps+1), 1);
p_frames = zeros(N*(steps+1), 1);
energy_frames = zeros(steps+1, 1);
M_all = zeros(25*N*steps, 1);
M_inv_all = zeros(25*N*steps, 1);
m4P_all = zeros(25*N*steps, 1);
Q4_all = zeros(25*N*steps, 1);
newton_iters = zeros(steps, 1);
gmres_iters = zeros(steps, 1);

q_frames(1:8*N) = interleaved8_reference_row_major(q, n);
p_frames(1:N) = field_col_to_row_major(p, n);
energy_frames(1) = total_energy_local(q, n, Length, c02, c21, c22, c24, rhos);

for step = 1:steps
    [M_vals, M_inv_vals, m4P_vals, Q4_vals, a_now] = build_closure_blocks(q, a_i, step, n);
    M_block = BE_block5_create(M_vals, n, sprintf('M_stage_p11_step_%d', step));
    M_inv_block = BE_block5_create(M_inv_vals, n, sprintf('M_inv_stage_p11_step_%d', step));
    m4P_block = BE_block5_create(m4P_vals, n, sprintf('m4P_stage_p11_step_%d', step));
    Q4_block = BE_block5_create(Q4_vals, n, sprintf('Q4_stage_p11_step_%d', step));

    block_offset = (step-1)*25*N;
    M_all(block_offset+1:block_offset+25*N) = blocks_col_to_row_major(M_vals, n);
    M_inv_all(block_offset+1:block_offset+25*N) = blocks_col_to_row_major(M_inv_vals, n);
    m4P_all(block_offset+1:block_offset+25*N) = blocks_col_to_row_major(m4P_vals, n);
    Q4_all(block_offset+1:block_offset+25*N) = blocks_col_to_row_major(Q4_vals, n);

    [q, p, niter, gmres_iter] = run_periodic_reference_step(q, p, n, nmax, dt, Length, ...
        c02, c21, c22, c24, M_block, M_inv_block, m4P_block, Q4_block, ...
        rhos, eta, newton_rel_tol, gmres_tol);
    a_i = a_now;

    frame_offset = step*8*N;
    q_frames(frame_offset+1:frame_offset+8*N) = interleaved8_reference_row_major(q, n);
    p_offset = step*N;
    p_frames(p_offset+1:p_offset+N) = field_col_to_row_major(p, n);
    energy_frames(step+1) = total_energy_local(q, n, Length, c02, c21, c22, c24, rhos);
    newton_iters(step) = niter;
    gmres_iters(step) = gmres_iter;
    fprintf('trajectory dump step %d/%d, E=%.16e, Newton=%d, GMRES=%d\n', ...
        step, steps, energy_frames(step+1), niter, gmres_iter);
end

path = fullfile(outdir, 'short_trajectory_periodic_n4_steps5_seed10.txt');
fid = fopen(path, 'w');
assert(fid > 0, 'cannot open %s', path);
cleanup = onCleanup(@() fclose(fid));

fprintf(fid, 'BE_SHORT_TRAJECTORY_PERIODIC_TEST_V1\n');
fprintf(fid, 'case periodic_short_trajectory_n4_steps5_seed10\n');
fprintf(fid, 'n %d\n', n);
fprintf(fid, 'components 8\n');
fprintf(fid, 'Length %.17e\n', Length);
fprintf(fid, 'dt %.17e\n', dt);
fprintf(fid, 'steps %d\n', steps);
fprintf(fid, 'params %.17e %.17e %.17e %.17e %.17e %.17e\n', c02, c21, c22, c24, rhos, eta);
fprintf(fid, 'solver %d %.17e %.17e\n', nmax, newton_rel_tol, gmres_tol);
write_section(fid, 'q_frames', q_frames);
write_section(fid, 'p_frames', p_frames);
write_section(fid, 'energy_frames', energy_frames);
write_section(fid, 'M_blocks', M_all);
write_section(fid, 'M_inv_blocks', M_inv_all);
write_section(fid, 'm4P_blocks', m4P_all);
write_section(fid, 'Q4_blocks', Q4_all);
write_section(fid, 'newton_iters', newton_iters);
write_section(fid, 'gmres_iters', gmres_iters);

fprintf('wrote %s\n', path);
end

function [M_vals, M_inv_vals, m4P_vals, Q4_vals, a_now] = build_closure_blocks(q, a_i, iter_time, n)
[~, mesh_eigval, mesh_eigvec] = Eigenvector(q, n);
N = n*n;
M_vals = zeros(25, N);
M_inv_vals = zeros(25, N);
m4P_vals = zeros(25, N);
Q4_vals = zeros(25, N);
a_now = cell(N, 1);
for k = 1:N
    [M, M_inv, m4P, Q4, a_temp] = M4tensor_Q(mesh_eigval{k}, mesh_eigvec{k}, a_i{k}, iter_time);
    M_vals(:, k) = M(:);
    M_inv_vals(:, k) = M_inv(:);
    m4P_vals(:, k) = m4P(:);
    Q4_vals(:, k) = Q4(:);
    a_now{k} = a_temp;
end
end

function [q_new, p_new, niter, gmres_iter_total] = run_periodic_reference_step(q_old, p_old, n, nmax, dt, Length, ...
    c02, c21, c22, c24, M, M_inv, m4P, Q4, rhos, eta, newton_rel_tol, gmres_tol)

q_new = q_old;
maxiter_number = min(5000, 8*n*n);
[q_index, v_index] = state_indices_local(n);
b_right = b_right_vec(q_old, p_old, n, Length, M, c02, c24, dt, m4P, rhos);
r0 = residual_periodic(q_new, q_old, n, Length, c21, c22, c24, dt, M, m4P, Q4, rhos, eta, b_right);
n0 = norm(r0, 2);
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
            warning('dump_short_trajectory_tests_periodic:GMRESNotConverged', 'GMRES flag=%d.', flag);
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
        nr = norm(residual_periodic(q_new, q_old, n, Length, c21, c22, c24, dt, M, m4P, Q4, rhos, eta, b_right), 2);
        if nr/n0 < newton_rel_tol
            break;
        end
    end
end

[q_new, p_new] = pressure_project_local(q_new, p_old, n, Length, dt, rhos);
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

function e = total_energy_local(q, n, Length, c02, c21, c22, c24, rhos)
[qx, qy] = periodic_state_first_derivatives(q, n, Length);
e = TotalEnergy(q, qx, qy, n, Length, c02, c21, c22, c24, rhos);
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

function v = interleaved8_reference_row_major(ref, n)
fields = cell(1,8);
for a = 1:8
    A = zeros(n,n);
    A(:) = ref(a:8:end);
    fields{a} = A;
end
v = interleaved_row_major(fields);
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
