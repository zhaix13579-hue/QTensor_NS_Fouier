% Test and diagnose the Dirichlet/LGL velocity projection.
clear; clc

Length = 2;
n = 31;
dt = 1e-3;
rhos = 1;

ops = BE_legendre_operators(n, Length);
bc = BE_default_dirichlet_bc('smooth_demo');
[qv, p] = initial_BE_dirichlet_legendre(ops, bc, "smooth");
bc_state = BE_dirichlet_state(ops, bc, dt);

[~, s0] = BE_velocity_divergence_legendre(qv, ops);
fprintf('Initial velocity:\n');
fprintf('  max interior |div v| = %.3e\n', s0.max_interior);
fprintf('  max all-grid |div v| = %.3e\n', s0.max_all);
fprintf('  max boundary |div v| = %.3e\n\n', s0.max_boundary);

% Add an artificial interior perturbation to make divergence visible.
X = ops.X;
Y = ops.Y;
v1_add = 1e-2 * (1 - X.^2) .* (1 - Y.^2) .* sin(2 * X + Y);
v2_add = 1e-2 * (1 - X.^2) .* (1 - Y.^2) .* cos(X - 2 * Y);
qv_bad = qv;
qv_bad(6:8:end) = qv_bad(6:8:end) + v1_add(:);
qv_bad(7:8:end) = qv_bad(7:8:end) + v2_add(:);
qv_bad = BE_apply_dirichlet_state(qv_bad, bc_state, ops, 6:8);

[~, sbad] = BE_velocity_divergence_legendre(qv_bad, ops);
fprintf('Before projection after artificial perturbation:\n');
fprintf('  max interior |div v| = %.3e\n', sbad.max_interior);
fprintf('  max all-grid |div v| = %.3e\n', sbad.max_all);
fprintf('  max boundary |div v| = %.3e\n\n', sbad.max_boundary);

[qv_proj, p_proj, info] = BE_pressure_project_legendre(qv_bad, p, ops, dt, rhos, bc_state); %#ok<ASGLU>
[~, sp] = BE_velocity_divergence_legendre(qv_proj, ops);

fprintf('After projection:\n');
fprintf('  max interior |div v| = %.3e\n', sp.max_interior);
fprintf('  max all-grid |div v| = %.3e\n', sp.max_all);
fprintf('  max boundary |div v| = %.3e\n', sp.max_boundary);
fprintf('  cleanup passes = %d\n\n', info.cleanup_passes);

fprintf('Projection info details:\n');
fprintf('  before interior       = %.3e\n', info.before.max_interior);
fprintf('  after Neumann interior= %.3e\n', info.after_neumann.max_interior);
fprintf('  final interior        = %.3e\n', info.after.max_interior);
