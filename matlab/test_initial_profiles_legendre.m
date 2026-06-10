function test_initial_profiles_legendre()
%TEST_INITIAL_PROFILES_LEGENDRE  Validate initial profile catalog.
    addpath(fileparts(mfilename('fullpath')));

    n = 9;
    ops = BE_legendre_operators(n, 2);
    bc_list = {'smooth_demo', 'uniform', 'plus_half_defect', 'minus_half_defect'};
    profiles = BE_initial_profile_catalog();

    for ib = 1:numel(bc_list)
        bc = BE_default_dirichlet_bc(bc_list{ib});
        bc_state = BE_dirichlet_state(ops, bc, 0);
        boundary_rows = BE_state_boundary_indices(ops, 1:8);

        for ip = 1:numel(profiles)
            name = profiles(ip).name;
            opts = struct('seed', 1234, 'noise_amplitude', 5e-3, ...
                'angle_amplitude', 0.08, 'scalar_amplitude', 0.02);
            [qv, p, meta] = initial_BE_dirichlet_legendre(ops, bc, name, opts);
            [qv2, p2] = initial_BE_dirichlet_legendre(ops, bc, name, opts);

            assert(numel(qv) == 8 * n * n);
            assert(numel(p) == n * n);
            assert(all(isfinite(qv)));
            assert(all(isfinite(p)));
            assert(norm(qv(boundary_rows) - bc_state(boundary_rows), inf) < 1e-12);
            assert(Quasi_entropy2_Flag(qv, n) == 1, 'Profile failed admissibility: %s', name);
            assert(norm(qv - qv2, inf) == 0, 'Profile is not reproducible: %s', name);
            assert(norm(p - p2, inf) == 0);
            assert(isfield(meta, 'boundary_error') && meta.boundary_error < 1e-12);
        end
    end

    fprintf('Initial profile catalog tests passed.\n');
end
