function [v_new, p_new, proj_info] = BE2_project_velocity_second_order(v_tilde, p_old, ops, params)
%BE2_PROJECT_VELOCITY_SECOND_ORDER Periodic CN pressure correction.
%   phi = (p_new - p_old)/2
%   Delta phi = rho_s/dt * div(v_tilde)
%   v_new = v_tilde - dt/rho_s * grad(phi)
%   p_new = p_old + 2*phi
    if nargin < 4 || isempty(params)
        params = BE2_default_params();
    else
        params = BE2_default_params(params);
    end
    if ndims(v_tilde) ~= 3 || size(v_tilde, 3) ~= 3
        error('BE2_project_velocity_second_order:InvalidVelocity', ...
            'v_tilde must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(p_old), [ops.Ny, ops.Nx])
        error('BE2_project_velocity_second_order:InvalidPressure', ...
            'p_old must be Ny-by-Nx.');
    end

    rho_s = params.rho_s;
    dt = params.dt;

    div_before = BE2_periodic_divergence(v_tilde, ops);
    rhs = (rho_s / dt) * div_before;
    [phi, poisson_info] = BE2_periodic_poisson_solve(rhs, ops);
    [phi_x, phi_y] = BE2_periodic_gradient(phi, ops);

    v_new = v_tilde;
    v_new(:, :, 1) = v_tilde(:, :, 1) - (dt / rho_s) * phi_x;
    v_new(:, :, 2) = v_tilde(:, :, 2) - (dt / rho_s) * phi_y;
    v_new(:, :, 3) = v_tilde(:, :, 3);

    p_new = p_old + 2 * phi;
    p_new = p_new - mean(p_new(:));

    div_after = BE2_periodic_divergence(v_new, ops);

    proj_info = struct();
    proj_info.div_before_norm = norm(div_before(:), 2);
    proj_info.div_after_norm = norm(div_after(:), 2);
    proj_info.div_before_max = norm(div_before(:), inf);
    proj_info.div_after_max = norm(div_after(:), inf);
    proj_info.pressure_mean = mean(p_new(:));
    proj_info.phi_mean = mean(phi(:));
    proj_info.poisson_residual_norm = poisson_info.residual_norm;
    proj_info.poisson_residual_rel = poisson_info.residual_rel;
    proj_info.v3_change_norm = norm(reshape(v_new(:, :, 3) - v_tilde(:, :, 3), [], 1), 2);
end

