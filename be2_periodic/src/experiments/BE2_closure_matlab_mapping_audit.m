function audit = BE2_closure_matlab_mapping_audit(opts)
%BE2_CLOSURE_MATLAB_MAPPING_AUDIT Locate MATLAB closure solver references.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    periodic_root = opt_value(opts, 'periodic_reference_root', ...
        '/Users/haixin/Desktop/二阶代码/MATLAB/BE_periodic_fft_project_fast');
    dirichlet_root = opt_value(opts, 'dirichlet_reference_root', ...
        '/Users/haixin/Desktop/二阶代码/MATLAB/BE_dirichlet_legendre_project_fast');

    names = {'bfgs.m', 'LineSearch.m', 'quasi_entropy4.m', ...
        'Quasi_entropy2.m', 'Quasi_entropy2_Flag.m', ...
        'Quasi_entropy2_dec1.m', 'Quasi_entropy2_dec2.m', ...
        'Quasi_entropy2_dec2_block5.m', 'M4tensor_Q.m', ...
        'BE_closure_basis_matrices.m'};
    periodic = collect_paths(periodic_root, names);
    dirichlet = collect_paths(dirichlet_root, names);

    audit = struct();
    audit.periodic_root = periodic_root;
    audit.dirichlet_root = dirichlet_root;
    audit.periodic = periodic;
    audit.dirichlet = dirichlet;
    audit.bfgs_same = same_text(periodic.bfgs_m, dirichlet.bfgs_m);
    audit.linesearch_same = same_text(periodic.LineSearch_m, dirichlet.LineSearch_m);
    audit.quasi_entropy4_same = same_text(periodic.quasi_entropy4_m, dirichlet.quasi_entropy4_m);
    audit.M4tensor_Q_same = same_text(periodic.M4tensor_Q_m, dirichlet.M4tensor_Q_m);
    audit.common_core = audit.bfgs_same && audit.linesearch_same && ...
        audit.quasi_entropy4_same;
    audit.BFGS_function = 'bfgs.m';
    audit.LineSearch_function = 'LineSearch.m';
    audit.objective_function = 'quasi_entropy4.m';
    audit.initial_inverse_hessian = 'eye(3)';
    audit.max_iteration = 100;
    audit.TOL = 1.0e-6;
    audit.wolfe_rho = 0.05;
    audit.wolfe_sigma = 0.9;
    audit.initial_alpha_upper = 2;
    audit.ys_reset_threshold = 1.0e-10;
    audit.y_norm_reset_threshold = 1.0e-10;
    audit.initial_a0_policy = ...
        'theta_i=lambda_i+1/3; MinTheta=min(theta); [theta1+theta3-MinTheta; theta2+theta3-MinTheta; 2*theta3-MinTheta]';
    audit.BE2_policy = 'production closure follows MATLAB BFGS plus Wolfe LineSearch';
end

function paths = collect_paths(root, names)
    paths = struct();
    for k = 1:numel(names)
        field = matlab.lang.makeValidName(strrep(names{k}, '.', '_'));
        path = fullfile(root, names{k});
        if exist(path, 'file') ~= 2
            path = '';
        end
        paths.(field) = path;
    end
end

function tf = same_text(path_a, path_b)
    tf = false;
    if isempty(path_a) || isempty(path_b)
        return;
    end
    tf = strcmp(fileread(path_a), fileread(path_b));
end

function value = opt_value(opts, name, default_value)
    if isfield(opts, name) && ~isempty(opts.(name))
        value = opts.(name);
    else
        value = default_value;
    end
end
