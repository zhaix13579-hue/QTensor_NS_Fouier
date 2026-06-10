function jaudit = BE2_pointwise_tensor_jvp_audit(opts)
%BE2_POINTWISE_TENSOR_JVP_AUDIT Classify analytic JVP structure.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    current_sparse = detect_sparse_in_production_jvp(root);

    jaudit = struct();
    jaudit.pointwise_terms = ["BE2_apply_block5 closure.M times DIplus", ...
        "local chemical-potential tensor contractions", ...
        "mobility local action from M and M_inv blocks", ...
        "stress local contractions using m4P and M4 blocks", ...
        "high-order tensor contractions after closure block construction"];
    jaudit.spectral_terms = ["BE2_periodic_derivatives", ...
        "BE2_periodic_gradient", "BE2_periodic_divergence", ...
        "BE2_periodic_laplacian", "periodic pressure projection"];
    jaudit.mixed_terms = ["div_N_mu uses pointwise m4P with FFT derivatives", ...
        "div_kappaM4 uses pointwise M4 with velocity derivatives", ...
        "gradQ_dot_mu combines q gradients with local mu terms", ...
        "advection uses pointwise fields with spectral derivatives"];
    jaudit.can_apply_pointwise_without_sparse = true;
    jaudit.requires_fft = true;
    jaudit.current_sparse_assembly_detected = current_sparse;
    jaudit.matrix_free_recommendation = ...
        "prefer_matrix_free_fft_plus_pointwise_blocks";
    jaudit.newton_local_coefficient_cache_candidate = true;
    jaudit.notes = ["pointwise blocks can be reused within a Newton state", ...
        "FFT derivative terms should remain operator based", ...
        "this reorganizes analytic evaluation only"];
    jaudit.pressure_diagnostic_only = true;
    jaudit.production_validated = false;

    if isfield(opts, 'include_locations') && logical(opts.include_locations)
        jaudit.locations = ["src/jvp/BE2_jvp_residual_Q_second_order_periodic.m", ...
            "src/jvp/BE2_jvp_residual_momentum_second_order_periodic.m", ...
            "src/residual/BE2_div_N_mu_periodic.m", ...
            "src/residual/BE2_div_kappaM4_periodic.m", ...
            "src/closure/BE2_apply_block5.m"];
    end
end

function tf = detect_sparse_in_production_jvp(root)
    files = [dir(fullfile(root, 'src', 'jvp', '*.m')); ...
        dir(fullfile(root, 'src', 'residual', '*.m'))];
    tf = false;
    for k = 1:numel(files)
        txt = fileread(fullfile(files(k).folder, files(k).name));
        if is_debug_sparse_audit(txt)
            continue;
        end
        if contains(txt, 'sparse(') || contains(txt, 'spdiags(')
            tf = true;
            return;
        end
    end
end

function tf = is_debug_sparse_audit(txt)
    tf = contains(txt, 'uses_global_sparse_debug_only') && ...
        contains(txt, 'uses_global_sparse_production = false');
end
