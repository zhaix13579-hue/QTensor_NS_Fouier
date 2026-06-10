function family = BE2_preconditioner_candidate_family_round52(opts)
%BE2_PRECONDITIONER_CANDIDATE_FAMILY_ROUND52 Round 52 default-off family.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    names = ["none", "P0_old", "P0s_spectral_only", "P0s_diag", ...
        "P0s_block", "P1_upper_rough", "P1_lower_rough", ...
        "P2_projection_velocity", "P3_additive_spectral_local"];
    family = repmat(empty_candidate(), numel(names), 1);
    for k = 1:numel(names)
        family(k) = make_candidate(names(k), opts);
    end
end

function c = make_candidate(name, opts)
    c = empty_candidate();
    c.candidate_name = name;
    c.default_on = false;
    c.right_or_left = "right";
    c.exact_jvp_unchanged = true;
    c.preconditioner_replaces_jvp = false;
    c.pressure_diagnostic_only = true;
    c.production_validated = false;
    switch name
        case "none"
            c.status = "implemented";
            c.q_block_model = "none";
            c.v_block_model = "none";
            c.coupling_model = "none";
            c.variable_scaling = "none";
            c.projection_handling = "baseline_operator_only";
            c.zero_mode_handling = "baseline_operator_only";
            c.description = "unpreconditioned GMRES baseline";
        case "P0_old"
            c.status = "implemented";
            c.q_block_model = "Round51 spectral local scalar Helmholtz";
            c.v_block_model = "projected spectral Helmholtz";
            c.coupling_model = "ignored";
            c.variable_scaling = "none";
            c.projection_handling = "velocity projection inside P0 apply";
            c.zero_mode_handling = "preserve velocity zero mode before denom";
            c.description = "Round51 P0 negative-result baseline";
        case "P0s_spectral_only"
            c.status = "implemented";
            c.q_block_model = "scaled spectral diffusion";
            c.v_block_model = "scaled projected spectral Helmholtz";
            c.coupling_model = "ignored";
            c.variable_scaling = "q/v scalar balance";
            c.projection_handling = "velocity projection inside spectral apply";
            c.zero_mode_handling = "preserve velocity zero mode before denom";
            c.description = "scaled spectral-only block diagonal baseline";
        case "P0s_diag"
            c.status = "implemented";
            c.q_block_model = "local diagonal closure-weighted Jacobi plus spectral";
            c.v_block_model = "scaled projected spectral Helmholtz";
            c.coupling_model = "ignored";
            c.variable_scaling = "q/v scalar balance with local diagonal";
            c.projection_handling = "velocity projection inside spectral apply";
            c.zero_mode_handling = "preserve velocity zero mode before denom";
            c.description = "scaled block diagonal with Q local diagonal";
        case "P0s_block"
            c.status = "implemented";
            c.q_block_model = "pointwise 5x5 closure block Jacobi plus spectral";
            c.v_block_model = "scaled projected spectral Helmholtz";
            c.coupling_model = "ignored";
            c.variable_scaling = "q/v scalar balance with local block";
            c.projection_handling = "velocity projection inside spectral apply";
            c.zero_mode_handling = "preserve velocity zero mode before denom";
            c.description = "scaled block diagonal with Q local 5x5 blocks";
        case "P1_upper_rough"
            c.status = "design_only";
            c.q_block_model = "P0s_block";
            c.v_block_model = "P2 projected velocity";
            c.coupling_model = "rough Jqv upper coupling";
            c.variable_scaling = "needed";
            c.projection_handling = "must be audited before implementation";
            c.zero_mode_handling = "must preserve mean velocity";
            c.description = "upper triangular field split, not implemented this round";
        case "P1_lower_rough"
            c.status = "design_only";
            c.q_block_model = "P0s_block";
            c.v_block_model = "P2 projected velocity";
            c.coupling_model = "rough Jvq lower coupling";
            c.variable_scaling = "needed";
            c.projection_handling = "must be audited before implementation";
            c.zero_mode_handling = "must preserve mean velocity";
            c.description = "lower triangular field split, not implemented this round";
        case "P2_projection_velocity"
            c.status = "implemented";
            c.q_block_model = "identity or light q scaling";
            c.v_block_model = "projection-aware velocity Helmholtz inverse";
            c.coupling_model = "ignored";
            c.variable_scaling = "velocity-focused";
            c.projection_handling = "project residual velocity before Helmholtz inverse";
            c.zero_mode_handling = "preserve mean velocity mode";
            c.description = "projection-aware velocity block audit";
        case "P3_additive_spectral_local"
            c.status = "implemented";
            c.q_block_model = "additive spectral inverse plus local block smoother";
            c.v_block_model = "projected spectral Helmholtz";
            c.coupling_model = "ignored";
            c.variable_scaling = "q/v scalar balance";
            c.projection_handling = "velocity projection inside spectral apply";
            c.zero_mode_handling = "preserve velocity zero mode before denom";
            c.description = "one local Q block smoother plus spectral inverse";
        otherwise
            error('BE2_preconditioner_candidate_family_round52:UnknownCandidate', ...
                'unknown candidate %s.', name);
    end
    if name == string(opts.round52_preconditioner_candidate)
        c.selected_by_option = true;
    end
end

function c = empty_candidate()
    c = struct();
    c.candidate_name = "";
    c.status = "unresolved";
    c.default_on = false;
    c.right_or_left = "right";
    c.variable_scaling = "";
    c.q_block_model = "";
    c.v_block_model = "";
    c.coupling_model = "";
    c.projection_handling = "";
    c.zero_mode_handling = "";
    c.description = "";
    c.selected_by_option = false;
    c.exact_jvp_unchanged = true;
    c.preconditioner_replaces_jvp = false;
    c.pressure_diagnostic_only = true;
    c.production_validated = false;
end
