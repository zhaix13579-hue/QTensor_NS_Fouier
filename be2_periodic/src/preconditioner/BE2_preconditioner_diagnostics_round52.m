function diag = BE2_preconditioner_diagnostics_round52(candidate, opts)
%BE2_PRECONDITIONER_DIAGNOSTICS_ROUND52 Describe one candidate.
    if nargin < 1 || isempty(candidate)
        candidate = "P0_old";
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    family = BE2_preconditioner_candidate_family_round52(opts);
    name = candidate_name(candidate);
    names = string({family.candidate_name});
    idx = find(names == name, 1);
    if isempty(idx)
        error('BE2_preconditioner_diagnostics_round52:UnknownCandidate', ...
            'unknown candidate %s.', name);
    end
    c = family(idx);
    diag = struct();
    diag.candidate_name = c.candidate_name;
    diag.status = c.status;
    diag.right_or_left = c.right_or_left;
    diag.variable_scaling = c.variable_scaling;
    diag.q_block_model = c.q_block_model;
    diag.v_block_model = c.v_block_model;
    diag.coupling_model = c.coupling_model;
    diag.projection_handling = c.projection_handling;
    diag.zero_mode_handling = c.zero_mode_handling;
    diag.setup_cost = setup_cost(c.candidate_name);
    diag.apply_cost = apply_cost(c.candidate_name);
    diag.operator_consistency_notes = ...
        "preconditioner is approximate; exact analytic JVP remains the GMRES operator";
    diag.failure_mode = failure_mode(c.candidate_name);
    diag.round51_P0_failure_hypotheses = [ ...
        "q_v_scaling_mismatch"; ...
        "missing_Q_local_stiffness"; ...
        "missing_Q_v_coupling"; ...
        "possible_velocity_projection_mismatch"; ...
        "right_preconditioner_wrapping_may_be_unhelpful"; ...
        "unpreconditioned_iteration_count_already_small"];
    diag.exact_jvp_unchanged = true;
    diag.preconditioner_replaces_jvp = false;
    diag.pressure_diagnostic_only = true;
    diag.production_validated = false;
end

function name = candidate_name(candidate)
    if isstruct(candidate) && isfield(candidate, 'candidate_name')
        name = string(candidate.candidate_name);
    else
        name = string(candidate);
    end
end

function cost = setup_cost(name)
    switch string(name)
        case "none"
            cost = "none";
        case {"P0_old", "P0s_spectral_only", "P2_projection_velocity"}
            cost = "spectral denominators only";
        case "P0s_diag"
            cost = "spectral denominators plus local diagonal extraction";
        case {"P0s_block", "P3_additive_spectral_local"}
            cost = "spectral denominators plus pointwise 5x5 local blocks";
        otherwise
            cost = "design estimate only";
    end
end

function cost = apply_cost(name)
    switch string(name)
        case "none"
            cost = "none";
        case {"P0_old", "P0s_spectral_only", "P2_projection_velocity"}
            cost = "FFT per component plus velocity projection";
        case "P0s_diag"
            cost = "FFT per component plus local diagonal q scaling";
        case {"P0s_block", "P3_additive_spectral_local"}
            cost = "FFT per component plus local 5x5 solves";
        otherwise
            cost = "design estimate only";
    end
end

function mode = failure_mode(name)
    switch string(name)
        case "P0_old"
            mode = "Round51 smoke increased iterations and worsened residual";
        case {"P1_upper_rough", "P1_lower_rough"}
            mode = "design_only_coupling_model_not_implemented";
        otherwise
            mode = "to_be_classified_by_smoke_matrix";
    end
end
