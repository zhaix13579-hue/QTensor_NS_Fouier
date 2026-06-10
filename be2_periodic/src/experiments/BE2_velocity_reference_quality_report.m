function qrep = BE2_velocity_reference_quality_report(strong_ref_report, startup_cmp, term_scaling, opts)
%BE2_VELOCITY_REFERENCE_QUALITY_REPORT Combine Round 22 velocity diagnostics.
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    if nargin < 1 || isempty(strong_ref_report)
        strong_ref_report = BE2_stronger_reference_velocity_experiment();
    end
    if nargin < 2 || isempty(startup_cmp)
        startup_cmp = BE2_compare_startup_policies_velocity();
    end
    if nargin < 3 || isempty(term_scaling)
        term_scaling = BE2_velocity_residual_term_scaling([], [], [], opts);
    end

    reference_conclusion = strong_ref_report.reference_quality_conclusion;
    startup_conclusion = startup_cmp.startup_policy_conclusion;
    projection_conclusion = projection_text(term_scaling);
    term_conclusion = term_scaling.term_scaling_conclusion;
    velocity_conclusion = classify_velocity(strong_ref_report, startup_cmp, term_scaling);

    qrep = struct();
    qrep.velocity_order_conclusion = velocity_conclusion;
    qrep.reference_conclusion = reference_conclusion;
    qrep.startup_conclusion = startup_conclusion;
    qrep.projection_conclusion = projection_conclusion;
    qrep.term_scaling_conclusion = term_conclusion;
    qrep.next_recommended_action = next_action(velocity_conclusion);
end

function text = projection_text(term_scaling)
    if contains(term_scaling.term_scaling_conclusion, 'pressure_or_projection')
        text = 'pressure/projection contribution is large in the velocity scale diagnostic';
    else
        text = 'projection is not isolated as the only velocity-order limiter';
    end
end

function conclusion = classify_velocity(strong_ref, startup_cmp, term_scaling)
    last_v = last_finite(strong_ref.v_order_last_by_reference);
    if isfinite(last_v) && last_v >= 1.8 && ...
            ~strcmp(strong_ref.reference_quality_conclusion, 'reference_still_too_weak')
        conclusion = 'velocity_appears_second_order';
    elseif strcmp(strong_ref.reference_quality_conclusion, 'reference_still_too_weak')
        conclusion = 'velocity_below_second_order_reference_limited';
    elseif strcmp(startup_cmp.startup_policy_conclusion, ...
            'startup_policy_affects_velocity_order')
        conclusion = 'velocity_below_second_order_startup_limited';
    elseif contains(term_scaling.term_scaling_conclusion, 'pressure_or_projection')
        conclusion = 'velocity_below_second_order_projection_or_pressure_limited';
    elseif strcmp(term_scaling.dominant_term, 'velocity_residual_norm')
        conclusion = 'velocity_below_second_order_equation_terms_suspected';
    else
        conclusion = 'velocity_below_second_order_unresolved';
    end
end

function value = last_finite(x)
    value = NaN;
    idx = find(isfinite(x), 1, 'last');
    if ~isempty(idx)
        value = x(idx);
    end
end

function text = next_action(conclusion)
    switch conclusion
        case 'velocity_appears_second_order'
            text = 'repeat with an independently validated reference before any production claim';
        case 'velocity_below_second_order_reference_limited'
            text = 'strengthen or replace the reference solution strategy';
        case 'velocity_below_second_order_startup_limited'
            text = 'test a second-order-consistent startup surrogate';
        case 'velocity_below_second_order_projection_or_pressure_limited'
            text = 'separate pressure-correction and projection-correction velocity histories';
        case 'velocity_below_second_order_equation_terms_suspected'
            text = 'audit momentum residual term scaling and time discretization contributions';
        otherwise
            text = 'collect stronger reference and per-step term diagnostics before changing formulas';
    end
end
