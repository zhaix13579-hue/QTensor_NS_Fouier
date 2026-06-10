function diag = test_BE2_profile_jvp_apply_substages()
%TEST_BE2_PROFILE_JVP_APPLY_SUBSTAGES Round 46 coarse JVP timing smoke.
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_coupled_directional_audit_case_v1.mat'), 'audit');
    audit = s.audit;
    ops = BE2_periodic_operators(audit.Nx, audit.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(audit.opts_relevant);
    opts.profile_jvp_substages = true;
    op = BE2_make_jvp_operator_periodic(audit.U_base, audit.q_cur, ...
        audit.q_prev, audit.v_cur, audit.v_prev, audit.p_cur, ops, ...
        audit.params, BE2_default_options(audit.opts_relevant));

    direct = BE2_apply_jvp_operator_periodic(op, audit.dU);
    [profiled, sub] = BE2_profile_jvp_apply_substages(op, audit.dU, opts);
    err = norm(direct(:) - profiled(:), inf);
    required = {'unpack_time', 'q_part_time', 'velocity_part_time', ...
        'gradient_fft_time', 'divergence_fft_time', ...
        'closure_term_time', 'chemical_potential_term_time', ...
        'mobility_term_time', 'stress_term_time', 'pack_time', ...
        'core_apply_time', 'total_time', 'call_count'};
    require_fields(sub, required);
    if err ~= 0 || sub.total_time < 0 || sub.call_count ~= 1 || ...
            ~sub.fine_internal_split_partial
        error('test_BE2_profile_jvp_apply_substages:Failed', ...
            'substage profiling changed output or missed fields.');
    end

    diag = struct();
    diag.jvp_error_inf = err;
    diag.total_time = sub.total_time;
    diag.core_apply_time = sub.core_apply_time;
    diag.fine_internal_split_partial = sub.fine_internal_split_partial;
end

function require_fields(s, names)
    for k = 1:numel(names)
        if ~isfield(s, names{k})
            error('test_BE2_profile_jvp_apply_substages:MissingField', ...
                'missing %s.', names{k});
        end
    end
end
