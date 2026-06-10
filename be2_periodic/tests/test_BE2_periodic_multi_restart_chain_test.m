function diag = test_BE2_periodic_multi_restart_chain_test()
%TEST_BE2_PERIODIC_MULTI_RESTART_CHAIN_TEST Round 40 restart chain.
    out = fullfile(tempdir, 'be2_round40_chain_test');
    chain = BE2_periodic_multi_restart_chain_test(struct('Nx', 4, 'Ny', 4, ...
        'total_steps', 6, 'segment_steps', 2, 'tolerance', 1.0e-9, ...
        'output_dir', out));

    required = {'success', 'reason', 'num_segments', 'q_l2', 'v_l2', ...
        'combined_qv_l2', 'p_zero_mean_l2', 'max_div_after_projection', ...
        'min_q_margin', 'closure_failure_count', 'newton_failure_count', ...
        'restart_success_flags'};
    require_fields(chain, required);
    if ~chain.success || chain.q_l2 > chain.tolerance || ...
            chain.v_l2 > chain.tolerance || ...
            chain.combined_qv_l2 > chain.tolerance
        error('test_BE2_periodic_multi_restart_chain_test:ChainFailed', ...
            'multi-restart chain failed: %s.', chain.reason);
    end
    if ~all(chain.restart_success_flags) || chain.closure_failure_count ~= 0 || ...
            chain.newton_failure_count ~= 0
        error('test_BE2_periodic_multi_restart_chain_test:BadDiagnostics', ...
            'restart-chain diagnostics indicate failure.');
    end
    if ~chain.pressure_diagnostic_only || ~isfinite(chain.p_zero_mean_l2)
        error('test_BE2_periodic_multi_restart_chain_test:PressurePolicy', ...
            'pressure must remain diagnostic-only.');
    end

    diag = struct();
    diag.success = chain.success;
    diag.reason = chain.reason;
    diag.num_segments = chain.num_segments;
    diag.q_l2 = chain.q_l2;
    diag.v_l2 = chain.v_l2;
    diag.combined_qv_l2 = chain.combined_qv_l2;
    diag.p_zero_mean_l2 = chain.p_zero_mean_l2;
    diag.max_div_after_projection = chain.max_div_after_projection;
    diag.min_q_margin = chain.min_q_margin;
end

function require_fields(s, names)
    for k = 1:numel(names)
        if ~isfield(s, names{k})
            error('test_BE2_periodic_multi_restart_chain_test:MissingField', ...
                'missing %s.', names{k});
        end
    end
end
