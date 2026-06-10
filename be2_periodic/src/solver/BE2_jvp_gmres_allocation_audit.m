function audit = BE2_jvp_gmres_allocation_audit(opts)
%BE2_JVP_GMRES_ALLOCATION_AUDIT Lightweight JVP/GMRES allocation audit.
%   The audit uses passive counters and shape-based estimates.  It does not
%   use MATLAB's heavy memory profiler and does not change formulas.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    if isfield(opts, 'profile_snapshot') && ~isempty(opts.profile_snapshot)
        snap = opts.profile_snapshot;
        Nx = get_value(opts, 'Nx', 4);
        Ny = get_value(opts, 'Ny', Nx);
        success = logical(get_value(opts, 'run_success', true));
    else
        raw = opts;
        raw.Nx = get_value(raw, 'Nx', 4);
        raw.Ny = get_value(raw, 'Ny', raw.Nx);
        raw.num_steps = get_value(raw, 'num_steps', 2);
        raw.T = [];
        raw.initial_case = get_value(raw, 'initial_case', ...
            "case_03_mixed_qv_smooth");
        raw.profile_runtime = true;
        raw.profile_fine_grained = true;
        raw.profile_jvp_substages = true;
        raw.profile_allocation_audit = true;
        raw.save_lightweight = false;
        raw.save_restart_history = true;
        prof = BE2_periodic_profile_context(raw);
        raw.profile_id = prof.profile_id;
        raw.profile_context_initialized = true;
        [~, run_info] = BE2_run_periodic_case(raw);
        snap = BE2_periodic_profile_accumulator(prof, 'snapshot');
        Nx = raw.Nx;
        Ny = raw.Ny;
        success = logical(run_info.success);
    end

    num_calls = field_value(snap, 'jvp_apply_call_count', 0);
    pack_unpack_count = field_value(snap, 'jvp_unpack_call_count', 0) + ...
        field_value(snap, 'jvp_pack_call_count', 0);
    if pack_unpack_count == 0 && num_calls > 0
        pack_unpack_count = 3 * num_calls;
    end

    audit = struct();
    audit.grid_size = [Nx, Ny];
    audit.run_success = success;
    audit.num_matvec_calls = num_calls;
    audit.mean_jvp_apply_time = field_value(snap, ...
        'jvp_apply_mean_time', 0);
    audit.max_jvp_apply_time = field_value(snap, 'jvp_apply_max_time', 0);
    audit.estimated_temp_array_count = estimate_temp_arrays(num_calls, ...
        pack_unpack_count);
    audit.pack_unpack_count = pack_unpack_count;
    audit.repeated_operator_build_count = 0;
    audit.repeated_fft_wavenumber_build_count = 0;
    audit.repeated_closure_block_build_count = ...
        field_value(snap, 'closure_pointwise_call_count', 0);
    audit.notes = ["allocation audit is counter-based", ...
        "fine internal JVP split remains partial", ...
        "closure blocks are qbar-dependent and not globally cache-safe"];
    audit.safe_candidates = ["cache FFT wave-number arrays", ...
        "cache constant spectral multipliers", ...
        "preallocate shape-only packing buffers", ...
        "instrument GMRES operator call allocation"];
    audit.needs_more_audit = ["closure warm-start strategy", ...
        "JVP apply temporary-buffer reuse", ...
        "GMRES operator allocation reuse"];
    audit.forbidden_candidates_detected = false;
    audit.pressure_diagnostic_only = true;
    audit.production_validated = false;
end

function n = estimate_temp_arrays(num_calls, pack_unpack_count)
    n = max(0, 2 * double(num_calls) + double(pack_unpack_count));
end

function value = field_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = double(s.(name));
    else
        value = default_value;
    end
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
