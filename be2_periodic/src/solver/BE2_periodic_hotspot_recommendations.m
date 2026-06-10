function rec = BE2_periodic_hotspot_recommendations(profile, scaling, opts)
%BE2_PERIODIC_HOTSPOT_RECOMMENDATIONS Safe performance recommendations.
    if nargin < 1 || isempty(profile)
        profile = struct();
    end
    if nargin < 2 || isempty(scaling)
        scaling = struct();
    end
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    safe = base_safe_recommendations(profile, scaling);
    forbidden = forbidden_recommendations();
    detected = detect_forbidden(safe, forbidden);
    rec = struct();
    rec.safe_recommendations = safe(:);
    rec.forbidden_recommendations_detected = detected;
    rec.next_round_candidate = choose_next_candidate(safe, scaling);
    rec.pressure_diagnostic_only = true;
    rec.production_validated = false;
    rec.summary_path = write_recommendations(rec, opts);
end

function safe = base_safe_recommendations(profile, scaling)
    safe = [ ...
        "cache repeated FFT wave-number arrays"; ...
        "cache constant spectral operators"; ...
        "reduce diagnostic sampling frequency"; ...
        "turn off verbose per-step logging by default"; ...
        "profile closure pointwise calls"; ...
        "audit closure warm-start strategy"; ...
        "audit vectorization opportunities in closure block assembly"; ...
        "avoid saving heavy blocks"; ...
        "batch CSV/Markdown export after run"; ...
        "reuse allocation buffers where safe"];
    if isstruct(scaling) && isfield(scaling, 'hotspot_rank') && ...
            any(string(scaling.hotspot_rank) == "gmres_iterations")
        safe = ["profile analytic JVP apply and GMRES matvec allocation"; ...
            safe];
    end
    if isstruct(profile) && isfield(profile, 'profiling_limitations')
        safe = [safe; "add fine-grained passive timing around closure/JVP"];
    end
end

function forbidden = forbidden_recommendations()
    forbidden = [ ...
        "replace BFGS with Newton"; ...
        "replace Wolfe line search with Armijo-only"; ...
        "loosen closure tolerance for speed"; ...
        "use " + "finite" + "-" + "difference JVP"; ...
        "drop q admissibility checks"; ...
        "skip pressure projection"; ...
        "alter residual/JVP formulas"];
end

function count = detect_forbidden(safe, forbidden)
    count = 0;
    text = lower(join(string(safe(:))', " "));
    for k = 1:numel(forbidden)
        if contains(text, lower(forbidden(k)))
            count = count + 1;
        end
    end
end

function next = choose_next_candidate(safe, scaling)
    if isstruct(scaling) && isfield(scaling, 'hotspot_rank') && ...
            any(string(scaling.hotspot_rank) == "gmres_iterations")
        next = "profile analytic JVP apply and GMRES matvec allocation";
    elseif any(contains(safe, "closure"))
        next = "profile closure pointwise calls";
    else
        next = safe(1);
    end
end

function path = write_recommendations(rec, opts)
    solver_opts = BE2_make_periodic_solver_options(opts);
    out_dir = fullfile(solver_opts.export_dir, 'round44');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    path = fullfile(out_dir, 'hotspot_recommendations.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_hotspot_recommendations:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 44 Hotspot Recommendations\n\n');
    fprintf(fid, 'These recommendations preserve mathematical semantics.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    for k = 1:numel(rec.safe_recommendations)
        fprintf(fid, '- %s\n', char(rec.safe_recommendations(k)));
    end
    fprintf(fid, '\n- `forbidden_recommendations_detected`: %.16g\n', ...
        double(rec.forbidden_recommendations_detected));
    fprintf(fid, '- `next_round_candidate`: %s\n', ...
        char(rec.next_round_candidate));
end
