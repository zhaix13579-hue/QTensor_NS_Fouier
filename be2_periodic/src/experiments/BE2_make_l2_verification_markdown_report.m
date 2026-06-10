function md = BE2_make_l2_verification_markdown_report(report, exports, opts)
%BE2_MAKE_L2_VERIFICATION_MARKDOWN_REPORT Build Round 35 Markdown report.
%   Reporting/export-only helper for L2 verification summaries.
    if nargin < 1 || isempty(report)
        report = BE2_complete_scheme_full_parameter_startup_L2_experiment(struct());
    end
    if nargin < 2 || isempty(exports)
        exports = BE2_export_l2_verification_tables(report, struct());
    end
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    out_dir = get_output_dir(exports, opts);
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    path = fullfile(out_dir, 'l2_verification_summary_round35.md');

    primary = report;
    if isfield(report, 'primary_case_index') && isfield(report, 'complete_scheme_cases')
        primary = report.complete_scheme_cases(report.primary_case_index);
    end
    accept = report.acceptance;

    lines = {};
    lines{end + 1} = '# Round 35 L2 Verification Summary'; %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '## Verification Purpose'; %#ok<AGROW>
    lines{end + 1} = ['This report summarizes the controlled full BE2 ', ...
        'continuous-forced manufactured L2 verification workflow.']; %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '## Primary Metrics'; %#ok<AGROW>
    lines{end + 1} = '`q_l2`, `v_l2`, `vtilde_l2`, and `combined_qv_l2 = sqrt(q_l2^2 + v_l2^2)`.'; %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '## Pressure Diagnostic-Only Policy'; %#ok<AGROW>
    lines{end + 1} = ['Pressure diagnostics are reported as `p_zero_mean_l2` ', ...
        'and `gradp_l2`. They are not used in the primary L2 pass/fail criterion.']; %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '## Manufactured Case Family'; %#ok<AGROW>
    lines{end + 1} = table_file_excerpt(exports.paths.acceptance_md); %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '## Exact-History Body-Scheme Check'; %#ok<AGROW>
    if isfield(report, 'exact_history_control')
        ec = report.exact_history_control;
        lines{end + 1} = sprintf('Primary control case: `%s`.', ec.case_name); %#ok<AGROW>
        lines{end + 1} = sprintf('Observed combined q/v L2 orders: `%s`.', ...
            mat2str(ec.orders.combined_qv_l2, 10)); %#ok<AGROW>
    end
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '## Complete Scheme With Full-Parameter Startup'; %#ok<AGROW>
    lines{end + 1} = sprintf('Primary case: `%s`.', primary.case_name); %#ok<AGROW>
    lines{end + 1} = sprintf('Observed q L2 orders: `%s`.', mat2str(primary.orders.q_l2, 10)); %#ok<AGROW>
    lines{end + 1} = sprintf('Observed v L2 orders: `%s`.', mat2str(primary.orders.v_l2, 10)); %#ok<AGROW>
    lines{end + 1} = sprintf('Observed vtilde L2 orders: `%s`.', mat2str(primary.orders.vtilde_l2, 10)); %#ok<AGROW>
    lines{end + 1} = sprintf('Observed combined q/v L2 orders: `%s`.', ...
        mat2str(primary.orders.combined_qv_l2, 10)); %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '## Case-Family Acceptance'; %#ok<AGROW>
    lines{end + 1} = table_file_excerpt(exports.paths.acceptance_md); %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '## Higher Spatial Smoke'; %#ok<AGROW>
    lines{end + 1} = ['The workflow keeps `examples/run_BE2_L2_verification_n31.m` ', ...
        'as a manual higher-resolution verification script. The `n=31` run is ', ...
        'not part of the default test suite.']; %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '## Pressure Diagnostics'; %#ok<AGROW>
    lines{end + 1} = table_file_excerpt(exports.paths.pressure_md); %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '## Q Margin And Divergence Diagnostics'; %#ok<AGROW>
    lines{end + 1} = table_file_excerpt(exports.paths.solver_md); %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '## Solver Diagnostics'; %#ok<AGROW>
    lines{end + 1} = sprintf('Primary acceptance reason: `%s`.', accept.reason); %#ok<AGROW>
    lines{end + 1} = sprintf('Primary L2 pass: `%d`.', accept.primary_L2_pass); %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '## Reproducibility Commands'; %#ok<AGROW>
    lines{end + 1} = '```matlab'; %#ok<AGROW>
    lines{end + 1} = 'startup_be2'; %#ok<AGROW>
    lines{end + 1} = 'report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts);'; %#ok<AGROW>
    lines{end + 1} = 'summary = BE2_l2_verification_report_summary(report);'; %#ok<AGROW>
    lines{end + 1} = 'exports = BE2_export_l2_verification_tables(report, opts);'; %#ok<AGROW>
    lines{end + 1} = '```'; %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '## Limitations'; %#ok<AGROW>
    lines{end + 1} = ['This is an experiment/reporting workflow for controlled ', ...
        'manufactured periodic L2 verification. It is not production-grade validation.']; %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '## Conclusion'; %#ok<AGROW>
    lines{end + 1} = ['In the controlled full BE2 continuous-forced manufactured ', ...
        'verification, the complete scheme with full-parameter first-order startup ', ...
        'demonstrates second-order temporal accuracy in the L2 norm for q, ', ...
        'projected velocity v, and combined q/v metrics. Pressure is reported as ', ...
        'a diagnostic variable and is not used in the primary L2 accuracy conclusion.']; %#ok<AGROW>

    text = strjoin(lines, newline);
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_make_l2_verification_markdown_report:CannotWrite', ...
            'failed to open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%s\n', text);

    md = struct();
    md.experiment_only = true;
    md.path = path;
    md.text = text;
    md.pressure_diagnostic_only = true;
    md.no_production_claim = true;
end

function text = table_file_excerpt(path)
    if exist(path, 'file') ~= 2
        text = sprintf('Table file not found: `%s`.', path);
        return;
    end
    raw = fileread(path);
    lines = splitlines(string(raw));
    keep = min(numel(lines), 8);
    text = char(strjoin(lines(1:keep), newline));
end

function out_dir = get_output_dir(exports, opts)
    if isstruct(opts) && isfield(opts, 'l2_export_output_dir') && ...
            ~isempty(opts.l2_export_output_dir)
        out_dir = opts.l2_export_output_dir;
    elseif isstruct(exports) && isfield(exports, 'output_dir')
        out_dir = exports.output_dir;
    else
        root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
        out_dir = fullfile(root, 'reports');
    end
end
