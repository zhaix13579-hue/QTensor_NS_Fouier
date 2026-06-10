function bundle = BE2_l2_verification_reproducibility_bundle(opts)
%BE2_L2_VERIFICATION_REPRODUCIBILITY_BUNDLE Round 35 reproducibility bundle.
%   Creates reporting instructions and small-grid exported artifacts.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    out_dir = get_output_dir(opts);
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end

    report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts);
    summary = BE2_l2_verification_report_summary(report);
    exports = BE2_export_l2_verification_tables(report, opts);
    tex = BE2_make_l2_verification_latex_tables(report, exports, opts);
    plot_data = BE2_make_l2_verification_plot_data(report, exports, opts);
    md = BE2_make_l2_verification_markdown_report(report, exports, opts);

    repro_path = fullfile(out_dir, 'l2_verification_reproducibility_round35.md');
    lines = {};
    lines{end + 1} = '# Round 35 L2 Verification Reproducibility'; %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = 'Run from MATLAB with the BE2 periodic project as current folder:'; %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '```matlab'; %#ok<AGROW>
    lines{end + 1} = 'startup_be2'; %#ok<AGROW>
    lines{end + 1} = 'opts = struct(''l2_verification_Nx'', 4, ''l2_verification_Ny'', 4, ...'; %#ok<AGROW>
    lines{end + 1} = '    ''l2_verification_T'', 2.0e-3, ''l2_ntime_list'', [2, 4, 8]);'; %#ok<AGROW>
    lines{end + 1} = 'report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts);'; %#ok<AGROW>
    lines{end + 1} = 'summary = BE2_l2_verification_report_summary(report);'; %#ok<AGROW>
    lines{end + 1} = 'exports = BE2_export_l2_verification_tables(report, opts);'; %#ok<AGROW>
    lines{end + 1} = 'md = BE2_make_l2_verification_markdown_report(report, exports, opts);'; %#ok<AGROW>
    lines{end + 1} = 'tex = BE2_make_l2_verification_latex_tables(report, exports, opts);'; %#ok<AGROW>
    lines{end + 1} = 'plot_data = BE2_make_l2_verification_plot_data(report, exports, opts);'; %#ok<AGROW>
    lines{end + 1} = '```'; %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = 'Manual higher-resolution command:'; %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = '```matlab'; %#ok<AGROW>
    lines{end + 1} = 'run(''be2_periodic/examples/run_BE2_L2_verification_n31.m'')'; %#ok<AGROW>
    lines{end + 1} = '```'; %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = ['n=31 is a manual verification experiment and is not ', ...
        'part of the default test suite.']; %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = 'Generated artifact paths:'; %#ok<AGROW>
    lines{end + 1} = sprintf('- Markdown summary: `%s`', md.path); %#ok<AGROW>
    lines{end + 1} = sprintf('- Primary order TeX: `%s`', tex.paths.primary_orders); %#ok<AGROW>
    lines{end + 1} = sprintf('- Acceptance TeX: `%s`', tex.paths.acceptance); %#ok<AGROW>
    lines{end + 1} = sprintf('- Plot data CSV: `%s`', plot_data.paths.csv); %#ok<AGROW>
    lines{end + 1} = ''; %#ok<AGROW>
    lines{end + 1} = 'This reporting bundle is not a production runner.'; %#ok<AGROW>

    text = strjoin(lines, newline);
    fid = fopen(repro_path, 'w');
    if fid < 0
        error('BE2_l2_verification_reproducibility_bundle:CannotWrite', ...
            'failed to open %s.', repro_path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%s\n', text);

    bundle = struct();
    bundle.experiment_only = true;
    bundle.report = report;
    bundle.summary = summary;
    bundle.exports = exports;
    bundle.markdown = md;
    bundle.latex = tex;
    bundle.plot_data = plot_data;
    bundle.reproducibility_markdown_path = repro_path;
    bundle.reproducibility_markdown_text = text;
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    bundle.manual_n31_script = fullfile(root, 'examples', ...
        'run_BE2_L2_verification_n31.m');
    bundle.no_production_runner = true;
end

function out_dir = get_output_dir(opts)
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    out_dir = fullfile(root, 'reports');
    if isstruct(opts) && isfield(opts, 'l2_export_output_dir') && ...
            ~isempty(opts.l2_export_output_dir)
        out_dir = opts.l2_export_output_dir;
    end
end
