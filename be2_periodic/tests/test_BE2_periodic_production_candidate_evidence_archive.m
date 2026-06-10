function diag = test_BE2_periodic_production_candidate_evidence_archive()
%TEST_BE2_PERIODIC_PRODUCTION_CANDIDATE_EVIDENCE_ARCHIVE Round 42 archive.
    out = fullfile(tempdir, 'be2_round42_evidence_archive');
    archive = BE2_periodic_production_candidate_evidence_archive(struct( ...
        'export_dir', out));
    if exist(archive.markdown_path, 'file') ~= 2 || ...
            exist(archive.mat_path, 'file') ~= 2
        error('test_BE2_periodic_production_candidate_evidence_archive:MissingFile', ...
            'archive files were not generated.');
    end
    txt = lower(fileread(archive.markdown_path));
    required = {'l2 manufactured verification', ...
        'bfgs+linesearch closure', 'bounded smoke', ...
        'restart-chain', 'stress-matrix', 'limitations'};
    for k = 1:numel(required)
        if ~contains(txt, required{k})
            error('test_BE2_periodic_production_candidate_evidence_archive:MissingText', ...
                'archive missing %s.', required{k});
        end
    end
    if ~contains(txt, 'not fully production-validated') || ...
            archive.production_validated || ~archive.pressure_diagnostic_only
        error('test_BE2_periodic_production_candidate_evidence_archive:BadPolicy', ...
            'archive maturity policy is incorrect.');
    end

    diag = struct();
    diag.markdown_exists = exist(archive.markdown_path, 'file') == 2;
    diag.mat_exists = exist(archive.mat_path, 'file') == 2;
    diag.l2_verification_status = archive.l2_verification_status;
    diag.n32_status = archive.n32_status;
    diag.production_validated = archive.production_validated;
end
