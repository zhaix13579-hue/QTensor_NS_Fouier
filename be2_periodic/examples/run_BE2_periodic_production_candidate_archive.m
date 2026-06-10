%RUN_BE2_PERIODIC_PRODUCTION_CANDIDATE_ARCHIVE Build Round 42 archive.
%   This reads saved artifacts and does not rerun solver cases.
startup_be2;
status = BE2_periodic_multi_round_status_from_artifacts([], struct());
archive = BE2_periodic_production_candidate_evidence_archive(struct());
disp(status);
disp(archive);
