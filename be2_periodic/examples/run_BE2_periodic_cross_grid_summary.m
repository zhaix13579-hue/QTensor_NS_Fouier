%RUN_BE2_PERIODIC_CROSS_GRID_SUMMARY Build Round 43 cross-grid summary.
%   This example expects Round 42/43 artifact structs to be available.
startup_be2;
load(fullfile(pwd, 'reports', 'round42_results.mat'), 'long2', 'case32');
load(fullfile(pwd, 'reports', 'round43_results.mat'), ...
    'case16long', 'case32ext');
trend = BE2_periodic_cross_grid_diagnostics_summary( ...
    {long2, case16long, case32, case32ext}, struct());
disp(trend);
