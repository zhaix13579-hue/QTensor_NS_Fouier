% One-click MATLAB comparison for C++ and MATLAB qn_step histories.
%
% Usage:
%   Open this file in MATLAB and click Run.
%
% Optional:
%   If you want to compare a specific run, set run_dir below. Leave it empty
%   to auto-detect the newest folder under compare_runs.

clear;
clc;

run_dir = '';

script_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(script_dir);

if isempty(run_dir)
    run_dir = local_find_latest_compare_run(fullfile(project_root, 'compare_runs'));
else
    if ~isfolder(run_dir)
        error('Configured run_dir does not exist: %s', run_dir);
    end
end

cpp_dir = fullfile(run_dir, 'cpp_qn_steps');
matlab_dir = fullfile(run_dir, 'matlab_qn_steps');
out_csv = fullfile(run_dir, 'error_by_step_matlab.csv');
out_mat = fullfile(run_dir, 'error_by_step_matlab.mat');
out_png = fullfile(run_dir, 'error_by_step_matlab.png');

if ~isfolder(cpp_dir)
    error('C++ qn directory not found: %s', cpp_dir);
end
if ~isfolder(matlab_dir)
    error('MATLAB qn directory not found: %s', matlab_dir);
end

cpp_files = dir(fullfile(cpp_dir, 'qn_step_*.mat'));
matlab_files = dir(fullfile(matlab_dir, 'qn_step_*.mat'));
if isempty(cpp_files) || isempty(matlab_files)
    error('Could not find qn_step_*.mat files in both directories.');
end

cpp_steps = local_extract_steps({cpp_files.name});
matlab_steps = local_extract_steps({matlab_files.name});
steps = intersect(cpp_steps, matlab_steps);
steps = sort(steps(:));
if isempty(steps)
    error('No common qn_step files found.');
end

time = nan(numel(steps), 1);
abs_l2 = nan(numel(steps), 1);
rel_l2 = nan(numel(steps), 1);
abs_linf = nan(numel(steps), 1);
rms_error = nan(numel(steps), 1);

for idx = 1:numel(steps)
    step = steps(idx);
    filename = sprintf('qn_step_%06d.mat', step);
    cpp_data = load(fullfile(cpp_dir, filename), 'qn', 't');
    matlab_data = load(fullfile(matlab_dir, filename), 'qn', 't');

    cpp_q = cpp_data.qn(:);
    matlab_q = matlab_data.qn(:);
    if numel(cpp_q) ~= numel(matlab_q)
        error('Vector length mismatch at step %d: C++=%d, MATLAB=%d.', ...
            step, numel(cpp_q), numel(matlab_q));
    end

    diff_q = cpp_q - matlab_q;
    abs_l2(idx) = norm(diff_q, 2);
    rel_l2(idx) = abs_l2(idx) / max(1, norm(matlab_q, 2));
    abs_linf(idx) = norm(diff_q, inf);
    rms_error(idx) = sqrt(mean(diff_q.^2));

    if isfield(cpp_data, 't')
        time(idx) = double(cpp_data.t);
    elseif isfield(matlab_data, 't')
        time(idx) = double(matlab_data.t);
    else
        time(idx) = step;
    end
end

result = table(steps, time, abs_l2, rel_l2, abs_linf, rms_error, ...
    'VariableNames', {'step', 'time', 'abs_l2', 'rel_l2', 'abs_linf', 'rms'});
writetable(result, out_csv);
save(out_mat, 'result', 'run_dir', 'cpp_dir', 'matlab_dir');

[max_linf_value, max_linf_idx] = max(abs_linf);
[max_rel_value, max_rel_idx] = max(rel_l2);

fprintf('\nComparison finished.\n');
fprintf('Run directory: %s\n', run_dir);
fprintf('Compared steps: %d to %d (%d files)\n', steps(1), steps(end), numel(steps));
fprintf('CSV written: %s\n', out_csv);
fprintf('MAT written: %s\n', out_mat);
fprintf('Max Linf error: %.17e at step %d, time %.17g\n', ...
    max_linf_value, steps(max_linf_idx), time(max_linf_idx));
fprintf('Max relative L2 error: %.17e at step %d, time %.17g\n', ...
    max_rel_value, steps(max_rel_idx), time(max_rel_idx));
fprintf('Final step %d: Linf = %.17e, rel_l2 = %.17e, abs_l2 = %.17e, rms = %.17e\n', ...
    steps(end), abs_linf(end), rel_l2(end), abs_l2(end), rms_error(end));

figure('Color', 'w', 'Name', 'C++ vs MATLAB qn error');
tiledlayout(2, 1);

nexttile;
semilogy(steps, max(abs_linf, eps), 'LineWidth', 1.5);
grid on;
xlabel('step');
ylabel('Linf error');
title('C++ vs MATLAB max absolute error');

nexttile;
semilogy(steps, max(rel_l2, eps), 'LineWidth', 1.5);
grid on;
xlabel('step');
ylabel('relative L2 error');
title('C++ vs MATLAB relative L2 error');

exportgraphics(gcf, out_png, 'Resolution', 160);
fprintf('Plot written: %s\n\n', out_png);

function run_dir = local_find_latest_compare_run(compare_root)
    if ~isfolder(compare_root)
        error('compare_runs folder not found: %s', compare_root);
    end

    candidates = dir(compare_root);
    candidates = candidates([candidates.isdir]);
    candidates = candidates(~ismember({candidates.name}, {'.', '..'}));
    if isempty(candidates)
        error('No compare run folders found under: %s', compare_root);
    end

    valid = false(numel(candidates), 1);
    for i = 1:numel(candidates)
        candidate_dir = fullfile(compare_root, candidates(i).name);
        valid(i) = isfolder(fullfile(candidate_dir, 'cpp_qn_steps')) && ...
            isfolder(fullfile(candidate_dir, 'matlab_qn_steps'));
    end
    candidates = candidates(valid);
    if isempty(candidates)
        error('No compare run folder contains both cpp_qn_steps and matlab_qn_steps.');
    end

    [~, idx] = max([candidates.datenum]);
    run_dir = fullfile(compare_root, candidates(idx).name);
end

function steps = local_extract_steps(names)
    steps = nan(numel(names), 1);
    for i = 1:numel(names)
        token = regexp(names{i}, '^qn_step_(\d+)\.mat$', 'tokens', 'once');
        if isempty(token)
            continue;
        end
        steps(i) = str2double(token{1});
    end
    steps = steps(isfinite(steps));
end
