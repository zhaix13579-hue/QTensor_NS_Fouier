function latest_step = BE_stepfile_find_latest(outdir)
%BE_STEPFILE_FIND_LATEST  Find the latest completed step in a step-file directory.

    latest_info = fullfile(outdir, 'latest_step.mat');
    if exist(latest_info, 'file') == 2
        s = load(latest_info, 'latest_step');
        latest_step = double(s.latest_step);
        return;
    end

    files = dir(fullfile(outdir, 'step_*.mat'));
    if isempty(files)
        error('No step_*.mat files found in directory: %s', outdir);
    end

    steps = NaN(numel(files), 1);
    for k = 1:numel(files)
        token = regexp(files(k).name, '^step_(\d+)\.mat$', 'tokens', 'once');
        if ~isempty(token)
            steps(k) = str2double(token{1});
        end
    end
    steps = steps(~isnan(steps));
    if isempty(steps)
        error('No valid step_*.mat files found in directory: %s', outdir);
    end
    latest_step = max(steps);
end
