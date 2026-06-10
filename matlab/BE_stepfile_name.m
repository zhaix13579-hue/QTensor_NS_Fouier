function filename = BE_stepfile_name(outdir, step)
%BE_STEPFILE_NAME  Return the standard file name for one saved step.
    filename = fullfile(outdir, sprintf('step_%06d.mat', double(step)));
end
