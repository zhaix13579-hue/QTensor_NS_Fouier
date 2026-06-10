function test_legendre_stepfile_latest_stride()
%TEST_LEGENDRE_STEPFILE_LATEST_STRIDE  Latest restart works with sparse full frames.
    addpath(fileparts(mfilename('fullpath')));

    outdir = tempname;
    cleanup = onCleanup(@() cleanup_dir(outdir));

    qv0 = (1:16).';
    p0 = (1:4).';
    writer = BE_stepfile_writer_open(outdir, qv0, p0, 10, 0.1, struct(), ...
        struct('precision', 'double', 'overwrite', true, ...
        'latest_save_mode', 'state_only'));

    writer = BE_stepfile_writer_append(writer, 0, 0, qv0, p0, struct('tag', 'initial'), true);
    qv2 = qv0 + 2;
    p2 = p0 - 2;
    writer = BE_stepfile_writer_append(writer, 2, 0.2, qv2, p2, struct('tag', 'latest_only'), false);

    assert(exist(BE_stepfile_name(outdir, 0), 'file') == 2);
    assert(exist(BE_stepfile_name(outdir, 2), 'file') ~= 2);

    [qv, p, t, step, ~, diag] = BE_stepfile_read_frame(outdir, 'latest');
    assert(step == 2);
    assert(abs(t - 0.2) < 10 * eps);
    assert(norm(qv - qv2, inf) == 0);
    assert(norm(p - p2, inf) == 0);
    assert(isstruct(diag) && ~isfield(diag, 'tag'));

    [qv, p, t, step, ~, diag] = BE_stepfile_read_frame(outdir, 0);
    assert(step == 0);
    assert(t == 0);
    assert(norm(qv - qv0, inf) == 0);
    assert(norm(p - p0, inf) == 0);
    assert(strcmp(diag.tag, 'initial'));

    outdir_full = tempname;
    cleanup_full = onCleanup(@() cleanup_dir(outdir_full));
    writer = BE_stepfile_writer_open(outdir_full, qv0, p0, 10, 0.1, struct(), ...
        struct('precision', 'double', 'overwrite', true, ...
        'latest_save_mode', 'full'));
    writer = BE_stepfile_writer_append(writer, 0, 0, qv0, p0, struct('tag', 'initial'), true);
    writer = BE_stepfile_writer_append(writer, 2, 0.2, qv2, p2, struct('tag', 'latest_full'), false);
    [qv, p, t, step, ~, diag] = BE_stepfile_read_frame(outdir_full, 'latest');
    assert(step == 2);
    assert(abs(t - 0.2) < 10 * eps);
    assert(norm(qv - qv2, inf) == 0);
    assert(norm(p - p2, inf) == 0);
    assert(strcmp(diag.tag, 'latest_full'));

    outdir_pointer = tempname;
    cleanup_pointer = onCleanup(@() cleanup_dir(outdir_pointer));
    writer = BE_stepfile_writer_open(outdir_pointer, qv0, p0, 10, 0.1, struct(), ...
        struct('precision', 'double', 'overwrite', true, ...
        'latest_save_mode', 'pointer_only'));
    writer = BE_stepfile_writer_append(writer, 0, 0, qv0, p0, struct('tag', 'initial'), true);
    writer = BE_stepfile_writer_append(writer, 2, 0.2, qv2, p2, struct('tag', 'latest_pointer'), false);
    [qv, p, t, step, ~, diag] = BE_stepfile_read_frame(outdir_pointer, 'latest');
    assert(step == 0);
    assert(t == 0);
    assert(norm(qv - qv0, inf) == 0);
    assert(norm(p - p0, inf) == 0);
    assert(strcmp(diag.tag, 'initial'));

    fprintf('Stepfile latest-stride test passed.\n');
end

function cleanup_dir(outdir)
    if exist(outdir, 'dir') == 7
        rmdir(outdir, 's');
    end
end
