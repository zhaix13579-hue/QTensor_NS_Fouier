function writer = BE_trajectory_writer_flush(writer)
%BE_TRAJECTORY_WRITER_FLUSH  Flush the in-memory frame buffer to disk.

    if isempty(writer) || writer.count == 0
        return;
    end

    idx = 1:writer.count;
    steps = writer.step_buffer(idx);
    cols = steps + 1;

    rows = 1:writer.state_size;
    writer.mat.qv_history(rows, cols) = writer.qv_buffer(rows, idx);
    writer.mat.t(1, cols) = writer.t_buffer(idx);
    writer.mat.completed_step = uint32(max(steps));

    writer.count = 0;
end
