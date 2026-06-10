function writer = BE_trajectory_writer_append(writer, step, t, qv)
%BE_TRAJECTORY_WRITER_APPEND  Append one time frame to the trajectory writer.

    if isempty(writer)
        return;
    end
    if numel(qv) ~= writer.state_size
        error('State size mismatch: got %d entries, expected %d.', numel(qv), writer.state_size);
    end

    writer.count = writer.count + 1;
    if writer.count > writer.buffer_size
        writer = BE_trajectory_writer_flush(writer);
        writer.count = 1;
    end

    writer.step_buffer(writer.count) = step;
    writer.t_buffer(writer.count) = t;
    if strcmp(writer.precision, 'single')
        writer.qv_buffer(:, writer.count) = single(qv(:));
    else
        writer.qv_buffer(:, writer.count) = qv(:);
    end

    if writer.count >= writer.buffer_size
        writer = BE_trajectory_writer_flush(writer);
    end
end
