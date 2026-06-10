function rel = relative_state_change_legendre(qnew, qold)
%RELATIVE_STATE_CHANGE_LEGENDRE  L2 relative state increment.
    if numel(qnew) ~= numel(qold)
        error('relative_state_change_legendre:SizeMismatch', ...
            'qnew and qold must have the same number of entries.');
    end
    rel = norm(qnew(:) - qold(:), 2) / max(1, norm(qold(:), 2));
end
