function key = BE_block5_cache_key(A)
    % Lightweight cache key for structured 5-by-5 block operators.

    if isstruct(A) && isfield(A, 'format') && strcmp(A.format, 'block5') && isfield(A, 'id')
        key = A.id;
    else
        key = [];
    end
end
