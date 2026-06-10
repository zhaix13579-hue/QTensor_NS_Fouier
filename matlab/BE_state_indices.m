function [q_index, v_index] = BE_state_indices(n)
    % Indices for Q and velocity blocks in the 8-component nodal state vector.

    v_l = 8 * n * n;
    q_index = zeros(5 * n * n, 1);
    v_index = zeros(3 * n * n, 1);

    for comp = 1:5
        q_index(comp:5:end) = comp:8:v_l;
    end

    for comp = 1:3
        v_index(comp:3:end) = 5 + comp:8:v_l;
    end
end
