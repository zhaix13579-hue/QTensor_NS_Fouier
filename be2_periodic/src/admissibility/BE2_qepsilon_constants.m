function c = BE2_qepsilon_constants(epsilon)
%BE2_QEPSILON_CONSTANTS Constants for the Q_epsilon eigenvalue simplex.
    if nargin < 1 || isempty(epsilon)
        epsilon = 1.0e-5;
    end
    if epsilon <= 0 || epsilon >= 1/3
        error('BE2_qepsilon_constants:InvalidEpsilon', ...
            'epsilon must lie in (0, 1/3).');
    end

    c = struct();
    c.epsilon = epsilon;
    c.L = -1/3 + epsilon;
    c.U =  2/3 - 2*epsilon;
    c.Smax = 1/3 - epsilon;
    c.C_low = -1 + 3*epsilon;
    c.C_high = 1 - 3*epsilon;
end

