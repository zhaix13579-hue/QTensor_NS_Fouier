function rel = relative_energy_change_legendre(enew, eold)
%RELATIVE_ENERGY_CHANGE_LEGENDRE  Relative total-energy increment.
    rel = abs(enew - eold) / max(1, abs(eold));
end
