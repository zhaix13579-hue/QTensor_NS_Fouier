function varargout = BE2_periodic_gradient(f, ops)
%BE2_PERIODIC_GRADIENT Fourier periodic gradient.
    [fx, fy] = BE2_periodic_derivatives(f, ops);
    if nargout <= 1
        varargout{1} = cat(3, fx, fy);
    else
        varargout{1} = fx;
        varargout{2} = fy;
    end
end

