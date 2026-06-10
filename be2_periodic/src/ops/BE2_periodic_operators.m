function ops = BE2_periodic_operators(Nx, Ny, Lx, Ly)
%BE2_PERIODIC_OPERATORS Build 2D periodic Fourier grid and wave numbers.
    if nargin < 1 || isempty(Nx), Nx = 16; end
    if nargin < 2 || isempty(Ny), Ny = Nx; end
    if nargin < 3 || isempty(Lx), Lx = 2*pi; end
    if nargin < 4 || isempty(Ly), Ly = Lx; end

    if Nx < 2 || Ny < 2
        error('BE2_periodic_operators:InvalidGrid', 'Nx and Ny must be at least 2.');
    end

    x = (0:Nx-1) * Lx / Nx;
    y = (0:Ny-1) * Ly / Ny;
    [X, Y] = meshgrid(x, y);

    kx = (2*pi/Lx) * fft_modes(Nx);
    ky = (2*pi/Ly) * fft_modes(Ny);
    [KX, KY] = meshgrid(kx, ky);
    K2 = KX.^2 + KY.^2;

    ops = struct();
    ops.Nx = Nx;
    ops.Ny = Ny;
    ops.Lx = Lx;
    ops.Ly = Ly;
    ops.dx = Lx / Nx;
    ops.dy = Ly / Ny;
    ops.x = x;
    ops.y = y;
    ops.X = X;
    ops.Y = Y;
    ops.kx = kx;
    ops.ky = ky;
    ops.KX = KX;
    ops.KY = KY;
    ops.K2 = K2;
end

function modes = fft_modes(N)
    if mod(N, 2) == 0
        modes = [0:(N/2-1), -N/2:-1];
    else
        modes = [0:((N-1)/2), (-(N-1)/2):-1];
    end
end
