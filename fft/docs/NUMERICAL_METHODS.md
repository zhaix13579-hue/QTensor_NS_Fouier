# Numerical methods

The spatial discretization is periodic Fourier pseudo-spectral collocation on a uniform `n x n` grid.

The time step follows the validated semi-implicit Beris-Edwards residual:

- old-time local closure blocks `M`, `M_inv`, `m4P`, and `Q4`;
- implicit `nu_plus`;
- explicit `nu_minus`;
- flow coupling through `computeKappaTNProjection`, `computeDivNMuS`, and `computeDivKappaM4`;
- matrix-free Newton/GMRES;
- Fourier pressure projection with zero-mean gauge.

The local closure keeps the BFGS inverse-Hessian update and Wolfe/cubic line-search structure.  The production Newton JVP is the analytic periodic `Jacobi_G` action ported from MATLAB; finite-difference JVP is reserved only for external diagnostic tests and is not a production fallback.
