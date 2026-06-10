# Performance Notes

## FFT Backend

`PeriodicSpectral2D` uses FFTW3 when available.  If FFTW3 is not found at build time, the naive DFT fallback is allowed only for `n <= 8`; `n > 8` raises an error instead of silently using the O(n^4) path.

Configure with `BE_USE_FFTW=ON` in FFTW environments:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBE_USE_FFTW=ON
cmake --build build -j
```

If FFTW3 is unavailable, configure with `-DBE_USE_FFTW=OFF`; those builds are limited to `n <= 8` by construction.  The local validation used FFTW 3.3.10 detected through `pkg-config`.

## Small Runs

Release executable, FFTW backend, analytic Jacobi_G JVP, `newton_tol=1e-8`, `newton_abs_tol=1e-10`, `allow_unconverged_output=0`.  The `qn_steps/` folder writes one complete CSV `q` snapshot per time step.

| Case | Command parameters | FFT backend | Total seconds | `/usr/bin/time real` | Newton iters | GMRES iters | Converged | Per-step disk write |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| n=16 | `--n 16 --ntime 1 --time 0.0001` | `fftw` | 0.0211679 | 0.03 | 1 | 14 | yes | yes |
| n=32 | `--n 32 --ntime 1 --time 0.0005` | `fftw` | 0.420197 | 0.44 | 2 | 20 | yes | yes |
| n=32, dt=1e-5 | `--n 32 --ntime 5 --time 0.00005` | `fftw` | 1.10979 | not measured | 1 per step | 12 per step | yes | yes |

The `n=16` and `dt=1e-5` rows reach an absolute residual of order `1e-10` before the relative residual reaches `1e-8`; they are accepted through `newton_abs_tol`, not through `--allow-unconverged-output`.

These runs confirm that `n=16` and `n=32` small production paths no longer hit the previous naive DFT bottleneck.
