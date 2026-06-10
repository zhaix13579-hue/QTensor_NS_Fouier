# BE_cpp_periodic_fft

Independent C++17 periodic Fourier-spectral port of `BE_periodic_fft_project_fast`.

This project is standalone: it does not symlink to `BE_cpp_hpc_port`, does not include files from another final project, and builds its own executable.

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBE_USE_FFTW=ON
cmake --build build
```

The periodic spectral backend uses FFTW3 when it is available.  Without FFTW3, the internal naive DFT fallback is allowed only for `n <= 8`, and constructing `PeriodicSpectral2D` with `n > 8` is a hard error.

On systems where FFTW is installed through Homebrew, CMake detects it through `pkg-config fftw3`.

## Run

```bash
./be_periodic_fft --config configs/periodic_default.json
```

CLI options override config values:

```bash
./be_periodic_fft --n 16 --ntime 1 --time 0.0001 --newton-tol 1e-6 --ic smooth_uniaxial --output trajectory_periodic_fft
```

Newton non-convergence is a hard error by default.  A step is converged when either the relative tolerance `newton_tol` or the absolute tolerance `newton_abs_tol` is satisfied.  `--allow-unconverged-output` exists for diagnostics, but acceptance runs should leave it disabled.

All run outputs are placed under the process current directory as:

```text
release/NS_data_dt_<dt>_steps_<ntime>_T_<time>_space_periodic_fourier_fft_n_<n>_backend_<backend>_bc_periodic_ic_<ic>_c02_<...>_c21_<...>_c22_<...>_c24_<...>_rhos_<...>_eta_<...>/
```

`--output` selects only the output prefix inside that generated directory; parent directories in `--output` are intentionally ignored.  The directory contains `<prefix>_stats.csv`, `run_metadata.txt`, and a `qn_steps/` subdirectory.

Console progress is emitted as parseable `step_stats` lines plus a final `run_summary`.  Each printed step reports only the current time step: energy, closure wall time, BFGS iteration counts, Newton wall time, Newton iterations, GMRES iterations, Newton relative and absolute residuals, and projected velocity divergence diagnostics.  The same data for every completed step is saved to the generated stats CSV, with `initial`, `step`, `failed_step` when applicable, and `summary` records.  `qn_steps/qn_steps_<step>.csv` saves one complete 8-component `q` snapshot per time step, including `qn_steps_000000.csv` for the initial value.  For the periodic grid, `div_int_*` excludes the outer one-cell frame and `div_global_*` uses all grid points.

## Presets

Supported periodic initial-condition presets:

- `isotropic_noise`: deterministic low-frequency Fourier noise with amplitude below `0.02`, zero velocity, and traceless Q stored through `q1..q5`.
- `smooth_uniaxial`: `Q = s(n n^T - I/3)` with `theta = theta0 + A sin(x) sin(y)` and zero velocity.
- `taylor_green_flow`: smooth uniaxial Q with `vx = U sin(x) cos(y)`, `vy = -U cos(x) sin(y)`.
- `shear_alignment_periodic`: smooth uniaxial Q with periodic shear-like velocity `vx = U sin(y)`, `vy = eps sin(x)`.
- `defect_pair_periodic`: periodic `+1/2` / `-1/2` phase field with `s(r) = s0 tanh(r1/core) tanh(r2/core)`.
- `biaxial_patch`: Gaussian blend from a uniaxial background to `R diag(0.20, -0.05, -0.15) R^T`.
- `multi_defect_lattice`: four periodic `+1/2` / `-1/2` defects with zero total charge.
- `random_director_smooth`: deterministic low-frequency random director and order-parameter field.
- `stripe_labyrinth`: periodic stripe/labyrinth director field with modulated scalar order.
- `biaxial_patch_array`: multiple Gaussian biaxial inclusions in a smooth uniaxial background.
- `nematic_droplet`: ordered island with a smooth interface and a softened central defect core.
- `anti_parallel_domain_walls`: two periodic domain walls between orthogonal director domains.
- `taylor_green_defect_pair`: defect pair coupled to a divergence-free Taylor-Green velocity field.
- `periodic_shear_band`: stronger periodic shear-alignment band with director modulation.
- `out_of_plane_helical`: 3D director field with periodic out-of-plane helical escape.
- `high_low_order_quench`: low-frequency random high/low scalar-order quench with isotropic patches.

The construction formulas for these richer presets are documented in `docs/PERIODIC_INITIAL_CONDITION_RECIPES.md`.

Aliases retained for compatibility:

- `normal` maps to the smooth uniaxial family.
- `stable` is a lower-amplitude smooth uniaxial state.
- `labyrinth` maps to `stripe_labyrinth`.
- `ordered_island` maps to `nematic_droplet`.
- `domain_walls` maps to `anti_parallel_domain_walls`.
- `shear_band` maps to `periodic_shear_band`.
- `helical_escape` maps to `out_of_plane_helical`.
- `order_quench` maps to `high_low_order_quench`.

Every generated Q initial value is checked for eigenvalue admissibility during normal startup:

```text
lambda_i(Q) in (-1/3, 2/3)
```

## MATLAB Reading

Each `qn_steps_*.csv` file can be read directly in MATLAB:

```matlab
T = readtable('release/NS_data_.../qn_steps/qn_steps_000001.csv');
```

## Notes

The production stepper uses the validated periodic full residual, old-time closure blocks from the C++ BFGS/Wolfe closure builder, analytic MATLAB `Jacobi_G`-style Jacobian-vector products, matrix-free GMRES, Fourier pressure projection, and CSV step output.  Finite-difference JVP is disabled in the production solver; `--jvp fd` exits with an error by policy.
