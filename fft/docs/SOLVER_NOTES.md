# Solver Notes

## Newton/GMRES JVP Policy

Production Newton/GMRES uses `analytic_jacobi_g_periodic`, the C++ analytic Jacobian-vector action matching MATLAB `Jacobi_G.m`.

Finite-difference JVP is disabled in the production executable.  Passing `--jvp fd` exits with:

```text
Analytic Jacobi_G JVP is required for Newton/GMRES. Finite-difference JVP is disabled by project policy.
```

The local closure code still uses the existing BFGS inverse-Hessian update and Wolfe/cubic line-search structure.  That core algorithm was not changed.

GMRES convergence is measured relative to the preconditioned initial right-hand-side norm.  It must not use `max(1, norm(b))`, because that turns the relative tolerance into an absolute tolerance for small residuals and can make Newton stall near the fixed tolerance threshold.

## Strict Convergence

The executable treats Newton non-convergence as a hard failure by default.  A step is converged when either the relative tolerance `newton_tol` or the absolute tolerance `newton_abs_tol` is satisfied.  The production default is:

```text
newton_tol = 1e-8
newton_abs_tol = 1e-10
```

If neither criterion is satisfied after `newton_max`, the program returns nonzero and does not save the unconverged step as a completed `qn_steps` CSV.

The only override is explicit:

```text
--allow-unconverged-output
```

This option is for diagnostics only; the default acceptance path must leave `allow_unconverged_output=0`.

## Auto Iteration Limits

`RunConfig` stores:

```text
newton_max = -1
gmres_max = -1
```

After config and CLI parsing:

```text
newton_max = 8*n
gmres_max = 8*n*n
```

The executable prints the resolved values together with:

```text
jvp_mode=analytic
fft_backend=fftw
```

## Runtime Statistics

The executable emits one `step_stats` line for every printed time step.  The fields are key-value pairs and describe only the current step:

```text
step t energy closure_sec bfgs_iter bfgs_iter_max bfgs_converged newton_sec newton_iter gmres_iter newton_relres newton_absres div_int_rms div_int_max div_global_rms div_global_max div_global_mean converged
```

The full per-step diagnostics are also saved in the generated output directory:

```text
release/NS_data_.../<prefix>_stats.csv
```

Each run creates a current-working-directory relative folder named `release/NS_data_...`.  The name encodes `dt`, `ntime`, final time, periodic Fourier/FFT spatial discretization, FFT backend, boundary condition, initial condition, and model parameters `c02`, `c21`, `c22`, `c24`, `rhos`, and `eta`.  `--output` is interpreted as the output prefix inside this folder.  The folder also contains `run_metadata.txt` and `qn_steps/`.

The `qn_steps/` subdirectory stores a complete 8-component `q` snapshot for the initial value and every completed time step:

```text
qn_steps/qn_steps_000000.csv
qn_steps/qn_steps_000001.csv
qn_steps/qn_steps_000002.csv
...
qn_steps/qn_steps_index.csv
```

The CSV contains `initial`, `step`, `failed_step` when applicable, and `summary` records.  `summary` stores the run totals for closure time, BFGS iterations, Newton time, Newton iterations, and GMRES iterations.  If the program stops due to strict non-convergence, the unconverged trajectory is still refused, but the partial stats CSV is saved for diagnostics.  In this periodic code, `div_int_*` means the velocity divergence measured after pressure projection on grid points excluding the outer one-cell frame; `div_global_*` uses every periodic grid point.
