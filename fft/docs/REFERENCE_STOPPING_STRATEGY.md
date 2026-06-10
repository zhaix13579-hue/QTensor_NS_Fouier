# Reference-style stopping and failure strategy

This periodic FFT version now follows the stopping logic used in `reference.zip` as closely as possible while preserving the periodic Fourier formulation and the analytic `Jacobi_G` Jacobian-vector product.

## Newton stopping

For each time step, the nonlinear solve stops when either condition holds:

```text
final_residual_norm <= newton_abs_tol
final_residual_norm / initial_residual_norm <= newton_tol
```

If the initial residual is zero, the relative residual is recorded as zero. The comparison is inclusive (`<=`), matching the reference code.

## GMRES failure handling

The Newton linear solve must use the analytic `Jacobi_G` path. Finite-difference JVP is still disabled.

If GMRES does not converge to `gmres_tol`, the Newton step is marked as failed with

```text
failure_reason = gmres_failed
```

The main driver then refuses to save the unconverged step unless `--allow-unconverged-output` is explicitly supplied. This mirrors the reference program's strict non-convergence policy while still writing partial diagnostics.

## Physical admissibility line search

The Newton update uses a physical-region protection line search. Starting from `alpha = 1`, the step is halved until the candidate Q field remains admissible. If no admissible alpha is found above `1e-12`, the step is marked as failed with

```text
failure_reason = line_search_failed_admissibility
```

## Steady-state early stopping

The driver monitors

```text
q_relative_change      = ||q^{n+1} - q^n|| / max(1, ||q^n||)
energy_relative_change = |E^{n+1} - E^n| / max(1, |E^n|)
```

If both are below their tolerances for `steady_patience` consecutive steps after `steady_min_steps`, the run stops early with

```text
stop_reason = steady_state
```

Default values:

```text
enable_steady_stop       = true
steady_q_rel_tol         = 1e-10
steady_energy_rel_tol    = 1e-12
steady_patience          = 20
steady_min_steps         = 1000
```

## Manual truncation

Use `--stop-step <k>` or JSON key `"stop_step": k` to run only through step `k`. The summary row records

```text
stop_reason = stop_step
```

## CLI options

```bash
--disable-steady-stop
--enable-steady-stop
--steady-q-rel-tol <value>
--steady-energy-rel-tol <value>
--steady-patience <int>
--steady-min-steps <int>
--stop-step <int>
```

The same parameter names are accepted in JSON config files, with snake_case keys.

## New stats columns

The stats CSV appends these columns:

```text
q_relative_change, energy_relative_change, steady_counter, stop_reason, failure_reason
```
