# Periodic Solver Failure Policy

Status: production-candidate failure handling policy. It is not yet a fully production-validated solver.

## Closure Failure

Closure uses the locked MATLAB BFGS plus LineSearch path. If closure fails and `opts.stop_on_closure_failure = true`, the step or run returns `success = false` with a `closure_failure:*` reason. The run records closure counters and q-margin diagnostics when available. There must be no silent NaN closure.

## Newton Failure

If Newton/GMRES does not meet the residual policy and `opts.stop_on_newton_failure = true`, the run stops with a startup or Newton failure reason. Residual history and Newton/GMRES counts remain diagnostics; the workflow must not report fake success.

## Q Inadmissibility

Initial states and accepted steps must be q-admissible. The existing q line-search policy protects candidate updates. If q admissibility cannot be maintained and `opts.stop_on_q_inadmissible = true`, the run returns a q-inadmissibility reason.

## Projection Divergence

The second-order pressure projection records divergence before and after projection. The default threshold is infinite, so divergence is diagnostic-only unless `opts.divergence_failure_threshold` is set. If the threshold is exceeded, the step returns `projection_divergence_too_large`.

## Pressure

Pressure is zero-mean normalized when `opts.pressure_zero_mean = true`. Pressure remains diagnostic-only and is not added to the primary q/v combined norm policy.
