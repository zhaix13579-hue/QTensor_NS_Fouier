# Temporal Convergence Protocol V2

## Purpose

Protocol V2 keeps the Round 19 smoke experiment small and deterministic, but
changes the convergence interpretation:

- q and velocity are the primary convergence quantities;
- pressure is reported separately;
- the primary combined norm is `combined_qv_l2`;
- `combined_qv_l2` does not include pressure;
- the experiment remains smoke-only and is not a production second-order proof.

## Default Setup

- `Nx = Ny = 4`
- `T = 2e-5`
- comparison `dt_list = [1e-5, 5e-6, 2.5e-6]`
- reference `dt_ref = 1.25e-6`
- startup policy: `first_order_startup`
- nonlinear stepper: `BE2_step2_newton_smoke`

## Flow

For each comparison dt and for `dt_ref`:

1. Build deterministic smooth state at `t0`.
2. Run first-step startup smoke helper to obtain `q1, v1, p1`.
3. Use the Newton smoke second-order stepper from `t1` to `T`.
4. Compare each comparison-dt final state to the extra-fine reference.
5. Estimate observed order for q, velocity, `combined_qv`, pressure, and grad-pressure.

## Interpretation

The report may be marked velocity-informative if q/v errors are finite,
monotone decreasing, and above the roundoff floor. Pressure can be lower order
without invalidating the velocity-focused smoke diagnostic.

This protocol does not claim production-grade second-order validation.
