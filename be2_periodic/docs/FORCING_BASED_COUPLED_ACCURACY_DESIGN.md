# Forcing-Based Coupled Accuracy Design

Round 24 does not implement a forced coupled BE2 solve. It records the design
needed for a future independent manufactured-solution experiment.

## Goal

Choose smooth periodic exact fields:

```text
Q_exact(t,x,y)
v_exact(t,x,y)
p_exact(t,x,y)
```

with q admissibility and divergence-free velocity. Evaluate the existing BE2
discrete residual on the exact histories:

```text
forcing_Q = R_Q(Q_exact, v_exact, p_exact)
forcing_v = R_v(Q_exact, v_exact, p_exact)
```

Then solve an experiment-only forced problem and compare against the exact
manufactured state.

## Required Guardrails

- Do not modify `BE2_residual_coupled_second_order_periodic`.
- Do not modify analytic JVP formulas.
- Add forcing only in an experiment wrapper.
- Keep grid and time windows smoke-sized until the protocol is validated.
- Do not claim production-grade convergence from smoke tests.

## Stub

```matlab
design = BE2_forcing_based_coupled_design_stub(opts)
```

The stub returns required forcing fields, non-goals, and recommended next steps.
