# Velocity Order Diagnostics Spec

Round 21 adds diagnostics to explain why velocity observed order is below two
in the short convergence smoke experiment. It does not alter residual, JVP, or
solver formulas.

## Quantities

Velocity diagnostics report:

```matlab
vdiag.v_l2
vdiag.v_linf
vdiag.v1_l2
vdiag.v2_l2
vdiag.v3_l2
vdiag.div_v_l2
vdiag.div_v_linf
vdiag.curl_or_vorticity_l2
vdiag.grad_v_l2
vdiag.v_mean_error
vdiag.v_component_dominance
```

These diagnostics are pressure-free. Pressure diagnostics stay in the Round 20
pressure diagnostic path.

## Diagnostic Questions

The velocity-focused report checks:

- which velocity component dominates the error;
- whether `v_tilde` and projected `v` have similar order;
- whether projection correction is responsible for order loss;
- whether the short startup window appears to dominate;
- whether the extra-fine reference is strong enough.

## Allowed Conclusions

The diagnostic conclusion is one of:

- `velocity_appears_second_order`
- `velocity_below_second_order_projection_effect_suspected`
- `velocity_below_second_order_startup_transient_suspected`
- `velocity_below_second_order_reference_not_strong_enough`
- `velocity_below_second_order_unresolved`
- `non_informative_machine_precision`

The report must not claim production-grade velocity second-order validation.
