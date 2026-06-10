# Pressure Diagnostic Only For L2 Verification

Round 34 is an L2-only verification round for `q`, projected velocity `v`,
temporary velocity `vtilde`, and `combined_qv`.

Pressure is intentionally excluded from the primary combined norm:

```matlab
combined_qv_l2 = sqrt(q_l2^2 + v_l2^2)
```

The following are auxiliary diagnostics only:

```text
p_zero_mean_l2
gradp_l2
```

Pressure order must not decide whether the Round 34 L2 verification passes.
This policy avoids turning pressure gauge/projection diagnostics into the
primary accuracy claim.
