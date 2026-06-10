# Periodic Solver Restart Policy

Status: restart support for the bounded production-candidate periodic workflow. It is not a fully production-validated solver.

Round 37 lightweight output saved only:

```text
q_cur
v_cur
p_cur
time
step
```

That is sufficient for load/inspection but not sufficient for second-order restart because the next second-order step also needs:

```text
q_prev
v_prev
```

Round 38 adds:

```matlab
opts.save_restart_history = true
```

When this option is enabled, saved states also include `q_prev` and `v_prev`. The output remains lightweight: it does not save closure heavy blocks, dense JVP artifacts, or Krylov vectors.

Restart behavior:

```matlab
loaded = BE2_load_periodic_run_lightweight(path);
[result2, run_info2] = BE2_restart_periodic_case_from_lightweight(path, restart_opts);
```

If restart history is missing, the restart helper returns:

```text
run_info.reason = insufficient_history_for_second_order_restart
```

It must not silently rebuild missing history or fake a successful restart.
