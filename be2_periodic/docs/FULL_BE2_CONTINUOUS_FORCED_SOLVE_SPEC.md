# Full BE2 Continuous-Forced Solve Spec

Round 30 adds an experiment-only full BE2 manufactured solve using the Round 27
continuous forcing map.  The forced residual is

```text
R_Q_forced = R_Q_unforced - dt * f_Q(t_n + dt/2)
R_v_forced = R_v_unforced - dt * f_v(t_n + dt/2)
```

The forcing is independent of the unknown vector, so the analytic JVP is the
existing second-order coupled JVP.  The new operator only replaces the stored
base residual with the full continuous-forced residual.

The solve path is smoke/experiment only:

```text
BE2_make_full_forced_exact_history
BE2_step2_full_continuous_forced_manufactured_smoke
BE2_run_short_full_continuous_forced_manufactured
BE2_full_continuous_forced_accuracy_experiment
```

No production residual, production JVP, production stepper, or production
trajectory runner is modified or added.
