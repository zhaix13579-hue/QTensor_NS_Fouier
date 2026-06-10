# Runtime Cap And Progress Policy

Status: Round 41 progress and safety-stop policy for bounded solver runs.

## Progress Fields

Progress records include:

```text
step
time
runtime_elapsed
q_margin_min
div_after_projection
newton_iterations
gmres_iterations
closure_max_iter
closure_max_grad_norm
residual_reduction_ratio
```

## Runtime Cap

The runtime cap is checked between completed solver steps. It does not alter a numerical step while it is being solved.

If the cap is reached before all requested steps complete, the run is marked:

```text
reason = runtime_cap_reached
```

The report must clearly mark the run as incomplete.
