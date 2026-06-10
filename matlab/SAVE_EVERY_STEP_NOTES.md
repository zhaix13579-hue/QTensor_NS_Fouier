# One-file-per-step saving and restart

This version uses one MAT file per time step by default.  The main directory is

```matlab
trajectory_dirichlet_legendre_steps/
```

The files are

```text
metadata.mat
latest_step.mat
step_000000.mat
step_000001.mat
step_000002.mat
...
```

Each `step_******.mat` file contains

```matlab
step   % integer time step
t      % physical time
qv     % full Q/velocity state
p      % pressure/correction state used by the next step
diag   % diagnostics for this step
```

Saving `p` is important for restart.  Restarting from only `qv` is possible but
less consistent with the pressure-correction formulation.

## Fresh run

In `Qtensor_flow2D_main_legendre.m`, use

```matlab
save_step_files = true;
step_output_dir = 'trajectory_dirichlet_legendre_steps';
restart_from_step_files = false;
overwrite_step_files = ~restart_from_step_files;
```

Then run

```matlab
clear; clc
Qtensor_flow2D_main_legendre
```

This deletes any old `trajectory_dirichlet_legendre_steps` directory and starts
from step 0.

## Restart from latest saved step

After an interrupted run, edit the top of `Qtensor_flow2D_main_legendre.m` to

```matlab
restart_from_step_files = true;
restart_step = 'latest';
overwrite_step_files = ~restart_from_step_files;
```

Then run

```matlab
clear; clc
Qtensor_flow2D_main_legendre
```

The code reads `latest_step.mat`, loads the corresponding `step_******.mat`, and
continues from `start_step + 1`.  Existing step files are not deleted.

## Restart from a specified step

For example, to restart from step 200, use

```matlab
restart_from_step_files = true;
restart_step = 200;
```

## Read one frame manually

```matlab
[qv, p, t, step, meta, diag] = BE_stepfile_read_frame('trajectory_dirichlet_legendre_steps', 'latest');
```

or

```matlab
[qv, p, t, step] = BE_stepfile_read_frame('trajectory_dirichlet_legendre_steps', 100);
```

For compatibility, the old reader also accepts this directory format:

```matlab
[qv, t, meta, p, diag] = BE_trajectory_read_frame('trajectory_dirichlet_legendre_steps', 'latest');
```

## Disk and speed notes

One-file-per-step saving is safer but slower than a single large MAT file.  For
long production runs, use `stepfile_precision = 'single'` only if disk space is
more important than high-accuracy post-processing of derivatives/divergence.
For debugging divergence, keep

```matlab
stepfile_precision = 'double';
```
