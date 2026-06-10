# Initial Profile Run Scripts

Each `run_*.m` file in this folder is a directly runnable MATLAB script for
one initial profile. Open a script in MATLAB and click **Run**, or call it from
the command line after adding this folder to the path.

Common run settings live in:

```matlab
initial_profile_run_defaults.m
```

Edit that file to change grid size, final time, Newton/GMRES tolerances, output
policy, or boundary condition for all profile scripts.

By default:

- closure eigenvalues are not computed during time stepping;
- `M` and `M_inv` 5-by-5 blocks are saved in each step diagnostic;
- eigenvalues can be computed after the run with `BE_closure_block_eigs_legendre`;
- each run writes to a timestamped output directory under
  `trajectory_initial_profiles/`.

Post-process closure eigenvalues from a saved step:

```matlab
[~, ~, ~, step, ~, diag] = BE_stepfile_read_frame(output_dir, 100);
stats = BE_closure_block_eigs_legendre(diag.M_blocks, diag.M_inv_blocks);
```
