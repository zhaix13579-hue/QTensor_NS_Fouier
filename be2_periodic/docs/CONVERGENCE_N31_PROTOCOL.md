# Convergence N31 Protocol

The intended manual Round 31 run is:

```matlab
startup_be2
opts = BE2_default_options();
opts.Nx = 31;
opts.Ny = 31;
opts.T = 2e-3;
opts.ntime_list = [2,4,8,16,32,64,128,256,512];
opts.startup_policy = "fft_first_order_startup";
report = BE2_ntime_doubling_self_convergence_experiment(opts);
summary = BE2_ntime_doubling_report_summary(report);
```

Each `ntime` is run independently from the same deterministic initial state.
The first step uses the FFT first-order startup, and the remaining time steps
use the existing second-order Newton smoke step.  The total final time is the
same for all runs.

This is a manual smoke-quality experiment.  It can be expensive because the
full list requires many independent solves.  It should not be included in the
default test suite.
