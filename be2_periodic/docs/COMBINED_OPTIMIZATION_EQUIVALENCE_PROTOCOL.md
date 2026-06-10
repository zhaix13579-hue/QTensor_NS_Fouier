# Combined Optimization Equivalence Protocol

`BE2_compare_round49_optimization_on_off_equivalence` compares these cases:

- baseline;
- closure parfor only;
- step-local cache only;
- Newton-local JVP cache only;
- pointwise block JVP only;
- GMRES shape buffers only;
- combined safe flags.

Each single flag is first compared against the baseline. Only equivalent single
flags are admitted into `combined_safe_flags`.

Primary acceptance uses q/v state differences. Pressure is zero-mean diagnostic
only and is not included in the primary combined q/v norm.
