# L2 Verification Reproducibility Guide

Use `BE2_l2_verification_reproducibility_bundle` to generate the complete
small-grid Round 35 reporting bundle:

```matlab
startup_be2
bundle = BE2_l2_verification_reproducibility_bundle(struct());
```

The bundle includes:

- the Round 34 complete-scheme L2 report struct;
- CSV and Markdown exported tables;
- LaTeX primary/acceptance/pressure diagnostic tables;
- plot data CSV and MAT files;
- a Markdown reproducibility guide.

Manual higher-resolution verification remains separate:

```matlab
run('be2_periodic/examples/run_BE2_L2_verification_n31.m')
```

The `n=31` run is a manual verification experiment and is not part of the
default test suite.
