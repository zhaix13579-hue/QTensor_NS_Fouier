# Profiling On/Off Equivalence Protocol

The equivalence check runs the same deterministic periodic BE2 case twice:

- profiling off;
- profiling on.

Both runs use the same initial condition, grid, timestep, and number of steps. The final q/v states must match to roundoff-level tolerance. Pressure is compared separately as a zero-mean diagnostic and is not part of the primary q/v combined norm.
