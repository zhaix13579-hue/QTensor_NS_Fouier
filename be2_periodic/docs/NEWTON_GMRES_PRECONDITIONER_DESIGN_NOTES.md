# Newton GMRES Preconditioner Design Notes

The Newton unknown is ordered as Q components followed by velocity components.
The design starts from the block structure:

```text
J = [Jqq Jqv
     Jvq Jvv]
```

The first recommended prototype is right-preconditioned GMRES with a block
diagonal spectral-local P0 approximation.  P0 combines Fourier constant-part
inversion with local block-Jacobi approximations.

The preconditioner is approximate and must not replace the analytic JVP.
