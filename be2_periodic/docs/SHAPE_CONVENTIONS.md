# Shape Conventions

The periodic BE2 prototype uses MATLAB array dimensions that match the
Fourier operator grid created by `BE2_periodic_operators`.

## Grid And Scalar Fields

- `ops.x`: `1 x Nx`
- `ops.y`: `1 x Ny`
- `ops.X`, `ops.Y`: `Ny x Nx`
- `ops.KX`, `ops.KY`: `Ny x Nx`
- scalar field: `Ny x Nx`

The first array dimension is the y-index and the second is the x-index.

## Q And Velocity Fields

- q-field: `Ny x Nx x 5`
- v-field: `Ny x Nx x 3`

The five q components are the fixed traceless-symmetric basis coefficients
used by `BE2_q5_to_Qmat` and `BE2_Qmat_to_q5`.  The three v components are
the velocity components stored as `v1,v2,v3`.

## Packed Q-Only Vector

Packed q-only vectors use grid-major interleaved five-component ordering:

```text
qvec(1:5:end) = q1(:)
qvec(2:5:end) = q2(:)
qvec(3:5:end) = q3(:)
qvec(4:5:end) = q4(:)
qvec(5:5:end) = q5(:)
```

Use `BE2_pack_qfield` and `BE2_unpack_qfield` for this conversion.

## Full State Vector

Full state vectors use grid-major interleaved eight-component ordering:

```text
state = [q1,q2,q3,q4,q5,v1,v2,v3] at each grid point
```

Use `BE2_pack_state` and `BE2_unpack_state` for full-state conversion.

## Derivatives

`BE2_periodic_derivatives`, `BE2_periodic_gradient`, and
`BE2_periodic_laplacian` operate on fields whose leading dimensions are
`Ny x Nx`.  Paged fields such as `Ny x Nx x 5` preserve their full size in
the derivative outputs.
