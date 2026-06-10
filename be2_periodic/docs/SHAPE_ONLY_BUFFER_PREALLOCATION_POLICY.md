# Shape-Only Buffer Preallocation Policy

Round 47 adds buffered pack/unpack prototypes:

```text
BE2_pack_unknown_qv_buffered
BE2_unpack_unknown_qv_buffered
```

## Rules

- Buffers are shape-only temporary storage.
- Buffers must not preserve solution history.
- Wrong-size buffers are rejected.
- Pack/unpack order must match `BE2_pack_unknown_qv` and `BE2_unpack_unknown_qv` exactly.
- Output must be elementwise identical to the original helpers.

MATLAB copy-on-write may limit measurable speedup. The prototype is kept for equivalence-proven future use.
