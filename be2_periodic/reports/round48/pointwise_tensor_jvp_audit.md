# Round 48 Pointwise Tensor JVP Audit

- `can_apply_pointwise_without_sparse`: 1
- `requires_fft`: 1
- `current_sparse_assembly_detected`: 0
- `matrix_free_recommendation`: prefer_matrix_free_fft_plus_pointwise_blocks

## Pointwise Terms

- BE2_apply_block5 closure.M times DIplus
- local chemical-potential tensor contractions
- mobility local action from M and M_inv blocks
- stress local contractions using m4P and M4 blocks
- high-order tensor contractions after closure block construction

## Spectral Terms

- BE2_periodic_derivatives
- BE2_periodic_gradient
- BE2_periodic_divergence
- BE2_periodic_laplacian
- periodic pressure projection

## Mixed Terms

- div_N_mu uses pointwise m4P with FFT derivatives
- div_kappaM4 uses pointwise M4 with velocity derivatives
- gradQ_dot_mu combines q gradients with local mu terms
- advection uses pointwise fields with spectral derivatives
