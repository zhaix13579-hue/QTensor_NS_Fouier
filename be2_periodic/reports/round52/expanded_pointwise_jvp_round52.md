# Round 52 Expanded Pointwise JVP Audit

- success: 1
- jvp_rel_error: 0
- split_completeness: substantial
- runtime_original: 0.3784058333333333
- runtime_pointwise: 0.04393454166666667
- speedup: 8.612945964118969
- matrix_free_fft_terms_remain_original: 1

Moved terms:
- Q residual dq_new mass
- momentum residual rho_s dv_tilde_new mass
- Q residual M*DIplus left M block after analytic DIplus vector


Left in original path:
- DIplus vector generation
- advection derivatives
- div_N_mu mixed derivative
- div_kappaM4 mixed derivative
- gradQ_dot_mu mixed derivative
- viscous spectral derivatives
- pressure/projection FFT terms

