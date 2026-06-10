# Round 50 选择性 profile 等价性

Pressure 仅作为诊断量，不进入 primary q/v combined norm。

- `profile_name`: step_local_cache_only
- `reason`: selective_profile_equivalent
- `production_validated`: false

| grid | q_l2 | v_l2 | combined_qv_l2 | p_zero_mean_l2 | tolerance | pass |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 4 | 9.377509920812042e-17 | 6.446868745132798e-17 | 1.137979828168753e-16 | 1.448239719132227e-14 | 1e-12 | 1 |
| 8 | 0 | 0 | 0 | 0 | 1e-12 | 1 |
| 16 | 2.537632350249741e-18 | 1.081030565868251e-17 | 1.110415626597433e-17 | 1.413904733918978e-14 | 1e-10 | 1 |
