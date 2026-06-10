%RUN_BE2_PERIODIC_RUNTIME_SCALING_REPORT Round 44 saved-artifact report.
startup_be2();

trend32 = BE2_periodic_saved_n32_trend_reader([], struct());
scaling = BE2_periodic_runtime_scaling_report(trend32.rows, struct());
rec = BE2_periodic_hotspot_recommendations(struct(), scaling, struct());

disp(trend32.conclusion);
disp(scaling.conclusion);
disp(rec.next_round_candidate);
