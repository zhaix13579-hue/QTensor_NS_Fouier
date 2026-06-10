#pragma once

#include "be2/coupling.hpp"

#include <vector>

namespace be2 {

struct PeriodicParams {
    double rho_s = 1.0;
    double eta = 1.0;
    double c = 1.0;
    double zeta = 1.0;
    double I22 = 1.0;
    double m0 = 1.0;
    double dt = 1.0e-3;
    ChemistryParams chemistry;
};

struct ResidualOptions {
    int radau_nq = 5;
    double epsilon_projection = 1.0e-5;
    bool use_projected_qbar_everywhere = false;
};

struct ResidualContext {
    Field qbar_raw;
    Field vbar;
    Field v_cur;
    ClosureField closure;
    Field qbar_proj;
    Field mu_minus_bar;
    Field grad_qbar_dx;
    Field grad_qbar_dy;
};

Field compute_qbar(const Field& q_cur, const Field& q_prev);
Field compute_vbar(const Field& v_cur, const Field& v_prev);

ResidualContext make_q_residual_context_periodic(
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const PeriodicOps& ops,
    const PeriodicParams& params = PeriodicParams(),
    const ResidualOptions& opts = ResidualOptions());

Field residual_Q_second_order_periodic(
    const Field& q_new,
    const Field& v_tilde_new,
    const Field& q_cur,
    const ResidualContext& ctx,
    const PeriodicOps& ops,
    const PeriodicParams& params = PeriodicParams(),
    const ResidualOptions& opts = ResidualOptions());

Field residual_momentum_second_order_periodic(
    const Field& v_tilde_new,
    const Field& q_new,
    const Field& p_cur,
    const Field& v_cur,
    const Field& q_cur,
    const ResidualContext& ctx,
    const PeriodicOps& ops,
    const PeriodicParams& params = PeriodicParams(),
    const ResidualOptions& opts = ResidualOptions());

std::vector<double> residual_coupled_second_order_periodic(
    const std::vector<double>& U_new_vec,
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const Field& p_cur,
    const PeriodicOps& ops,
    const PeriodicParams& params = PeriodicParams(),
    const ResidualOptions& opts = ResidualOptions());

}  // namespace be2
