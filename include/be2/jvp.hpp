#pragma once

#include "be2/residual.hpp"

#include <Eigen/Dense>

#include <functional>
#include <vector>

namespace be2 {

Field jvp_Iplus_periodic(
    const Field& q_new,
    const Field& q_cur,
    const Field& dq_new,
    const PeriodicOps& ops,
    const PeriodicParams& params = PeriodicParams(),
    const ResidualOptions& opts = ResidualOptions());

Field jvp_residual_Q_second_order_periodic(
    const Field& q_new,
    const Field& v_tilde_new,
    const Field& dq_new,
    const Field& dv_tilde_new,
    const Field& q_cur,
    const ResidualContext& ctx,
    const PeriodicOps& ops,
    const PeriodicParams& params = PeriodicParams(),
    const ResidualOptions& opts = ResidualOptions());

Field jvp_residual_momentum_second_order_periodic(
    const Field& v_tilde_new,
    const Field& q_new,
    const Field& dv_tilde_new,
    const Field& dq_new,
    const Field& q_cur,
    const ResidualContext& ctx,
    const PeriodicOps& ops,
    const PeriodicParams& params = PeriodicParams(),
    const ResidualOptions& opts = ResidualOptions());

std::vector<double> jvp_residual_coupled_second_order_periodic(
    const std::vector<double>& U_base_vec,
    const std::vector<double>& dU_vec,
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const Field& p_cur,
    const PeriodicOps& ops,
    const PeriodicParams& params = PeriodicParams(),
    const ResidualOptions& opts = ResidualOptions());

struct JvpOperator {
    std::function<Eigen::VectorXd(const Eigen::VectorXd&)> apply;
    Eigen::VectorXd U_base;
    Eigen::VectorXd R_base;
    int size = 0;
};

JvpOperator make_jvp_operator_periodic(
    const std::vector<double>& U_base_vec,
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const Field& p_cur,
    const PeriodicOps& ops,
    const PeriodicParams& params = PeriodicParams(),
    const ResidualOptions& opts = ResidualOptions());

}  // namespace be2
