#include "be2/jvp.hpp"

#include <stdexcept>

namespace be2 {
namespace {

void validate_qfield5(const Field& f, const PeriodicOps& ops, const char* label) {
    if (f.ny != ops.ny || f.nx != ops.nx || f.components != 5) {
        throw std::invalid_argument(label);
    }
}

void validate_vfield3(const Field& f, const PeriodicOps& ops, const char* label) {
    if (f.ny != ops.ny || f.nx != ops.nx || f.components != 3) {
        throw std::invalid_argument(label);
    }
}

void validate_scalar(const Field& f, const PeriodicOps& ops, const char* label) {
    if (f.ny != ops.ny || f.nx != ops.nx || f.components != 1) {
        throw std::invalid_argument(label);
    }
}

Field advect_from_grad(const Field& v, const Field& grad_x, const Field& grad_y) {
    if (v.ny != grad_x.ny || v.nx != grad_x.nx || v.components != 3 ||
        grad_x.components != 5 || grad_y.ny != grad_x.ny || grad_y.nx != grad_x.nx ||
        grad_y.components != 5) {
        throw std::invalid_argument("jvp advect_from_grad: incompatible field sizes");
    }
    Field adv = make_qfield(grad_x.ny, grad_x.nx);
    for (int p = 0; p < grad_x.points(); ++p) {
        for (int c = 0; c < 5; ++c) {
            adv.at_point(p, c) = v.at_point(p, 0) * grad_x.at_point(p, c) +
                                 v.at_point(p, 1) * grad_y.at_point(p, c);
        }
    }
    return adv;
}

Eigen::VectorXd vector_to_eigen(const std::vector<double>& x) {
    Eigen::VectorXd out(static_cast<int>(x.size()));
    for (int i = 0; i < out.size(); ++i) {
        out(i) = x[static_cast<size_t>(i)];
    }
    return out;
}

std::vector<double> eigen_to_vector(const Eigen::VectorXd& x) {
    std::vector<double> out(static_cast<size_t>(x.size()), 0.0);
    for (int i = 0; i < x.size(); ++i) {
        out[static_cast<size_t>(i)] = x(i);
    }
    return out;
}

}  // namespace

Field jvp_Iplus_periodic(
    const Field& q_new,
    const Field& q_cur,
    const Field& dq_new,
    const PeriodicOps& ops,
    const PeriodicParams& params,
    const ResidualOptions& opts) {
    validate_qfield5(q_new, ops, "jvp_Iplus_periodic: q_new mismatch");
    validate_qfield5(q_cur, ops, "jvp_Iplus_periodic: q_cur mismatch");
    validate_qfield5(dq_new, ops, "jvp_Iplus_periodic: dq_new mismatch");
    return Iplus_radau_periodic_jvp(dq_new, q_new, q_cur, ops, params.chemistry, opts.radau_nq);
}

Field jvp_residual_Q_second_order_periodic(
    const Field& q_new,
    const Field& v_tilde_new,
    const Field& dq_new,
    const Field& dv_tilde_new,
    const Field& q_cur,
    const ResidualContext& ctx,
    const PeriodicOps& ops,
    const PeriodicParams& params,
    const ResidualOptions& opts) {
    validate_qfield5(q_new, ops, "jvp_residual_Q_second_order_periodic: q_new mismatch");
    validate_vfield3(v_tilde_new, ops,
                     "jvp_residual_Q_second_order_periodic: v_tilde_new mismatch");
    validate_qfield5(dq_new, ops, "jvp_residual_Q_second_order_periodic: dq_new mismatch");
    validate_vfield3(dv_tilde_new, ops,
                     "jvp_residual_Q_second_order_periodic: dv_tilde_new mismatch");
    validate_qfield5(q_cur, ops, "jvp_residual_Q_second_order_periodic: q_cur mismatch");
    validate_qfield5(ctx.grad_qbar_dx, ops,
                     "jvp_residual_Q_second_order_periodic: grad_qbar_dx mismatch");
    validate_qfield5(ctx.grad_qbar_dy, ops,
                     "jvp_residual_Q_second_order_periodic: grad_qbar_dy mismatch");

    const Field DIplus = jvp_Iplus_periodic(q_new, q_cur, dq_new, ops, params, opts);
    const Field M_DIplus = apply_block5(ctx.closure.M, DIplus);
    const Field Jadv = advect_from_grad(dv_tilde_new, ctx.grad_qbar_dx, ctx.grad_qbar_dy);
    const Field DKN = kappaTN_projection_periodic(dv_tilde_new, ctx.closure, ops);

    Field JRQ = make_qfield(q_new.ny, q_new.nx);
    for (int p = 0; p < q_new.points(); ++p) {
        for (int c = 0; c < 5; ++c) {
            JRQ.at_point(p, c) = dq_new.at_point(p, c) +
                                 0.5 * params.dt * Jadv.at_point(p, c) +
                                 params.dt * M_DIplus.at_point(p, c) -
                                 0.5 * params.c * params.dt * DKN.at_point(p, c);
        }
    }
    return JRQ;
}

Field jvp_residual_momentum_second_order_periodic(
    const Field& v_tilde_new,
    const Field& q_new,
    const Field& dv_tilde_new,
    const Field& dq_new,
    const Field& q_cur,
    const ResidualContext& ctx,
    const PeriodicOps& ops,
    const PeriodicParams& params,
    const ResidualOptions& opts) {
    validate_vfield3(v_tilde_new, ops,
                     "jvp_residual_momentum_second_order_periodic: v_tilde_new mismatch");
    validate_qfield5(q_new, ops, "jvp_residual_momentum_second_order_periodic: q_new mismatch");
    validate_vfield3(dv_tilde_new, ops,
                     "jvp_residual_momentum_second_order_periodic: dv_tilde_new mismatch");
    validate_qfield5(dq_new, ops, "jvp_residual_momentum_second_order_periodic: dq_new mismatch");
    validate_qfield5(q_cur, ops, "jvp_residual_momentum_second_order_periodic: q_cur mismatch");
    validate_vfield3(ctx.vbar, ops, "jvp_residual_momentum_second_order_periodic: ctx.vbar mismatch");
    validate_qfield5(ctx.qbar_raw, ops,
                     "jvp_residual_momentum_second_order_periodic: ctx.qbar_raw mismatch");

    const double dt = params.dt;
    const double km4_coeff = params.c * params.zeta * params.I22 * params.dt /
                             (2.0 * params.m0);
    const Field DIplus = jvp_Iplus_periodic(q_new, q_cur, dq_new, ops, params, opts);
    const Field Jadv = advect_vfield_periodic(ctx.vbar, dv_tilde_new, ops);
    const Field JdivN = div_N_mu_periodic(ctx.closure, DIplus, ops);
    const Field Jvisc = div_sym_kappa_periodic(dv_tilde_new, ops);
    const Field JdivKM4 = div_kappaM4_periodic(dv_tilde_new, ctx.closure, ops);
    const Field JgradQ = gradQ_dot_mu_periodic(ctx.qbar_raw, DIplus, ops);

    Field JRv = make_vfield(v_tilde_new.ny, v_tilde_new.nx);
    for (int p = 0; p < v_tilde_new.points(); ++p) {
        for (int c = 0; c < 3; ++c) {
            JRv.at_point(p, c) = params.rho_s * dv_tilde_new.at_point(p, c) +
                                 0.5 * params.rho_s * dt * Jadv.at_point(p, c) -
                                 params.c * dt * JdivN.at_point(p, c) -
                                 params.eta * dt * Jvisc.at_point(p, c) -
                                 km4_coeff * JdivKM4.at_point(p, c) -
                                 dt * JgradQ.at_point(p, c);
        }
    }
    return JRv;
}

std::vector<double> jvp_residual_coupled_second_order_periodic(
    const std::vector<double>& U_base_vec,
    const std::vector<double>& dU_vec,
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const Field& p_cur,
    const PeriodicOps& ops,
    const PeriodicParams& params,
    const ResidualOptions& opts) {
    if (static_cast<int>(U_base_vec.size()) != 8 * ops.nx * ops.ny ||
        static_cast<int>(dU_vec.size()) != 8 * ops.nx * ops.ny) {
        throw std::invalid_argument("jvp_residual_coupled_second_order_periodic: vector size mismatch");
    }
    validate_scalar(p_cur, ops, "jvp_residual_coupled_second_order_periodic: p_cur mismatch");
    const auto base = unpack_unknown_qv(U_base_vec, ops.nx, ops.ny);
    const auto dir = unpack_unknown_qv(dU_vec, ops.nx, ops.ny);
    const ResidualContext ctx =
        make_q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ops, params, opts);
    const Field JRQ = jvp_residual_Q_second_order_periodic(
        base.first, base.second, dir.first, dir.second, q_cur, ctx, ops, params, opts);
    const Field JRv = jvp_residual_momentum_second_order_periodic(
        base.second, base.first, dir.second, dir.first, q_cur, ctx, ops, params, opts);
    return pack_unknown_qv(JRQ, JRv);
}

JvpOperator make_jvp_operator_periodic(
    const std::vector<double>& U_base_vec,
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const Field& p_cur,
    const PeriodicOps& ops,
    const PeriodicParams& params,
    const ResidualOptions& opts) {
    if (static_cast<int>(U_base_vec.size()) != 8 * ops.nx * ops.ny) {
        throw std::invalid_argument("make_jvp_operator_periodic: U_base_vec size mismatch");
    }
    const std::vector<double> R_base = residual_coupled_second_order_periodic(
        U_base_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
    JvpOperator op;
    op.U_base = vector_to_eigen(U_base_vec);
    op.R_base = vector_to_eigen(R_base);
    op.size = static_cast<int>(U_base_vec.size());
    op.apply = [U_base_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts](
                   const Eigen::VectorXd& dU) {
        if (dU.size() != static_cast<int>(U_base_vec.size())) {
            throw std::invalid_argument("JvpOperator.apply: dU size mismatch");
        }
        const std::vector<double> JdU = jvp_residual_coupled_second_order_periodic(
            U_base_vec, eigen_to_vector(dU), q_cur, q_prev, v_cur, v_prev, p_cur, ops, params,
            opts);
        return vector_to_eigen(JdU);
    };
    return op;
}

}  // namespace be2
