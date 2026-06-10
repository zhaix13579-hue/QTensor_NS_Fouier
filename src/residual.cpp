#include "be2/residual.hpp"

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

void validate_same_shape(const Field& a, const Field& b, const char* label) {
    if (a.ny != b.ny || a.nx != b.nx || a.components != b.components) {
        throw std::invalid_argument(label);
    }
}

Field extrapolate_second_order(const Field& cur, const Field& prev, const char* label) {
    validate_same_shape(cur, prev, label);
    Field out(cur.ny, cur.nx, cur.components);
    for (int p = 0; p < cur.points(); ++p) {
        for (int c = 0; c < cur.components; ++c) {
            out.at_point(p, c) = 1.5 * cur.at_point(p, c) - 0.5 * prev.at_point(p, c);
        }
    }
    return out;
}

Field advect_from_grad(const Field& v, const Field& grad_x, const Field& grad_y) {
    if (v.ny != grad_x.ny || v.nx != grad_x.nx || v.components != 3 ||
        grad_x.components != 5 || grad_y.ny != grad_x.ny || grad_y.nx != grad_x.nx ||
        grad_y.components != 5) {
        throw std::invalid_argument("advect_from_grad: incompatible field sizes");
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

}  // namespace

Field compute_qbar(const Field& q_cur, const Field& q_prev) {
    if (q_cur.components != 5 || q_prev.components != 5) {
        throw std::invalid_argument("compute_qbar: q fields must have 5 components");
    }
    return extrapolate_second_order(q_cur, q_prev, "compute_qbar: q_cur and q_prev must match");
}

Field compute_vbar(const Field& v_cur, const Field& v_prev) {
    if (v_cur.components != 3 || v_prev.components != 3) {
        throw std::invalid_argument("compute_vbar: v fields must have 3 components");
    }
    return extrapolate_second_order(v_cur, v_prev, "compute_vbar: v_cur and v_prev must match");
}

ResidualContext make_q_residual_context_periodic(
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const PeriodicOps& ops,
    const PeriodicParams& params,
    const ResidualOptions& opts) {
    validate_qfield5(q_cur, ops, "make_q_residual_context_periodic: q_cur mismatch");
    validate_qfield5(q_prev, ops, "make_q_residual_context_periodic: q_prev mismatch");
    validate_vfield3(v_cur, ops, "make_q_residual_context_periodic: v_cur mismatch");
    validate_vfield3(v_prev, ops, "make_q_residual_context_periodic: v_prev mismatch");

    Field qbar_raw = compute_qbar(q_cur, q_prev);
    Field vbar = compute_vbar(v_cur, v_prev);
    ClosureField closure = closure_from_qbar_periodic(qbar_raw, ClosureBfgsOptions(),
                                                      opts.epsilon_projection);
    const Field& q_for_explicit =
        opts.use_projected_qbar_everywhere ? closure.qbar_proj : qbar_raw;
    const PeriodicDerivatives qbar_deriv = periodic_derivatives(q_for_explicit, ops);
    Field mu_minus_bar = mu_minus(q_for_explicit, ops, params.chemistry);

    return ResidualContext{qbar_raw,
                           vbar,
                           v_cur,
                           closure,
                           closure.qbar_proj,
                           mu_minus_bar,
                           qbar_deriv.fx,
                           qbar_deriv.fy};
}

Field residual_Q_second_order_periodic(
    const Field& q_new,
    const Field& v_tilde_new,
    const Field& q_cur,
    const ResidualContext& ctx,
    const PeriodicOps& ops,
    const PeriodicParams& params,
    const ResidualOptions& opts) {
    validate_qfield5(q_new, ops, "residual_Q_second_order_periodic: q_new mismatch");
    validate_qfield5(q_cur, ops, "residual_Q_second_order_periodic: q_cur mismatch");
    validate_vfield3(v_tilde_new, ops, "residual_Q_second_order_periodic: v_tilde_new mismatch");
    validate_vfield3(ctx.v_cur, ops, "residual_Q_second_order_periodic: ctx.v_cur mismatch");
    validate_qfield5(ctx.grad_qbar_dx, ops, "residual_Q_second_order_periodic: grad_qbar_dx mismatch");
    validate_qfield5(ctx.grad_qbar_dy, ops, "residual_Q_second_order_periodic: grad_qbar_dy mismatch");

    const Field adv_new = advect_from_grad(v_tilde_new, ctx.grad_qbar_dx, ctx.grad_qbar_dy);
    const Field adv_cur = advect_from_grad(ctx.v_cur, ctx.grad_qbar_dx, ctx.grad_qbar_dy);
    const Field Iplus = Iplus_radau_periodic(q_new, q_cur, ops, params.chemistry, opts.radau_nq);
    const Field M_Iplus = apply_block5(ctx.closure.M, Iplus);
    const Field M_mu_minus = apply_block5(ctx.closure.M, ctx.mu_minus_bar);
    const Field KN_new = kappaTN_projection_periodic(v_tilde_new, ctx.closure, ops);
    const Field KN_cur = kappaTN_projection_periodic(ctx.v_cur, ctx.closure, ops);

    Field RQ = make_qfield(q_new.ny, q_new.nx);
    for (int p = 0; p < q_new.points(); ++p) {
        for (int c = 0; c < 5; ++c) {
            const double left = q_new.at_point(p, c) +
                                0.5 * params.dt * adv_new.at_point(p, c) +
                                params.dt * M_Iplus.at_point(p, c) -
                                0.5 * params.c * params.dt * KN_new.at_point(p, c);
            const double right = q_cur.at_point(p, c) -
                                 0.5 * params.dt * adv_cur.at_point(p, c) +
                                 params.dt * M_mu_minus.at_point(p, c) +
                                 0.5 * params.c * params.dt * KN_cur.at_point(p, c);
            RQ.at_point(p, c) = left - right;
        }
    }
    return RQ;
}

Field residual_momentum_second_order_periodic(
    const Field& v_tilde_new,
    const Field& q_new,
    const Field& p_cur,
    const Field& v_cur,
    const Field& q_cur,
    const ResidualContext& ctx,
    const PeriodicOps& ops,
    const PeriodicParams& params,
    const ResidualOptions& opts) {
    validate_vfield3(v_tilde_new, ops,
                     "residual_momentum_second_order_periodic: v_tilde_new mismatch");
    validate_qfield5(q_new, ops, "residual_momentum_second_order_periodic: q_new mismatch");
    validate_scalar(p_cur, ops, "residual_momentum_second_order_periodic: p_cur mismatch");
    validate_vfield3(v_cur, ops, "residual_momentum_second_order_periodic: v_cur mismatch");
    validate_qfield5(q_cur, ops, "residual_momentum_second_order_periodic: q_cur mismatch");
    validate_vfield3(ctx.vbar, ops, "residual_momentum_second_order_periodic: ctx.vbar mismatch");
    validate_qfield5(ctx.qbar_raw, ops, "residual_momentum_second_order_periodic: ctx.qbar_raw mismatch");

    const double dt = params.dt;
    const double km4_coeff = params.c * params.zeta * params.I22 * params.dt /
                             (2.0 * params.m0);

    const Field adv_new = advect_vfield_periodic(ctx.vbar, v_tilde_new, ops);
    const Field adv_cur = advect_vfield_periodic(ctx.vbar, v_cur, ops);
    const Field gradp = pressure_gradient_periodic(p_cur, ops);
    const Field visc_new = div_sym_kappa_periodic(v_tilde_new, ops);
    const Field visc_cur = div_sym_kappa_periodic(v_cur, ops);
    const Field Iplus = Iplus_radau_periodic(q_new, q_cur, ops, params.chemistry, opts.radau_nq);
    const Field divN_Iplus = div_N_mu_periodic(ctx.closure, Iplus, ops);
    const Field divN_mu_minus = div_N_mu_periodic(ctx.closure, ctx.mu_minus_bar, ops);
    const Field divKM4_new = div_kappaM4_periodic(v_tilde_new, ctx.closure, ops);
    const Field divKM4_cur = div_kappaM4_periodic(v_cur, ctx.closure, ops);
    const Field gradQ_Iplus = gradQ_dot_mu_periodic(ctx.qbar_raw, Iplus, ops);
    const Field gradQ_mu_minus = gradQ_dot_mu_periodic(ctx.qbar_raw, ctx.mu_minus_bar, ops);

    Field Rv = make_vfield(v_tilde_new.ny, v_tilde_new.nx);
    for (int p = 0; p < v_tilde_new.points(); ++p) {
        for (int c = 0; c < 3; ++c) {
            const double left = params.rho_s * v_tilde_new.at_point(p, c) +
                                0.5 * params.rho_s * dt * adv_new.at_point(p, c) -
                                params.c * dt * divN_Iplus.at_point(p, c) -
                                params.eta * dt * visc_new.at_point(p, c) -
                                km4_coeff * divKM4_new.at_point(p, c) -
                                dt * gradQ_Iplus.at_point(p, c);
            const double right = params.rho_s * v_cur.at_point(p, c) -
                                 0.5 * params.rho_s * dt * adv_cur.at_point(p, c) -
                                 dt * gradp.at_point(p, c) -
                                 params.c * dt * divN_mu_minus.at_point(p, c) +
                                 params.eta * dt * visc_cur.at_point(p, c) +
                                 km4_coeff * divKM4_cur.at_point(p, c) -
                                 dt * gradQ_mu_minus.at_point(p, c);
            Rv.at_point(p, c) = left - right;
        }
    }
    return Rv;
}

std::vector<double> residual_coupled_second_order_periodic(
    const std::vector<double>& U_new_vec,
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const Field& p_cur,
    const PeriodicOps& ops,
    const PeriodicParams& params,
    const ResidualOptions& opts) {
    const auto unpacked = unpack_unknown_qv(U_new_vec, ops.nx, ops.ny);
    const Field& q_new = unpacked.first;
    const Field& v_tilde_new = unpacked.second;
    const ResidualContext ctx =
        make_q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ops, params, opts);
    const Field RQ =
        residual_Q_second_order_periodic(q_new, v_tilde_new, q_cur, ctx, ops, params, opts);
    const Field Rv = residual_momentum_second_order_periodic(
        v_tilde_new, q_new, p_cur, v_cur, q_cur, ctx, ops, params, opts);
    return pack_unknown_qv(RQ, Rv);
}

}  // namespace be2
