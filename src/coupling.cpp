#include "be2/coupling.hpp"

#include <algorithm>
#include <cmath>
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

Field block_to_field_pages(const BlockField& blocks) {
    Field pages(blocks.ny, blocks.nx, blocks.rows * blocks.cols);
    for (int p = 0; p < blocks.points(); ++p) {
        for (int r = 0; r < blocks.rows; ++r) {
            for (int c = 0; c < blocks.cols; ++c) {
                pages.at_point(p, r * blocks.cols + c) = blocks(p, r, c);
            }
        }
    }
    return pages;
}

BlockField field_pages_to_block(const Field& pages, int rows, int cols) {
    BlockField blocks(pages.ny, pages.nx, rows, cols);
    for (int p = 0; p < pages.points(); ++p) {
        for (int r = 0; r < rows; ++r) {
            for (int c = 0; c < cols; ++c) {
                blocks(p, r, c) = pages.at_point(p, r * cols + c);
            }
        }
    }
    return blocks;
}

std::pair<BlockField, BlockField> block_first_derivatives(
    const BlockField& blocks,
    const PeriodicOps& ops) {
    const Field pages = block_to_field_pages(blocks);
    const auto deriv = periodic_derivatives(pages, ops);
    return {field_pages_to_block(deriv.fx, blocks.rows, blocks.cols),
            field_pages_to_block(deriv.fy, blocks.rows, blocks.cols)};
}

double pick1(int d, const Field& fx, const Field& fy, int p, int comp) {
    if (d == 1) {
        return fx.at_point(p, comp - 1);
    }
    if (d == 2) {
        return fy.at_point(p, comp - 1);
    }
    throw std::invalid_argument("only directions 1=x and 2=y are supported");
}

double pick2(int outer,
             int inner,
             const Field& fxx,
             const Field& fxy,
             const Field& fyy,
             int p,
             int comp) {
    if (outer == 1 && inner == 1) {
        return fxx.at_point(p, comp - 1);
    }
    if ((outer == 1 && inner == 2) || (outer == 2 && inner == 1)) {
        return fxy.at_point(p, comp - 1);
    }
    if (outer == 2 && inner == 2) {
        return fyy.at_point(p, comp - 1);
    }
    throw std::invalid_argument("only directions 1=x and 2=y are supported");
}

}  // namespace

BlockField::BlockField(int ny_in, int nx_in, int rows_in, int cols_in)
    : ny(ny_in),
      nx(nx_in),
      rows(rows_in),
      cols(cols_in),
      data(static_cast<size_t>(ny_in * nx_in * rows_in * cols_in), 0.0) {
    if (ny <= 0 || nx <= 0 || rows <= 0 || cols <= 0) {
        throw std::invalid_argument("BlockField: dimensions must be positive");
    }
}

double& BlockField::operator()(int point, int row, int col) {
    return data[static_cast<size_t>((row * cols + col) * points() + point)];
}

double BlockField::operator()(int point, int row, int col) const {
    return data[static_cast<size_t>((row * cols + col) * points() + point)];
}

ClosureField closure_from_qbar_periodic(
    const Field& qbar,
    const ClosureBfgsOptions& opts,
    double epsilon) {
    if (qbar.components != 5) {
        throw std::invalid_argument("closure_from_qbar_periodic: qbar must have 5 components");
    }
    auto [qproj, proj_info] = project_qfield_qepsilon(qbar, epsilon);
    ClosureField closure{qproj,
                         proj_info,
                         BlockField(qbar.ny, qbar.nx, 5, 5),
                         BlockField(qbar.ny, qbar.nx, 5, 5),
                         BlockField(qbar.ny, qbar.nx, 5, 5),
                         BlockField(qbar.ny, qbar.nx, 5, 5)};
    for (int p = 0; p < qbar.points(); ++p) {
        auto [point, info] = closure_solve_from_q5(qfield_point_to_q5(qproj, p), opts);
        if (!info.bfgs.success) {
            throw std::runtime_error("closure_from_qbar_periodic: point closure solve failed");
        }
        for (int r = 0; r < 5; ++r) {
            for (int c = 0; c < 5; ++c) {
                closure.M(p, r, c) = point.blocks.M(r, c);
                closure.M_inv(p, r, c) = point.blocks.M_inv(r, c);
                closure.N(p, r, c) = point.blocks.m4P(r, c);
                closure.M4(p, r, c) = point.blocks.Q4(r, c);
            }
        }
    }
    return closure;
}

Field apply_block5(const BlockField& blocks, const Field& x) {
    if (blocks.ny != x.ny || blocks.nx != x.nx || blocks.rows != 5 ||
        blocks.cols != 5 || x.components != 5) {
        throw std::invalid_argument("apply_block5: expected Ny-by-Nx 5x5 blocks and q field");
    }
    Field y = make_qfield(x.ny, x.nx);
    for (int p = 0; p < x.points(); ++p) {
        for (int r = 0; r < 5; ++r) {
            double acc = 0.0;
            for (int c = 0; c < 5; ++c) {
                acc += blocks(p, r, c) * x.at_point(p, c);
            }
            y.at_point(p, r) = acc;
        }
    }
    return y;
}

Field advect_vfield_periodic(const Field& v_adv, const Field& v_target, const PeriodicOps& ops) {
    validate_vfield3(v_adv, ops, "advect_vfield_periodic: v_adv must be Ny-by-Nx-by-3");
    validate_vfield3(v_target, ops, "advect_vfield_periodic: v_target must be Ny-by-Nx-by-3");
    const auto deriv = periodic_derivatives(v_target, ops);
    Field adv = make_vfield(v_target.ny, v_target.nx);
    for (int p = 0; p < v_target.points(); ++p) {
        for (int c = 0; c < 3; ++c) {
            adv.at_point(p, c) = v_adv.at_point(p, 0) * deriv.fx.at_point(p, c) +
                                 v_adv.at_point(p, 1) * deriv.fy.at_point(p, c);
        }
    }
    return adv;
}

Field pressure_gradient_periodic(const Field& p, const PeriodicOps& ops) {
    validate_scalar(p, ops, "pressure_gradient_periodic: p must be scalar Ny-by-Nx");
    auto [px, py] = periodic_gradient(p, ops);
    Field grad = make_vfield(p.ny, p.nx);
    for (int point = 0; point < p.points(); ++point) {
        grad.at_point(point, 0) = px.at_point(point, 0);
        grad.at_point(point, 1) = py.at_point(point, 0);
        grad.at_point(point, 2) = 0.0;
    }
    return grad;
}

Field div_sym_kappa_periodic(const Field& v, const PeriodicOps& ops) {
    validate_vfield3(v, ops, "div_sym_kappa_periodic: v must be Ny-by-Nx-by-3");
    const auto d = periodic_derivatives(v, ops);
    const auto dx = periodic_derivatives(d.fx, ops);
    const auto dy = periodic_derivatives(d.fy, ops);
    Field out = make_vfield(v.ny, v.nx);
    for (int p = 0; p < v.points(); ++p) {
        out.at_point(p, 0) = 2.0 * dx.fx.at_point(p, 0) + dy.fy.at_point(p, 0) +
                             dx.fy.at_point(p, 1);
        out.at_point(p, 1) = dx.fy.at_point(p, 0) + dx.fx.at_point(p, 1) +
                             2.0 * dy.fy.at_point(p, 1);
        out.at_point(p, 2) = d.lap.at_point(p, 2);
    }
    return out;
}

Field gradQ_dot_mu_periodic(const Field& q, const Field& mu, const PeriodicOps& ops) {
    validate_qfield5(q, ops, "gradQ_dot_mu_periodic: q must be Ny-by-Nx-by-5");
    validate_qfield5(mu, ops, "gradQ_dot_mu_periodic: mu must be Ny-by-Nx-by-5");
    const auto d = periodic_derivatives(q, ops);
    const double lambda[5] = {2.0 / 3.0, 2.0, 0.5, 0.5, 0.5};
    Field out = make_vfield(q.ny, q.nx);
    for (int p = 0; p < q.points(); ++p) {
        double gx = 0.0;
        double gy = 0.0;
        for (int c = 0; c < 5; ++c) {
            gx += lambda[c] * d.fx.at_point(p, c) * mu.at_point(p, c);
            gy += lambda[c] * d.fy.at_point(p, c) * mu.at_point(p, c);
        }
        out.at_point(p, 0) = gx;
        out.at_point(p, 1) = gy;
        out.at_point(p, 2) = 0.0;
    }
    return out;
}

Field kappaTN_projection_periodic(const Field& v, const ClosureField& closure, const PeriodicOps& ops) {
    validate_vfield3(v, ops, "kappaTN_projection_periodic: v must be Ny-by-Nx-by-3");
    validate_qfield5(closure.qbar_proj, ops, "kappaTN_projection_periodic: qbar_proj mismatch");
    if (closure.N.ny != ops.ny || closure.N.nx != ops.nx || closure.N.rows != 5 ||
        closure.N.cols != 5) {
        throw std::invalid_argument("kappaTN_projection_periodic: N must be Ny-by-Nx 5x5");
    }
    const auto d = periodic_derivatives(v, ops);
    auto K = [&](int p, int inner, int comp) {
        return pick1(inner, d.fx, d.fy, p, comp);
    };
    auto Jq = [&](int p, int a, int inner, int comp) {
        return closure.qbar_proj.at_point(p, a - 1) * K(p, inner, comp);
    };
    auto JB = [&](int p, int beta, int alpha, int inner, int comp) {
        return closure.N(p, beta - 1, alpha - 1) * K(p, inner, comp);
    };

    Field out = make_qfield(v.ny, v.nx);
    for (int p = 0; p < v.points(); ++p) {
        const double J1 =
            2.0 / 9.0 * JB(p, 1, 1, 2, 2) - 4.0 / 9.0 * JB(p, 1, 1, 1, 1) -
            2.0 / 3.0 * JB(p, 2, 1, 2, 2) - 1.0 / 3.0 * JB(p, 3, 1, 1, 2) -
            1.0 / 3.0 * JB(p, 3, 1, 2, 1) - 1.0 / 3.0 * JB(p, 4, 1, 1, 3) -
            1.0 / 3.0 * JB(p, 5, 1, 2, 3) + 4.0 / 21.0 * Jq(p, 1, 1, 1) -
            2.0 / 21.0 * Jq(p, 1, 2, 2) - 3.0 / 7.0 * Jq(p, 3, 1, 2) -
            2.0 / 7.0 * Jq(p, 2, 2, 2) + 4.0 / 7.0 * Jq(p, 3, 2, 1) -
            3.0 / 7.0 * Jq(p, 4, 1, 3) - 1.0 / 7.0 * Jq(p, 5, 2, 3);

        const double J2 =
            2.0 / 3.0 * JB(p, 1, 2, 2, 2) - 4.0 / 3.0 * JB(p, 1, 2, 1, 1) -
            2.0 * JB(p, 2, 2, 2, 2) - JB(p, 3, 2, 1, 2) -
            JB(p, 3, 2, 2, 1) - JB(p, 4, 2, 1, 3) - JB(p, 5, 2, 2, 3) -
            4.0 / 7.0 * Jq(p, 2, 1, 1) - 2.0 / 7.0 * Jq(p, 1, 2, 2) +
            5.0 / 7.0 * Jq(p, 3, 1, 2) + 2.0 / 7.0 * Jq(p, 2, 2, 2) -
            2.0 / 7.0 * Jq(p, 3, 2, 1) - 5.0 / 7.0 * Jq(p, 4, 1, 3) -
            Jq(p, 5, 2, 3);

        const double J3 =
            1.0 / 6.0 * JB(p, 1, 3, 2, 2) - 1.0 / 3.0 * JB(p, 1, 3, 1, 1) -
            1.0 / 2.0 * JB(p, 2, 3, 2, 2) - 1.0 / 4.0 * JB(p, 3, 3, 1, 2) -
            1.0 / 4.0 * JB(p, 3, 3, 2, 1) - 1.0 / 4.0 * JB(p, 4, 3, 1, 3) -
            1.0 / 4.0 * JB(p, 5, 3, 2, 3) + 4.0 / 7.0 * Jq(p, 1, 1, 2) -
            3.0 / 7.0 * Jq(p, 1, 2, 1) - 2.0 / 7.0 * Jq(p, 2, 1, 2) +
            1.0 / 14.0 * Jq(p, 3, 1, 1) + 5.0 / 7.0 * Jq(p, 2, 2, 1) +
            1.0 / 14.0 * Jq(p, 3, 2, 2) - 1.0 / 7.0 * Jq(p, 5, 1, 3) -
            1.0 / 7.0 * Jq(p, 4, 2, 3);

        const double J4 =
            1.0 / 6.0 * JB(p, 1, 4, 2, 2) - 1.0 / 3.0 * JB(p, 1, 4, 1, 1) -
            1.0 / 2.0 * JB(p, 2, 4, 2, 2) - 1.0 / 4.0 * JB(p, 3, 4, 1, 2) -
            1.0 / 4.0 * JB(p, 3, 4, 2, 1) - 1.0 / 4.0 * JB(p, 4, 4, 1, 3) -
            1.0 / 4.0 * JB(p, 5, 4, 2, 3) + 4.0 / 7.0 * Jq(p, 1, 1, 3) +
            2.0 / 7.0 * Jq(p, 2, 1, 3) + 1.0 / 14.0 * Jq(p, 4, 1, 1) -
            1.0 / 7.0 * Jq(p, 5, 1, 2) + 5.0 / 14.0 * Jq(p, 3, 2, 3) -
            1.0 / 7.0 * Jq(p, 4, 2, 2) + 5.0 / 14.0 * Jq(p, 5, 2, 1);

        const double J5 =
            1.0 / 6.0 * JB(p, 1, 5, 2, 2) - 1.0 / 3.0 * JB(p, 1, 5, 1, 1) -
            1.0 / 2.0 * JB(p, 2, 5, 2, 2) - 1.0 / 4.0 * JB(p, 3, 5, 1, 2) -
            1.0 / 4.0 * JB(p, 3, 5, 2, 1) - 1.0 / 4.0 * JB(p, 4, 5, 1, 3) -
            1.0 / 4.0 * JB(p, 5, 5, 2, 3) - 1.0 / 7.0 * Jq(p, 1, 2, 3) +
            5.0 / 14.0 * Jq(p, 3, 1, 3) + 5.0 / 14.0 * Jq(p, 4, 1, 2) -
            1.0 / 7.0 * Jq(p, 5, 1, 1) + Jq(p, 2, 2, 3) -
            1.0 / 7.0 * Jq(p, 4, 2, 1) + 1.0 / 14.0 * Jq(p, 5, 2, 2);

        out.at_point(p, 0) = 1.5 * J1;
        out.at_point(p, 1) = 0.5 * J2;
        out.at_point(p, 2) = 2.0 * J3;
        out.at_point(p, 3) = 2.0 * J4;
        out.at_point(p, 4) = 2.0 * J5;
    }
    return out;
}

Field div_N_mu_periodic(const ClosureField& closure, const Field& mu, const PeriodicOps& ops) {
    validate_qfield5(closure.qbar_proj, ops, "div_N_mu_periodic: qbar_proj mismatch");
    validate_qfield5(mu, ops, "div_N_mu_periodic: mu must be Ny-by-Nx-by-5");
    if (closure.N.ny != ops.ny || closure.N.nx != ops.nx || closure.N.rows != 5 ||
        closure.N.cols != 5) {
        throw std::invalid_argument("div_N_mu_periodic: N must be Ny-by-Nx 5x5");
    }
    const auto qd = periodic_derivatives(closure.qbar_proj, ops);
    const auto md = periodic_derivatives(mu, ops);
    const auto block_derivs = block_first_derivatives(closure.N, ops);
    const BlockField& Bx = block_derivs.first;
    const BlockField& By = block_derivs.second;

    auto Hq = [&](int p, int a, int d, int b) {
        return closure.qbar_proj.at_point(p, a - 1) * pick1(d, md.fx, md.fy, p, b) +
               mu.at_point(p, b - 1) * pick1(d, qd.fx, qd.fy, p, a);
    };
    auto HB = [&](int p, int beta, int alpha, int d) {
        const double Bv = closure.N(p, beta - 1, alpha - 1);
        const double dB = d == 1 ? Bx(p, beta - 1, alpha - 1) : By(p, beta - 1, alpha - 1);
        return Bv * pick1(d, md.fx, md.fy, p, alpha) + mu.at_point(p, alpha - 1) * dB;
    };

    Field out = make_vfield(mu.ny, mu.nx);
    for (int p = 0; p < mu.points(); ++p) {
        double h1 = 0.0;
        h1 += 2.0 / 7.0 * Hq(p, 1, 1, 1) - 2.0 / 7.0 * Hq(p, 2, 1, 2);
        h1 += 6.0 / 7.0 * Hq(p, 3, 2, 1) - 6.0 / 7.0 * Hq(p, 1, 2, 3);
        h1 += -1.0 / 7.0 * Hq(p, 3, 2, 2) + 1.0 / 7.0 * Hq(p, 3, 1, 3);
        h1 += 10.0 / 7.0 * Hq(p, 2, 2, 3) + 1.0 / 7.0 * Hq(p, 4, 1, 4);
        h1 += 5.0 / 7.0 * Hq(p, 5, 2, 4) - 2.0 / 7.0 * Hq(p, 5, 1, 5);
        h1 += -2.0 / 7.0 * Hq(p, 4, 2, 5);
        for (int a = 1; a <= 5; ++a) {
            h1 += -2.0 / 3.0 * HB(p, 1, a, 1);
            h1 += -1.0 / 2.0 * HB(p, 3, a, 2);
        }

        double h2 = 0.0;
        h2 += -1.0 / 7.0 * Hq(p, 1, 2, 1) - 9.0 / 14.0 * Hq(p, 3, 1, 1);
        h2 += -3.0 / 7.0 * Hq(p, 2, 2, 1) - 1.0 / 7.0 * Hq(p, 1, 2, 2);
        h2 += 8.0 / 7.0 * Hq(p, 1, 1, 3) + 5.0 / 14.0 * Hq(p, 3, 1, 2);
        h2 += 1.0 / 7.0 * Hq(p, 2, 2, 2) - 4.0 / 7.0 * Hq(p, 2, 1, 3);
        h2 += 1.0 / 7.0 * Hq(p, 3, 2, 3) - 2.0 / 7.0 * Hq(p, 5, 1, 4);
        h2 += -2.0 / 7.0 * Hq(p, 4, 2, 4) + 5.0 / 7.0 * Hq(p, 4, 1, 5);
        h2 += 1.0 / 7.0 * Hq(p, 5, 2, 5);
        for (int a = 1; a <= 5; ++a) {
            h2 += 1.0 / 3.0 * HB(p, 1, a, 2);
            h2 += -HB(p, 2, a, 2);
            h2 += -1.0 / 2.0 * HB(p, 3, a, 1);
        }

        double h3 = 0.0;
        h3 += 8.0 / 7.0 * Hq(p, 1, 1, 4) - 9.0 / 14.0 * Hq(p, 4, 1, 1);
        h3 += -5.0 / 14.0 * Hq(p, 4, 1, 2) + 4.0 / 7.0 * Hq(p, 2, 1, 4);
        h3 += -3.0 / 14.0 * Hq(p, 5, 2, 1) - 2.0 / 7.0 * Hq(p, 1, 2, 5);
        h3 += -1.0 / 2.0 * Hq(p, 5, 2, 2) - 2.0 / 7.0 * Hq(p, 5, 1, 3);
        h3 += -2.0 / 7.0 * Hq(p, 4, 2, 3) + 5.0 / 7.0 * Hq(p, 3, 2, 4);
        h3 += 5.0 / 7.0 * Hq(p, 3, 1, 5) + 2.0 * Hq(p, 2, 2, 5);
        for (int a = 1; a <= 5; ++a) {
            h3 += -1.0 / 2.0 * HB(p, 4, a, 1);
            h3 += -1.0 / 2.0 * HB(p, 5, a, 2);
        }

        out.at_point(p, 0) = h1;
        out.at_point(p, 1) = h2;
        out.at_point(p, 2) = h3;
    }
    return out;
}

Field div_kappaM4_periodic(const Field& v, const ClosureField& closure, const PeriodicOps& ops) {
    validate_vfield3(v, ops, "div_kappaM4_periodic: v must be Ny-by-Nx-by-3");
    validate_qfield5(closure.qbar_proj, ops, "div_kappaM4_periodic: qbar_proj mismatch");
    if (closure.M4.ny != ops.ny || closure.M4.nx != ops.nx || closure.M4.rows != 5 ||
        closure.M4.cols != 5) {
        throw std::invalid_argument("div_kappaM4_periodic: M4 must be Ny-by-Nx 5x5");
    }

    const auto qd = periodic_derivatives(closure.qbar_proj, ops);
    const auto block_derivs = block_first_derivatives(closure.M4, ops);
    const BlockField& Bx = block_derivs.first;
    const BlockField& By = block_derivs.second;
    const auto vd = periodic_derivatives(v, ops);
    const auto vdx = periodic_derivatives(vd.fx, ops);
    const auto vdy = periodic_derivatives(vd.fy, ops);

    auto GV = [&](int p, int outer, int inner, int comp) {
        return pick2(outer, inner, vdx.fx, vdx.fy, vdy.fy, p, comp);
    };
    auto Gq = [&](int p, int a, int outer, int inner, int comp) {
        return closure.qbar_proj.at_point(p, a - 1) * GV(p, outer, inner, comp) +
               pick1(outer, qd.fx, qd.fy, p, a) * pick1(inner, vd.fx, vd.fy, p, comp);
    };
    auto GB = [&](int p, int alpha, int beta, int outer, int inner, int comp) {
        const double Bv = closure.M4(p, alpha - 1, beta - 1);
        const double dB = outer == 1 ? Bx(p, alpha - 1, beta - 1)
                                     : By(p, alpha - 1, beta - 1);
        return Bv * GV(p, outer, inner, comp) + dB * pick1(inner, vd.fx, vd.fy, p, comp);
    };

    Field out = make_vfield(v.ny, v.nx);
    for (int p = 0; p < v.points(); ++p) {
        const double g1 =
            1.0 / 5.0 * GV(p, 1, 1, 1) + 1.0 / 15.0 * GV(p, 2, 1, 2) +
            1.0 / 15.0 * GV(p, 1, 2, 2) + 1.0 / 15.0 * GV(p, 2, 2, 1) +
            4.0 / 7.0 * Gq(p, 1, 1, 1, 1) + 1.0 / 21.0 * Gq(p, 1, 2, 1, 2) +
            1.0 / 21.0 * Gq(p, 1, 1, 2, 2) + 1.0 / 21.0 * Gq(p, 1, 2, 2, 1) +
            3.0 / 14.0 * Gq(p, 3, 1, 1, 2) + 1.0 / 7.0 * Gq(p, 2, 2, 1, 2) +
            3.0 / 14.0 * Gq(p, 3, 2, 1, 1) + 1.0 / 7.0 * Gq(p, 2, 1, 2, 2) +
            3.0 / 14.0 * Gq(p, 3, 1, 2, 1) + 1.0 / 7.0 * Gq(p, 2, 2, 2, 1) +
            3.0 / 14.0 * Gq(p, 4, 1, 1, 3) + 3.0 / 14.0 * Gq(p, 3, 2, 2, 2) +
            1.0 / 14.0 * Gq(p, 5, 2, 1, 3) + 1.0 / 14.0 * Gq(p, 5, 1, 2, 3) +
            1.0 / 14.0 * Gq(p, 4, 2, 2, 3) +
            4.0 / 9.0 * GB(p, 1, 1, 1, 1, 1) -
            2.0 / 9.0 * GB(p, 1, 1, 1, 2, 2) +
            1.0 / 3.0 * GB(p, 1, 3, 2, 1, 1) -
            1.0 / 6.0 * GB(p, 1, 3, 2, 2, 2) +
            2.0 / 3.0 * GB(p, 2, 1, 1, 2, 2) +
            1.0 / 2.0 * GB(p, 2, 3, 2, 2, 2) +
            1.0 / 3.0 * GB(p, 3, 1, 1, 1, 2) +
            1.0 / 3.0 * GB(p, 3, 1, 1, 2, 1) +
            1.0 / 4.0 * GB(p, 3, 3, 2, 1, 2) +
            1.0 / 4.0 * GB(p, 3, 3, 2, 2, 1) +
            1.0 / 3.0 * GB(p, 4, 1, 1, 1, 3) +
            1.0 / 4.0 * GB(p, 4, 3, 2, 1, 3) +
            1.0 / 3.0 * GB(p, 5, 1, 1, 2, 3) +
            1.0 / 4.0 * GB(p, 5, 3, 2, 2, 3);

        const double g2 =
            1.0 / 15.0 * GV(p, 1, 1, 2) + 1.0 / 15.0 * GV(p, 2, 1, 1) +
            1.0 / 15.0 * GV(p, 1, 2, 1) + 1.0 / 5.0 * GV(p, 2, 2, 2) +
            1.0 / 21.0 * Gq(p, 1, 1, 1, 2) + 1.0 / 21.0 * Gq(p, 1, 2, 1, 1) +
            1.0 / 21.0 * Gq(p, 1, 1, 2, 1) + 1.0 / 7.0 * Gq(p, 2, 1, 1, 2) +
            3.0 / 14.0 * Gq(p, 3, 1, 1, 1) + 1.0 / 7.0 * Gq(p, 2, 2, 1, 1) +
            1.0 / 7.0 * Gq(p, 2, 1, 2, 1) - 2.0 / 7.0 * Gq(p, 1, 2, 2, 2) +
            3.0 / 14.0 * Gq(p, 3, 2, 1, 2) + 3.0 / 14.0 * Gq(p, 3, 1, 2, 2) +
            6.0 / 7.0 * Gq(p, 2, 2, 2, 2) + 3.0 / 14.0 * Gq(p, 3, 2, 2, 1) +
            1.0 / 14.0 * Gq(p, 5, 1, 1, 3) + 1.0 / 14.0 * Gq(p, 4, 2, 1, 3) +
            1.0 / 14.0 * Gq(p, 4, 1, 2, 3) + 3.0 / 14.0 * Gq(p, 5, 2, 2, 3) -
            2.0 / 9.0 * GB(p, 1, 1, 2, 1, 1) +
            2.0 / 3.0 * GB(p, 1, 2, 2, 1, 1) +
            1.0 / 3.0 * GB(p, 1, 3, 1, 1, 1) +
            1.0 / 9.0 * GB(p, 1, 1, 2, 2, 2) -
            1.0 / 3.0 * GB(p, 1, 2, 2, 2, 2) -
            1.0 / 6.0 * GB(p, 1, 3, 1, 2, 2) -
            1.0 / 3.0 * GB(p, 2, 1, 2, 2, 2) + GB(p, 2, 2, 2, 2, 2) +
            1.0 / 2.0 * GB(p, 2, 3, 1, 2, 2) -
            1.0 / 6.0 * GB(p, 3, 1, 2, 1, 2) -
            1.0 / 6.0 * GB(p, 3, 1, 2, 2, 1) +
            1.0 / 2.0 * GB(p, 3, 2, 2, 1, 2) +
            1.0 / 2.0 * GB(p, 3, 2, 2, 2, 1) +
            1.0 / 4.0 * GB(p, 3, 3, 1, 1, 2) +
            1.0 / 4.0 * GB(p, 3, 3, 1, 2, 1) -
            1.0 / 6.0 * GB(p, 4, 1, 2, 1, 3) +
            1.0 / 2.0 * GB(p, 4, 2, 2, 1, 3) +
            1.0 / 4.0 * GB(p, 4, 3, 1, 1, 3) -
            1.0 / 6.0 * GB(p, 5, 1, 2, 2, 3) +
            1.0 / 2.0 * GB(p, 5, 2, 2, 2, 3) +
            1.0 / 4.0 * GB(p, 5, 3, 1, 2, 3);

        const double g3 =
            1.0 / 15.0 * GV(p, 1, 1, 3) + 1.0 / 15.0 * GV(p, 2, 2, 3) +
            1.0 / 21.0 * Gq(p, 1, 1, 1, 3) - 1.0 / 7.0 * Gq(p, 2, 1, 1, 3) +
            3.0 / 14.0 * Gq(p, 4, 1, 1, 1) - 2.0 / 21.0 * Gq(p, 1, 2, 2, 3) +
            1.0 / 14.0 * Gq(p, 5, 1, 1, 2) + 1.0 / 14.0 * Gq(p, 3, 2, 1, 3) +
            1.0 / 14.0 * Gq(p, 4, 2, 1, 2) + 1.0 / 14.0 * Gq(p, 5, 2, 1, 1) +
            1.0 / 14.0 * Gq(p, 3, 1, 2, 3) + 1.0 / 14.0 * Gq(p, 4, 1, 2, 2) +
            1.0 / 14.0 * Gq(p, 5, 1, 2, 1) + 1.0 / 14.0 * Gq(p, 4, 2, 2, 1) +
            3.0 / 14.0 * Gq(p, 5, 2, 2, 2) +
            1.0 / 3.0 * GB(p, 1, 4, 1, 1, 1) -
            1.0 / 6.0 * GB(p, 1, 4, 1, 2, 2) +
            1.0 / 3.0 * GB(p, 1, 5, 2, 1, 1) -
            1.0 / 6.0 * GB(p, 1, 5, 2, 2, 2) +
            1.0 / 2.0 * GB(p, 2, 4, 1, 2, 2) +
            1.0 / 2.0 * GB(p, 2, 5, 2, 2, 2) +
            1.0 / 4.0 * GB(p, 3, 4, 1, 1, 2) +
            1.0 / 4.0 * GB(p, 3, 4, 1, 2, 1) +
            1.0 / 4.0 * GB(p, 3, 5, 2, 1, 2) +
            1.0 / 4.0 * GB(p, 3, 5, 2, 2, 1) +
            1.0 / 4.0 * GB(p, 4, 4, 1, 1, 3) +
            1.0 / 4.0 * GB(p, 4, 5, 2, 1, 3) +
            1.0 / 4.0 * GB(p, 5, 4, 1, 2, 3) +
            1.0 / 4.0 * GB(p, 5, 5, 2, 2, 3);

        out.at_point(p, 0) = g1;
        out.at_point(p, 1) = g2;
        out.at_point(p, 2) = g3;
    }
    return out;
}

}  // namespace be2
