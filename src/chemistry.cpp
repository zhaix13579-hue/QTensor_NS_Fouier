#include "be2/chemistry.hpp"

#include <array>
#include <stdexcept>

namespace be2 {
namespace {

void validate_qfield(const Field& q, const char* label) {
    if (q.components != 5 || q.ny <= 0 || q.nx <= 0) {
        throw std::invalid_argument(label);
    }
}

struct QDerivatives {
    Field qx;
    Field qy;
    Field qxx;
    Field qxy;
    Field qyy;
};

QDerivatives q_derivatives(const Field& q, const PeriodicOps& ops) {
    const PeriodicDerivatives d = periodic_derivatives(q, ops);
    const PeriodicDerivatives dx = periodic_derivatives(d.fx, ops);
    const PeriodicDerivatives dy = periodic_derivatives(d.fy, ops);
    return QDerivatives{d.fx, d.fy, dx.fx, dx.fy, dy.fy};
}

std::array<double, 5> comps(const Field& f, int p) {
    return {f.at_point(p, 0), f.at_point(p, 1), f.at_point(p, 2),
            f.at_point(p, 3), f.at_point(p, 4)};
}

}  // namespace

Field quasi_entropy2_dec1(const Field& q) {
    validate_qfield(q, "quasi_entropy2_dec1: q must be a 5-component field");
    Field out = make_qfield(q.ny, q.nx);
    for (int p = 0; p < q.points(); ++p) {
        const double q1 = q.at_point(p, 0);
        const double q2 = q.at_point(p, 1);
        const double q3 = q.at_point(p, 2);
        const double q4 = q.at_point(p, 3);
        const double q5 = q.at_point(p, 4);

        const double Q1_11 = 2.0 / 3.0 * q1 + 1.0 / 3.0;
        const double Q1_22 = -1.0 / 3.0 * q1 + q2 + 1.0 / 3.0;
        const double Q1_33 = -1.0 / 3.0 * q1 - q2 + 1.0 / 3.0;
        const double Q2_11 = 1.0 / 3.0 - 1.0 / 3.0 * q1;
        const double Q2_22 = 1.0 / 3.0 + 1.0 / 6.0 * q1 - 0.5 * q2;
        const double Q2_33 = 1.0 / 3.0 + 1.0 / 6.0 * q1 + 0.5 * q2;

        const double det_Q_1 = Q1_11 * Q1_22 * Q1_33 + 0.25 * q3 * q4 * q5 -
                               0.25 * q4 * q4 * Q1_22 - 0.25 * q3 * q3 * Q1_33 -
                               0.25 * q5 * q5 * Q1_11;
        const double det_Q_2 = Q2_11 * Q2_22 * Q2_33 - 1.0 / 32.0 * q3 * q4 * q5 -
                               1.0 / 16.0 * q4 * q4 * Q2_22 -
                               1.0 / 16.0 * q3 * q3 * Q2_33 -
                               1.0 / 16.0 * q5 * q5 * Q2_11;
        const double det_Q_1_inv = 1.0 / det_Q_1;
        const double det_Q_2_inv = 1.0 / det_Q_2;

        const double xi_l_1 = (2.0 / 3.0 * Q1_22 * Q1_33 -
                               1.0 / 3.0 * Q1_11 * Q1_33 -
                               1.0 / 3.0 * Q1_11 * Q1_22 +
                               1.0 / 12.0 * q4 * q4 + 1.0 / 12.0 * q3 * q3 -
                               1.0 / 6.0 * q5 * q5) *
                              det_Q_1_inv;
        const double xi_r_1 = (-1.0 / 3.0 * Q2_22 * Q2_33 +
                               1.0 / 6.0 * Q2_11 * Q2_22 +
                               1.0 / 6.0 * Q2_11 * Q2_33 +
                               1.0 / 48.0 * q5 * q5 - 1.0 / 96.0 * q4 * q4 -
                               1.0 / 96.0 * q3 * q3) *
                              det_Q_2_inv;
        const double xi_l_2 =
            (Q1_11 * Q1_33 - Q1_11 * Q1_22 - 0.25 * q4 * q4 + 0.25 * q3 * q3) *
            det_Q_1_inv;
        const double xi_r_2 =
            (-0.5 * Q2_11 * Q2_33 + 0.5 * Q2_11 * Q2_22 +
             1.0 / 32.0 * q4 * q4 - 1.0 / 32.0 * q3 * q3) *
            det_Q_2_inv;
        const double xi_l_3 = (0.25 * q4 * q5 - 0.5 * q3 * Q1_33) * det_Q_1_inv;
        const double xi_r_3 = (-1.0 / 32.0 * q4 * q5 - 0.125 * q3 * Q2_33) *
                              det_Q_2_inv;
        const double xi_l_4 = (0.25 * q3 * q5 - 0.5 * q4 * Q1_22) * det_Q_1_inv;
        const double xi_r_4 = (-1.0 / 32.0 * q3 * q5 - 0.125 * q4 * Q2_22) *
                              det_Q_2_inv;
        const double xi_l_5 = (0.25 * q3 * q4 - 0.5 * q5 * Q1_11) * det_Q_1_inv;
        const double xi_r_5 = (-1.0 / 32.0 * q3 * q4 - 0.125 * q5 * Q2_11) *
                              det_Q_2_inv;

        out.at_point(p, 0) = -xi_l_1 - 2.0 * xi_r_1;
        out.at_point(p, 1) = -xi_l_2 - 2.0 * xi_r_2;
        out.at_point(p, 2) = -xi_l_3 - 2.0 * xi_r_3;
        out.at_point(p, 3) = -xi_l_4 - 2.0 * xi_r_4;
        out.at_point(p, 4) = -xi_l_5 - 2.0 * xi_r_5;
    }
    return out;
}

Field quasi_entropy2_dec2_apply(const Field& q, const Field& h) {
    validate_qfield(q, "quasi_entropy2_dec2_apply: q must be a 5-component field");
    validate_qfield(h, "quasi_entropy2_dec2_apply: h must be a 5-component field");
    if (q.ny != h.ny || q.nx != h.nx) {
        throw std::invalid_argument("quasi_entropy2_dec2_apply: q and h grids must match");
    }
    Field out = make_qfield(q.ny, q.nx);
    for (int p = 0; p < q.points(); ++p) {
        const double q1 = q.at_point(p, 0);
        const double q2 = q.at_point(p, 1);
        const double q3 = q.at_point(p, 2);
        const double q4 = q.at_point(p, 3);
        const double q5 = q.at_point(p, 4);
        const double Q1_11 = 2.0 / 3.0 * q1 + 1.0 / 3.0;
        const double Q1_22 = -1.0 / 3.0 * q1 + q2 + 1.0 / 3.0;
        const double Q1_33 = -1.0 / 3.0 * q1 - q2 + 1.0 / 3.0;
        const double Q2_11 = 1.0 / 3.0 - 1.0 / 3.0 * q1;
        const double Q2_22 = 1.0 / 3.0 + 1.0 / 6.0 * q1 - 0.5 * q2;
        const double Q2_33 = 1.0 / 3.0 + 1.0 / 6.0 * q1 + 0.5 * q2;
        const double det_Q_1 = Q1_11 * Q1_22 * Q1_33 + 0.25 * q3 * q4 * q5 -
                               0.25 * q4 * q4 * Q1_22 - 0.25 * q3 * q3 * Q1_33 -
                               0.25 * q5 * q5 * Q1_11;
        const double det_Q_2 = Q2_11 * Q2_22 * Q2_33 - 1.0 / 32.0 * q3 * q4 * q5 -
                               1.0 / 16.0 * q4 * q4 * Q2_22 -
                               1.0 / 16.0 * q3 * q3 * Q2_33 -
                               1.0 / 16.0 * q5 * q5 * Q2_11;
        const double det_Q_1_inv = 1.0 / det_Q_1;
        const double det_Q_2_inv = 1.0 / det_Q_2;

        const double l1 = (2.0 / 3.0 * Q1_22 * Q1_33 -
                           1.0 / 3.0 * Q1_11 * Q1_33 -
                           1.0 / 3.0 * Q1_11 * Q1_22 +
                           1.0 / 12.0 * q4 * q4 + 1.0 / 12.0 * q3 * q3 -
                           1.0 / 6.0 * q5 * q5) *
                          det_Q_1_inv;
        const double l2 =
            (Q1_11 * Q1_33 - Q1_11 * Q1_22 - 0.25 * q4 * q4 + 0.25 * q3 * q3) *
            det_Q_1_inv;
        const double l3 = (0.25 * q4 * q5 - 0.5 * q3 * Q1_33) * det_Q_1_inv;
        const double l4 = (0.25 * q3 * q5 - 0.5 * q4 * Q1_22) * det_Q_1_inv;
        const double l5 = (0.25 * q3 * q4 - 0.5 * q5 * Q1_11) * det_Q_1_inv;

        const double r1 = (-1.0 / 3.0 * Q2_22 * Q2_33 +
                           1.0 / 6.0 * Q2_11 * Q2_22 +
                           1.0 / 6.0 * Q2_11 * Q2_33 +
                           1.0 / 48.0 * q5 * q5 - 1.0 / 96.0 * q4 * q4 -
                           1.0 / 96.0 * q3 * q3) *
                          det_Q_2_inv;
        const double r2 =
            (-0.5 * Q2_11 * Q2_33 + 0.5 * Q2_11 * Q2_22 +
             1.0 / 32.0 * q4 * q4 - 1.0 / 32.0 * q3 * q3) *
            det_Q_2_inv;
        const double r3 = (-1.0 / 32.0 * q4 * q5 - 0.125 * q3 * Q2_33) *
                          det_Q_2_inv;
        const double r4 = (-1.0 / 32.0 * q3 * q5 - 0.125 * q4 * Q2_22) *
                          det_Q_2_inv;
        const double r5 = (-1.0 / 32.0 * q3 * q4 - 0.125 * q5 * Q2_11) *
                          det_Q_2_inv;

        double B[5][5];
        B[0][0] = -(-l1 * l1 + (4.0 / 9.0 * q1 - 2.0 / 9.0) * det_Q_1_inv) -
                  2.0 * (-r1 * r1 - 1.0 / 18.0 * (q1 + 1.0) * det_Q_2_inv);
        B[0][1] = -(-l1 * l2 - 4.0 / 3.0 * q2 * det_Q_1_inv) -
                  2.0 * (-r1 * r2 + 1.0 / 6.0 * q2 * det_Q_2_inv);
        B[0][2] = -(-l1 * l3 + 1.0 / 6.0 * q3 * det_Q_1_inv) -
                  2.0 * (-r1 * r3 - 1.0 / 48.0 * q3 * det_Q_2_inv);
        B[0][3] = -(-l1 * l4 + 1.0 / 6.0 * q4 * det_Q_1_inv) -
                  2.0 * (-r1 * r4 - 1.0 / 48.0 * q4 * det_Q_2_inv);
        B[0][4] = -(-l1 * l5 - 1.0 / 3.0 * q5 * det_Q_1_inv) -
                  2.0 * (-r1 * r5 + 1.0 / 24.0 * q5 * det_Q_2_inv);
        B[1][0] = -(-l2 * l1 - 4.0 / 3.0 * q2 * det_Q_1_inv) -
                  2.0 * (-r2 * r1 + 1.0 / 6.0 * q2 * det_Q_2_inv);
        B[1][1] = -(-l2 * l2 - 2.0 * Q1_11 * det_Q_1_inv) -
                  2.0 * (-r2 * r2 - 0.5 * Q2_11 * det_Q_2_inv);
        B[1][2] = -(-l2 * l3 + 0.5 * q3 * det_Q_1_inv) -
                  2.0 * (-r2 * r3 - 1.0 / 16.0 * q3 * det_Q_2_inv);
        B[1][3] = -(-l2 * l4 - 0.5 * q4 * det_Q_1_inv) -
                  2.0 * (-r2 * r4 + 1.0 / 16.0 * q4 * det_Q_2_inv);
        B[1][4] = -(-l2 * l5) - 2.0 * (-r2 * r5);
        B[2][0] = -(-l3 * l1 + 1.0 / 6.0 * q3 * det_Q_1_inv) -
                  2.0 * (-r3 * r1 - 1.0 / 48.0 * q3 * det_Q_2_inv);
        B[2][1] = -(-l3 * l2 + 0.5 * q3 * det_Q_1_inv) -
                  2.0 * (-r3 * r2 - 1.0 / 16.0 * q3 * det_Q_2_inv);
        B[2][2] = -(-l3 * l3 - 0.5 * Q1_33 * det_Q_1_inv) -
                  2.0 * (-r3 * r3 - 0.125 * Q2_33 * det_Q_2_inv);
        B[2][3] = -(-l3 * l4 + 0.25 * q5 * det_Q_1_inv) -
                  2.0 * (-r3 * r4 - 1.0 / 32.0 * q5 * det_Q_2_inv);
        B[2][4] = -(-l3 * l5 + 0.25 * q4 * det_Q_1_inv) -
                  2.0 * (-r3 * r5 - 1.0 / 32.0 * q4 * det_Q_2_inv);
        B[3][0] = -(-l4 * l1 + 1.0 / 6.0 * q4 * det_Q_1_inv) -
                  2.0 * (-r4 * r1 - 1.0 / 48.0 * q4 * det_Q_2_inv);
        B[3][1] = -(-l4 * l2 - 0.5 * q4 * det_Q_1_inv) -
                  2.0 * (-r4 * r2 + 1.0 / 16.0 * q4 * det_Q_2_inv);
        B[3][2] = -(-l4 * l3 + 0.25 * q5 * det_Q_1_inv) -
                  2.0 * (-r4 * r3 - 1.0 / 32.0 * q5 * det_Q_2_inv);
        B[3][3] = -(-l4 * l4 - 0.5 * Q1_22 * det_Q_1_inv) -
                  2.0 * (-r4 * r4 - 0.125 * Q2_22 * det_Q_2_inv);
        B[3][4] = -(-l4 * l5 + 0.25 * q3 * det_Q_1_inv) -
                  2.0 * (-r4 * r5 - 1.0 / 32.0 * q3 * det_Q_2_inv);
        B[4][0] = -(-l5 * l1 - 1.0 / 3.0 * q5 * det_Q_1_inv) -
                  2.0 * (-r5 * r1 + 1.0 / 24.0 * q5 * det_Q_2_inv);
        B[4][1] = -(-l5 * l2) - 2.0 * (-r5 * r2);
        B[4][2] = -(-l5 * l3 + 0.25 * q4 * det_Q_1_inv) -
                  2.0 * (-r5 * r3 - 1.0 / 32.0 * q4 * det_Q_2_inv);
        B[4][3] = -(-l5 * l4 + 0.25 * q3 * det_Q_1_inv) -
                  2.0 * (-r5 * r4 - 1.0 / 32.0 * q3 * det_Q_2_inv);
        B[4][4] = -(-l5 * l5 - 0.5 * Q1_11 * det_Q_1_inv) -
                  2.0 * (-r5 * r5 - 0.125 * Q2_11 * det_Q_2_inv);

        for (int r = 0; r < 5; ++r) {
            double acc = 0.0;
            for (int c = 0; c < 5; ++c) {
                acc += B[r][c] * h.at_point(p, c);
            }
            out.at_point(p, r) = acc;
        }
    }
    return out;
}

Field mu_minus(const Field& q, const PeriodicOps& ops, ChemistryParams params) {
    validate_qfield(q, "mu_minus: q must be a 5-component field");
    if (params.debug_c24_zero) {
        params.c24 = 0.0;
    }
    const QDerivatives d = q_derivatives(q, ops);
    Field mu = make_qfield(q.ny, q.nx);
    for (int p = 0; p < q.points(); ++p) {
        const auto Q = comps(q, p);
        const auto qx = comps(d.qx, p);
        const auto qy = comps(d.qy, p);
        const auto qxx = comps(d.qxx, p);
        const auto qxy = comps(d.qxy, p);
        const auto qyy = comps(d.qyy, p);
        const double q1 = Q[0], q2 = Q[1], q3 = Q[2], q4 = Q[3], q5 = Q[4];
        const double q1_x = qx[0], q2_x = qx[1], q3_x = qx[2], q4_x = qx[3], q5_x = qx[4];
        const double q1_y = qy[0], q2_y = qy[1], q3_y = qy[2], q4_y = qy[3], q5_y = qy[4];
        const double q1_xx = qxx[0], q2_xx = qxx[1], q3_xx = qxx[2], q4_xx = qxx[3], q5_xx = qxx[4];
        const double q1_xy = qxy[0], q2_xy = qxy[1], q3_xy = qxy[2], q4_xy = qxy[3], q5_xy = qxy[4];
        const double q1_yy = qyy[0], q2_yy = qyy[1], q3_yy = qyy[2], q4_yy = qyy[3], q5_yy = qyy[4];
        const double c02 = params.c02;
        const double c24 = params.c24;

        const double sg = 2.0 / 3.0 * (q1_x * q1_x + q1_y * q1_y) +
                          2.0 * (q2_x * q2_x + q2_y * q2_y) +
                          0.5 * (q3_x * q3_x + q3_y * q3_y) +
                          0.5 * (q4_x * q4_x + q4_y * q4_y) +
                          0.5 * (q5_x * q5_x + q5_y * q5_y);

        mu.at_point(p, 0) =
            2.0 / 3.0 * (c02 + c24) * q1 -
            2.0 / 9.0 * c24 * (q1_xx + q1_yy) -
            2.0 / 3.0 * c24 * (q1_xx + q1_yy) * sg -
            4.0 / 3.0 * c24 *
                (2.0 / 3.0 *
                     (q1_x * q1_x * q1_xx + q1_y * q1_y * q1_yy +
                      2.0 * q1_x * q1_y * q1_xy) +
                 2.0 *
                     (q1_x * q2_x * q2_xx + q1_y * q2_x * q2_xy +
                      q1_x * q2_y * q2_xy + q1_y * q2_y * q2_yy) +
                 0.5 *
                     (q1_x * q3_x * q3_xx + q1_y * q3_x * q3_xy +
                      q1_x * q3_y * q3_xy + q1_y * q3_y * q3_yy) +
                 0.5 *
                     (q1_x * q4_x * q4_xx + q1_y * q4_x * q4_xy +
                      q1_x * q4_y * q4_xy + q1_y * q4_y * q4_yy) +
                 0.5 *
                     (q1_x * q5_x * q5_xx + q1_y * q5_x * q5_xy +
                      q1_x * q5_y * q5_xy + q1_y * q5_y * q5_yy));

        mu.at_point(p, 1) =
            2.0 * (c02 + c24) * q2 - 2.0 / 3.0 * c24 * (q2_xx + q2_yy) -
            2.0 * c24 * (q2_xx + q2_yy) * sg -
            4.0 * c24 *
                (2.0 * (q2_x * q2_x * q2_xx + q2_y * q2_y * q2_yy +
                        2.0 * q2_x * q2_y * q2_xy) +
                 2.0 / 3.0 *
                     (q2_x * q1_x * q1_xx + q2_y * q1_x * q1_xy +
                      q2_x * q1_y * q1_xy + q2_y * q1_y * q1_yy) +
                 0.5 *
                     (q2_x * q3_x * q3_xx + q2_y * q3_x * q3_xy +
                      q2_x * q3_y * q3_xy + q2_y * q3_y * q3_yy) +
                 0.5 *
                     (q2_x * q4_x * q4_xx + q2_y * q4_x * q4_xy +
                      q2_x * q4_y * q4_xy + q2_y * q4_y * q4_yy) +
                 0.5 *
                     (q2_x * q5_x * q5_xx + q2_y * q5_x * q5_xy +
                      q2_x * q5_y * q5_xy + q2_y * q5_y * q5_yy));

        auto common_tail = [&](double qa_x, double qa_y, double qa_xx, double qa_xy,
                               double qa_yy, double self_coeff) {
            return self_coeff * (qa_x * qa_x * qa_xx + qa_y * qa_y * qa_yy +
                                 2.0 * qa_x * qa_y * qa_xy);
        };
        mu.at_point(p, 2) =
            0.5 * (c02 + c24) * q3 - 1.0 / 6.0 * c24 * (q3_xx + q3_yy) -
            0.5 * c24 * (q3_xx + q3_yy) * sg -
            c24 *
                (common_tail(q3_x, q3_y, q3_xx, q3_xy, q3_yy, 0.5) +
                 2.0 *
                     (q3_x * q2_x * q2_xx + q3_y * q2_x * q2_xy +
                      q3_x * q2_y * q2_xy + q3_y * q2_y * q2_yy) +
                 2.0 / 3.0 *
                     (q3_x * q1_x * q1_xx + q3_y * q1_x * q1_xy +
                      q3_x * q1_y * q1_xy + q3_y * q1_y * q1_yy) +
                 0.5 *
                     (q3_x * q4_x * q4_xx + q3_y * q4_x * q4_xy +
                      q3_x * q4_y * q4_xy + q3_y * q4_y * q4_yy) +
                 0.5 *
                     (q3_x * q5_x * q5_xx + q3_y * q5_x * q5_xy +
                      q3_x * q5_y * q5_xy + q3_y * q5_y * q5_yy));

        mu.at_point(p, 3) =
            0.5 * (c02 + c24) * q4 - 1.0 / 6.0 * c24 * (q4_xx + q4_yy) -
            0.5 * c24 * (q4_xx + q4_yy) * sg -
            c24 *
                (common_tail(q4_x, q4_y, q4_xx, q4_xy, q4_yy, 0.5) +
                 2.0 *
                     (q4_x * q2_x * q2_xx + q4_y * q2_x * q2_xy +
                      q4_x * q2_y * q2_xy + q4_y * q2_y * q2_yy) +
                 2.0 / 3.0 *
                     (q4_x * q1_x * q1_xx + q4_y * q1_x * q1_xy +
                      q4_x * q1_y * q1_xy + q4_y * q1_y * q1_yy) +
                 0.5 *
                     (q4_x * q3_x * q3_xx + q4_y * q3_x * q3_xy +
                      q4_x * q3_y * q3_xy + q4_y * q3_y * q3_yy) +
                 0.5 *
                     (q4_x * q5_x * q5_xx + q4_y * q5_x * q5_xy +
                      q4_x * q5_y * q5_xy + q4_y * q5_y * q5_yy));

        mu.at_point(p, 4) =
            0.5 * (c02 + c24) * q5 - 1.0 / 6.0 * c24 * (q5_xx + q5_yy) -
            0.5 * c24 * (q5_xx + q5_yy) * sg -
            c24 *
                (common_tail(q5_x, q5_y, q5_xx, q5_xy, q5_yy, 0.5) +
                 2.0 *
                     (q5_x * q2_x * q2_xx + q5_y * q2_x * q2_xy +
                      q5_x * q2_y * q2_xy + q5_y * q2_y * q2_yy) +
                 2.0 / 3.0 *
                     (q5_x * q1_x * q1_xx + q5_y * q1_x * q1_xy +
                      q5_x * q1_y * q1_xy + q5_y * q1_y * q1_yy) +
                 0.5 *
                     (q5_x * q3_x * q3_xx + q5_y * q3_x * q3_xy +
                      q5_x * q3_y * q3_xy + q5_y * q3_y * q3_yy) +
                 0.5 *
                     (q5_x * q4_x * q4_xx + q5_y * q4_x * q4_xy +
                      q5_x * q4_y * q4_xy + q5_y * q4_y * q4_yy));
    }
    return mu;
}

Field mu_plus(const Field& q, const PeriodicOps& ops, ChemistryParams params) {
    validate_qfield(q, "mu_plus: q must be a 5-component field");
    if (params.debug_c24_zero) {
        params.c24 = 0.0;
    }
    const QDerivatives d = q_derivatives(q, ops);
    const Field xi = quasi_entropy2_dec1(q);
    Field mu = make_qfield(q.ny, q.nx);
    for (int p = 0; p < q.points(); ++p) {
        const auto Q = comps(q, p);
        const auto qx = comps(d.qx, p);
        const auto qy = comps(d.qy, p);
        const auto qxx = comps(d.qxx, p);
        const auto qxy = comps(d.qxy, p);
        const auto qyy = comps(d.qyy, p);
        const double q1 = Q[0], q2 = Q[1], q3 = Q[2], q4 = Q[3], q5 = Q[4];
        const double q1_x = qx[0], q2_x = qx[1], q3_x = qx[2], q4_x = qx[3], q5_x = qx[4];
        const double q1_y = qy[0], q2_y = qy[1], q3_y = qy[2], q4_y = qy[3], q5_y = qy[4];
        const double q1_xx = qxx[0], q2_xx = qxx[1], q3_xx = qxx[2], q4_xx = qxx[3], q5_xx = qxx[4];
        const double q1_xy = qxy[0], q2_xy = qxy[1], q3_xy = qxy[2], q4_xy = qxy[3], q5_xy = qxy[4];
        const double q1_yy = qyy[0], q2_yy = qyy[1], q3_yy = qyy[2], q4_yy = qyy[3], q5_yy = qyy[4];
        const double c21 = params.c21;
        const double c22 = params.c22;
        const double c24 = params.c24;

        const double sgxx = 2.0 / 3.0 * q1_x * q1_x + 2.0 * q2_x * q2_x +
                            0.5 * q3_x * q3_x + 0.5 * q4_x * q4_x +
                            0.5 * q5_x * q5_x;
        const double sgyy = 2.0 / 3.0 * q1_y * q1_y + 2.0 * q2_y * q2_y +
                            0.5 * q3_y * q3_y + 0.5 * q4_y * q4_y +
                            0.5 * q5_y * q5_y;
        const double sgxy = 2.0 / 3.0 * q1_x * q1_y + 2.0 * q2_x * q2_y +
                            0.5 * q3_x * q3_y + 0.5 * q4_x * q4_y +
                            0.5 * q5_x * q5_y;
        const double sg = sgxx + sgyy;

        auto tail = [&](double ax, double ay, double bxx, double bxy, double byy) {
            return ax * ax * bxx + 2.0 * ax * ay * bxy + ay * ay * byy;
        };
        auto cross = [](double ax, double ay, double bx, double by, double bxx, double bxy,
                        double byy) {
            return ax * bx * bxx + ax * by * bxy + ay * bx * bxy + ay * by * byy;
        };

        mu.at_point(p, 0) =
            xi.at_point(p, 0) - 2.0 / 3.0 * (c21 + c24 / 3.0) * (q1_xx + q1_yy) -
            c22 * (4.0 / 9.0 * q1_xx + 1.0 / 9.0 * q1_yy -
                   1.0 / 3.0 * q2_yy + 1.0 / 6.0 * q3_xy) -
            2.0 / 3.0 * c24 *
                (2.0 / 3.0 * q1_x * q1_x - 1.0 / 3.0 * q1_y * q1_y +
                 2.0 / 3.0 * q1 * q1_xx - 1.0 / 3.0 * q1 * q1_yy +
                 0.5 * q3_x * q1_y + 0.5 * q3_y * q1_x + q2_y * q1_y +
                 q2 * q1_yy + q3 * q1_xy) +
            1.0 / 3.0 * c24 * (sgxx - 0.5 * sgyy) + 2.0 / 3.0 * c24 * q1 -
            2.0 / 3.0 * c24 * (q1_xx + q1_yy) * sg -
            4.0 / 3.0 * c24 *
                (2.0 / 3.0 * tail(q1_x, q1_y, q1_xx, q1_xy, q1_yy) +
                 2.0 * cross(q1_x, q1_y, q2_x, q2_y, q2_xx, q2_xy, q2_yy) +
                 0.5 * cross(q1_x, q1_y, q3_x, q3_y, q3_xx, q3_xy, q3_yy) +
                 0.5 * cross(q1_x, q1_y, q4_x, q4_y, q4_xx, q4_xy, q4_yy) +
                 0.5 * cross(q1_x, q1_y, q5_x, q5_y, q5_xx, q5_xy, q5_yy));

        mu.at_point(p, 1) =
            xi.at_point(p, 1) - 2.0 * (c21 + c24 / 3.0) * (q2_xx + q2_yy) -
            c22 * (-1.0 / 3.0 * q1_yy + q2_yy + 0.5 * q3_xy) -
            2.0 * c24 *
                (2.0 / 3.0 * q1_x * q2_x - 1.0 / 3.0 * q1_y * q2_y +
                 2.0 / 3.0 * q1 * q2_xx - 1.0 / 3.0 * q1 * q2_yy +
                 0.5 * q3_x * q2_y + 0.5 * q3_y * q2_x + q2_y * q2_y +
                 q2 * q2_yy + q3 * q2_xy) +
            0.5 * c24 * sgyy + 2.0 * c24 * q2 - 2.0 * c24 * (q2_xx + q2_yy) * sg -
            4.0 * c24 *
                (2.0 * tail(q2_x, q2_y, q2_xx, q2_xy, q2_yy) +
                 2.0 / 3.0 *
                     cross(q2_x, q2_y, q1_x, q1_y, q1_xx, q1_xy, q1_yy) +
                 0.5 * cross(q2_x, q2_y, q3_x, q3_y, q3_xx, q3_xy, q3_yy) +
                 0.5 * cross(q2_x, q2_y, q4_x, q4_y, q4_xx, q4_xy, q4_yy) +
                 0.5 * cross(q2_x, q2_y, q5_x, q5_y, q5_xx, q5_xy, q5_yy));

        mu.at_point(p, 2) =
            xi.at_point(p, 2) - 0.5 * (c21 + c24 / 3.0) * (q3_xx + q3_yy) -
            0.5 * c22 * (1.0 / 3.0 * q1_xy + q2_xy + 0.5 * q3_xx + 0.5 * q3_yy) -
            0.5 * c24 *
                (2.0 / 3.0 * q1_x * q3_x - 1.0 / 3.0 * q1_y * q3_y +
                 2.0 / 3.0 * q1 * q3_xx - 1.0 / 3.0 * q1 * q3_yy +
                 q3_x * q3_y + q2_y * q3_y + q2 * q3_yy + q3 * q3_xy) +
            0.5 * c24 * sgxy + 0.5 * c24 * q3 -
            0.5 * c24 * (q3_xx + q3_yy) * sg -
            c24 *
                (0.5 * tail(q3_x, q3_y, q3_xx, q3_xy, q3_yy) +
                 2.0 * cross(q3_x, q3_y, q2_x, q2_y, q2_xx, q2_xy, q2_yy) +
                 2.0 / 3.0 *
                     cross(q3_x, q3_y, q1_x, q1_y, q1_xx, q1_xy, q1_yy) +
                 0.5 * cross(q3_x, q3_y, q4_x, q4_y, q4_xx, q4_xy, q4_yy) +
                 0.5 * cross(q3_x, q3_y, q5_x, q5_y, q5_xx, q5_xy, q5_yy));

        mu.at_point(p, 3) =
            xi.at_point(p, 3) - 0.5 * (c21 + c24 / 3.0) * (q4_xx + q4_yy) -
            0.5 * c22 * (0.5 * q4_xx + 0.5 * q5_xy) -
            0.5 * c24 *
                (2.0 / 3.0 * q1_x * q4_x - 1.0 / 3.0 * q1_y * q4_y +
                 2.0 / 3.0 * q1 * q4_xx - 1.0 / 3.0 * q1 * q4_yy +
                 0.5 * q3_x * q4_y + 0.5 * q3_y * q4_x + q2_y * q4_y +
                 q2 * q4_yy + q3 * q4_xy) +
            0.5 * c24 * q4 - 0.5 * c24 * (q4_xx + q4_yy) * sg -
            c24 *
                (0.5 * tail(q4_x, q4_y, q4_xx, q4_xy, q4_yy) +
                 2.0 * cross(q4_x, q4_y, q2_x, q2_y, q2_xx, q2_xy, q2_yy) +
                 2.0 / 3.0 *
                     cross(q4_x, q4_y, q1_x, q1_y, q1_xx, q1_xy, q1_yy) +
                 0.5 * cross(q4_x, q4_y, q3_x, q3_y, q3_xx, q3_xy, q3_yy) +
                 0.5 * cross(q4_x, q4_y, q5_x, q5_y, q5_xx, q5_xy, q5_yy));

        mu.at_point(p, 4) =
            xi.at_point(p, 4) - 0.5 * (c21 + c24 / 3.0) * (q5_xx + q5_yy) -
            0.5 * c22 * (0.5 * q4_xy + 0.5 * q5_yy) -
            0.5 * c24 *
                (2.0 / 3.0 * q1_x * q5_x - 1.0 / 3.0 * q1_y * q5_y +
                 2.0 / 3.0 * q1 * q5_xx - 1.0 / 3.0 * q1 * q5_yy +
                 0.5 * q3_x * q5_y + 0.5 * q3_y * q5_x + q2_y * q5_y +
                 q2 * q5_yy + q3 * q5_xy) +
            0.5 * c24 * q5 - 0.5 * c24 * (q5_xx + q5_yy) * sg -
            c24 *
                (0.5 * tail(q5_x, q5_y, q5_xx, q5_xy, q5_yy) +
                 2.0 * cross(q5_x, q5_y, q2_x, q2_y, q2_xx, q2_xy, q2_yy) +
                 2.0 / 3.0 *
                     cross(q5_x, q5_y, q1_x, q1_y, q1_xx, q1_xy, q1_yy) +
                 0.5 * cross(q5_x, q5_y, q3_x, q3_y, q3_xx, q3_xy, q3_yy) +
                 0.5 * cross(q5_x, q5_y, q4_x, q4_y, q4_xx, q4_xy, q4_yy));
    }
    return mu;
}

Field Dmu_plus_jvp(const Field& q, const Field& h, const PeriodicOps& ops, ChemistryParams params) {
    validate_qfield(q, "Dmu_plus_jvp: q must be a 5-component field");
    validate_qfield(h, "Dmu_plus_jvp: h must be a 5-component field");
    if (q.nx != h.nx || q.ny != h.ny) {
        throw std::invalid_argument("Dmu_plus_jvp: q and h grids must match");
    }
    if (params.debug_c24_zero) {
        params.c24 = 0.0;
    }
    const QDerivatives qd = q_derivatives(q, ops);
    const QDerivatives hd = q_derivatives(h, ops);
    Field out = quasi_entropy2_dec2_apply(q, h);
    const double basis[5] = {2.0 / 3.0, 2.0, 0.5, 0.5, 0.5};

    auto c22_linear = [](int comp,
                         const std::array<double, 5>& hxx,
                         const std::array<double, 5>& hxy,
                         const std::array<double, 5>& hyy) {
        switch (comp) {
            case 0:
                return 4.0 / 9.0 * hxx[0] + 1.0 / 9.0 * hyy[0] -
                       1.0 / 3.0 * hyy[1] + 1.0 / 6.0 * hxy[2];
            case 1:
                return -1.0 / 3.0 * hyy[0] + hyy[1] + 0.5 * hxy[2];
            case 2:
                return 1.0 / 6.0 * hxy[0] + 0.5 * hxy[1] + 0.25 * hxx[2] +
                       0.25 * hyy[2];
            case 3:
                return 0.25 * hxx[3] + 0.25 * hxy[4];
            default:
                return 0.25 * hxy[3] + 0.25 * hyy[4];
        }
    };

    for (int p = 0; p < q.points(); ++p) {
        const auto qv = comps(q, p);
        const auto hv = comps(h, p);
        const auto qx = comps(qd.qx, p);
        const auto qy = comps(qd.qy, p);
        const auto qxx = comps(qd.qxx, p);
        const auto qxy = comps(qd.qxy, p);
        const auto qyy = comps(qd.qyy, p);
        const auto hx = comps(hd.qx, p);
        const auto hy = comps(hd.qy, p);
        const auto hxx = comps(hd.qxx, p);
        const auto hxy = comps(hd.qxy, p);
        const auto hyy = comps(hd.qyy, p);

        double Sx = 0.0;
        double Sy = 0.0;
        double dSx = 0.0;
        double dSy = 0.0;
        double dSxy = 0.0;
        for (int c = 0; c < 5; ++c) {
            Sx += basis[c] * qx[c] * qx[c];
            Sy += basis[c] * qy[c] * qy[c];
            dSx += 2.0 * basis[c] * qx[c] * hx[c];
            dSy += 2.0 * basis[c] * qy[c] * hy[c];
            dSxy += basis[c] * (hx[c] * qy[c] + qx[c] * hy[c]);
        }
        const double S = Sx + Sy;
        const double dS = dSx + dSy;

        auto A_jvp = [&](int comp) {
            return 2.0 / 3.0 * (hx[0] * qx[comp] + qx[0] * hx[comp]) -
                   1.0 / 3.0 * (hy[0] * qy[comp] + qy[0] * hy[comp]) +
                   2.0 / 3.0 * (hv[0] * qxx[comp] + qv[0] * hxx[comp]) -
                   1.0 / 3.0 * (hv[0] * qyy[comp] + qv[0] * hyy[comp]) +
                   0.5 * (hx[2] * qy[comp] + qx[2] * hy[comp]) +
                   0.5 * (hy[2] * qx[comp] + qy[2] * hx[comp]) +
                   hy[1] * qy[comp] + qy[1] * hy[comp] +
                   hv[1] * qyy[comp] + qv[1] * hyy[comp] +
                   hv[2] * qxy[comp] + qv[2] * hxy[comp];
        };
        auto G_jvp = [&](int a, int b) {
            return hx[a] * qx[b] * qxx[b] + qx[a] * hx[b] * qxx[b] +
                   qx[a] * qx[b] * hxx[b] + hx[a] * qy[b] * qxy[b] +
                   qx[a] * hy[b] * qxy[b] + qx[a] * qy[b] * hxy[b] +
                   hy[a] * qx[b] * qxy[b] + qy[a] * hx[b] * qxy[b] +
                   qy[a] * qx[b] * hxy[b] + hy[a] * qy[b] * qyy[b] +
                   qy[a] * hy[b] * qyy[b] + qy[a] * qy[b] * hyy[b];
        };
        auto B_jvp = [&](int comp) {
            double acc = 0.0;
            for (int other = 0; other < 5; ++other) {
                acc += basis[other] * G_jvp(comp, other);
            }
            return acc;
        };
        auto c24_gradient = [&](int comp) {
            if (comp == 0) {
                return 1.0 / 3.0 * dSx - 1.0 / 6.0 * dSy;
            }
            if (comp == 1) {
                return 0.5 * dSy;
            }
            if (comp == 2) {
                return 0.5 * dSxy;
            }
            return 0.0;
        };

        for (int comp = 0; comp < 5; ++comp) {
            const double lap_q = qxx[comp] + qyy[comp];
            const double lap_h = hxx[comp] + hyy[comp];
            out.at_point(p, comp) +=
                -basis[comp] * (params.c21 + params.c24 / 3.0) * lap_h -
                params.c22 * c22_linear(comp, hxx, hxy, hyy) -
                basis[comp] * params.c24 * A_jvp(comp) +
                params.c24 * c24_gradient(comp) + basis[comp] * params.c24 * hv[comp] -
                basis[comp] * params.c24 * (lap_h * S + lap_q * dS) -
                2.0 * basis[comp] * params.c24 * B_jvp(comp);
        }
    }
    return out;
}

RadauRule radau01_rule(int nq) {
    switch (nq) {
        case 1:
            return {{1.0}, {1.0}};
        case 2:
            return {{0.33333333333333337, 1.0},
                    {0.75000000000000011, 0.24999999999999992}};
        case 3:
            return {{0.15505102572168206, 0.64494897427831777, 1.0},
                    {0.37640306270046719, 0.51248582618842176,
                     0.11111111111111108}};
        case 4:
            return {{0.088587959512703651, 0.40946686444073477, 0.78765946176084667,
                     1.0},
                    {0.22046221117676845, 0.38819346884317207, 0.32884431998005892,
                     0.062500000000000625}};
        case 5:
            return {{0.057104196114517947, 0.2768430136381238, 0.58359043236891683,
                     0.86024013565621904, 1.0},
                    {0.14371356079122677, 0.28135601514946251, 0.31182652297573987,
                     0.2231039010835707, 0.040000000000000091}};
        default:
            throw std::invalid_argument("radau01_rule: currently supports nq=1..5");
    }
}

Field Iplus_radau_periodic(
    const Field& q_new,
    const Field& q_old,
    const PeriodicOps& ops,
    ChemistryParams params,
    int radau_nq) {
    validate_qfield(q_new, "Iplus_radau_periodic: q_new must be a 5-component field");
    validate_qfield(q_old, "Iplus_radau_periodic: q_old must be a 5-component field");
    if (q_new.nx != q_old.nx || q_new.ny != q_old.ny) {
        throw std::invalid_argument("Iplus_radau_periodic: q_new and q_old grids must match");
    }
    const RadauRule rule = radau01_rule(radau_nq);
    Field out = make_qfield(q_new.ny, q_new.nx);
    for (size_t r = 0; r < rule.s.size(); ++r) {
        Field stage = make_qfield(q_new.ny, q_new.nx);
        for (int p = 0; p < q_new.points(); ++p) {
            for (int c = 0; c < 5; ++c) {
                stage.at_point(p, c) = rule.s[r] * q_new.at_point(p, c) +
                                       (1.0 - rule.s[r]) * q_old.at_point(p, c);
            }
        }
        Field mu_stage = mu_plus(stage, ops, params);
        for (int p = 0; p < out.points(); ++p) {
            for (int c = 0; c < 5; ++c) {
                out.at_point(p, c) += rule.w[r] * mu_stage.at_point(p, c);
            }
        }
    }
    return out;
}

Field Iplus_radau_periodic_jvp(
    const Field& h,
    const Field& q_new,
    const Field& q_old,
    const PeriodicOps& ops,
    ChemistryParams params,
    int radau_nq) {
    validate_qfield(h, "Iplus_radau_periodic_jvp: h must be a 5-component field");
    validate_qfield(q_new, "Iplus_radau_periodic_jvp: q_new must be a 5-component field");
    validate_qfield(q_old, "Iplus_radau_periodic_jvp: q_old must be a 5-component field");
    if (h.nx != q_new.nx || h.ny != q_new.ny || q_old.nx != q_new.nx ||
        q_old.ny != q_new.ny) {
        throw std::invalid_argument("Iplus_radau_periodic_jvp: field grids must match");
    }
    const RadauRule rule = radau01_rule(radau_nq);
    Field out = make_qfield(q_new.ny, q_new.nx);
    for (size_t r = 0; r < rule.s.size(); ++r) {
        Field stage = make_qfield(q_new.ny, q_new.nx);
        for (int p = 0; p < q_new.points(); ++p) {
            for (int c = 0; c < 5; ++c) {
                stage.at_point(p, c) = rule.s[r] * q_new.at_point(p, c) +
                                       (1.0 - rule.s[r]) * q_old.at_point(p, c);
            }
        }
        Field dmu_stage = Dmu_plus_jvp(stage, h, ops, params);
        for (int p = 0; p < out.points(); ++p) {
            for (int c = 0; c < 5; ++c) {
                out.at_point(p, c) += rule.w[r] * rule.s[r] * dmu_stage.at_point(p, c);
            }
        }
    }
    return out;
}

}  // namespace be2
