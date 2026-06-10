#pragma once

#include "be2/state.hpp"

#include <tuple>
#include <vector>

namespace be2 {

struct PeriodicOps {
    int nx = 16;
    int ny = 16;
    double Lx = 2.0 * 3.141592653589793238462643383279502884;
    double Ly = 2.0 * 3.141592653589793238462643383279502884;
    double dx = Lx / nx;
    double dy = Ly / ny;
    std::vector<double> x;
    std::vector<double> y;
    std::vector<double> kx;
    std::vector<double> ky;
    std::vector<double> K2;
};

struct PeriodicDerivatives {
    Field fx;
    Field fy;
    Field lap;
};

struct PoissonInfo {
    double rhs_mean = 0.0;
    double solution_mean = 0.0;
    double residual_norm = 0.0;
    double residual_rel = 0.0;
};

struct ProjectionParams {
    double rho_s = 1.0;
    double dt = 1.0e-3;
};

struct VelocityProjectionInfo {
    int projection_order = 2;
    double pressure_update_factor = 2.0;
    double div_before_norm = 0.0;
    double div_after_norm = 0.0;
    double div_before_max = 0.0;
    double div_after_max = 0.0;
    double pressure_mean = 0.0;
    double phi_mean = 0.0;
    double poisson_residual_norm = 0.0;
    double poisson_residual_rel = 0.0;
    double v3_change_norm = 0.0;
};

PeriodicOps make_periodic_ops(
    int nx = 16,
    int ny = 16,
    double Lx = 2.0 * 3.141592653589793238462643383279502884,
    double Ly = 2.0 * 3.141592653589793238462643383279502884);

Field make_scalar_field(int ny, int nx);
PeriodicDerivatives periodic_derivatives(const Field& f, const PeriodicOps& ops);
Field periodic_laplacian(const Field& f, const PeriodicOps& ops);
std::pair<Field, Field> periodic_gradient(const Field& f, const PeriodicOps& ops);
Field periodic_divergence(const Field& v, const PeriodicOps& ops);
std::pair<Field, PoissonInfo> periodic_poisson_solve(const Field& rhs, const PeriodicOps& ops);

std::tuple<Field, Field, VelocityProjectionInfo> project_velocity_first_order(
    const Field& v_tilde,
    const Field& p_old,
    const PeriodicOps& ops,
    const ProjectionParams& params = ProjectionParams());

std::tuple<Field, Field, VelocityProjectionInfo> project_velocity_second_order(
    const Field& v_tilde,
    const Field& p_old,
    const PeriodicOps& ops,
    const ProjectionParams& params = ProjectionParams());

}  // namespace be2
