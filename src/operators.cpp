#include "be2/operators.hpp"

#include <fftw3.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <numeric>
#include <stdexcept>
#include <tuple>

namespace be2 {
namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

std::vector<double> fft_modes(int n) {
    std::vector<double> modes(static_cast<size_t>(n), 0.0);
    if (n % 2 == 0) {
        for (int k = 0; k < n / 2; ++k) {
            modes[static_cast<size_t>(k)] = static_cast<double>(k);
        }
        for (int k = n / 2; k < n; ++k) {
            modes[static_cast<size_t>(k)] = static_cast<double>(k - n);
        }
    } else {
        for (int k = 0; k <= (n - 1) / 2; ++k) {
            modes[static_cast<size_t>(k)] = static_cast<double>(k);
        }
        for (int k = (n + 1) / 2; k < n; ++k) {
            modes[static_cast<size_t>(k)] = static_cast<double>(k - n);
        }
    }
    return modes;
}

void validate_ops_field(const Field& f, const PeriodicOps& ops, const char* label) {
    if (f.nx != ops.nx || f.ny != ops.ny) {
        throw std::invalid_argument(label);
    }
}

size_t row_major_index(int j, int i, int nx) {
    return static_cast<size_t>(j * nx + i);
}

double mean_field(const Field& f, int component = 0) {
    double sum = 0.0;
    for (int p = 0; p < f.points(); ++p) {
        sum += f.at_point(p, component);
    }
    return sum / static_cast<double>(f.points());
}

double norm2_field(const Field& f, int component = 0) {
    double sum = 0.0;
    for (int p = 0; p < f.points(); ++p) {
        const double value = f.at_point(p, component);
        sum += value * value;
    }
    return std::sqrt(sum);
}

double norminf_field(const Field& f, int component = 0) {
    double out = 0.0;
    for (int p = 0; p < f.points(); ++p) {
        out = std::max(out, std::abs(f.at_point(p, component)));
    }
    return out;
}

void subtract_mean(Field& f, int component = 0) {
    const double m = mean_field(f, component);
    for (int p = 0; p < f.points(); ++p) {
        f.at_point(p, component) -= m;
    }
}

struct ComplexFftWorkspace {
    int ny = 0;
    int nx = 0;
    std::vector<std::complex<double>> in;
    std::vector<std::complex<double>> out;
    fftw_plan forward = nullptr;
    fftw_plan inverse = nullptr;

    ComplexFftWorkspace(int ny_in, int nx_in)
        : ny(ny_in),
          nx(nx_in),
          in(static_cast<size_t>(ny_in * nx_in)),
          out(static_cast<size_t>(ny_in * nx_in)) {
        forward = fftw_plan_dft_2d(
            ny,
            nx,
            reinterpret_cast<fftw_complex*>(in.data()),
            reinterpret_cast<fftw_complex*>(out.data()),
            FFTW_FORWARD,
            FFTW_ESTIMATE);
        inverse = fftw_plan_dft_2d(
            ny,
            nx,
            reinterpret_cast<fftw_complex*>(in.data()),
            reinterpret_cast<fftw_complex*>(out.data()),
            FFTW_BACKWARD,
            FFTW_ESTIMATE);
        if (!forward || !inverse) {
            throw std::runtime_error("ComplexFftWorkspace: fftw plan creation failed");
        }
    }

    ComplexFftWorkspace(const ComplexFftWorkspace&) = delete;
    ComplexFftWorkspace& operator=(const ComplexFftWorkspace&) = delete;

    ~ComplexFftWorkspace() {
        if (forward) {
            fftw_destroy_plan(forward);
        }
        if (inverse) {
            fftw_destroy_plan(inverse);
        }
    }
};

std::vector<std::complex<double>> fft2_component(
    ComplexFftWorkspace& ws,
    const Field& f,
    int component) {
    std::fill(ws.in.begin(), ws.in.end(), std::complex<double>(0.0, 0.0));
    for (int i = 0; i < f.nx; ++i) {
        for (int j = 0; j < f.ny; ++j) {
            ws.in[row_major_index(j, i, f.nx)] = {f(j, i, component), 0.0};
        }
    }
    fftw_execute(ws.forward);
    return ws.out;
}

Field ifft2_real_to_field(
    ComplexFftWorkspace& ws,
    const std::vector<std::complex<double>>& spectrum,
    int component_count,
    int target_component,
    Field* target) {
    ws.in = spectrum;
    fftw_execute(ws.inverse);
    Field local = target ? Field() : Field(ws.ny, ws.nx, component_count);
    Field& out = target ? *target : local;
    const double scale = 1.0 / static_cast<double>(ws.ny * ws.nx);
    for (int i = 0; i < ws.nx; ++i) {
        for (int j = 0; j < ws.ny; ++j) {
            out(j, i, target_component) = ws.out[row_major_index(j, i, ws.nx)].real() * scale;
        }
    }
    return out;
}

}  // namespace

PeriodicOps make_periodic_ops(int nx, int ny, double Lx, double Ly) {
    if (nx < 2 || ny < 2) {
        throw std::invalid_argument("make_periodic_ops: Nx and Ny must be at least 2");
    }
    PeriodicOps ops;
    ops.nx = nx;
    ops.ny = ny;
    ops.Lx = Lx;
    ops.Ly = Ly;
    ops.dx = Lx / static_cast<double>(nx);
    ops.dy = Ly / static_cast<double>(ny);
    ops.x.resize(static_cast<size_t>(nx));
    ops.y.resize(static_cast<size_t>(ny));
    for (int i = 0; i < nx; ++i) {
        ops.x[static_cast<size_t>(i)] = static_cast<double>(i) * ops.dx;
    }
    for (int j = 0; j < ny; ++j) {
        ops.y[static_cast<size_t>(j)] = static_cast<double>(j) * ops.dy;
    }

    std::vector<double> mx = fft_modes(nx);
    std::vector<double> my = fft_modes(ny);
    ops.kx.resize(static_cast<size_t>(nx));
    ops.ky.resize(static_cast<size_t>(ny));
    for (int i = 0; i < nx; ++i) {
        ops.kx[static_cast<size_t>(i)] = (2.0 * kPi / Lx) * mx[static_cast<size_t>(i)];
    }
    for (int j = 0; j < ny; ++j) {
        ops.ky[static_cast<size_t>(j)] = (2.0 * kPi / Ly) * my[static_cast<size_t>(j)];
    }
    ops.K2.resize(static_cast<size_t>(nx * ny), 0.0);
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            const double kxv = ops.kx[static_cast<size_t>(i)];
            const double kyv = ops.ky[static_cast<size_t>(j)];
            ops.K2[row_major_index(j, i, nx)] = kxv * kxv + kyv * kyv;
        }
    }
    return ops;
}

Field make_scalar_field(int ny, int nx) {
    return Field(ny, nx, 1);
}

PeriodicDerivatives periodic_derivatives(const Field& f, const PeriodicOps& ops) {
    validate_ops_field(f, ops, "periodic_derivatives: field size must match ops");
    PeriodicDerivatives deriv{Field(f.ny, f.nx, f.components),
                              Field(f.ny, f.nx, f.components),
                              Field(f.ny, f.nx, f.components)};
    ComplexFftWorkspace ws(f.ny, f.nx);
    for (int c = 0; c < f.components; ++c) {
        const auto fhat = fft2_component(ws, f, c);
        std::vector<std::complex<double>> spec_x = fhat;
        std::vector<std::complex<double>> spec_y = fhat;
        std::vector<std::complex<double>> spec_lap = fhat;
        for (int i = 0; i < f.nx; ++i) {
            for (int j = 0; j < f.ny; ++j) {
                const size_t idx = row_major_index(j, i, f.nx);
                const std::complex<double> I(0.0, 1.0);
                spec_x[idx] *= I * ops.kx[static_cast<size_t>(i)];
                spec_y[idx] *= I * ops.ky[static_cast<size_t>(j)];
                spec_lap[idx] *= -ops.K2[idx];
            }
        }
        ifft2_real_to_field(ws, spec_x, f.components, c, &deriv.fx);
        ifft2_real_to_field(ws, spec_y, f.components, c, &deriv.fy);
        ifft2_real_to_field(ws, spec_lap, f.components, c, &deriv.lap);
    }
    return deriv;
}

Field periodic_laplacian(const Field& f, const PeriodicOps& ops) {
    return periodic_derivatives(f, ops).lap;
}

std::pair<Field, Field> periodic_gradient(const Field& f, const PeriodicOps& ops) {
    const PeriodicDerivatives d = periodic_derivatives(f, ops);
    return {d.fx, d.fy};
}

Field periodic_divergence(const Field& v, const PeriodicOps& ops) {
    validate_ops_field(v, ops, "periodic_divergence: velocity grid size must match ops");
    if (v.components < 2) {
        throw std::invalid_argument("periodic_divergence: v must have at least 2 components");
    }
    Field v1(v.ny, v.nx, 1);
    Field v2(v.ny, v.nx, 1);
    for (int p = 0; p < v.points(); ++p) {
        v1.at_point(p, 0) = v.at_point(p, 0);
        v2.at_point(p, 0) = v.at_point(p, 1);
    }
    const PeriodicDerivatives d1 = periodic_derivatives(v1, ops);
    const PeriodicDerivatives d2 = periodic_derivatives(v2, ops);
    Field div = make_scalar_field(v.ny, v.nx);
    for (int p = 0; p < v.points(); ++p) {
        div.at_point(p, 0) = d1.fx.at_point(p, 0) + d2.fy.at_point(p, 0);
    }
    return div;
}

std::pair<Field, PoissonInfo> periodic_poisson_solve(const Field& rhs, const PeriodicOps& ops) {
    validate_ops_field(rhs, ops, "periodic_poisson_solve: rhs grid size must match ops");
    if (rhs.components != 1) {
        throw std::invalid_argument("periodic_poisson_solve: rhs must be scalar");
    }
    Field rhs0 = rhs;
    PoissonInfo info;
    info.rhs_mean = mean_field(rhs);
    for (int p = 0; p < rhs0.points(); ++p) {
        rhs0.at_point(p, 0) -= info.rhs_mean;
    }

    ComplexFftWorkspace ws(rhs.ny, rhs.nx);
    std::vector<std::complex<double>> rhs_hat = fft2_component(ws, rhs0, 0);
    for (int i = 0; i < rhs.nx; ++i) {
        for (int j = 0; j < rhs.ny; ++j) {
            const size_t idx = row_major_index(j, i, rhs.nx);
            double k2 = ops.K2[idx];
            if (i == 0 && j == 0) {
                k2 = 1.0;
            }
            rhs_hat[idx] = -rhs_hat[idx] / k2;
        }
    }
    rhs_hat[row_major_index(0, 0, rhs.nx)] = {0.0, 0.0};
    Field phi = make_scalar_field(rhs.ny, rhs.nx);
    ifft2_real_to_field(ws, rhs_hat, 1, 0, &phi);
    subtract_mean(phi);

    Field residual = periodic_laplacian(phi, ops);
    for (int p = 0; p < rhs.points(); ++p) {
        residual.at_point(p, 0) -= rhs0.at_point(p, 0);
    }
    info.solution_mean = mean_field(phi);
    info.residual_norm = norm2_field(residual);
    info.residual_rel = info.residual_norm / std::max(1.0, norm2_field(rhs0));
    return {phi, info};
}

std::tuple<Field, Field, VelocityProjectionInfo> project_velocity_first_order(
    const Field& v_tilde,
    const Field& p_old,
    const PeriodicOps& ops,
    const ProjectionParams& params) {
    validate_ops_field(v_tilde, ops, "project_velocity_first_order: v_tilde grid mismatch");
    validate_ops_field(p_old, ops, "project_velocity_first_order: p_old grid mismatch");
    if (v_tilde.components != 3 || p_old.components != 1) {
        throw std::invalid_argument("project_velocity_first_order: expected 3-component v and scalar p");
    }

    const Field div_before = periodic_divergence(v_tilde, ops);
    Field rhs = div_before;
    for (int p = 0; p < rhs.points(); ++p) {
        rhs.at_point(p, 0) *= params.rho_s / params.dt;
    }
    auto [phi, poisson_info] = periodic_poisson_solve(rhs, ops);
    auto [phi_x, phi_y] = periodic_gradient(phi, ops);

    Field v_new = v_tilde;
    for (int p = 0; p < v_new.points(); ++p) {
        v_new.at_point(p, 0) = v_tilde.at_point(p, 0) -
                               (params.dt / params.rho_s) * phi_x.at_point(p, 0);
        v_new.at_point(p, 1) = v_tilde.at_point(p, 1) -
                               (params.dt / params.rho_s) * phi_y.at_point(p, 0);
        v_new.at_point(p, 2) = v_tilde.at_point(p, 2);
    }

    Field p_new = p_old;
    for (int p = 0; p < p_new.points(); ++p) {
        p_new.at_point(p, 0) = p_old.at_point(p, 0) + phi.at_point(p, 0);
    }
    subtract_mean(p_new);
    const Field div_after = periodic_divergence(v_new, ops);

    VelocityProjectionInfo info;
    info.projection_order = 1;
    info.pressure_update_factor = 1.0;
    info.div_before_norm = norm2_field(div_before);
    info.div_after_norm = norm2_field(div_after);
    info.div_before_max = norminf_field(div_before);
    info.div_after_max = norminf_field(div_after);
    info.pressure_mean = mean_field(p_new);
    info.phi_mean = mean_field(phi);
    info.poisson_residual_norm = poisson_info.residual_norm;
    info.poisson_residual_rel = poisson_info.residual_rel;
    Field v3diff = make_scalar_field(v_new.ny, v_new.nx);
    for (int p = 0; p < v_new.points(); ++p) {
        v3diff.at_point(p, 0) = v_new.at_point(p, 2) - v_tilde.at_point(p, 2);
    }
    info.v3_change_norm = norm2_field(v3diff);
    return {v_new, p_new, info};
}

std::tuple<Field, Field, VelocityProjectionInfo> project_velocity_second_order(
    const Field& v_tilde,
    const Field& p_old,
    const PeriodicOps& ops,
    const ProjectionParams& params) {
    validate_ops_field(v_tilde, ops, "project_velocity_second_order: v_tilde grid mismatch");
    validate_ops_field(p_old, ops, "project_velocity_second_order: p_old grid mismatch");
    if (v_tilde.components != 3 || p_old.components != 1) {
        throw std::invalid_argument("project_velocity_second_order: expected 3-component v and scalar p");
    }

    const Field div_before = periodic_divergence(v_tilde, ops);
    Field rhs = div_before;
    for (int p = 0; p < rhs.points(); ++p) {
        rhs.at_point(p, 0) *= params.rho_s / params.dt;
    }
    auto [phi, poisson_info] = periodic_poisson_solve(rhs, ops);
    auto [phi_x, phi_y] = periodic_gradient(phi, ops);

    Field v_new = v_tilde;
    for (int p = 0; p < v_new.points(); ++p) {
        v_new.at_point(p, 0) = v_tilde.at_point(p, 0) -
                               (params.dt / params.rho_s) * phi_x.at_point(p, 0);
        v_new.at_point(p, 1) = v_tilde.at_point(p, 1) -
                               (params.dt / params.rho_s) * phi_y.at_point(p, 0);
        v_new.at_point(p, 2) = v_tilde.at_point(p, 2);
    }

    Field p_new = p_old;
    for (int p = 0; p < p_new.points(); ++p) {
        p_new.at_point(p, 0) = p_old.at_point(p, 0) + 2.0 * phi.at_point(p, 0);
    }
    subtract_mean(p_new);
    const Field div_after = periodic_divergence(v_new, ops);

    VelocityProjectionInfo info;
    info.projection_order = 2;
    info.pressure_update_factor = 2.0;
    info.div_before_norm = norm2_field(div_before);
    info.div_after_norm = norm2_field(div_after);
    info.div_before_max = norminf_field(div_before);
    info.div_after_max = norminf_field(div_after);
    info.pressure_mean = mean_field(p_new);
    info.phi_mean = mean_field(phi);
    info.poisson_residual_norm = poisson_info.residual_norm;
    info.poisson_residual_rel = poisson_info.residual_rel;
    Field v3diff = make_scalar_field(v_new.ny, v_new.nx);
    for (int p = 0; p < v_new.points(); ++p) {
        v3diff.at_point(p, 0) = v_new.at_point(p, 2) - v_tilde.at_point(p, 2);
    }
    info.v3_change_norm = norm2_field(v3diff);
    return {v_new, p_new, info};
}

}  // namespace be2
