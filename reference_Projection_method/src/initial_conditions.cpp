#include "initial_conditions.hpp"
#include "dirichlet.hpp"
#include "legendre_utils.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <string>

namespace qtensor {
namespace {

std::string normalize_token(const std::string& text) {
    std::string value;
    value.reserve(text.size());
    for (char c : text) {
        if (c == '-' || c == ' ' || c == '\t') {
            value.push_back('_');
        } else {
            value.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(c))));
        }
    }
    return value;
}

Eigen::VectorXd zero_q() {
    return Eigen::VectorXd::Zero(5);
}

Eigen::VectorXd q_from_angle(double psi, double s) {
    return detail::q_from_director(Eigen::Vector3d(std::cos(psi), std::sin(psi), 0.0), s);
}

Eigen::VectorXd q_radial_hedgehog_at(double x, double y, const SolverParams& params) {
    const double r = std::hypot(x, y);
    if (r <= 1.0e-14) {
        return zero_q();
    }
    const double rho = std::max(params.initial_core_radius, 1.0e-12);
    const double s = params.initial_s0 * std::tanh(r / rho);
    return detail::q_from_director(Eigen::Vector3d(x / r, y / r, 0.0), s);
}

Eigen::VectorXd q_double_half_at(double x, double y, const SolverParams& params) {
    const double d = std::max(params.initial_half_defect_distance, 1.0e-12);
    const double rho = std::max(params.initial_core_radius, 1.0e-12);

    const double x1 = x + d;
    const double x2 = x - d;
    const double r1 = std::hypot(x1, y);
    const double r2 = std::hypot(x2, y);
    if (r1 <= 1.0e-14 || r2 <= 1.0e-14) {
        return zero_q();
    }

    const double theta1 = std::atan2(y, x1);
    const double theta2 = std::atan2(y, x2);
    const double psi = 0.5 * theta1 + 0.5 * theta2 + params.initial_phase_shift;
    const double s = params.initial_s0 * std::tanh(r1 / rho) * std::tanh(r2 / rho);
    return q_from_angle(psi, s);
}

Eigen::VectorXd q_wors_diagonal_at(double x, double y, const SolverParams& params) {
    const double s0 = params.initial_s0;
    const double rho = std::max(params.initial_core_radius, 1.0e-12);
    const double delta = std::max(params.initial_transition_width, 1.0e-12);

    // Square tangent/parallel anchoring has horizontal order on the top/bottom
    // edges and vertical order on the left/right edges.  This smooth switch
    // matches that structure and puts the transition near |x| = |y|.
    const Eigen::VectorXd Qx = detail::q_from_director(Eigen::Vector3d(1.0, 0.0, 0.0), s0);
    const Eigen::VectorXd Qy = detail::q_from_director(Eigen::Vector3d(0.0, 1.0, 0.0), s0);
    const double eta = 0.5 * (1.0 + std::tanh((std::abs(y) - std::abs(x)) / delta));

    // Two low-order diagonal cores seed the WORS/order-reconstruction pattern.
    const double dplus = std::abs(x - y) / std::sqrt(2.0);
    const double dminus = std::abs(x + y) / std::sqrt(2.0);
    const double amplitude = std::tanh(dplus / rho) * std::tanh(dminus / rho);
    return amplitude * (eta * Qx + (1.0 - eta) * Qy);
}

Eigen::VectorXd q_wors_diagonal_vertical_at(double x, double y, const SolverParams& params) {
    const double s0 = params.initial_s0;
    const double rho = std::max(params.initial_core_radius, 1.0e-12);
    const double delta = std::max(params.initial_transition_width, 1.0e-12);

    const Eigen::VectorXd Qx = detail::q_from_director(Eigen::Vector3d(1.0, 0.0, 0.0), s0);
    const Eigen::VectorXd Qy = detail::q_from_director(Eigen::Vector3d(0.0, 1.0, 0.0), s0);
    const double eta = 0.5 * (1.0 + std::tanh((std::abs(y) - std::abs(x)) / delta));

    const double dplus = std::abs(x - y) / std::sqrt(2.0);
    const double dminus = std::abs(x + y) / std::sqrt(2.0);
    const double amplitude = std::tanh(dplus / rho) * std::tanh(dminus / rho);
    return amplitude * (eta * Qy + (1.0 - eta) * Qx);
}

}  // namespace

const char* initial_condition_type_name(InitialConditionType initial_condition) {
    switch (initial_condition) {
        case InitialConditionType::HarmonicExtension:
            return "harmonic_extension";
        case InitialConditionType::WorsDiagonalDefect:
            return "wors_diagonal_defect";
        case InitialConditionType::WorsDiagonalVerticalDefect:
            return "wors_diagonal_vertical_defect";
        case InitialConditionType::RadialHedgehogDefect:
            return "radial_hedgehog_defect";
        case InitialConditionType::DoubleHalfDefect:
            return "double_half_defect";
        case InitialConditionType::SmoothEfficiency:
            return "smooth_efficiency";
    }
    return "harmonic_extension";
}

InitialConditionType initial_condition_type_from_string(const std::string& text) {
    const std::string value = normalize_token(text);
    if (value == "harmonic" || value == "harmonic_extension" || value == "extension" ||
        value == "dirichlet_extension") {
        return InitialConditionType::HarmonicExtension;
    }
    if (value == "wors" || value == "wors_diagonal" || value == "wors_diagonal_defect" ||
        value == "diagonal" || value == "diagonal_defect") {
        return InitialConditionType::WorsDiagonalDefect;
    }
    if (value == "wors_vertical" || value == "wors_diagonal_vertical" ||
        value == "wors_diagonal_vertical_defect" || value == "vertical_wors" ||
        value == "normal_wors" || value == "wors_diagonal_normal_defect") {
        return InitialConditionType::WorsDiagonalVerticalDefect;
    }
    if (value == "radial" || value == "radial_hedgehog" || value == "radial_hedgehog_defect" ||
        value == "radial_defect" || value == "plus_one" || value == "degree_one") {
        return InitialConditionType::RadialHedgehogDefect;
    }
    if (value == "double_half" || value == "double_half_defect" || value == "two_half" ||
        value == "two_plus_half" || value == "two_1_2" || value == "split_plus_one") {
        return InitialConditionType::DoubleHalfDefect;
    }
    if (value == "smooth" || value == "smooth_efficiency" ||
        value == "efficiency_smooth" || value == "smooth_profile") {
        return InitialConditionType::SmoothEfficiency;
    }

    throw std::invalid_argument(
        "Unknown initial condition. Use harmonic_extension, wors_diagonal_defect, "
        "wors_diagonal_vertical_defect, radial_hedgehog_defect, double_half_defect, "
        "or smooth_efficiency.");
}

Eigen::VectorXd initial_condition_values(const LegendreDirichletDisc& disc,
                                         const SolverParams& params,
                                         double t0) {
    if (params.initial_condition == InitialConditionType::HarmonicExtension) {
        return dirichlet_extension(disc, t0, params.anchoring);
    }

    Eigen::VectorXd q = Eigen::VectorXd::Zero(disc.ndof);
    for (int k = 0; k < disc.n * disc.n; ++k) {
        const double x = disc.xx(k);
        const double y = disc.yy(k);
        Eigen::VectorXd val;
        switch (params.initial_condition) {
            case InitialConditionType::HarmonicExtension:
                val = zero_q();
                break;
            case InitialConditionType::WorsDiagonalDefect:
                val = q_wors_diagonal_at(x, y, params);
                break;
            case InitialConditionType::WorsDiagonalVerticalDefect:
                val = q_wors_diagonal_vertical_at(x, y, params);
                break;
            case InitialConditionType::RadialHedgehogDefect:
                val = q_radial_hedgehog_at(x, y, params);
                break;
            case InitialConditionType::DoubleHalfDefect:
                val = q_double_half_at(x, y, params);
                break;
            case InitialConditionType::SmoothEfficiency:
                val = detail::smooth_efficiency_q(x, y);
                break;
        }
        q.segment<5>(5 * k) = val;
    }

    // The analytic seed is only used inside the domain.  The exact prescribed
    // Dirichlet values always win on the boundary.
    return apply_dirichlet_boundary(q, disc, t0, params.anchoring);
}

}  // namespace qtensor
