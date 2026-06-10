#include "dirichlet.hpp"
#include "legendre_utils.hpp"

#include <Eigen/Sparse>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <string>

namespace qtensor {

const char* anchoring_type_name(AnchoringType anchoring) {
    switch (anchoring) {
        case AnchoringType::NormalAnchoring:
            return "normal";
        case AnchoringType::ParallelAnchoring:
            return "parallel";
        case AnchoringType::TangentCcw45Anchoring:
            return "tangent_ccw45";
        case AnchoringType::RadialDefectAnchoring:
            return "radial_defect";
        case AnchoringType::VerticalAnchoring:
            return "vertical";
        case AnchoringType::SmoothEfficiencyAnchoring:
            return "smooth_efficiency";
    }
    return "parallel";
}

AnchoringType anchoring_type_from_string(const std::string& text) {
    std::string value;
    value.reserve(text.size());
    for (char c : text) {
        if (c == '-' || c == ' ' || c == '\t') {
            value.push_back('_');
        } else {
            value.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(c))));
        }
    }

    if (value == "normal" || value == "anchoring_normal") {
        return AnchoringType::NormalAnchoring;
    }
    if (value == "parallel" || value == "tangent" || value == "tangential" ||
        value == "anchoring_parallel") {
        return AnchoringType::ParallelAnchoring;
    }
    if (value == "tangent_ccw45" || value == "ccw45" || value == "45" ||
        value == "tangent45" || value == "anchoring_tangent_ccw45") {
        return AnchoringType::TangentCcw45Anchoring;
    }
    if (value == "radial" || value == "radial_defect" || value == "radial_hedgehog" ||
        value == "anchoring_radial_defect") {
        return AnchoringType::RadialDefectAnchoring;
    }
    if (value == "vertical" || value == "homeotropic" || value == "anchoring_vertical") {
        return AnchoringType::VerticalAnchoring;
    }
    if (value == "smooth" || value == "smooth_efficiency" ||
        value == "efficiency_smooth" || value == "smooth_profile") {
        return AnchoringType::SmoothEfficiencyAnchoring;
    }

    throw std::invalid_argument(
        "Unknown anchoring type. Use normal, parallel, tangent_ccw45, radial_defect, "
        "vertical, or smooth_efficiency.");
}

Eigen::VectorXd dirichlet_bc_general(double x, double y, double t, AnchoringType anchoring) {
    (void)t;
    const double s0 = 0.60;
    const double tol = 1.0e-12;

    if (anchoring == AnchoringType::RadialDefectAnchoring) {
        Eigen::Vector3d n(x, y, 0.0);
        const double r = n.norm();
        if (r <= tol) {
            return Eigen::VectorXd::Zero(5);
        }
        return detail::q_from_director(n / r, s0);
    }
    if (anchoring == AnchoringType::SmoothEfficiencyAnchoring) {
        return detail::smooth_efficiency_q(x, y);
    }

    Eigen::VectorXd QH;
    Eigen::VectorXd QV;

    switch (anchoring) {
        case AnchoringType::NormalAnchoring:
        case AnchoringType::VerticalAnchoring:
            QH = detail::q_from_director(Eigen::Vector3d(0.0, 1.0, 0.0), s0);
            QV = detail::q_from_director(Eigen::Vector3d(1.0, 0.0, 0.0), s0);
            break;
        case AnchoringType::ParallelAnchoring:
            QH = detail::q_from_director(Eigen::Vector3d(1.0, 0.0, 0.0), s0);
            QV = detail::q_from_director(Eigen::Vector3d(0.0, 1.0, 0.0), s0);
            break;
        case AnchoringType::TangentCcw45Anchoring:
            QH = detail::q_from_director(Eigen::Vector3d(1.0, 1.0, 0.0), s0);
            QV = detail::q_from_director(Eigen::Vector3d(-1.0, 1.0, 0.0), s0);
            break;
        case AnchoringType::RadialDefectAnchoring:
            // Handled above before the piecewise side-based anchoring.
            break;
        case AnchoringType::SmoothEfficiencyAnchoring:
            // Handled above before the piecewise side-based anchoring.
            break;
    }

    bool on_left_or_right = std::abs(std::abs(x) - 1.0) <= tol;
    bool on_bottom_or_top = std::abs(std::abs(y) - 1.0) <= tol;

    if (on_left_or_right && on_bottom_or_top) {
        return Eigen::VectorXd::Zero(5);
    }
    if (on_bottom_or_top) {
        return QH;
    }
    if (on_left_or_right) {
        return QV;
    }

    double delta = 0.05;
    double weight_H = 0.5 * (1.0 + std::tanh((std::abs(y) - std::abs(x)) / delta));
    return weight_H * QH + (1.0 - weight_H) * QV;
}

Eigen::VectorXd dirichlet_values(const LegendreDirichletDisc& disc,
                                 double t,
                                 AnchoringType anchoring) {
    Eigen::VectorXd qbc = Eigen::VectorXd::Zero(disc.ndof);
    for (int k = 0; k < disc.n * disc.n; ++k) {
        Eigen::VectorXd val = dirichlet_bc_general(disc.xx(k), disc.yy(k), t, anchoring);
        qbc.segment<5>(5 * k) = val;
    }
    return qbc;
}

Eigen::VectorXd apply_dirichlet_boundary(Eigen::VectorXd q,
                                         const LegendreDirichletDisc& disc,
                                         double t,
                                         AnchoringType anchoring) {
    Eigen::VectorXd qbc = dirichlet_values(disc, t, anchoring);
    for (int dof : disc.boundary_dofs) {
        q(dof) = qbc(dof);
    }
    return q;
}

Eigen::VectorXd dirichlet_extension(const LegendreDirichletDisc& disc,
                                    double t,
                                    AnchoringType anchoring) {
    Eigen::VectorXd qbc = dirichlet_values(disc, t, anchoring);
    Eigen::VectorXd q = qbc;
    const int n = disc.n;
    const int ngrid = n * n;
    const int ninterior = static_cast<int>(disc.interior_nodes.size());
    if (ninterior == 0) {
        return q;
    }

    std::vector<int> interior_index(ngrid, -1);
    std::vector<char> is_boundary(ngrid, 0);
    for (int idx = 0; idx < ninterior; ++idx) {
        interior_index[disc.interior_nodes[idx]] = idx;
    }
    for (int node : disc.boundary_nodes) {
        is_boundary[node] = 1;
    }

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(static_cast<std::size_t>(ninterior) * static_cast<std::size_t>(2 * n));
    std::array<Eigen::VectorXd, 5> rhs;
    for (auto& b : rhs) {
        b = Eigen::VectorXd::Zero(ninterior);
    }

    for (int row = 0; row < ninterior; ++row) {
        const int k = disc.interior_nodes[row];
        const int i = k % n;
        const int j = k / n;

        for (int c = 0; c < n; ++c) {
            const int col_node = i + c * n;
            const double coeff = disc.Dxx(j, c);
            const int col = interior_index[col_node];
            if (col >= 0) {
                triplets.emplace_back(row, col, coeff);
            } else if (is_boundary[col_node]) {
                for (int a = 0; a < 5; ++a) {
                    rhs[a](row) -= coeff * qbc(5 * col_node + a);
                }
            }
        }

        for (int r = 0; r < n; ++r) {
            const int col_node = r + j * n;
            const double coeff = disc.Dyy(i, r);
            const int col = interior_index[col_node];
            if (col >= 0) {
                triplets.emplace_back(row, col, coeff);
            } else if (is_boundary[col_node]) {
                for (int a = 0; a < 5; ++a) {
                    rhs[a](row) -= coeff * qbc(5 * col_node + a);
                }
            }
        }
    }

    Eigen::SparseMatrix<double> A(ninterior, ninterior);
    A.setFromTriplets(triplets.begin(), triplets.end());
    Eigen::SparseLU<Eigen::SparseMatrix<double>> solver;
    solver.analyzePattern(A);
    solver.factorize(A);
    if (solver.info() != Eigen::Success) {
        throw std::runtime_error("Dirichlet extension sparse factorization failed.");
    }

    for (int a = 0; a < 5; ++a) {
        Eigen::VectorXd interior_values = solver.solve(rhs[a]);
        if (solver.info() != Eigen::Success) {
            throw std::runtime_error("Dirichlet extension sparse solve failed.");
        }
        for (int idx = 0; idx < ninterior; ++idx) {
            q(5 * disc.interior_nodes[idx] + a) = interior_values(idx);
        }
    }

    return q;
}

}  // namespace qtensor
