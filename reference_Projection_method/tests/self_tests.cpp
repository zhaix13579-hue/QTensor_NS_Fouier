#include "gmres.hpp"
#include "legendre_utils.hpp"
#include "legendre.hpp"
#include "physics.hpp"
#include "quasi.hpp"

#include <Eigen/Dense>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

void require(bool condition, const std::string& message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void test_component_matrix_view_layout() {
    const int n = 4;
    Eigen::VectorXd q(5 * n * n);
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            const int k = i + j * n;
            for (int a = 0; a < 5; ++a) {
                q(5 * k + a) = 100.0 * a + 10.0 * j + i;
            }
        }
    }

    for (int a = 0; a < 5; ++a) {
        auto F = qtensor::detail::component_matrix_view(q, a, n);
        for (int j = 0; j < n; ++j) {
            for (int i = 0; i < n; ++i) {
                const double expected = 100.0 * a + 10.0 * j + i;
                require(F(i, j) == expected, "component_matrix_view uses the wrong stride");
            }
        }
    }
}

void test_constant_field_has_no_elastic_force() {
    qtensor::LegendreDirichletDisc disc = qtensor::legendre_dirichlet_discretization(4);
    Eigen::VectorXd q = Eigen::VectorXd::Zero(disc.ndof);
    const Eigen::Matrix<double, 5, 1> component_values =
        (Eigen::Matrix<double, 5, 1>() << 0.01, -0.015, 0.02, -0.01, 0.005).finished();

    for (int k = 0; k < disc.n * disc.n; ++k) {
        q.segment<5>(5 * k) = component_values;
    }
    require(qtensor::quasi_entropy2_flag(q), "constant test field is outside the physical region");

    const Eigen::VectorXd without_elastic =
        qtensor::nu_plus_legendre_c24_zero(q, disc, 0.0, 0.0);
    const Eigen::VectorXd with_elastic = qtensor::nu_plus_legendre_c24_zero(q, disc, 0.16, 0.2);
    const double max_diff = (with_elastic - without_elastic).lpNorm<Eigen::Infinity>();
    require(max_diff < 1.0e-10, "constant field produced a nonzero elastic force");
}

void test_restarted_gmres_reports_total_iterations() {
    const int n = 4;
    Eigen::MatrixXd A = Eigen::MatrixXd::Zero(n, n);
    A.diagonal() << 1.0, 2.0, 3.0, 4.0;
    Eigen::VectorXd b(n);
    b << 1.0, -2.0, 3.0, -4.0;

    auto apply_A = [&](const Eigen::VectorXd& x) { return A * x; };
    auto identity = [](const Eigen::VectorXd& x) { return x; };
    qtensor::detail::GmresResult result =
        qtensor::detail::gmres_left_preconditioned(apply_A, b, 1.0e-14, 6, identity, 1);

    require(result.total_iter > 1, "GMRES restart test did not perform multiple iterations");
    require(result.iter == 1, "GMRES iter should describe the last restart cycle");
    require(result.total_iter >= result.iter, "GMRES total_iter is inconsistent with iter");
}

}  // namespace

int main() {
    try {
        test_component_matrix_view_layout();
        test_constant_field_has_no_elastic_force();
        test_restarted_gmres_reports_total_iterations();
    } catch (const std::exception& ex) {
        std::cerr << "qtensor_self_tests failed: " << ex.what() << "\n";
        return 1;
    }
    return 0;
}
