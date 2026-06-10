#include "optimize.hpp"
#include "quasi.hpp"

#include <Eigen/Dense>
#include <cmath>
#include <functional>
#include <iostream>
#include <stdexcept>

namespace qtensor {
namespace {

int Wolfe(double a,
          double ruo,
          double sigma,
          double phia,
          double phi0,
          double difa,
          double dif0,
          const std::function<int(double)>& mark,
          double a0) {
    (void)mark;
    if (phia - phi0 <= ruo * (a - a0) * dif0 && difa >= sigma * dif0) {
        return 1;
    }
    return 0;
}

double Min_Interp_3_ThreePoints(double alpha_0,
                                double alpha_1,
                                double alpha_2,
                                double varphi_0,
                                double varphi_1,
                                double varphi_2,
                                double diff_0,
                                double diff_1,
                                int Tab) {
    Eigen::Matrix4d A;
    Eigen::Vector4d rhs;

    if (Tab == 0) {
        A << std::pow(alpha_0, 3), std::pow(alpha_0, 2), alpha_0, 1.0,
            std::pow(alpha_1, 3), std::pow(alpha_1, 2), alpha_1, 1.0,
            std::pow(alpha_2, 3), std::pow(alpha_2, 2), alpha_2, 1.0,
            3.0 * std::pow(alpha_0, 2), 2.0 * alpha_0, 1.0, 0.0;
        rhs << varphi_0, varphi_1, varphi_2, diff_0;
    } else {
        A << std::pow(alpha_0, 3), std::pow(alpha_0, 2), alpha_0, 1.0,
            std::pow(alpha_1, 3), std::pow(alpha_1, 2), alpha_1, 1.0,
            std::pow(alpha_2, 3), std::pow(alpha_2, 2), alpha_2, 1.0,
            3.0 * std::pow(alpha_1, 2), 2.0 * alpha_1, 1.0, 0.0;
        rhs << varphi_0, varphi_1, varphi_2, diff_1;
    }

    Eigen::Vector4d vec_par = A.fullPivLu().solve(rhs);
    double a = vec_par(0);
    double b = vec_par(1);
    double c = vec_par(2);

    if (a != 0.0) {
        return (-b + std::sqrt(b * b - 3.0 * a * c)) / (3.0 * a);
    }

    return alpha_1;
}

double Min_Interp_3_TwoPoints(double alpha_0,
                              double alpha_2,
                              double varphi_0,
                              double varphi_2,
                              double diff_0,
                              double diff_2) {
    Eigen::Matrix4d A;
    A << std::pow(alpha_0, 3), std::pow(alpha_0, 2), alpha_0, 1.0,
        std::pow(alpha_2, 3), std::pow(alpha_2, 2), alpha_2, 1.0,
        3.0 * std::pow(alpha_0, 2), 2.0 * alpha_0, 1.0, 0.0,
        3.0 * std::pow(alpha_2, 2), 2.0 * alpha_2, 1.0, 0.0;

    Eigen::Vector4d rhs;
    rhs << varphi_0, varphi_2, diff_0, diff_2;
    Eigen::Vector4d vec_par = A.fullPivLu().solve(rhs);

    double a = vec_par(0);
    double b = vec_par(1);
    double c = vec_par(2);

    if (a != 0.0) {
        return (-b + std::sqrt(b * b - 3.0 * a * c)) / (3.0 * a);
    }

    return alpha_0;
}

struct LineSearchDiagnostics {
    double alpha;
    int steps;
};

LineSearchDiagnostics line_search_impl(const std::function<double(double)>& phi,
                                       const std::function<double(double)>& dif,
                                       const std::function<int(double)>& mark) {
    double ruo = 0.05;
    double sigma = 0.9;
    double a0 = 0.0;
    double a2 = 2.0;
    int steps = 0;

    while (mark(a2) == 0) {
        ++steps;
        if (a2 < 1e-15) {
            double a = (a0 + a2) / 2.0;
            return LineSearchDiagnostics{a, steps};
        }
        a2 = a2 / 2.0;
    }

    double a1 = (a0 + a2) / 2.0;
    double a = a1;

    double phi0 = phi(a0);
    double phi1 = phi(a1);
    double phi2 = phi(a2);
    double dif0 = dif(a0);
    double dif1 = dif(a1);
    double dif2 = dif(a2);

    int Flag_wolfe = Wolfe(a1, ruo, sigma, phi1, phi0, dif1, dif0, mark, a0);
    ++steps;

    if (Flag_wolfe == 1) {
        a = a1;
        return LineSearchDiagnostics{a, steps};
    }

    int num = 0;
    int Flag = 0;

    if (a0 < a1 && a1 < a2 && phi0 > phi1 && phi2 > phi1) {
        Flag = 1;
    } else if (a0 < a2 && phi0 < phi2 && dif0 < 0.0) {
        Flag = 2;
    } else if (a0 < a2 && phi0 > phi2 && dif0 < 0.0 && dif2 > 0.0) {
        Flag = 3;
    } else if (a0 < a2 && phi0 > phi2 && dif0 < 0.0 && dif2 < 0.0) {
        Flag = 4;
    }

    while (num < 100 && std::abs(dif(a)) > 1e-12) {
        ++steps;
        switch (Flag) {
            case 0:
                break;
            case 1: {
                double Epsilon = 1e-3;
                a = Min_Interp_3_ThreePoints(a0, a1, a2, phi0, phi1, phi2, dif0, dif1, 0);

                if (std::abs(a - a1) < Epsilon) {
                    a = Min_Interp_3_ThreePoints(a0, a1, a2, phi0, phi1, phi2, dif0, dif1, 1);
                }

                double phia = phi(a);
                double difa = dif(a);

                if (Wolfe(a, ruo, sigma, phia, phi0, difa, dif0, mark, a0) == 1) {
                    Flag = 0;
                } else {
                    Flag = 1;

                    if (a < a1) {
                        if (phia > phi1) {
                            a0 = a;
                            phi0 = phia;
                            dif0 = difa;
                        } else {
                            a2 = a1;
                            phi2 = phi1;
                            dif2 = dif1;
                            a1 = a;
                            phi1 = phia;
                            dif1 = difa;
                        }
                    } else {
                        if (phia > phi1) {
                            a2 = a;
                            phi2 = phia;
                            dif2 = difa;
                        } else {
                            a0 = a1;
                            phi0 = phi1;
                            dif0 = dif1;
                            a1 = a;
                            phi1 = phia;
                            dif1 = difa;
                        }
                    }
                }
                break;
            }
            case 2: {
                a1 = Min_Interp_3_TwoPoints(a0, a2, phi0, phi2, dif0, dif2);
                phi1 = phi(a1);
                dif1 = dif(a1);

                if (Wolfe(a1, ruo, sigma, phi1, phi0, dif1, dif0, mark, a0) == 1) {
                    Flag = 0;
                } else {
                    if (phi1 < phi0 && phi1 < phi2) {
                        Flag = 1;
                    } else if (phi1 > phi0) {
                    }
                }
                break;
            }
            case 3: {
                a1 = Min_Interp_3_TwoPoints(a0, a2, phi0, phi2, dif0, dif2);
                phi1 = phi(a1);
                dif1 = dif(a1);

                if (Wolfe(a1, ruo, sigma, phi1, phi0, dif1, dif0, mark, a0) == 1) {
                    Flag = 0;
                } else {
                    if (phi1 < phi0 && phi1 < phi2) {
                        Flag = 1;
                    } else {
                        if (dif1 > 0.0) {
                            Flag = 3;
                            a2 = a1;
                            phi2 = phi1;
                            dif2 = dif1;
                        } else {
                            Flag = 2;
                            a0 = a1;
                            phi0 = phi1;
                            dif0 = dif1;
                        }
                    }
                }
                break;
            }
            case 4: {
                a1 = a2;
                phi1 = phi2;
                dif1 = dif2;
                double a_max_npd = -1.0;

                if (a_max_npd == -1.0) {
                    a2 = a2 * 2.0;
                }

                while (mark(a2) == 0) {
                    a_max_npd = a2;
                    a2 = (a1 + a_max_npd) / 2.0;
                }

                phi2 = phi(a2);
                dif2 = dif(a2);

                if (Wolfe(a2, ruo, sigma, phi2, phi0, dif2, dif0, mark, a0) == 1) {
                    Flag = 0;
                } else {
                    if (phi1 < phi2 && phi1 < phi0) {
                        Flag = 1;
                    } else {
                        if (dif2 > 0.0) {
                            Flag = 2;
                        } else {
                            std::cout << "Case 4 to case 4 !!! \n";
                            Flag = 4;
                        }
                    }
                }
                break;
            }
        }

        num = num + 1;
    }

    return LineSearchDiagnostics{a, steps};
}

}  // namespace

double line_search(const std::function<double(double)>& phi,
                   const std::function<double(double)>& dif,
                   const std::function<int(double)>& mark) {
    return line_search_impl(phi, dif, mark).alpha;
}

BfgsResult bfgs(Eigen::Matrix3d Hessian,
                const Eigen::Vector3d& a0,
                int max_iteration,
                double TOL,
                double s,
                double b) {
    int k = 0;
    Eigen::Vector3d a = a0;
    QuasiEntropy4Result qe = quasi_entropy4(a, s, b);
    Eigen::Vector3d grad_qe = qe.gradient;
    int marks = qe.label_pd;
    int line_search_steps = 0;

    if (marks == 0) {
        throw std::runtime_error("a0 is nor definitive!!!");
    }

    while (grad_qe.norm() > TOL && k < max_iteration) {
        Eigen::Vector3d dir = -Hessian * grad_qe;

        auto phi = [&](double alpha) {
            return quasi_entropy4(a + alpha * dir, s, b).xi4;
        };
        auto phi_diff = [&](double alpha) {
            QuasiEntropy4Result grad_diff_qe = quasi_entropy4(a + alpha * dir, s, b);
            return grad_diff_qe.gradient.dot(dir);
        };
        auto mark = [&](double alpha) {
            return quasi_entropy4(a + alpha * dir, s, b).label_pd;
        };

        LineSearchDiagnostics search = line_search_impl(phi, phi_diff, mark);
        double alpha = search.alpha;
        line_search_steps += search.steps;

        Eigen::Vector3d s_dir = alpha * dir;
        a = a + s_dir;

        Eigen::Vector3d grad_new = quasi_entropy4(a, s, b).gradient;
        Eigen::Vector3d y = grad_new - grad_qe;
        double ys = y.dot(s_dir);

        if (y.norm() < 1e-10 || ys <= 1e-10) {
            Hessian = Eigen::Matrix3d::Identity();
        } else {
            Hessian =
                Hessian +
                (1.0 + (y.transpose() * Hessian * y)(0, 0) / (y.transpose() * s_dir)(0, 0)) *
                    (s_dir * s_dir.transpose()) / (y.transpose() * s_dir)(0, 0) -
                (s_dir * y.transpose() * Hessian + Hessian * y * s_dir.transpose()) /
                    (y.transpose() * s_dir)(0, 0);
            Hessian = (Hessian + Hessian.transpose()) / 2.0;
        }

        grad_qe = grad_new;
        k = k + 1;
    }

    if (grad_qe.norm() <= TOL) {
    } else if (k > max_iteration) {
        std::cout << "\n  Number of iteration exceeds max_iter.  \n";
    }

    return BfgsResult{a, k, line_search_steps};
}

}  // namespace qtensor
