#pragma once
#include "quasi_entropy.hpp"
#include <functional>

namespace be {
using ScalarFun = std::function<double(double)>;
using MarkFun = std::function<bool(double)>;

double line_search_wolfe(const ScalarFun& phi, const ScalarFun& dif, const MarkFun& mark);
struct BFGSResult { Vec3 a; int iter; bool converged; };
BFGSResult bfgs_quasi_entropy4(const Vec3& a0, double s, double b, int max_iter=100, double tol=1e-6);
}
