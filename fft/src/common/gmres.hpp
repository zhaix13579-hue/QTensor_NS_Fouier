#pragma once
#include "small_linalg.hpp"
#include <functional>

namespace be {
struct GMRESOptions { int max_iter=200; int restart=0; double tol=1e-6; bool verbose=false; };
struct GMRESResult { Vec x; int iterations=0; bool converged=false; double relres=0; };
using MatVec = std::function<Vec(const Vec&)>;
using Precond = std::function<Vec(const Vec&)>;
GMRESResult gmres(const MatVec& A, const Vec& b, const GMRESOptions& opt, const Precond& M = nullptr);
}
