#pragma once
#include "small_linalg.hpp"

namespace be {
struct QE4Result { double value; Vec3 grad; bool positive; };
QE4Result quasi_entropy4(const Vec3& a, double s, double b);
double quasi_entropy2_point(double q1,double q2,double q3,double q4,double q5);
Vec3 q_eigenvalues_from_coeffs(double q1,double q2,double q3,double q4,double q5);
std::array<double,5> quasi_entropy2_grad_point(double q1,double q2,double q3,double q4,double q5);
bool quasi_entropy2_admissible_state(const Vec& qv, int n);
Vec quasi_entropy2_grad(const Vec& q, int n, bool interleaved8);
}
