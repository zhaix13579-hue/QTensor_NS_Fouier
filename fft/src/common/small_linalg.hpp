#pragma once
#include <array>
#include <vector>
#include <cmath>
#include <stdexcept>
#include <algorithm>
#include <numeric>
#include <limits>
#include <iostream>

namespace be {
using Vec = std::vector<double>;
using Vec3 = std::array<double,3>;
using Mat3 = std::array<double,9>;   // row-major
using Mat5 = std::array<double,25>;  // row-major
using Mat33 = std::array<std::array<double,3>,3>;

inline double& M3(Mat3& A, int i, int j){ return A[3*i+j]; }
inline double  M3(const Mat3& A, int i, int j){ return A[3*i+j]; }
inline double& M5(Mat5& A, int i, int j){ return A[5*i+j]; }
inline double  M5(const Mat5& A, int i, int j){ return A[5*i+j]; }

Mat3 zero3();
Mat3 eye3();
Mat5 zero5();
Mat5 eye5();
Mat5 add5(const Mat5& A, const Mat5& B, double a=1.0, double b=1.0);
Mat5 scale5(const Mat5& A, double s);
Mat5 mul5(const Mat5& A, const Mat5& B);
Mat5 transpose5(const Mat5& A);
Mat5 inv5(const Mat5& A);
Vec3 mat3_vec(const Mat3& A, const Vec3& x);
Mat3 mat3_from_q(double q1,double q2,double q3,double q4,double q5);
double det3(const Mat3& A);
Mat3 inv3(const Mat3& A);

struct Eig3 { Vec3 values; Mat3 vectors; }; // columns are eigenvectors, values sorted descending
Eig3 symmetric_eigen3(const Mat3& A);

inline double dot(const Vec& a, const Vec& b){
    double s=0.0; for(size_t i=0;i<a.size();++i) s += a[i]*b[i]; return s;
}
inline double norm2(const Vec& a){ return std::sqrt(dot(a,a)); }
inline void axpy(Vec& y, double a, const Vec& x){ for(size_t i=0;i<y.size();++i) y[i]+=a*x[i]; }
inline Vec add(const Vec& a, const Vec& b, double sa=1.0, double sb=1.0){
    Vec y(a.size()); for(size_t i=0;i<a.size();++i) y[i]=sa*a[i]+sb*b[i]; return y;
}
inline Vec scale(const Vec& a, double s){ Vec y(a.size()); for(size_t i=0;i<a.size();++i) y[i]=s*a[i]; return y; }

std::array<double,4> solve4x4(std::array<double,16> A, std::array<double,4> b);

} // namespace be
