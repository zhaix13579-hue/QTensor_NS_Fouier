#pragma once
#include "small_linalg.hpp"
#include <memory>
#include <string>

namespace be {
struct DerivResult { Vec f, fx, fy, fxx, fxy, fyy; };

class Derivative2D {
public:
    int n; double Length;
    explicit Derivative2D(int n_, double L): n(n_), Length(L) {}
    virtual ~Derivative2D() = default;
    virtual DerivResult all(const Vec& f) const = 0;
    virtual Vec dx(const Vec& f) const { return all(f).fx; }
    virtual Vec dy(const Vec& f) const { return all(f).fy; }
    virtual Vec dxx(const Vec& f) const { return all(f).fxx; }
    virtual Vec dxy(const Vec& f) const { return all(f).fxy; }
    virtual Vec dyy(const Vec& f) const { return all(f).fyy; }
    virtual Vec poisson_zero_mean(const Vec& rhs) const;
    virtual std::vector<double> nodes() const = 0;
    virtual std::vector<double> weights2d() const = 0;
};

struct PeriodicSpectral2DImpl;

class PeriodicSpectral2D : public Derivative2D {
public:
    PeriodicSpectral2D(int n_, double L);
    ~PeriodicSpectral2D() override;
    DerivResult all(const Vec& f) const override;
    Vec poisson_zero_mean(const Vec& rhs) const override;
    std::vector<double> nodes() const override;
    std::vector<double> weights2d() const override;
    const char* backend_name() const;
private:
    std::vector<double> kx_, ky_;
    std::unique_ptr<PeriodicSpectral2DImpl> impl_;
};
}
