#pragma once

#include <fftw3.h>

#include <complex>
#include <vector>

namespace be2 {

class Real2DPeriodicFft {
public:
    Real2DPeriodicFft(int ny, int nx);
    Real2DPeriodicFft(const Real2DPeriodicFft&) = delete;
    Real2DPeriodicFft& operator=(const Real2DPeriodicFft&) = delete;
    Real2DPeriodicFft(Real2DPeriodicFft&& other) noexcept;
    Real2DPeriodicFft& operator=(Real2DPeriodicFft&& other) noexcept;
    ~Real2DPeriodicFft();

    int ny() const { return ny_; }
    int nx() const { return nx_; }
    int complex_cols() const { return nx_ / 2 + 1; }

    std::vector<std::complex<double>> forward(const std::vector<double>& real);
    std::vector<double> inverse(const std::vector<std::complex<double>>& spectrum);

private:
    void destroy();

    int ny_ = 0;
    int nx_ = 0;
    std::vector<double> real_buffer_;
    std::vector<std::complex<double>> complex_buffer_;
    fftw_plan forward_plan_ = nullptr;
    fftw_plan inverse_plan_ = nullptr;
};

}  // namespace be2

