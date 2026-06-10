#include "be2/fft.hpp"

#include <algorithm>
#include <stdexcept>

namespace be2 {

Real2DPeriodicFft::Real2DPeriodicFft(int ny, int nx) : ny_(ny), nx_(nx) {
    if (ny <= 0 || nx <= 0) {
        throw std::invalid_argument("Real2DPeriodicFft: dimensions must be positive");
    }
    real_buffer_.assign(static_cast<size_t>(ny_) * static_cast<size_t>(nx_), 0.0);
    complex_buffer_.assign(static_cast<size_t>(ny_) * static_cast<size_t>(complex_cols()), {});
    forward_plan_ = fftw_plan_dft_r2c_2d(
        ny_, nx_, real_buffer_.data(),
        reinterpret_cast<fftw_complex*>(complex_buffer_.data()), FFTW_MEASURE);
    inverse_plan_ = fftw_plan_dft_c2r_2d(
        ny_, nx_, reinterpret_cast<fftw_complex*>(complex_buffer_.data()),
        real_buffer_.data(), FFTW_MEASURE);
    if (!forward_plan_ || !inverse_plan_) {
        destroy();
        throw std::runtime_error("Real2DPeriodicFft: fftw plan creation failed");
    }
}

Real2DPeriodicFft::Real2DPeriodicFft(Real2DPeriodicFft&& other) noexcept {
    *this = std::move(other);
}

Real2DPeriodicFft& Real2DPeriodicFft::operator=(Real2DPeriodicFft&& other) noexcept {
    if (this != &other) {
        destroy();
        ny_ = other.ny_;
        nx_ = other.nx_;
        real_buffer_ = std::move(other.real_buffer_);
        complex_buffer_ = std::move(other.complex_buffer_);
        forward_plan_ = other.forward_plan_;
        inverse_plan_ = other.inverse_plan_;
        other.ny_ = 0;
        other.nx_ = 0;
        other.forward_plan_ = nullptr;
        other.inverse_plan_ = nullptr;
    }
    return *this;
}

Real2DPeriodicFft::~Real2DPeriodicFft() {
    destroy();
}

void Real2DPeriodicFft::destroy() {
    if (forward_plan_) {
        fftw_destroy_plan(forward_plan_);
        forward_plan_ = nullptr;
    }
    if (inverse_plan_) {
        fftw_destroy_plan(inverse_plan_);
        inverse_plan_ = nullptr;
    }
}

std::vector<std::complex<double>> Real2DPeriodicFft::forward(const std::vector<double>& real) {
    if (real.size() != real_buffer_.size()) {
        throw std::invalid_argument("Real2DPeriodicFft::forward: input size mismatch");
    }
    std::copy(real.begin(), real.end(), real_buffer_.begin());
    fftw_execute(forward_plan_);
    return complex_buffer_;
}

std::vector<double> Real2DPeriodicFft::inverse(
    const std::vector<std::complex<double>>& spectrum) {
    if (spectrum.size() != complex_buffer_.size()) {
        throw std::invalid_argument("Real2DPeriodicFft::inverse: input size mismatch");
    }
    std::copy(spectrum.begin(), spectrum.end(), complex_buffer_.begin());
    fftw_execute(inverse_plan_);
    const double scale = 1.0 / static_cast<double>(ny_ * nx_);
    std::vector<double> out = real_buffer_;
    for (double& value : out) {
        value *= scale;
    }
    return out;
}

}  // namespace be2

