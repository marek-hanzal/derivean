#pragma once

#include "spectral/type/SpectralBasis.hpp"

namespace derivean::spectral::detail {

// In-place radix-2 Cooley-Tukey FFT using precomputed bit-reversal and exact twiddle tables.
void fftRadix2(const SpectralBasis& b, double* __restrict re, double* __restrict im, bool inverse);

} // namespace derivean::spectral::detail
