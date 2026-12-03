#include "spectral/fn/SpectralFft.hpp"

#include <utility>

namespace derivean::spectral::detail {

void fftRadix2(const SpectralBasis& b, double* __restrict re, double* __restrict im, bool inverse) {
    const int n = b.nLon;
    const int* __restrict bitRev = b.fftBitRev.data();
    for (int i = 0; i < n; ++i) {
        const int j = bitRev[i];
        if (i < j) {
            std::swap(re[i], re[j]);
            std::swap(im[i], im[j]);
        }
    }
    const double* __restrict twRe = b.fftTwiddleRe.data();
    const double* __restrict twIm = b.fftTwiddleIm.data();
    const double sign = inverse ? 1.0 : -1.0;
    for (int len = 2; len <= n; len <<= 1) {
        const int half = len >> 1;
        const double* __restrict wRePtr = twRe + half;
        const double* __restrict wImPtr = twIm + half;
        for (int i = 0; i < n; i += len) {
            for (int j = 0; j < half; ++j) {
                const double wRe = wRePtr[j];
                const double wIm = sign * wImPtr[j];
                const int u = i + j, v = u + half;
                const double tRe = re[v] * wRe - im[v] * wIm;
                const double tIm = re[v] * wIm + im[v] * wRe;
                re[v] = re[u] - tRe;
                im[v] = im[u] - tIm;
                re[u] += tRe;
                im[u] += tIm;
            }
        }
    }
    if (!inverse) {
        const double invN = 1.0 / double(n);
        for (int i = 0; i < n; ++i) {
            re[i] *= invN;
            im[i] *= invN;
        }
    }
}

} // namespace derivean::spectral::detail
