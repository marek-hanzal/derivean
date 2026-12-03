#include "spectral/fn/SpectralBasis.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <mutex>
#include <numbers>
#include <unordered_map>

namespace derivean::spectral {
namespace {

void gaussLegendre(int n, std::vector<double>& mu, std::vector<double>& weight) {
    mu.resize(size_t(n));
    weight.resize(size_t(n));
    const int half = (n + 1) / 2;
    for (int i = 0; i < half; ++i) {
        double x = core::exact::cos(std::numbers::pi * (double(i) + 0.75) / (double(n) + 0.5));
        double dp = 0.0;
        for (int iter = 0; iter < 16; ++iter) {
            double p0 = 1.0, p1 = x;
            for (int k = 2; k <= n; ++k) {
                const double pk = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / double(k);
                p0 = p1;
                p1 = pk;
            }
            dp = double(n) * (x * p1 - p0) / (x * x - 1.0);
            const double dx = p1 / dp;
            x -= dx;
            if (std::abs(dx) <= 1e-15) break;
        }
        const double w = 2.0 / ((1.0 - x * x) * dp * dp);
        mu[size_t(i)] = x;
        mu[size_t(n - 1 - i)] = -x;
        weight[size_t(i)] = w;
        weight[size_t(n - 1 - i)] = w;
    }
}

int nextPowerOf2(int v) {
    int p = 1;
    while (p < v) p <<= 1;
    return p;
}

} // namespace

SpectralBasis makeSpectralBasis(int truncation) {
    assert(truncation >= 4 && truncation <= 128);
    SpectralBasis b;
    b.truncation = truncation;
    // Quadratic dealiasing: nLat >= (3T + 1) / 2, even; nLon power of 2 >= 2 * nLat.
    b.nLat = ((3 * truncation + 4) / 4) * 2;
    b.nLon = nextPowerOf2(std::max(3 * truncation + 1, 2 * b.nLat));
    b.modes = (truncation + 1) * (truncation + 2) / 2;
    const int halfLat = b.nLat / 2;

    gaussLegendre(b.nLat, b.mu, b.weight);
    b.lat.resize(size_t(b.nLat));
    b.cosLat.resize(size_t(b.nLat));
    for (int j = 0; j < b.nLat; ++j) {
        b.lat[size_t(j)] = core::exact::asin(std::clamp(b.mu[size_t(j)], -1.0, 1.0));
        b.cosLat[size_t(j)] = std::sqrt(std::max(0.0, 1.0 - b.mu[size_t(j)] * b.mu[size_t(j)]));
    }
    b.cosLon.resize(size_t(b.nLon));
    b.sinLon.resize(size_t(b.nLon));
    for (int i = 0; i < b.nLon; ++i) {
        const double lon = 2.0 * std::numbers::pi * double(i) / double(b.nLon);
        b.cosLon[size_t(i)] = core::exact::cos(lon);
        b.sinLon[size_t(i)] = core::exact::sin(lon);
    }

    // Precompute exact FFT bit-reversal permutation and stage twiddle tables.
    b.fftBitRev.resize(size_t(b.nLon));
    for (int i = 0, j = 0; i < b.nLon; ++i) {
        b.fftBitRev[size_t(i)] = j;
        int bit = b.nLon >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
    }
    b.fftTwiddleRe.assign(size_t(b.nLon), 1.0);
    b.fftTwiddleIm.assign(size_t(b.nLon), 0.0);
    for (int len = 2; len <= b.nLon; len <<= 1) {
        const int half = len >> 1;
        for (int j = 0; j < half; ++j) {
            const double ang = 2.0 * std::numbers::pi * double(j) / double(len);
            b.fftTwiddleRe[size_t(half + j)] = core::exact::cos(ang);
            b.fftTwiddleIm[size_t(half + j)] = core::exact::sin(ang);
        }
    }

    b.P.assign(size_t(b.modes) * size_t(halfLat), 0.0);
    b.dP.assign(size_t(b.modes) * size_t(halfLat), 0.0);
    b.lapInv.assign(size_t(b.modes), 0.0);
    b.lapSq.assign(size_t(b.modes), 0.0);
    b.modeL.resize(size_t(b.modes));
    b.modeM.resize(size_t(b.modes));

    const double r2 = geometry::PlanetRadius * geometry::PlanetRadius;
    for (int m = 0; m <= truncation; ++m) {
        for (int l = m; l <= truncation; ++l) {
            const int idx = spectralMode(truncation, l, m);
            b.modeL[size_t(idx)] = l;
            b.modeM[size_t(idx)] = m;
            if (l > 0) {
                const double ev = double(l) * double(l + 1);
                b.lapInv[size_t(idx)] = -r2 / ev;
                const double k2 = ev / r2;
                b.lapSq[size_t(idx)] = k2 * k2;
            }
        }
    }

    // Northern-hemisphere orthonormal associated Legendre polynomials P_lm and (1-μ²) dP_lm/dμ.
    const auto eps = [](int l, int m) -> double {
        return l <= m ? 0.0 : std::sqrt(double(l * l - m * m) / double(4 * l * l - 1));
    };
    for (int j = 0; j < halfLat; ++j) {
        const double x = b.mu[size_t(j)], c = b.cosLat[size_t(j)];
        double diag = 1.0;
        for (int m = 0; m <= truncation; ++m) {
            if (m > 0) diag *= std::sqrt(double(2 * m + 1) / double(2 * m)) * c;
            double pPrev = 0.0, pCurr = diag;
            b.P[size_t(spectralMode(truncation, m, m)) * size_t(halfLat) + size_t(j)] = pCurr;
            for (int l = m + 1; l <= truncation + 1; ++l) {
                const double eCurr = eps(l, m);
                const double ePrev = eps(l - 1, m);
                const double pNext = (x * pCurr - ePrev * pPrev) / eCurr;
                const int deg = l - 1;
                b.dP[size_t(spectralMode(truncation, deg, m)) * size_t(halfLat) + size_t(j)] =
                    double(deg + 1) * ePrev * pPrev - double(deg) * eCurr * pNext;
                if (l <= truncation)
                    b.P[size_t(spectralMode(truncation, l, m)) * size_t(halfLat) + size_t(j)] = pNext;
                pPrev = pCurr;
                pCurr = pNext;
            }
        }
    }
    return b;
}

std::shared_ptr<const SpectralBasis> sharedSpectralBasis(int truncation) {
    static std::mutex cacheMutex;
    static std::unordered_map<int, std::shared_ptr<const SpectralBasis>> cache;
    std::lock_guard<std::mutex> lock(cacheMutex);
    auto& slot = cache[truncation];
    if (!slot) slot = std::make_shared<const SpectralBasis>(makeSpectralBasis(truncation));
    return slot;
}

} // namespace derivean::spectral
