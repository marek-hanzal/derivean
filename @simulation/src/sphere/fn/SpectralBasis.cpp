// Cohesive Gauss-Legendre quadrature, N-S parity P_lm, paired real radix-2 FFT, curl and Helmholtz owner (524 lines).
#include "sphere/fn/SpectralBasis.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <mutex>
#include <numbers>
#include <unordered_map>

namespace derivean::sim {
namespace {

// In-place radix-2 Cooley-Tukey FFT using precomputed bit-reversal and exact twiddle tables.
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
        for (int i = 0; i < n; ++i) { re[i] *= invN; im[i] *= invN; }
    }
}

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

void toSpectral(const SpectralBasis& b, const std::vector<double>& grid,
                std::vector<double>& re, std::vector<double>& im, SpectralWorkspace* externalWs) {
    const int nLat = b.nLat, nLon = b.nLon, T = b.truncation, halfLat = nLat / 2;
    assert(int(grid.size()) == nLat * nLon);
    re.assign(size_t(b.modes), 0.0);
    im.assign(size_t(b.modes), 0.0);

    SpectralWorkspace localWs;
    SpectralWorkspace& ws = externalWs ? *externalWs : localWs;
    const size_t halfGrid = size_t(T + 1) * size_t(halfLat);
    ws.symRe.resize(halfGrid);
    ws.symIm.resize(halfGrid);
    ws.antiRe.resize(halfGrid);
    ws.antiIm.resize(halfGrid);
    ws.bufRe.resize(size_t(nLon));
    ws.bufIm.resize(size_t(nLon));

    // Pair north row j and south row (nLat-1-j) into one complex FFT (2x fewer FFTs).
    for (int j = 0; j < halfLat; ++j) {
        const double* rowN = grid.data() + size_t(j) * size_t(nLon);
        const double* rowS = grid.data() + size_t(nLat - 1 - j) * size_t(nLon);
        std::copy_n(rowN, nLon, ws.bufRe.data());
        std::copy_n(rowS, nLon, ws.bufIm.data());
        fftRadix2(b, ws.bufRe.data(), ws.bufIm.data(), false);
        const double w = 0.5 * b.weight[size_t(j)];
        ws.symRe[size_t(j)] = w * (ws.bufRe[0] + ws.bufIm[0]);
        ws.symIm[size_t(j)] = 0.0;
        ws.antiRe[size_t(j)] = w * (ws.bufRe[0] - ws.bufIm[0]);
        ws.antiIm[size_t(j)] = 0.0;
        for (int m = 1; m <= T; ++m) {
            const double zrP = ws.bufRe[size_t(m)], ziP = ws.bufIm[size_t(m)];
            const double zrM = ws.bufRe[size_t(nLon - m)], ziM = ws.bufIm[size_t(nLon - m)];
            const double nRe = 0.5 * (zrP + zrM), nIm = 0.5 * (ziP - ziM);
            const double sRe = 0.5 * (ziP + ziM), sIm = 0.5 * (zrM - zrP);
            const size_t off = size_t(m) * size_t(halfLat) + size_t(j);
            ws.symRe[off] = w * (nRe + sRe);
            ws.symIm[off] = w * (nIm + sIm);
            ws.antiRe[off] = w * (nRe - sRe);
            ws.antiIm[off] = w * (nIm - sIm);
        }
    }

    // N-S parity Legendre projection over halfLat rows, paired by parity (l, l+2) to halve
    // sym/anti memory loads while keeping bit-identical per-mode accumulation order.
    for (int m = 0; m <= T; ++m) {
        const double* __restrict sRe = ws.symRe.data() + size_t(m) * size_t(halfLat);
        const double* __restrict sIm = ws.symIm.data() + size_t(m) * size_t(halfLat);
        const double* __restrict aRe = ws.antiRe.data() + size_t(m) * size_t(halfLat);
        const double* __restrict aIm = ws.antiIm.data() + size_t(m) * size_t(halfLat);
        const auto projectParity = [&](int startL, const double* __restrict fRe, const double* __restrict fIm) {
            int l = startL;
            for (; l + 2 <= T; l += 4) {
                const int idx0 = spectralMode(T, l, m);
                const int idx1 = spectralMode(T, l + 2, m);
                const double* __restrict p0 = b.P.data() + size_t(idx0) * size_t(halfLat);
                const double* __restrict p1 = b.P.data() + size_t(idx1) * size_t(halfLat);
                double r0 = 0.0, i0 = 0.0, r1 = 0.0, i1 = 0.0;
                // Explicit std::fma keeps identical single-rounding FMA across ARM64 and x86-64
                // (prevents ARM64 auto-vectorization from splitting reduction products into fmul+fadd).
                for (int j = 0; j < halfLat; ++j) {
                    const double fr = fRe[j], fi = fIm[j];
                    const double q0 = p0[j], q1 = p1[j];
                    r0 = std::fma(q0, fr, r0);
                    i0 = std::fma(q0, fi, i0);
                    r1 = std::fma(q1, fr, r1);
                    i1 = std::fma(q1, fi, i1);
                }
                re[size_t(idx0)] = r0;
                im[size_t(idx0)] = (m == 0) ? 0.0 : i0;
                re[size_t(idx1)] = r1;
                im[size_t(idx1)] = (m == 0) ? 0.0 : i1;
            }
            for (; l <= T; l += 2) {
                const int idx = spectralMode(T, l, m);
                const double* __restrict p = b.P.data() + size_t(idx) * size_t(halfLat);
                double accRe = 0.0, accIm = 0.0;
                for (int j = 0; j < halfLat; ++j) {
                    const double q = p[j];
                    accRe = std::fma(q, fRe[j], accRe);
                    accIm = std::fma(q, fIm[j], accIm);
                }
                re[size_t(idx)] = accRe;
                im[size_t(idx)] = (m == 0) ? 0.0 : accIm;
            }
        };
        projectParity(m, sRe, sIm);
        projectParity(m + 1, aRe, aIm);
    }
}

void toGrid(const SpectralBasis& b, const std::vector<double>& re, const std::vector<double>& im,
            std::vector<double>& grid, SpectralWorkspace* externalWs) {
    const int nLat = b.nLat, nLon = b.nLon, T = b.truncation, halfLat = nLat / 2;
    grid.resize(size_t(nLat) * size_t(nLon));
    SpectralWorkspace localWs;
    SpectralWorkspace& ws = externalWs ? *externalWs : localWs;
    const size_t halfGrid = size_t(T + 1) * size_t(halfLat);
    ws.symRe.assign(halfGrid, 0.0);
    ws.symIm.assign(halfGrid, 0.0);
    ws.antiRe.assign(halfGrid, 0.0);
    ws.antiIm.assign(halfGrid, 0.0);

    for (int m = 0; m <= T; ++m) {
        double* __restrict sRe = ws.symRe.data() + size_t(m) * size_t(halfLat);
        double* __restrict sIm = ws.symIm.data() + size_t(m) * size_t(halfLat);
        double* __restrict aRe = ws.antiRe.data() + size_t(m) * size_t(halfLat);
        double* __restrict aIm = ws.antiIm.data() + size_t(m) * size_t(halfLat);
        const auto synthParity = [&](int startL, double* __restrict fRe, double* __restrict fIm) {
            int l = startL;
            for (; l + 2 <= T; l += 4) {
                const int idx0 = spectralMode(T, l, m);
                const int idx1 = spectralMode(T, l + 2, m);
                const double cRe0 = re[size_t(idx0)], cIm0 = im[size_t(idx0)];
                const double cRe1 = re[size_t(idx1)], cIm1 = im[size_t(idx1)];
                const double* __restrict p0 = b.P.data() + size_t(idx0) * size_t(halfLat);
                const double* __restrict p1 = b.P.data() + size_t(idx1) * size_t(halfLat);
                for (int j = 0; j < halfLat; ++j) {
                    const double q0 = p0[j], q1 = p1[j];
                    fRe[j] = std::fma(cRe1, q1, std::fma(cRe0, q0, fRe[j]));
                    fIm[j] = std::fma(cIm1, q1, std::fma(cIm0, q0, fIm[j]));
                }
            }
            for (; l <= T; l += 2) {
                const int idx = spectralMode(T, l, m);
                const double cRe = re[size_t(idx)], cIm = im[size_t(idx)];
                const double* __restrict p = b.P.data() + size_t(idx) * size_t(halfLat);
                for (int j = 0; j < halfLat; ++j) {
                    const double q = p[j];
                    fRe[j] = std::fma(cRe, q, fRe[j]);
                    fIm[j] = std::fma(cIm, q, fIm[j]);
                }
            }
        };
        synthParity(m, sRe, sIm);
        synthParity(m + 1, aRe, aIm);
    }

    ws.bufRe.resize(size_t(nLon));
    ws.bufIm.resize(size_t(nLon));
    for (int j = 0; j < halfLat; ++j) {
        std::fill(ws.bufRe.begin(), ws.bufRe.end(), 0.0);
        std::fill(ws.bufIm.begin(), ws.bufIm.end(), 0.0);
        ws.bufRe[0] = ws.symRe[size_t(j)] + ws.antiRe[size_t(j)];
        ws.bufIm[0] = ws.symRe[size_t(j)] - ws.antiRe[size_t(j)];
        for (int m = 1; m <= T; ++m) {
            const size_t off = size_t(m) * size_t(halfLat) + size_t(j);
            const double nRe = ws.symRe[off] + ws.antiRe[off], nIm = ws.symIm[off] + ws.antiIm[off];
            const double sRe = ws.symRe[off] - ws.antiRe[off], sIm = ws.symIm[off] - ws.antiIm[off];
            ws.bufRe[size_t(m)] = nRe - sIm;
            ws.bufIm[size_t(m)] = nIm + sRe;
            ws.bufRe[size_t(nLon - m)] = nRe + sIm;
            ws.bufIm[size_t(nLon - m)] = -nIm + sRe;
        }
        fftRadix2(b, ws.bufRe.data(), ws.bufIm.data(), true);
        std::copy_n(ws.bufRe.data(), nLon, grid.data() + size_t(j) * size_t(nLon));
        std::copy_n(ws.bufIm.data(), nLon, grid.data() + size_t(nLat - 1 - j) * size_t(nLon));
    }
}

void windFromStream(const SpectralBasis& b, const std::vector<double>& psiRe, const std::vector<double>& psiIm,
                    std::vector<double>& eastWind, std::vector<double>& northWind, SpectralWorkspace* externalWs) {
    const int nLat = b.nLat, nLon = b.nLon, T = b.truncation, halfLat = nLat / 2;
    eastWind.resize(size_t(nLat) * size_t(nLon));
    northWind.resize(size_t(nLat) * size_t(nLon));

    SpectralWorkspace localWs;
    SpectralWorkspace& ws = externalWs ? *externalWs : localWs;
    const size_t halfGrid = size_t(T + 1) * size_t(halfLat);
    ws.symRe.assign(halfGrid, 0.0);  ws.symIm.assign(halfGrid, 0.0);  // uSym (dP even: l-m odd)
    ws.antiRe.assign(halfGrid, 0.0); ws.antiIm.assign(halfGrid, 0.0); // uAnti (dP odd: l-m even)
    ws.sym2Re.assign(halfGrid, 0.0); ws.sym2Im.assign(halfGrid, 0.0); // vSym (P even: l-m even)
    ws.anti2Re.assign(halfGrid, 0.0); ws.anti2Im.assign(halfGrid, 0.0); // vAnti (P odd: l-m odd)

    for (int m = 0; m <= T; ++m) {
        const size_t base = size_t(m) * size_t(halfLat);
        double* __restrict uSRe = ws.symRe.data() + base;   double* __restrict uSIm = ws.symIm.data() + base;
        double* __restrict uARe = ws.antiRe.data() + base;  double* __restrict uAIm = ws.antiIm.data() + base;
        double* __restrict vSRe = ws.sym2Re.data() + base;  double* __restrict vSIm = ws.sym2Im.data() + base;
        double* __restrict vARe = ws.anti2Re.data() + base; double* __restrict vAIm = ws.anti2Im.data() + base;
        const double dm = double(m);
        for (int l = m; l <= T; ++l) {
            const int idx = spectralMode(T, l, m);
            const double pRe = psiRe[size_t(idx)], pIm = psiIm[size_t(idx)];
            const double dmPIm = dm * pIm, dmPRe = dm * pRe;
            const double* __restrict P = b.P.data() + size_t(idx) * size_t(halfLat);
            const double* __restrict dP = b.dP.data() + size_t(idx) * size_t(halfLat);
            const bool oddP = ((l - m) & 1) != 0;
            double* __restrict fuRe = oddP ? uSRe : uARe;
            double* __restrict fuIm = oddP ? uSIm : uAIm;
            double* __restrict fvRe = oddP ? vARe : vSRe;
            double* __restrict fvIm = oddP ? vAIm : vSIm;
            for (int j = 0; j < halfLat; ++j) {
                const double pv = P[j], dpv = dP[j];
                fuRe[j] = std::fma(-pRe, dpv, fuRe[j]);
                fuIm[j] = std::fma(-pIm, dpv, fuIm[j]);
                fvRe[j] = std::fma(-dmPIm, pv, fvRe[j]);
                fvIm[j] = std::fma(dmPRe, pv, fvIm[j]);
            }
        }
    }

    ws.bufRe.resize(size_t(nLon));
    ws.bufIm.resize(size_t(nLon));
    const auto synthPair = [&](int latIdx, double invRCos, double signAnti, int j) {
        std::fill(ws.bufRe.begin(), ws.bufRe.end(), 0.0);
        std::fill(ws.bufIm.begin(), ws.bufIm.end(), 0.0);
        ws.bufRe[0] = (ws.symRe[size_t(j)] + signAnti * ws.antiRe[size_t(j)]) * invRCos;
        ws.bufIm[0] = (ws.sym2Re[size_t(j)] + signAnti * ws.anti2Re[size_t(j)]) * invRCos;
        for (int m = 1; m <= T; ++m) {
            const size_t off = size_t(m) * size_t(halfLat) + size_t(j);
            const double uRe = (ws.symRe[off] + signAnti * ws.antiRe[off]) * invRCos;
            const double uIm = (ws.symIm[off] + signAnti * ws.antiIm[off]) * invRCos;
            const double vRe = (ws.sym2Re[off] + signAnti * ws.anti2Re[off]) * invRCos;
            const double vIm = (ws.sym2Im[off] + signAnti * ws.anti2Im[off]) * invRCos;
            ws.bufRe[size_t(m)] = uRe - vIm;
            ws.bufIm[size_t(m)] = uIm + vRe;
            ws.bufRe[size_t(nLon - m)] = uRe + vIm;
            ws.bufIm[size_t(nLon - m)] = -uIm + vRe;
        }
        fftRadix2(b, ws.bufRe.data(), ws.bufIm.data(), true);
        std::copy_n(ws.bufRe.data(), nLon, eastWind.data() + size_t(latIdx) * size_t(nLon));
        std::copy_n(ws.bufIm.data(), nLon, northWind.data() + size_t(latIdx) * size_t(nLon));
    };
    for (int j = 0; j < halfLat; ++j) {
        const double invRCos = 1.0 / (geometry::PlanetRadius * b.cosLat[size_t(j)]);
        synthPair(j, invRCos, 1.0, j);
        synthPair(nLat - 1 - j, invRCos, -1.0, j);
    }
}

void gradFromScalar(const SpectralBasis& b, const std::vector<double>& phiRe, const std::vector<double>& phiIm,
                    std::vector<double>& eastGrad, std::vector<double>& northGrad, SpectralWorkspace* ws) {
    // Helmholtz duality on S²: grad(φ) = (v_curl(φ), -u_curl(φ)) with zero extra allocations.
    windFromStream(b, phiRe, phiIm, northGrad, eastGrad, ws);
    for (double& v : northGrad) v = -v;
}

void curlToSpectral(const SpectralBasis& b, std::span<const double> east, std::span<const double> north,
                    std::vector<double>& zetaRe, std::vector<double>& zetaIm, SpectralWorkspace* externalWs) {
    const int nLat = b.nLat, nLon = b.nLon, T = b.truncation, halfLat = nLat / 2;
    assert(int(east.size()) == nLat * nLon && int(north.size()) == nLat * nLon);
    zetaRe.assign(size_t(b.modes), 0.0);
    zetaIm.assign(size_t(b.modes), 0.0);

    SpectralWorkspace localWs;
    SpectralWorkspace& ws = externalWs ? *externalWs : localWs;
    const size_t halfGrid = size_t(T + 1) * size_t(halfLat);
    ws.symRe.resize(halfGrid);   ws.symIm.resize(halfGrid);   // uSym
    ws.antiRe.resize(halfGrid);  ws.antiIm.resize(halfGrid);  // uAnti
    ws.sym2Re.resize(halfGrid);  ws.sym2Im.resize(halfGrid);  // vSym
    ws.anti2Re.resize(halfGrid); ws.anti2Im.resize(halfGrid); // vAnti
    ws.bufRe.resize(size_t(nLon));
    ws.bufIm.resize(size_t(nLon));

    auto fftRowPair = [&](int latIdx, double* uReOut, double* uImOut, double* vReOut, double* vImOut) {
        std::copy_n(east.data() + size_t(latIdx) * size_t(nLon), nLon, ws.bufRe.data());
        std::copy_n(north.data() + size_t(latIdx) * size_t(nLon), nLon, ws.bufIm.data());
        fftRadix2(b, ws.bufRe.data(), ws.bufIm.data(), false);
        const double s = 0.5 * b.weight[size_t(latIdx)] / (geometry::PlanetRadius * b.cosLat[size_t(latIdx)]);
        uReOut[0] = s * ws.bufRe[0]; uImOut[0] = 0.0;
        vReOut[0] = s * ws.bufIm[0]; vImOut[0] = 0.0;
        for (int m = 1; m <= T; ++m) {
            const double zrP = ws.bufRe[size_t(m)], ziP = ws.bufIm[size_t(m)];
            const double zrM = ws.bufRe[size_t(nLon - m)], ziM = ws.bufIm[size_t(nLon - m)];
            uReOut[m] = s * 0.5 * (zrP + zrM); uImOut[m] = s * 0.5 * (ziP - ziM);
            vReOut[m] = s * 0.5 * (ziP + ziM); vImOut[m] = s * 0.5 * (zrM - zrP);
        }
    };

    std::array<double, 129> uNRe, uNIm, vNRe, vNIm, uSRe, uSIm, vSRe, vSIm;
    for (int j = 0; j < halfLat; ++j) {
        fftRowPair(j, uNRe.data(), uNIm.data(), vNRe.data(), vNIm.data());
        fftRowPair(nLat - 1 - j, uSRe.data(), uSIm.data(), vSRe.data(), vSIm.data());
        for (int m = 0; m <= T; ++m) {
            const size_t off = size_t(m) * size_t(halfLat) + size_t(j);
            ws.symRe[off] = uNRe[size_t(m)] + uSRe[size_t(m)];
            ws.symIm[off] = uNIm[size_t(m)] + uSIm[size_t(m)];
            ws.antiRe[off] = uNRe[size_t(m)] - uSRe[size_t(m)];
            ws.antiIm[off] = uNIm[size_t(m)] - uSIm[size_t(m)];
            ws.sym2Re[off] = vNRe[size_t(m)] + vSRe[size_t(m)];
            ws.sym2Im[off] = vNIm[size_t(m)] + vSIm[size_t(m)];
            ws.anti2Re[off] = vNRe[size_t(m)] - vSRe[size_t(m)];
            ws.anti2Im[off] = vNIm[size_t(m)] - vSIm[size_t(m)];
        }
    }

    for (int m = 0; m <= T; ++m) {
        const double dm = double(m);
        const size_t base = size_t(m) * size_t(halfLat);
        const double* __restrict uSReP = ws.symRe.data() + base;   const double* __restrict uSImP = ws.symIm.data() + base;
        const double* __restrict uAReP = ws.antiRe.data() + base;  const double* __restrict uAImP = ws.antiIm.data() + base;
        const double* __restrict vSReP = ws.sym2Re.data() + base;  const double* __restrict vSImP = ws.sym2Im.data() + base;
        const double* __restrict vAReP = ws.anti2Re.data() + base; const double* __restrict vAImP = ws.anti2Im.data() + base;
        for (int l = m; l <= T; ++l) {
            const int idx = spectralMode(T, l, m);
            const double* __restrict P = b.P.data() + size_t(idx) * size_t(halfLat);
            const double* __restrict dP = b.dP.data() + size_t(idx) * size_t(halfLat);
            const bool oddP = ((l - m) & 1) != 0;
            const double* __restrict ur = oddP ? uSReP : uAReP;
            const double* __restrict ui = oddP ? uSImP : uAImP;
            const double* __restrict vr = oddP ? vAReP : vSReP;
            const double* __restrict vi = oddP ? vAImP : vSImP;
            double sRe = 0.0, sIm = 0.0;
            // Explicit std::fma keeps identical single-rounding contraction across ARM64 and x86-64.
            for (int j = 0; j < halfLat; ++j) {
                const double pv = dm * P[j], dpv = dP[j];
                sRe = std::fma(-pv, vi[j], std::fma(dpv, ur[j], sRe));
                sIm = std::fma(pv, vr[j], std::fma(dpv, ui[j], sIm));
            }
            zetaRe[size_t(idx)] = sRe;
            zetaIm[size_t(idx)] = (m == 0) ? 0.0 : sIm;
        }
    }
}

void helmholtzToroidal(const SpectralBasis& b, std::span<const double> east, std::span<const double> north,
                       std::vector<double>& toroidalEast, std::vector<double>& toroidalNorth,
                       SpectralWorkspace* externalWs) {
    SpectralWorkspace localWs;
    SpectralWorkspace& ws = externalWs ? *externalWs : localWs;
    curlToSpectral(b, east, north, ws.zetaRe, ws.zetaIm, &ws);
    ws.psiRe.assign(size_t(b.modes), 0.0);
    ws.psiIm.assign(size_t(b.modes), 0.0);
    for (int k = 1; k < b.modes; ++k) {
        ws.psiRe[size_t(k)] = ws.zetaRe[size_t(k)] * b.lapInv[size_t(k)];
        ws.psiIm[size_t(k)] = ws.zetaIm[size_t(k)] * b.lapInv[size_t(k)];
    }
    windFromStream(b, ws.psiRe, ws.psiIm, toroidalEast, toroidalNorth, &ws);
}

} // namespace derivean::sim
