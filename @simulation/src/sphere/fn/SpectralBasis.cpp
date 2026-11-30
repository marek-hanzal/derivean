// Cohesive Gauss-Legendre quadrature, orthonormal P_lm and radix-2 FFT transform owner (338 lines).
#include "sphere/fn/SpectralBasis.hpp"
#include "core/fn/Exact.hpp"

#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

// In-place radix-2 Cooley-Tukey FFT on power-of-2 length n (inverse == false: forward e^{-i 2π k j / n}).
void fftRadix2(double* re, double* im, int n, bool inverse) {
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            std::swap(re[i], re[j]);
            std::swap(im[i], im[j]);
        }
    }
    // Precompute exact stage twiddle steps once per power-of-2 stage (up to 2^14 = 16384).
    static const auto twiddles = [] {
        std::array<std::pair<double, double>, 15> t{};
        for (int s = 1; s < 15; ++s) {
            const double ang = 2.0 * std::numbers::pi / double(1 << s);
            t[size_t(s)] = {exact::cos(ang), exact::sin(ang)};
        }
        return t;
    }();
    const double sign = inverse ? 1.0 : -1.0;
    int stage = 1;
    for (int len = 2; len <= n; len <<= 1, ++stage) {
        double wStepRe, wStepIm;
        if (stage < 15) {
            wStepRe = twiddles[size_t(stage)].first;
            wStepIm = sign * twiddles[size_t(stage)].second;
        } else {
            const double ang = sign * 2.0 * std::numbers::pi / double(len);
            wStepRe = exact::cos(ang);
            wStepIm = exact::sin(ang);
        }
        const int half = len >> 1;
        for (int i = 0; i < n; i += len) {
            double wRe = 1.0, wIm = 0.0;
            for (int j = 0; j < half; ++j) {
                const int u = i + j, v = u + half;
                const double tRe = re[v] * wRe - im[v] * wIm;
                const double tIm = re[v] * wIm + im[v] * wRe;
                re[v] = re[u] - tRe;
                im[v] = im[u] - tIm;
                re[u] += tRe;
                im[u] += tIm;
                const double nwRe = wRe * wStepRe - wIm * wStepIm;
                wIm = wRe * wStepIm + wIm * wStepRe;
                wRe = nwRe;
            }
        }
    }
    if (!inverse) {
        const double invN = 1.0 / double(n);
        for (int i = 0; i < n; ++i) re[i] *= invN, im[i] *= invN;
    }
}

void gaussLegendre(int n, std::vector<double>& mu, std::vector<double>& weight) {
    mu.resize(size_t(n));
    weight.resize(size_t(n));
    const int half = (n + 1) / 2;
    for (int i = 0; i < half; ++i) {
        // Descending from north (+1) to south (-1).
        double x = exact::cos(std::numbers::pi * (double(i) + 0.75) / (double(n) + 0.5));
        double dp = 0;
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

    gaussLegendre(b.nLat, b.mu, b.weight);
    b.lat.resize(size_t(b.nLat));
    b.cosLat.resize(size_t(b.nLat));
    for (int j = 0; j < b.nLat; ++j) {
        b.lat[size_t(j)] = exact::asin(std::clamp(b.mu[size_t(j)], -1.0, 1.0));
        b.cosLat[size_t(j)] = std::sqrt(std::max(0.0, 1.0 - b.mu[size_t(j)] * b.mu[size_t(j)]));
    }
    b.cosLon.resize(size_t(b.nLon));
    b.sinLon.resize(size_t(b.nLon));
    for (int i = 0; i < b.nLon; ++i) {
        const double lon = 2.0 * std::numbers::pi * double(i) / double(b.nLon);
        b.cosLon[size_t(i)] = exact::cos(lon);
        b.sinLon[size_t(i)] = exact::sin(lon);
    }

    b.P.assign(size_t(b.modes) * size_t(b.nLat), 0.0);
    b.dP.assign(size_t(b.modes) * size_t(b.nLat), 0.0);
    b.lapInv.assign(size_t(b.modes), 0.0);
    b.lapSq.assign(size_t(b.modes), 0.0);
    b.modeL.resize(size_t(b.modes));
    b.modeM.resize(size_t(b.modes));

    const double r2 = PlanetRadius * PlanetRadius;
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

    // Orthonormal associated Legendre polynomials P_lm with ∫_{-1}^1 P_lm² dμ = 2.
    // Diagonal: P_00 = 1, P_mm = sqrt((2m+1)/(2m)) * cosLat * P_{m-1,m-1}.
    // Column:   P_lm = a_lm * mu * P_{l-1,m} - b_lm * P_{l-2,m}
    // Derivative: (1 - μ²) dP_lm/dμ = l * eps_{l+1,m} * P_{l+1,m} - (l + 1) * eps_{l,m} * P_{l-1,m}
    // where eps_{l,m} = sqrt((l² - m²) / (4 l² - 1)).
    const auto eps = [](int l, int m) -> double {
        return l <= m ? 0.0 : std::sqrt(double(l * l - m * m) / double(4 * l * l - 1));
    };

    for (int j = 0; j < b.nLat; ++j) {
        const double x = b.mu[size_t(j)], c = b.cosLat[size_t(j)];
        double diag = 1.0;
        for (int m = 0; m <= truncation; ++m) {
            if (m > 0) diag *= std::sqrt(double(2 * m + 1) / double(2 * m)) * c;
            double pPrev = 0.0, pCurr = diag;
            b.P[size_t(spectralMode(truncation, m, m)) * size_t(b.nLat) + size_t(j)] = pCurr;
            for (int l = m + 1; l <= truncation + 1; ++l) {
                const double eCurr = eps(l, m);
                const double ePrev = eps(l - 1, m);
                const double pNext = (x * pCurr - ePrev * pPrev) / eCurr;
                // Now we have P_{l-2,m}=pPrev, P_{l-1,m}=pCurr, P_{l,m}=pNext:
                // Compute dP for degree (l - 1): (1-x²) dP_{l-1,m}/dx = (l-1)*eCurr*pNext - l*ePrev*pPrev?
                // Careful: standard identity is (1-x²) dP_n/dx = -n*x*P_n + n*P_{n-1} (unnormalized)
                // For normalized P_lm: (1-x²) dP_lm/dx = -l * eps(l+1,m) * P_{l+1,m} + (l+1) * eps(l,m) * P_{l-1,m}.
                const int deg = l - 1;
                b.dP[size_t(spectralMode(truncation, deg, m)) * size_t(b.nLat) + size_t(j)] =
                    double(deg + 1) * ePrev * pPrev - double(deg) * eCurr * pNext;
                if (l <= truncation) {
                    b.P[size_t(spectralMode(truncation, l, m)) * size_t(b.nLat) + size_t(j)] = pNext;
                }
                pPrev = pCurr;
                pCurr = pNext;
            }
        }
    }
    return b;
}

void toSpectral(const SpectralBasis& b, const std::vector<double>& grid, std::vector<double>& re, std::vector<double>& im) {
    const int nLat = b.nLat, nLon = b.nLon, T = b.truncation;
    assert(int(grid.size()) == nLat * nLon);
    re.assign(size_t(b.modes), 0.0);
    im.assign(size_t(b.modes), 0.0);

    // Row-wise forward FFT: f_m(lat_j) = (1/nLon) Σ_i f(lat_j, lon_i) e^{-i m lon_i}.
    std::vector<double> fourierRe(size_t(nLat) * size_t(T + 1));
    std::vector<double> fourierIm(size_t(nLat) * size_t(T + 1));
    std::vector<double> bufRe(static_cast<size_t>(nLon)), bufIm(static_cast<size_t>(nLon));
    for (int j = 0; j < nLat; ++j) {
        const double* row = grid.data() + size_t(j) * size_t(nLon);
        std::copy_n(row, nLon, bufRe.data());
        std::fill(bufIm.begin(), bufIm.end(), 0.0);
        fftRadix2(bufRe.data(), bufIm.data(), nLon, false);
        const double w = 0.5 * b.weight[size_t(j)];
        for (int m = 0; m <= T; ++m) {
            fourierRe[size_t(m) * size_t(nLat) + size_t(j)] = w * bufRe[size_t(m)];
            fourierIm[size_t(m) * size_t(nLat) + size_t(j)] = w * bufIm[size_t(m)];
        }
    }

    // Gauss-Legendre projection onto P_lm: a_lm = 0.5 * Σ_j w_j P_lm(μ_j) f_m(μ_j).
    for (int m = 0; m <= T; ++m) {
        const double* fRe = fourierRe.data() + size_t(m) * size_t(nLat);
        const double* fIm = fourierIm.data() + size_t(m) * size_t(nLat);
        for (int l = m; l <= T; ++l) {
            const int idx = spectralMode(T, l, m);
            const double* p = b.P.data() + size_t(idx) * size_t(nLat);
            double sRe = 0, sIm = 0;
            for (int j = 0; j < nLat; ++j) {
                const double tRe = p[j] * fRe[j], tIm = p[j] * fIm[j];
                sRe += tRe;
                sIm += tIm;
            }
            re[size_t(idx)] = sRe;
            im[size_t(idx)] = (m == 0) ? 0.0 : sIm;
        }
    }
}

void toGrid(const SpectralBasis& b, const std::vector<double>& re, const std::vector<double>& im, std::vector<double>& grid) {
    const int nLat = b.nLat, nLon = b.nLon, T = b.truncation;
    grid.resize(size_t(nLat) * size_t(nLon));
    std::vector<double> fourierRe(size_t(nLat) * size_t(T + 1), 0.0);
    std::vector<double> fourierIm(size_t(nLat) * size_t(T + 1), 0.0);

    for (int m = 0; m <= T; ++m) {
        double* fRe = fourierRe.data() + size_t(m) * size_t(nLat);
        double* fIm = fourierIm.data() + size_t(m) * size_t(nLat);
        for (int l = m; l <= T; ++l) {
            const int idx = spectralMode(T, l, m);
            const double aRe = re[size_t(idx)], aIm = im[size_t(idx)];
            const double* p = b.P.data() + size_t(idx) * size_t(nLat);
            for (int j = 0; j < nLat; ++j) {
                fRe[j] += aRe * p[j];
                fIm[j] += aIm * p[j];
            }
        }
    }

    std::vector<double> bufRe(static_cast<size_t>(nLon)), bufIm(static_cast<size_t>(nLon));
    for (int j = 0; j < nLat; ++j) {
        std::fill(bufRe.begin(), bufRe.end(), 0.0);
        std::fill(bufIm.begin(), bufIm.end(), 0.0);
        bufRe[0] = fourierRe[size_t(j)];
        for (int m = 1; m <= T; ++m) {
            const double cRe = fourierRe[size_t(m) * size_t(nLat) + size_t(j)];
            const double cIm = fourierIm[size_t(m) * size_t(nLat) + size_t(j)];
            bufRe[size_t(m)] = cRe;
            bufIm[size_t(m)] = cIm;
            // Real-field Hermitian symmetry: f_{-m} = conj(f_m).
            bufRe[size_t(nLon - m)] = cRe;
            bufIm[size_t(nLon - m)] = -cIm;
        }
        fftRadix2(bufRe.data(), bufIm.data(), nLon, true);
        std::copy_n(bufRe.data(), nLon, grid.data() + size_t(j) * size_t(nLon));
    }
}

void windFromStream(const SpectralBasis& b, const std::vector<double>& psiRe, const std::vector<double>& psiIm,
                    std::vector<double>& eastWind, std::vector<double>& northWind) {
    const int nLat = b.nLat, nLon = b.nLon, T = b.truncation;
    eastWind.resize(size_t(nLat) * size_t(nLon));
    northWind.resize(size_t(nLat) * size_t(nLon));

    // u = -(1/R) ∂ψ/∂φ = -(1 / (R cosLat)) * ((1-μ²) ∂ψ/∂μ)
    // v = +(1/(R cosLat)) ∂ψ/∂λ = (1 / (R cosLat)) * (i m ψ_m)
    std::vector<double> uRe(size_t(nLat) * size_t(T + 1), 0.0), uIm(size_t(nLat) * size_t(T + 1), 0.0);
    std::vector<double> vRe(size_t(nLat) * size_t(T + 1), 0.0), vIm(size_t(nLat) * size_t(T + 1), 0.0);

    for (int m = 0; m <= T; ++m) {
        double* fuRe = uRe.data() + size_t(m) * size_t(nLat);
        double* fuIm = uIm.data() + size_t(m) * size_t(nLat);
        double* fvRe = vRe.data() + size_t(m) * size_t(nLat);
        double* fvIm = vIm.data() + size_t(m) * size_t(nLat);
        const double dm = double(m);
        for (int l = m; l <= T; ++l) {
            const int idx = spectralMode(T, l, m);
            const double pRe = psiRe[size_t(idx)], pIm = psiIm[size_t(idx)];
            const double* P = b.P.data() + size_t(idx) * size_t(nLat);
            const double* dP = b.dP.data() + size_t(idx) * size_t(nLat);
            for (int j = 0; j < nLat; ++j) {
                fuRe[j] -= pRe * dP[j];
                fuIm[j] -= pIm * dP[j];
                // i * m * (pRe + i pIm) = (-m * pIm) + i (m * pRe)
                fvRe[j] -= dm * pIm * P[j];
                fvIm[j] += dm * pRe * P[j];
            }
        }
    }

    std::vector<double> bufRe(static_cast<size_t>(nLon)), bufIm(static_cast<size_t>(nLon));
    const auto synth = [&](const std::vector<double>& fRe, const std::vector<double>& fIm, std::vector<double>& out) {
        for (int j = 0; j < nLat; ++j) {
            const double invRCos = 1.0 / (PlanetRadius * b.cosLat[size_t(j)]);
            std::fill(bufRe.begin(), bufRe.end(), 0.0);
            std::fill(bufIm.begin(), bufIm.end(), 0.0);
            bufRe[0] = fRe[size_t(j)] * invRCos;
            for (int m = 1; m <= T; ++m) {
                const double cRe = fRe[size_t(m) * size_t(nLat) + size_t(j)] * invRCos;
                const double cIm = fIm[size_t(m) * size_t(nLat) + size_t(j)] * invRCos;
                bufRe[size_t(m)] = cRe;
                bufIm[size_t(m)] = cIm;
                bufRe[size_t(nLon - m)] = cRe;
                bufIm[size_t(nLon - m)] = -cIm;
            }
            fftRadix2(bufRe.data(), bufIm.data(), nLon, true);
            std::copy_n(bufRe.data(), nLon, out.data() + size_t(j) * size_t(nLon));
        }
    };
    synth(uRe, uIm, eastWind);
    synth(vRe, vIm, northWind);
}

void gradFromScalar(const SpectralBasis& b, const std::vector<double>& phiRe, const std::vector<double>& phiIm,
                    std::vector<double>& eastGrad, std::vector<double>& northGrad) {
    // By Helmholtz duality on S²: grad(φ) = (v_curl(φ), -u_curl(φ)), since
    //   u_curl = -(1/R) ∂φ/∂lat  =>  v_grad = -u_curl = +(1/R) ∂φ/∂lat
    //   v_curl = +(1/(R cos)) ∂φ/∂lon  =>  u_grad = +v_curl
    std::vector<double> tmpU, tmpV;
    windFromStream(b, phiRe, phiIm, tmpU, tmpV);
    eastGrad.swap(tmpV);
    northGrad.resize(tmpU.size());
    for (size_t i = 0; i < tmpU.size(); ++i) northGrad[i] = -tmpU[i];
}

} // namespace derivean::sim
