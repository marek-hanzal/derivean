#include "spectral/fn/SpectralBasis.hpp"
#include "spectral/fn/SpectralFft.hpp"

#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>

namespace derivean::spectral {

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
        detail::fftRadix2(b, ws.bufRe.data(), ws.bufIm.data(), true);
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
        detail::fftRadix2(b, ws.bufRe.data(), ws.bufIm.data(), false);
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

} // namespace derivean::spectral
