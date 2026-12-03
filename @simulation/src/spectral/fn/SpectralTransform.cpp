#include "spectral/fn/SpectralBasis.hpp"
#include "spectral/fn/SpectralFft.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>

namespace derivean::spectral {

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
        detail::fftRadix2(b, ws.bufRe.data(), ws.bufIm.data(), false);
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
                // Explicit std::fma keeps identical single-rounding FMA across ARM64 and x86-64.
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
        detail::fftRadix2(b, ws.bufRe.data(), ws.bufIm.data(), true);
        std::copy_n(ws.bufRe.data(), nLon, grid.data() + size_t(j) * size_t(nLon));
        std::copy_n(ws.bufIm.data(), nLon, grid.data() + size_t(nLat - 1 - j) * size_t(nLon));
    }
}

} // namespace derivean::spectral
