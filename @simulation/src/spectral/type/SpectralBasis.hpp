#pragma once

#include <vector>

namespace derivean::spectral {

// Triangular spectral truncation T on a Gauss-Legendre grid (nLat × nLon, nLon power of 2).
// Mode index for 0 <= m <= l <= T: spectralMode(T, l, m) = m * (T + 1) - m * (m - 1) / 2 + (l - m).
struct SpectralBasis {
    int truncation{};      // T (e.g. 21 or 42)
    int nLat{};            // Gauss-Legendre latitudes (even, >= (3*T + 1) / 2)
    int nLon{};            // longitudes (power of 2, >= 2 * nLat)
    int modes{};           // (T + 1) * (T + 2) / 2

    std::vector<double> mu;           // sin(lat), descending from north (+1) to south (-1)
    std::vector<double> lat;          // rad, asin(mu)
    std::vector<double> cosLat;       // sqrt(1 - mu²)
    std::vector<double> cosLon;       // cos(2π i / nLon) precomputed per longitude column
    std::vector<double> sinLon;       // sin(2π i / nLon) precomputed per longitude column
    std::vector<double> weight;       // Gauss-Legendre weights, Σ weight = 2.0
    // Northern-hemisphere (halfLat = nLat / 2) orthonormal P_lm(mu_j) with ∫_{-1}^1 P_lm² dμ = 2
    // and (1 - mu²) dP_lm/dmu, indexed [mode * halfLat + j]. Southern hemisphere uses exact parity (-1)^(l-m).
    std::vector<double> P;
    std::vector<double> dP;
    std::vector<double> lapInv;       // -R² / (l(l+1)) for l >= 1, 0 for l == 0 (exact Poisson)
    std::vector<double> lapSq;        // (l(l+1) / R²)² for exact analytic hyperdamping
    std::vector<int> modeL, modeM;
    // Precomputed radix-2 FFT permutation and twiddle factors for length nLon.
    std::vector<int> fftBitRev;
    std::vector<double> fftTwiddleRe; // indexed [half + j] for stage half = 1, 2, ..., nLon/2
    std::vector<double> fftTwiddleIm;
};

// Reusable scratch buffers eliminating per-transform heap allocations in mantle and atmosphere steps.
struct SpectralWorkspace {
    std::vector<double> symRe, symIm, antiRe, antiIm;
    std::vector<double> sym2Re, sym2Im, anti2Re, anti2Im;
    std::vector<double> bufRe, bufIm;
    std::vector<double> zetaRe, zetaIm, psiRe, psiIm;
};

// Triangular spectral mode index for 0 <= m <= l <= T.
inline int spectralMode(int T, int l, int m) {
    return m * (T + 1) - (m * (m - 1)) / 2 + (l - m);
}

} // namespace derivean::spectral
