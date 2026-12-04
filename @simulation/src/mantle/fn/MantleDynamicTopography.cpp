#include "mantle/fn/MantleInternal.hpp"

#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/MantleStokes.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "spectral/fn/SpectralBasis.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::mantle {

void computeDynamicTopographyFromSpectral(const spectral::SpectralBasis& b,
                                          const std::vector<double>& tRe,
                                          const std::vector<double>& tIm,
                                          std::vector<double>& outGrid,
                                          spectral::SpectralWorkspace* ws) {
    // Air-loaded Stokes dynamic topography per spherical-harmonic mode (Hager & Richards 1989 Eq. 11;
    // Forte & Peltier 1987; Kramer, Davies & Wilson 2021 §2.3; Chopelas & Boehler 1992):
    //   h_dyn,lm = (UpperMantleDensity / AsthenosphereDensity) * H_l * LithosphereExpansion * D_layer * T_lm
    // MantleStokesInternal already scales lower-mantle buoyancy by alpha_lower / alpha_upper = 1/3,
    // so the prefactor uses upper-mantle LithosphereExpansion (3.0e-5 K^-1) without double-discounting.
    // Degree l = 0 is zeroed so global dynamic topography has exact zero mean.
    const auto kernels = mantleStokesDynamicTopographyKernels();
    const double baseScale = (UpperMantleDensity / petrology::AsthenosphereDensity)
        * petrology::LithosphereExpansion * mantleStokesBuoyancyLayerDepthM();
    std::vector<double> hRe(size_t(b.modes), 0.0), hIm(size_t(b.modes), 0.0);
    for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
        for (int l = std::max(1, mOrd); l <= b.truncation; ++l) {
            const int k = spectral::spectralMode(b.truncation, l, mOrd);
            const double gain = baseScale * kernels[size_t(l)];
            hRe[size_t(k)] = tRe[size_t(k)] * gain;
            hIm[size_t(k)] = tIm[size_t(k)] * gain;
        }
    }
    spectral::toGrid(b, hRe, hIm, outGrid, ws);
}

void computeMantleDynamicTopography(const MantleState& m, std::vector<double>& outGrid,
                                    spectral::SpectralWorkspace* ws) {
    if (!m.basis || m.temp.empty()) {
        outGrid.clear();
        return;
    }
    const spectral::SpectralBasis& b = m.spectralBasis();
    std::vector<double> tRe, tIm;
    spectral::toSpectral(b, m.temp, tRe, tIm, ws);
    tRe[0] = tIm[0] = 0.0;
    computeDynamicTopographyFromSpectral(b, tRe, tIm, outGrid, ws);
}

void refreshMantleDynamicTopography(MantleState& m, spectral::SpectralWorkspace* ws) {
    computeMantleDynamicTopography(m, m.dynamicTopographyM, ws);
}

double sampleMantleDynamicTopographyM(const MantleState& m, geometry::Vec3 unitDir, const MantleInterpolation& sample) {
    if (!m.basis || m.dynamicTopographyM.size() != m.temp.size() || m.dynamicTopographyM.empty())
        return 0.0;
    const geometry::Vec3 u = normalized(unitDir);
    const spectral::SpectralBasis& b = m.spectralBasis();
    double h = interpolateMantle(sample, m.dynamicTopographyM);
    if (!b.mu.empty() && (u.z > b.mu.front() || u.z < b.mu.back())) {
        const int ring = u.z > 0.0 ? 0 : b.nLat - 1;
        const double cosRing = b.cosLat[size_t(ring)];
        const double cosU = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
        const double poleWeight = cosRing > 0.0 ? std::clamp(1.0 - cosU / cosRing, 0.0, 1.0) : 1.0;
        if (poleWeight > 0.0) {
            double ringSum = 0.0;
            const int base = ring * b.nLon;
            for (int i = 0; i < b.nLon; ++i) ringSum += m.dynamicTopographyM[size_t(base + i)];
            h = std::lerp(h, ringSum / double(b.nLon), poleWeight);
        }
    }
    return h;
}

double sampleMantleDynamicTopographyM(const MantleState& m, geometry::Vec3 unitDir) {
    if (!m.basis || m.dynamicTopographyM.size() != m.temp.size() || m.dynamicTopographyM.empty())
        return 0.0;
    return sampleMantleDynamicTopographyM(m, unitDir, mantleInterpolation(m.spectralBasis(), unitDir));
}

} // namespace derivean::mantle
