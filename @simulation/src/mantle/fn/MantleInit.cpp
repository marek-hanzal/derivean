#include "mantle/fn/MantleInternal.hpp"

#include "astronomy/constant/DeepTime.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "spectral/fn/SpectralBasis.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::mantle {

// Exact half-space erfc thermal boundary-layer RMS temperature anomaly across the mantle shell
// (Turcotte & Schubert 2014, §4.15 & §6.19–6.21; Herzberg et al. 2007; Dalton et al. 2014):
//   integral_0^inf [erfc(sqrt(pi)/2 * u)]^2 du = 2*(2 - sqrt(2)) / pi,
// giving sigma_T = deltaT_BL * sqrt((2 - sqrt(2)) * delta_TBL / (2 * pi * D_mantle)) (~56.4 K at Earth).
double boundaryLayerRmsKelvin(double potentialKelvin, double surfaceKelvin) {
    const double deltaT = std::max(0.0, potentialKelvin - surfaceKelvin);
    if (!(deltaT > 0.0)) return 0.0;
    const double boundaryM = mantleBoundaryDepth(potentialKelvin, surfaceKelvin, 1.0);
    const double blShare = std::clamp(boundaryM / MantleShellDepthM, 0.0, 1.0);
    constexpr double ErfcVarianceCoeff = (2.0 - std::numbers::sqrt2) / (2.0 * std::numbers::pi);
    return deltaT * std::sqrt(ErfcVarianceCoeff * blShare);
}

void updateDeepTimeState(MantleState& m, double timeYears) {
    const double siderealSec = std::max(14400.0, astronomy::deepTimeAt(timeYears).siderealDay);
    const double solarSec = std::max(14400.0, astronomy::solarDay(siderealSec));
    m.dayHours = solarSec / 3600.0;
    m.omega = 2.0 * std::numbers::pi / siderealSec;
    m.radiogenicHeat = radiogenicHeatAt(timeYears);
}

bool limitMantleAnomalies(const spectral::SpectralBasis& basis, std::span<double> anomaly, double maxAnomalyK) {
    const double boundK = std::max(1.0, maxAnomalyK);
    bool clipped = false;
    for (double& value : anomaly) {
        const double limited = std::clamp(value, -boundK, boundK);
        clipped |= value != limited;
        value = limited;
    }
    if (!clipped) return false;

    double integral = 0.0, area = 0.0;
    for (size_t i = 0; i < anomaly.size(); ++i) {
        const double weight = basis.weight[i / size_t(basis.nLon)];
        integral += weight * anomaly[i];
        area += weight;
    }
    const double mean = integral / area;
    const double scale = boundK / (boundK + std::abs(mean));
    for (double& value : anomaly) value = scale * (value - mean);
    return true;
}

double radiogenicHeatAt(double timeYears) {
    const double beforeGyr = (astronomy::PresentAge - std::max(0.0, timeYears)) * 1.0e-9;
    return 0.382 * core::exact::exp2(beforeGyr / 4.468)
         + 0.017 * core::exact::exp2(beforeGyr / 0.7038)
         + 0.405 * core::exact::exp2(beforeGyr / 14.05)
         + 0.196 * core::exact::exp2(beforeGyr / 1.248);
}

MantleState makeMantle(uint64_t seed, int truncation) {
    MantleState m;
    m.basis = spectral::sharedSpectralBasis(truncation);
    const spectral::SpectralBasis& b = m.spectralBasis();
    const size_t total = size_t(b.nLat) * size_t(b.nLon);
    m.temp.assign(total, 0.0);
    updateDeepTimeState(m, 0.0);

    // Isotropic spherical-shell thermal seed peaked at the Chandrasekhar (1961) critical
    // convective harmonic degree l_c = pi * R_mid / (sqrt(2) * D_mantle) (~3.77) and scaled
    // to the Turcotte & Schubert (2014) erfc boundary-layer RMS (~56.4 K at reference Earth).
    constexpr double ReferenceSurfaceK = 288.0;
    constexpr double MidRadiusM = geometry::PlanetRadius - 0.5 * MantleShellDepthM;
    constexpr double CriticalDegree = std::numbers::pi * MidRadiusM / (std::numbers::sqrt2 * MantleShellDepthM);
    const double targetRmsK = boundaryLayerRmsKelvin(ReferenceMantleKelvin, ReferenceSurfaceK);
    const auto shapeAt = [](int l) {
        const double x = double(l) / CriticalDegree;
        const double s = 1.0 + x * x;
        return x / (s * std::sqrt(s));
    };
    double unitVariance = 0.0;
    for (int l = 1; l <= b.truncation; ++l) {
        const double s = shapeAt(l);
        unitVariance += double(2 * l + 1) * (s * s) / 3.0;
    }
    const double normScale = unitVariance > 0.0 ? targetRmsK / std::sqrt(unitVariance) : 0.0;

    std::vector<double> tRe(size_t(b.modes), 0.0), tIm(size_t(b.modes), 0.0);
    const uint64_t tSeed = core::stream(seed, 0x4d414e54); // "MANT"
    for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
        for (int l = std::max(1, mOrd); l <= b.truncation; ++l) {
            const int k = spectral::spectralMode(b.truncation, l, mOrd);
            const double amp = normScale * shapeAt(l);
            const double modeAmp = mOrd > 0 ? (amp / std::numbers::sqrt2) : amp;
            tRe[size_t(k)] = core::ranged(core::hash(tSeed, uint64_t(k) * 2), -modeAmp, modeAmp);
            tIm[size_t(k)] = mOrd > 0 ? core::ranged(core::hash(tSeed, uint64_t(k) * 2 + 1), -modeAmp, modeAmp) : 0.0;
        }
    }
    spectral::toGrid(b, tRe, tIm, m.temp);
    limitMantleAnomalies(b, m.temp, 0.5 * (ReferenceMantleKelvin - ReferenceSurfaceK));
    zeroMantleFlow(m);
    return m;
}

} // namespace derivean::mantle
