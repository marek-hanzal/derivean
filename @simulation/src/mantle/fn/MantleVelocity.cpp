#include "mantle/fn/MantleInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/MantleStokes.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "spectral/fn/SpectralBasis.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::mantle {

double computeMantleStokesScale(double potentialKelvin, double surfaceKelvin) {
    const double solidFraction = mantleSolidFraction(potentialKelvin);
    if (!(solidFraction > 0.0) || !std::isfinite(potentialKelvin) || !std::isfinite(surfaceKelvin))
        return 0.0;
    // Physical Stokes buoyancy scaling coupled to thermal boundary-layer thickness
    // δ/δ_ref = (Ra/Ra_ref)^(-1/3) (Turcotte & Schubert 2014; Foley & Bercovici 2014;
    // Mitrovica & Forte 2004: η_upper_ref = 3.5e20 Pa s, η_lower/η_upper = 20).
    constexpr double ReferenceDeltaT = ReferenceMantleKelvin - 288.0;
    constexpr double ReferenceBoundaryM = 70'000.0;
    constexpr double MaxBlDepthRatio = MantleShellDepthM / ReferenceBoundaryM;
    const double viscRatio = std::max(1.0e-6, mantleSolidViscosityRatio(potentialKelvin));
    const double deltaTRatio = std::max(0.05, std::max(0.0, potentialKelvin - surfaceKelvin) / ReferenceDeltaT);
    const double blDepthRatio = std::min(MaxBlDepthRatio, core::exact::cbrt(viscRatio / deltaTRatio));
    return solidFraction
        * (UpperMantleDensity * physics::Gravity * petrology::SilicateExpansion * geometry::PlanetRadius * geometry::PlanetRadius
           * blDepthRatio / (UpperMantleRefViscosity * viscRatio))
        * astronomy::JulianYear;
}

void zeroMantleFlow(MantleState& m) {
    const spectral::SpectralBasis& b = m.spectralBasis();
    const size_t total = size_t(b.nLat) * size_t(b.nLon);
    m.velEast.assign(total, 0.0);
    m.velNorth.assign(total, 0.0);
    m.divergence.assign(total, 0.0);
    m.rmsSpeed = m.peakSpeed = m.lastStokesScale = 0.0;
}

void scaleMantleVelocity(MantleState& m, double factor) {
    for (size_t i = 0; i < m.divergence.size(); ++i) {
        m.velEast[i] *= factor;
        m.velNorth[i] *= factor;
        m.divergence[i] *= factor;
    }
    m.rmsSpeed *= factor;
    m.peakSpeed *= factor;
    m.lastStokesScale *= factor;
}

void solveStokesFromSpectral(MantleState& m, const std::vector<double>& tRe,
                             const std::vector<double>& tIm, double stokesScale,
                             spectral::SpectralWorkspace* ws) {
    const spectral::SpectralBasis& b = m.spectralBasis();
    if (!(stokesScale > 0.0)) {
        zeroMantleFlow(m);
        return;
    }
    double power = 0.0;
    for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
        const double w = mOrd == 0 ? 1.0 : 2.0;
        for (int l = std::max(1, mOrd); l <= b.truncation; ++l) {
            const int k = spectral::spectralMode(b.truncation, l, mOrd);
            power += w * (tRe[size_t(k)] * tRe[size_t(k)] + tIm[size_t(k)] * tIm[size_t(k)]);
        }
    }
    if (std::sqrt(power) <= std::max(1.0e-9, 1.0e-11 * std::abs(tRe[0]))) {
        zeroMantleFlow(m);
        return;
    }

    const auto stokesGain = mantleStokesTangentialGains();
    std::vector<double> phiRe(size_t(b.modes), 0.0), phiIm(size_t(b.modes), 0.0);
    std::vector<double> divRe(size_t(b.modes), 0.0), divIm(size_t(b.modes), 0.0);
    for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
        for (int l = std::max(1, mOrd); l <= b.truncation; ++l) {
            const int k = spectral::spectralMode(b.truncation, l, mOrd);
            const double potentialGain = stokesScale * geometry::PlanetRadius * stokesGain[size_t(l)];
            const double divergenceGain = potentialGain / b.lapInv[size_t(k)];
            phiRe[size_t(k)] = tRe[size_t(k)] * potentialGain;
            phiIm[size_t(k)] = tIm[size_t(k)] * potentialGain;
            divRe[size_t(k)] = tRe[size_t(k)] * divergenceGain;
            divIm[size_t(k)] = tIm[size_t(k)] * divergenceGain;
        }
    }
    spectral::toGrid(b, divRe, divIm, m.divergence, ws);
    spectral::gradFromScalar(b, phiRe, phiIm, m.velEast, m.velNorth, ws);

    double energy = 0.0, peakSquared = 0.0, area = 0.0;
    for (int row = 0; row < b.nLat; ++row) {
        const double weight = b.weight[size_t(row)];
        double rowEnergy = 0.0;
        for (int i = row * b.nLon; i < (row + 1) * b.nLon; ++i) {
            const double east = m.velEast[size_t(i)], north = m.velNorth[size_t(i)];
            const double squared = east * east + north * north;
            rowEnergy += squared;
            peakSquared = std::max(peakSquared, squared);
        }
        energy += weight * rowEnergy;
        area += weight * b.nLon;
    }
    m.rmsSpeed = area > 0.0 ? std::sqrt(energy / area) : 0.0;
    m.peakSpeed = std::sqrt(peakSquared);
    m.lastStokesScale = stokesScale;
}

void solveStokesVelocityField(MantleState& m, double stokesScale, spectral::SpectralWorkspace* ws) {
    const spectral::SpectralBasis& b = m.spectralBasis();
    if (!(stokesScale > 0.0)) {
        zeroMantleFlow(m);
        return;
    }
    std::vector<double> tRe, tIm;
    spectral::toSpectral(b, m.temp, tRe, tIm, ws);
    solveStokesFromSpectral(m, tRe, tIm, stokesScale, ws);
}

void refreshMantleStokesVelocity(MantleState& m, double potentialKelvin, double surfaceKelvin) {
    solveStokesVelocityField(m, computeMantleStokesScale(potentialKelvin, surfaceKelvin));
}

void rescaleMantleStokesVelocity(MantleState& m, double potentialKelvin, double surfaceKelvin) {
    const double newScale = computeMantleStokesScale(potentialKelvin, surfaceKelvin);
    if (!(newScale > 0.0)) {
        zeroMantleFlow(m);
        return;
    }
    if (m.lastStokesScale > 0.0 && m.divergence.size() == m.temp.size()) {
        scaleMantleVelocity(m, newScale / m.lastStokesScale);
        return;
    }
    solveStokesVelocityField(m, newScale);
}

void setMantleConvectionSpeed(MantleState& m, double speedMPerYear) {
    if (!(speedMPerYear > 0.0)) {
        zeroMantleFlow(m);
        return;
    }
    if (m.rmsSpeed == speedMPerYear) return;
    if (!(m.rmsSpeed > 0.0)) {
        solveStokesVelocityField(m, 1.0);
        if (!(m.rmsSpeed > 0.0)) return;
    }
    scaleMantleVelocity(m, speedMPerYear / m.rmsSpeed);
    m.rmsSpeed = speedMPerYear;
}

} // namespace derivean::mantle
