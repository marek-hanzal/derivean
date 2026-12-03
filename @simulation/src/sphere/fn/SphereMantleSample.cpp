// Stokes velocity refresh/rescaling, cached ECEF sampling and pole interpolation for SphereMantle (298 lines).
#include "mantle/fn/SilicateThermal.hpp"
#include "sphere/fn/SphereMantleInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "sphere/fn/MantleStokes.hpp"
#include "spectral/fn/SpectralBasis.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {

double computeMantleStokesScale(double potentialKelvin, double surfaceKelvin) {
    const double solidFraction = mantle::mantleSolidFraction(potentialKelvin);
    if (!(solidFraction > 0.0) || !std::isfinite(potentialKelvin) || !std::isfinite(surfaceKelvin))
        return 0.0;
    // Physical Stokes buoyancy scaling coupled to thermal boundary-layer thickness
    // δ/δ_ref = (Ra/Ra_ref)^(-1/3) (Turcotte & Schubert 2014; Foley & Bercovici 2014;
    // Mitrovica & Forte 2004: η_upper_ref = 3.5e20 Pa s, η_lower/η_upper = 20).
    constexpr double ReferenceDeltaT = mantle::ReferenceMantleKelvin - 288.0;
    constexpr double ReferenceBoundaryM = 70'000.0;
    constexpr double MaxBlDepthRatio = mantle::MantleShellDepthM / ReferenceBoundaryM;
    const double viscRatio = std::max(1.0e-6, mantle::mantleSolidViscosityRatio(potentialKelvin));
    const double deltaTRatio = std::max(0.05, std::max(0.0, potentialKelvin - surfaceKelvin) / ReferenceDeltaT);
    const double blDepthRatio = std::min(MaxBlDepthRatio, core::exact::cbrt(viscRatio / deltaTRatio));
    return solidFraction
        * (mantle::UpperMantleDensity * physics::Gravity * mantle::SilicateExpansion * geometry::PlanetRadius * geometry::PlanetRadius
           * blDepthRatio / (mantle::UpperMantleRefViscosity * viscRatio))
        * astronomy::JulianYear;
}

void zeroMantleFlow(SphereMantle& m) {
    const spectral::SpectralBasis& b = m.spectralBasis();
    const size_t total = size_t(b.nLat) * size_t(b.nLon);
    m.velEast.assign(total, 0.0);
    m.velNorth.assign(total, 0.0);
    m.divergence.assign(total, 0.0);
    m.rmsSpeed = m.peakSpeed = m.lastStokesScale = 0.0;
}

void scaleMantleVelocity(SphereMantle& m, double factor) {
    for (size_t i = 0; i < m.divergence.size(); ++i) {
        m.velEast[i] *= factor;
        m.velNorth[i] *= factor;
        m.divergence[i] *= factor;
    }
    m.rmsSpeed *= factor;
    m.peakSpeed *= factor;
    m.lastStokesScale *= factor;
}

void solveStokesFromSpectral(SphereMantle& m, const std::vector<double>& tRe,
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

void solveStokesVelocityField(SphereMantle& m, double stokesScale, spectral::SpectralWorkspace* ws) {
    const spectral::SpectralBasis& b = m.spectralBasis();
    if (!(stokesScale > 0.0)) {
        zeroMantleFlow(m);
        return;
    }
    std::vector<double> tRe, tIm;
    spectral::toSpectral(b, m.temp, tRe, tIm, ws);
    solveStokesFromSpectral(m, tRe, tIm, stokesScale, ws);
}

void refreshMantleStokesVelocity(SphereMantle& m, double potentialKelvin, double surfaceKelvin) {
    solveStokesVelocityField(m, computeMantleStokesScale(potentialKelvin, surfaceKelvin));
}

void rescaleMantleStokesVelocity(SphereMantle& m, double potentialKelvin, double surfaceKelvin) {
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

void setMantleConvectionSpeed(SphereMantle& m, double speedMPerYear) {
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

MantleInterpolation mantleInterpolationLatLon(const spectral::SpectralBasis& b, double lat, double lon) {
    const int nLat = b.nLat, nLon = b.nLon;
    double l = std::fmod(lon, 2.0 * std::numbers::pi);
    if (l < 0.0) l += 2.0 * std::numbers::pi;
    const double fi = l / (2.0 * std::numbers::pi) * double(nLon);
    const int i0 = int(std::floor(fi)) % nLon;
    const int i1 = (i0 + 1) % nLon;
    const double wi = fi - std::floor(fi);

    int j0 = 0;
    while (j0 + 1 < nLat && b.lat[size_t(j0 + 1)] > lat) ++j0;
    const int j1 = std::min(j0 + 1, nLat - 1);
    const double dLat = b.lat[size_t(j0)] - b.lat[size_t(j1)];
    const double wj = dLat > 1e-12 ? std::clamp((b.lat[size_t(j0)] - lat) / dLat, 0.0, 1.0) : 0.0;
    return {{j0 * nLon + i0, j0 * nLon + i1, j1 * nLon + i0, j1 * nLon + i1}, wi, wj};
}

geometry::Vec3 nodeVelocityEcef(const spectral::SpectralBasis& b, std::span<const double> eastField,
                      std::span<const double> northField, int idx) {
    const int j = idx / b.nLon;
    const int i = idx - j * b.nLon;
    const double sinLat = b.mu[size_t(j)], cosLat = b.cosLat[size_t(j)];
    const double sinLon = b.sinLon[size_t(i)], cosLon = b.cosLon[size_t(i)];
    const geometry::Vec3 east{-sinLon, cosLon, 0.0};
    const geometry::Vec3 north{-sinLat * cosLon, -sinLat * sinLon, cosLat};
    return east * eastField[size_t(idx)] + north * northField[size_t(idx)];
}

MantleSampleCache prepareMantleSampleCache(const SphereMantle& m) {
    MantleSampleCache cache;
    const spectral::SpectralBasis& b = m.spectralBasis();
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);
    cache.velEcef.resize(total);
    for (int j = 0; j < nLat; ++j) {
        const double sinLat = b.mu[size_t(j)], cosLat = b.cosLat[size_t(j)];
        for (int i = 0; i < nLon; ++i) {
            const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
            const double sinLon = b.sinLon[size_t(i)], cosLon = b.cosLon[size_t(i)];
            const geometry::Vec3 east{-sinLon, cosLon, 0.0};
            const geometry::Vec3 north{-sinLat * cosLon, -sinLat * sinLon, cosLat};
            cache.velEcef[idx] = east * m.velEast[idx] + north * m.velNorth[idx];
        }
    }
    const double invLon = nLon > 0 ? 1.0 / double(nLon) : 0.0;
    const int southBase = (nLat - 1) * nLon;
    for (int i = 0; i < nLon; ++i) {
        cache.northTemp += m.temp[size_t(i)];
        cache.northDiv += m.divergence[size_t(i)];
        cache.northVel = cache.northVel + cache.velEcef[size_t(i)];
        cache.southTemp += m.temp[size_t(southBase + i)];
        cache.southDiv += m.divergence[size_t(southBase + i)];
        cache.southVel = cache.southVel + cache.velEcef[size_t(southBase + i)];
    }
    cache.northTemp *= invLon; cache.northDiv *= invLon; cache.northVel = cache.northVel * invLon;
    cache.southTemp *= invLon; cache.southDiv *= invLon; cache.southVel = cache.southVel * invLon;
    return cache;
}

MantleInterpolation mantleInterpolation(const spectral::SpectralBasis& b, geometry::Vec3 unitDir) {
    const geometry::Vec3 u = normalized(unitDir);
    const double lat = core::exact::asin(std::clamp(u.z, -1.0, 1.0));
    const double lon = core::exact::atan2(u.y, u.x);
    return mantleInterpolationLatLon(b, lat, lon);
}

double interpolateMantle(const MantleInterpolation& sample, std::span<const double> field) {
    const auto [a, b, c, d] = sample.nodes;
    const double x = sample.longitude, y = sample.latitude;
    const double north = field[size_t(a)] * (1.0 - x) + field[size_t(b)] * x;
    const double south = field[size_t(c)] * (1.0 - x) + field[size_t(d)] * x;
    return north * (1.0 - y) + south * y;
}

MantleSample sampleMantleAt(const SphereMantle& m, geometry::Vec3 unitDir, const MantleInterpolation& sample,
                            const MantleSampleCache& cache) {
    const geometry::Vec3 u = normalized(unitDir);
    const spectral::SpectralBasis& b = m.spectralBasis();
    const auto [na, nb, nc, nd] = sample.nodes;
    const double x = sample.longitude, y = sample.latitude;
    geometry::Vec3 vel3 = (cache.velEcef[size_t(na)] * (1.0 - x) + cache.velEcef[size_t(nb)] * x) * (1.0 - y)
              + (cache.velEcef[size_t(nc)] * (1.0 - x) + cache.velEcef[size_t(nd)] * x) * y;
    double temp = interpolateMantle(sample, m.temp);
    double div = interpolateMantle(sample, m.divergence);

    if (!b.mu.empty() && (u.z > b.mu.front() || u.z < b.mu.back())) {
        const bool north = u.z > 0.0;
        const double cosRing = b.cosLat[size_t(north ? 0 : b.nLat - 1)];
        const double cosU = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
        const double poleWeight = cosRing > 0.0 ? std::clamp(1.0 - cosU / cosRing, 0.0, 1.0) : 1.0;
        if (poleWeight > 0.0) {
            temp = std::lerp(temp, north ? cache.northTemp : cache.southTemp, poleWeight);
            div = std::lerp(div, north ? cache.northDiv : cache.southDiv, poleWeight);
            vel3 = vel3 * (1.0 - poleWeight) + (north ? cache.northVel : cache.southVel) * poleWeight;
        }
    }
    return {temp, vel3 - u * dot(vel3, u), div};
}

MantleSample sampleMantleAt(const SphereMantle& m, geometry::Vec3 unitDir, const MantleInterpolation& sample) {
    const geometry::Vec3 u = normalized(unitDir);
    const spectral::SpectralBasis& b = m.spectralBasis();
    const auto [na, nb, nc, nd] = sample.nodes;
    const double x = sample.longitude, y = sample.latitude;
    const geometry::Vec3 va = nodeVelocityEcef(b, m.velEast, m.velNorth, na);
    const geometry::Vec3 vb = nodeVelocityEcef(b, m.velEast, m.velNorth, nb);
    const geometry::Vec3 vc = nodeVelocityEcef(b, m.velEast, m.velNorth, nc);
    const geometry::Vec3 vd = nodeVelocityEcef(b, m.velEast, m.velNorth, nd);
    geometry::Vec3 vel3 = (va * (1.0 - x) + vb * x) * (1.0 - y) + (vc * (1.0 - x) + vd * x) * y;
    double temp = interpolateMantle(sample, m.temp);
    double div = interpolateMantle(sample, m.divergence);

    if (!b.mu.empty() && (u.z > b.mu.front() || u.z < b.mu.back())) {
        const int ring = u.z > 0.0 ? 0 : b.nLat - 1;
        const double cosRing = b.cosLat[size_t(ring)];
        const double cosU = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
        const double poleWeight = cosRing > 0.0 ? std::clamp(1.0 - cosU / cosRing, 0.0, 1.0) : 1.0;
        if (poleWeight > 0.0) {
            double ringTemp = 0.0, ringDiv = 0.0;
            geometry::Vec3 ringVel{};
            const int base = ring * b.nLon;
            for (int i = 0; i < b.nLon; ++i) {
                const int idx = base + i;
                ringTemp += m.temp[size_t(idx)];
                ringDiv += m.divergence[size_t(idx)];
                ringVel = ringVel + nodeVelocityEcef(b, m.velEast, m.velNorth, idx);
            }
            const double invLon = 1.0 / double(b.nLon);
            temp = std::lerp(temp, ringTemp * invLon, poleWeight);
            div = std::lerp(div, ringDiv * invLon, poleWeight);
            vel3 = vel3 * (1.0 - poleWeight) + ringVel * (poleWeight * invLon);
        }
    }
    return {temp, vel3 - u * dot(vel3, u), div};
}

MantleSample sampleMantleAt(const SphereMantle& m, geometry::Vec3 unitDir) {
    return sampleMantleAt(m, unitDir, mantleInterpolation(m.spectralBasis(), unitDir));
}

} // namespace derivean::sim
