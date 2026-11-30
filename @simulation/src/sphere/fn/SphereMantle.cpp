// Mantle heat exchange, anomaly transport and spectral velocity share one
// step and one field on the mantle grid (320 lines).
#include "sphere/fn/SphereMantle.hpp"
#include "core/fn/Exact.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Hash.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Mantle.hpp"
#include "sphere/fn/MantleStokes.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SpectralBasis.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace derivean::sim {
namespace {

constexpr double MaxMantleAnomaly = 320.0;                           // K

MantleInterpolation mantleInterpolation(const SpectralBasis& b, double lat, double lon) {
    const int nLat = b.nLat, nLon = b.nLon;
    double l = std::fmod(lon, 2.0 * std::numbers::pi);
    if (l < 0) l += 2.0 * std::numbers::pi;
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

void departureOnSphereTrig(double sinL, double cosL, double sinP, double cosP,
                           double uEast, double vNorth, double dtYears, double& dLat, double& dLon) {
    const Vec3 pos{cosL * cosP, cosL * sinP, sinL};
    const Vec3 east{-sinP, cosP, 0.0};
    const Vec3 north{-sinL * cosP, -sinL * sinP, cosL};
    const Vec3 dep = normalized(pos - (east * uEast + north * vNorth) * (dtYears / PlanetRadius));
    dLat = exact::asin(std::clamp(dep.z, -1.0, 1.0));
    dLon = exact::atan2(dep.y, dep.x);
}

void scaleMantleVelocity(SphereMantle& m, double factor) {
    for (size_t i = 0; i < m.divergence.size(); ++i) {
        m.velEast[i] *= factor;
        m.velNorth[i] *= factor;
        m.divergence[i] *= factor;
    }
    m.peakSpeed *= factor;
}

void refreshMantleVelocity(SphereMantle& m, double speed) {
    const SpectralBasis& b = m.basis;
    if (speed == 0.0) {
        const size_t total = size_t(b.nLat) * size_t(b.nLon);
        m.velEast.assign(total, 0.0);
        m.velNorth.assign(total, 0.0);
        m.divergence.assign(total, 0.0);
        m.rmsSpeed = m.peakSpeed = 0.0;
        return;
    }
    // Poloidal Stokes shell flow (Kramer, Davies & Wilson 2021, credits/planet.md):
    // warm anomalies rise and diverge, cold anomalies sink and converge, with
    // natural spherical-shell modal decay rather than a monochromatic peak.
    const auto stokesGain = mantleStokesTangentialGains();
    std::vector<double> tRe, tIm;
    toSpectral(b, m.temp, tRe, tIm);
    std::vector<double> phiRe(static_cast<size_t>(b.modes), 0.0), phiIm(static_cast<size_t>(b.modes), 0.0);
    std::vector<double> divRe(static_cast<size_t>(b.modes), 0.0), divIm(static_cast<size_t>(b.modes), 0.0);
    for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
        for (int l = mOrd; l <= b.truncation; ++l) {
            const int k = spectralMode(b.truncation, l, mOrd);
            if (l == 0) continue;
            // The spectral gradient uses metres on the reference sphere.
            const double potentialGain = PlanetRadius * stokesGain[size_t(l)];
            const double divergenceGain = potentialGain / b.lapInv[size_t(k)];
            phiRe[size_t(k)] = tRe[size_t(k)] * potentialGain;
            phiIm[size_t(k)] = tIm[size_t(k)] * potentialGain;
            divRe[size_t(k)] = tRe[size_t(k)] * divergenceGain;
            divIm[size_t(k)] = tIm[size_t(k)] * divergenceGain;
        }
    }
    toGrid(b, divRe, divIm, m.divergence);
    gradFromScalar(b, phiRe, phiIm, m.velEast, m.velNorth);

    double energy = 0.0, peakSquared = 0.0, area = 0.0;
    for (int row = 0; row < b.nLat; ++row) {
        const double weight = b.weight[row];
        double rowEnergy = 0.0;
        for (int i = row * b.nLon; i < (row + 1) * b.nLon; ++i) {
            const double east = m.velEast[i], north = m.velNorth[i];
            const double squared = east * east + north * north;
            rowEnergy += squared;
            peakSquared = std::max(peakSquared, squared);
        }
        energy += weight * rowEnergy;
        area += weight * b.nLon;
    }
    const double rawRms = std::sqrt(energy / area);
    m.peakSpeed = std::sqrt(peakSquared);
    scaleMantleVelocity(m, rawRms > 0.0 ? speed / rawRms : 0.0);
    m.rmsSpeed = rawRms > 0.0 ? speed : 0.0;
}

void updateDeepTimeState(SphereMantle& m, double timeYears) {
    const double secondsPerDay = std::max(14400.0, solarDay(deepTimeAt(timeYears).siderealDay));
    m.dayHours = secondsPerDay / 3600.0;
    m.omega = 2.0 * std::numbers::pi / secondsPerDay;
    m.radiogenicHeat = radiogenicHeatAt(timeYears);
}

void exchangeLidHeat(const SpectralBasis& basis, std::span<double> anomaly, MantleLidCooling cooling, double dtYears) {
    if (cooling.conductance.empty()) return;
    if (cooling.conductance.size() != anomaly.size()) throw std::invalid_argument("lid cooling must cover the mantle grid");

    constexpr double heatCapacity = MantleDensity * SilicateHeatCapacity * MantleAnomalyLayerM; // J/(m² K)
    const double scale = dtYears * JulianYear * cooling.contrastKelvin / heatCapacity;
    // Isolate the contrast caused by parallel lid paths at the committed
    // bulk thermal state. The bulk solver owns the shared conductive loss.
    // Reference subtraction keeps the uniform-conductance case exactly zero.
    const double reference = cooling.conductance[0];
    double weightedContrast = 0.0, area = 0.0;
    for (size_t i = 0; i < anomaly.size(); ++i) {
        const double weight = basis.weight[i / basis.nLon];
        weightedContrast += weight * (cooling.conductance[i] - reference);
        area += weight;
    }
    const double mean = weightedContrast / area;
    for (size_t i = 0; i < anomaly.size(); ++i)
        anomaly[i] += scale * (mean - (cooling.conductance[i] - reference));
}

void limitMantleAnomalies(const SpectralBasis& basis, std::span<double> anomaly) {
    bool clipped = false;
    for (double& value : anomaly) {
        const double limited = std::clamp(value, -MaxMantleAnomaly, MaxMantleAnomaly);
        clipped |= value != limited;
        value = limited;
    }
    if (!clipped) return;

    // Clipping the reconstructed spectrum can put its mean mode back.
    // Recenter and keep the recentered range within the anomaly limit.
    double integral = 0.0, area = 0.0;
    for (size_t i = 0; i < anomaly.size(); ++i) {
        const double weight = basis.weight[i / basis.nLon];
        integral += weight * anomaly[i];
        area += weight;
    }
    const double mean = integral / area;
    const double scale = MaxMantleAnomaly / (MaxMantleAnomaly + std::abs(mean));
    for (double& value : anomaly) value = scale * (value - mean);
}

} // namespace

double radiogenicHeatAt(double timeYears) {
    // Bulk Silicate Earth 4-isotope decay (238U, 235U, 232Th, 40K) normalized to 4.6 Gyr
    // (Turcotte & Schubert 2014, Table 4.2, credits/planet.md).
    const double beforeGyr = (4.6e9 - std::max(0.0, timeYears)) * 1.0e-9;
    return 0.382 * exact::exp2(beforeGyr / 4.468)
         + 0.017 * exact::exp2(beforeGyr / 0.7038)
         + 0.405 * exact::exp2(beforeGyr / 14.05)
         + 0.196 * exact::exp2(beforeGyr / 1.248);
}

SphereMantle makeSphereMantle(uint64_t seed, int truncation) {
    SphereMantle m;
    m.basis = makeSpectralBasis(truncation);
    const SpectralBasis& b = m.basis;
    const size_t total = size_t(b.nLat) * size_t(b.nLon);
    m.temp.assign(total, 0.0);
    updateDeepTimeState(m, 0.0);

    // Seed ONLY smooth primordial spherical-harmonic thermal & spin perturbations from `seed` (zero Voronoi!).
    // Broad turbulent magma-ocean cascade (l = 1..18) so early quenching forms fragmented convective
    // plates rather than a single giant blob; hyperdiffusion and Stokes flow later organize l = 2..6 cells.
    constexpr double AmpByL[19] = {
        0.0,  26.0, 56.0, 76.0, 80.0, 72.0, 62.0, 54.0, 48.0, 42.0,
        37.0, 32.0, 28.0, 24.0, 21.0, 18.0, 15.0, 13.0, 11.0
    };
    const int maxSeedL = std::min(18, b.truncation);
    std::vector<double> tRe(static_cast<size_t>(b.modes), 0.0), tIm(static_cast<size_t>(b.modes), 0.0);
    const uint64_t tSeed = stream(seed, 0x4d414e54);   // "MANT"
    for (int mOrd = 0; mOrd <= maxSeedL; ++mOrd) {
        for (int l = std::max(1, mOrd); l <= maxSeedL; ++l) {
            const int k = spectralMode(b.truncation, l, mOrd);
            // Weight m=0 (purely zonal lat-ring) down to 0.65 so 3D convection stays isotropic (both N-S & E-W continents!).
            const double amp = AmpByL[l] * (mOrd == 0 ? 0.65 : 1.0);
            tRe[size_t(k)] = ranged(hash(tSeed, l, mOrd, 1), -amp, amp);
            if (mOrd > 0) tIm[size_t(k)] = ranged(hash(tSeed, l, mOrd, 2), -amp, amp);
        }
    }
    toGrid(b, tRe, tIm, m.temp);
    limitMantleAnomalies(b, m.temp);
    refreshMantleVelocity(m, 0.0);
    return m;
}

void setMantleConvectionSpeed(SphereMantle& m, double speedMPerYear) {
    if (m.rmsSpeed == speedMPerYear) return;
    if (m.rmsSpeed == 0.0) {
        refreshMantleVelocity(m, speedMPerYear);
        return;
    }
    scaleMantleVelocity(m, speedMPerYear / m.rmsSpeed);
    m.rmsSpeed = speedMPerYear;
}

void stepSphereMantle(SphereMantle& m, MantleLidCooling cooling, const std::vector<double>& slabCooling,
                      double timeYears, double dtYears) {
    if (dtYears <= 0.0) return;
    updateDeepTimeState(m, timeYears);
    const SpectralBasis& b = m.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);

    // Accumulate growth, decay and spectral mixing in mantle overturns.
    // Keep the reduced anomaly coefficients at the reference overturn rate.
    constexpr double referenceOverturnMyr = MantleShellDepthM / (ReferenceMantleSpeedMPerYear * Myr);
    const double overturns = dtYears * m.rmsSpeed / MantleShellDepthM;
    const double elapsedAtReferenceMyr = overturns * referenceOverturnMyr;
    const double growth = (0.28 + 0.35 * std::min(3.0, m.radiogenicHeat)) * (elapsedAtReferenceMyr / 220.0);
    const double damping = elapsedAtReferenceMyr / 210.0;
    const double slabCoolingK = dtYears * (440.0 / (85.0 * Myr));

    std::vector<double> nextTemp(total);
    for (int j = 0; j < nLat; ++j) {
        const double lat = b.lat[size_t(j)];
        const double sinL = exact::sin(lat), cosL = exact::cos(lat);
        for (int i = 0; i < nLon; ++i) {
            const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
            double theta = m.temp[idx];
            if (overturns > 0.0) {
                double dLat = lat, dLon = 0.0;
                // Advect thermal anomalies at half the surface return speed so
                // pure-gradient poloidal flow does not artificially pinch cold
                // downwellings into razor-thin filaments before lids localize.
                departureOnSphereTrig(sinL, cosL, b.sinLon[size_t(i)], b.cosLon[size_t(i)],
                                      0.5 * m.velEast[idx], 0.5 * m.velNorth[idx], dtYears, dLat, dLon);
                theta = interpolateMantle(mantleInterpolation(b, dLat, dLon), m.temp);
                theta += theta * (growth * (1.0 - theta * theta / (180.0 * 180.0)) - damping);
            }
            const double slab = idx < slabCooling.size() ? slabCooling[idx] : 0.0;
            nextTemp[idx] = std::clamp(theta - slab * slabCoolingK, -MaxMantleAnomaly, MaxMantleAnomaly);
        }
    }
    exchangeLidHeat(b, nextTemp, cooling, dtYears);
    // Publish the boundary clock even when no coherent motion or local
    // heat source changes the seeded thermal anomalies.
    updateDeepTimeState(m, timeYears + dtYears);
    if (overturns == 0.0 && nextTemp == m.temp) return;

    // Spectral hyperdiffusion removes grid-scale noise while preserving long-wavelength l=2..8 convection cells.
    std::vector<double> tRe, tIm;
    toSpectral(b, nextTemp, tRe, tIm);
    tRe[0] = tIm[0] = 0.0;
    const double diffScale = 1.2e-10 * elapsedAtReferenceMyr;
    std::vector<double> dampByL(static_cast<size_t>(b.truncation) + 1, 1.0);
    for (int l = 1; l <= b.truncation; ++l) {
        const double l2 = double(l) * double(l + 1);
        dampByL[size_t(l)] = exact::exp(-diffScale * l2 * l2 * 4.5e2);
    }
    for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
        for (int l = mOrd; l <= b.truncation; ++l) {
            if (l == 0) continue;
            const int k = spectralMode(b.truncation, l, mOrd);
            const double dampT = dampByL[size_t(l)];
            tRe[size_t(k)] *= dampT;
            tIm[size_t(k)] *= dampT;
        }
    }
    toGrid(b, tRe, tIm, m.temp);
    limitMantleAnomalies(b, m.temp);
    refreshMantleVelocity(m, m.rmsSpeed);
}

MantleInterpolation mantleInterpolation(const SpectralBasis& b, Vec3 unitDir) {
    const Vec3 u = normalized(unitDir);
    const double lat = exact::asin(std::clamp(u.z, -1.0, 1.0));
    const double lon = exact::atan2(u.y, u.x);
    return mantleInterpolation(b, lat, lon);
}

double interpolateMantle(const MantleInterpolation& sample, std::span<const double> field) {
    const auto [a, b, c, d] = sample.nodes;
    const double x = sample.longitude, y = sample.latitude;
    const double north = field[a] * (1.0 - x) + field[b] * x;
    const double south = field[c] * (1.0 - x) + field[d] * x;
    return north * (1.0 - y) + south * y;
}

MantleSample sampleMantleAt(const SphereMantle& m, Vec3 unitDir, const MantleInterpolation& sample) {
    const SurfaceFrame f = geographicFrame(unitDir);
    const double ue = interpolateMantle(sample, m.velEast);
    const double vn = interpolateMantle(sample, m.velNorth);
    return {
        interpolateMantle(sample, m.temp),
        f.first * ue + f.second * vn,
        interpolateMantle(sample, m.divergence),
    };
}

MantleSample sampleMantleAt(const SphereMantle& m, Vec3 unitDir) {
    return sampleMantleAt(m, unitDir, mantleInterpolation(m.basis, unitDir));
}

} // namespace derivean::sim
