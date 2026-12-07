#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"

#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::engine::gpu {

namespace {

// Isotropic 3D ECEF wave modes resolved cleanly above D3 Nyquist (dx = 64 m -> lambda >= 210 m,
// and horizontal projection on the sphere only lengthens surface wavelength).
// Total max amplitude = 68.6 m (<< 128 m D3 horizon skirt drop), RMS height ~20.1 m, rolling 7-20 deg volcanic ridges.
constexpr std::array<double, kGpuCrustReliefModeCount> kCrustReliefWavelengthsMeters = {
    3600.0, 2200.0, 1400.0, 920.0, 620.0, 430.0, 300.0, 210.0
};
constexpr std::array<double, kGpuCrustReliefModeCount> kCrustReliefAmplitudesMeters = {
    18.0, 14.0, 11.0, 8.5, 6.5, 4.8, 3.4, 2.4
};

} // namespace

GpuCrustReliefParams buildSurfaceCrustReliefParams(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const voxel::SurfaceAnchor& surfaceAnchor
) noexcept {
    GpuCrustReliefParams params{};
    if (planetConfiguration.initialWaveAmplitudeMeters <= 0.0 ||
        !planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat ||
        !planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy) {
        return params;
    }

    const double twoPi = 2.0 * std::numbers::pi;
    const double radiusMeters = std::max(planetConfiguration.planetRadiusMeters, 1.0);
    const std::uint64_t seed = planetConfiguration.randomSeed ^ 0x517CC1B727220A95ULL;

    for (std::size_t m = 0U; m < kGpuCrustReliefModeCount; ++m) {
        const double z = std::clamp(
            simulation::math::sampleDeterministicSignedUnit(seed, m * 11ULL + 1ULL),
            -0.999999,
            0.999999
        );
        const double azimuth =
            (simulation::math::sampleDeterministicSignedUnit(seed, m * 11ULL + 2ULL) + 1.0) * std::numbers::pi;
        const double xy = std::sqrt(std::max(0.0, 1.0 - z * z));
        const simulation::math::Vector3Double unitDir{
            xy * std::cos(azimuth),
            xy * std::sin(azimuth),
            z,
        };
        const double waveNumber = twoPi / kCrustReliefWavelengthsMeters[m];
        const simulation::math::Vector3Double kEcef = simulation::math::scaleVector(unitDir, waveNumber);
        const double globalPhase =
            simulation::math::sampleDeterministicSignedUnit(seed, m * 11ULL + 3ULL) * std::numbers::pi;

        const double kEast = simulation::math::computeDotProduct(kEcef, surfaceAnchor.eastAxis);
        const double kNorth = simulation::math::computeDotProduct(kEcef, surfaceAnchor.northAxis);
        const double kUp = simulation::math::computeDotProduct(kEcef, surfaceAnchor.upAxis);

        // Reduce dot(k_ecef, R * anchorUp) + globalPhase modulo 2*pi in FP64 so GPU FP32 evaluation
        // keeps sub-millimeter phase accuracy anywhere on a 6371 km sphere.
        const double rawAnchorPhase = kUp * radiusMeters + globalPhase;
        const double reducedAnchorPhase = std::remainder(rawAnchorPhase, twoPi);

        params.waveVectorAndPhase[m] = std::array<float, 4>{
            static_cast<float>(kEast),
            static_cast<float>(kNorth),
            static_cast<float>(kUp),
            static_cast<float>(reducedAnchorPhase),
        };
        const float amp = static_cast<float>(kCrustReliefAmplitudesMeters[m]);
        if (m < 4U) {
            params.amplitudes03[m] = amp;
        } else {
            params.amplitudes47[m - 4U] = amp;
        }
    }

    return params;
}

double evaluateSurfaceCrustReliefMeters(
    const GpuCrustReliefParams& params,
    double localEastMeters,
    double localNorthMeters,
    double planetRadiusMeters
) noexcept {
    const double radius = std::max(planetRadiusMeters, 1.0);
    const double distanceMeters = std::hypot(localEastMeters, localNorthMeters);
    const double theta = distanceMeters / radius;
    const double sinc = (theta > 1.0e-4) ? (std::sin(theta) / theta) : (1.0 - (theta * theta) / 6.0);
    const double halfSin = std::sin(0.5 * theta);
    const double dE = localEastMeters * sinc;
    const double dN = localNorthMeters * sinc;
    const double dU = -2.0 * radius * halfSin * halfSin;

    double reliefMeters = 0.0;
    for (std::size_t m = 0U; m < kGpuCrustReliefModeCount; ++m) {
        const double amp = static_cast<double>((m < 4U) ? params.amplitudes03[m] : params.amplitudes47[m - 4U]);
        if (amp <= 0.0) {
            continue;
        }
        const auto& kv = params.waveVectorAndPhase[m];
        const double phase =
            static_cast<double>(kv[3]) +
            static_cast<double>(kv[0]) * dE +
            static_cast<double>(kv[1]) * dN +
            static_cast<double>(kv[2]) * dU;
        reliefMeters += amp * std::sin(phase);
    }
    return reliefMeters;
}

} // namespace derivean::engine::gpu
