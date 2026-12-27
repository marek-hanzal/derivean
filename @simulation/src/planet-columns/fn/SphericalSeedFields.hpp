// Cohesive deterministic Nyquist-band-limited spherical initial-field generator (290 lines): builds zero-mean
// solid-angle-normalized spherical harmonic mantle thermal perturbations and a Voronoi Nyquist-filtered 6-octave
// fractal lithospheric fabric (Turcotte 1989; Scholz 2002; Shannon 1949; exact 0.0 for seed == 0) with zero index bias.
#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::simulation::planetColumns {

inline constexpr std::uint32_t minimumSeedHarmonicDegree = 2U;
inline constexpr std::uint32_t maximumSeedHarmonicDegree = 10U;
inline constexpr double seedSpectrumAmplitudeExponent = 1.25;
inline constexpr std::uint32_t fractalFabricOctaveCount = 6U;
inline constexpr std::uint32_t fractalFabricWavesPerOctave = 18U;
inline constexpr double fractalFabricBaseAngularFrequency = 6.0;
inline constexpr double fractalFabricHurstExponent = 0.45;
// Shannon-Nyquist anti-aliasing band-limit fractions relative to the Voronoi mesh Nyquist angular wavenumber
// k_Nyquist = pi / meanAngularSpacing: full weight <= 0.55 * k_Nyquist, smooth cubic rolloff to exact 0.0 at
// 0.78 * k_Nyquist (strictly below local Nyquist even at wider pentagon cells so L4..L6 have zero grid-scale
// metaball aliasing at t = 0).
inline constexpr double seedAntiAliasingLowerNyquistFraction = 0.55;
inline constexpr double seedAntiAliasingUpperNyquistFraction = 0.78;

// Computes the Voronoi sphere Nyquist angular wavenumber k_Nyquist = pi / meanAngularSpacing [rad^-1] directly from
// the actual grid edge center distances (falling back to the hexagonal mean spacing sqrt(8*pi / (sqrt(3)*N))).
[[nodiscard]] inline double computeVoronoiNyquistAngularWavenumber(
    const world::voronoiSphere::VoronoiSphereGrid& grid) noexcept {
    if (grid.totalCellCount == 0U) {
        return 0.0;
    }
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    if (!grid.edges.empty()) {
        world::CompensatedSum angularSpacingSum{};
        for (const auto& edge : grid.edges) {
            world::accumulate(angularSpacingSum, std::max(edge.centerDistanceMeters, 1.0e-6) / planetRadiusMeters);
        }
        const double meanAngularSpacingRadians =
            world::combined(angularSpacingSum) / static_cast<double>(grid.edges.size());
        if (meanAngularSpacingRadians > 0.0) {
            return std::numbers::pi / meanAngularSpacingRadians;
        }
    }
    constexpr double hexagonalAreaFactor = 8.0 * std::numbers::pi / 1.7320508075688772935;
    const double meanAngularSpacingRadians = std::sqrt(hexagonalAreaFactor / static_cast<double>(grid.totalCellCount));
    return std::numbers::pi / std::max(meanAngularSpacingRadians, 1.0e-9);
}

// Smooth C^1 anti-aliasing spectral weight in [0, 1]: 1.0 below 0.55 * k_Nyquist, exact 0.0 at/above 0.78 * k_Nyquist.
[[nodiscard]] inline double computeSeedWaveAntiAliasingWeight(double angularWavenumber,
                                                              double nyquistAngularWavenumber) noexcept {
    if (!(nyquistAngularWavenumber > 0.0) || !(angularWavenumber >= 0.0)) {
        return 0.0;
    }
    const double lowerCutoff = seedAntiAliasingLowerNyquistFraction * nyquistAngularWavenumber;
    const double upperCutoff = seedAntiAliasingUpperNyquistFraction * nyquistAngularWavenumber;
    if (angularWavenumber <= lowerCutoff) {
        return 1.0;
    }
    if (angularWavenumber >= upperCutoff) {
        return 0.0;
    }
    const double normalized = (angularWavenumber - lowerCutoff) / std::max(upperCutoff - lowerCutoff, 1.0e-12);
    return 1.0 - (normalized * normalized * (3.0 - 2.0 * normalized));
}

namespace detail {

struct ZonalHarmonicWave {
    core::Vector3Double axis{};
    std::uint32_t degree = 2U;
    double amplitude = 0.0;
};

struct EdgeFabricWave {
    core::Vector3Double axis{};
    double angularFrequency = 1.0;
    double phaseRadians = 0.0;
    double amplitude = 0.0;
};

// SplitMix64 deterministic PRNG step (Steele, Lea & Flood 2014; docs/credits.md).
[[nodiscard]] inline std::uint64_t advanceSplitMix64(std::uint64_t& state) noexcept {
    state += 0x9e3779b97f4a7c15ULL;
    std::uint64_t mixed = state;
    mixed = (mixed ^ (mixed >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94d049bb133111ebULL;
    return mixed ^ (mixed >> 31U);
}

[[nodiscard]] inline double sampleUniformUnit(std::uint64_t& state) noexcept {
    return static_cast<double>(advanceSplitMix64(state) >> 11U) * (1.0 / 9007199254740992.0);
}

[[nodiscard]] inline double sampleUniformSignedUnit(std::uint64_t& state) noexcept {
    return sampleUniformUnit(state) * 2.0 - 1.0;
}

[[nodiscard]] inline core::Vector3Double sampleUniformSphereDirection(std::uint64_t& state) noexcept {
    const double coordinateZ = sampleUniformSignedUnit(state);
    const double azimuth = 2.0 * std::numbers::pi * sampleUniformUnit(state);
    const double radial = std::sqrt(std::max(0.0, 1.0 - coordinateZ * coordinateZ));
    return {radial * std::cos(azimuth), radial * std::sin(azimuth), coordinateZ};
}

// Exact Bonnet recurrence for Legendre polynomial P_l(x), l >= 0.
[[nodiscard]] inline double evaluateLegendrePolynomial(std::uint32_t degree, double cosineAngle) noexcept {
    if (degree == 0U) {
        return 1.0;
    }
    if (degree == 1U) {
        return cosineAngle;
    }
    double previousTwo = 1.0;
    double previousOne = cosineAngle;
    for (std::uint32_t current = 2U; current <= degree; ++current) {
        const double currentDouble = static_cast<double>(current);
        const double nextValue =
            ((2.0 * currentDouble - 1.0) * cosineAngle * previousOne - (currentDouble - 1.0) * previousTwo) /
            currentDouble;
        previousTwo = previousOne;
        previousOne = nextValue;
    }
    return previousOne;
}

} // namespace detail

// Rotationally isotropic multi-scale red-spectrum (l = 2..10, amplitude ~ l^-1.25) zero-mean thermal field on S^2.
[[nodiscard]] inline std::vector<double> buildIsotropicThermalPerturbationKelvin(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint64_t seed, double peakAmplitudeKelvin,
    double totalSolidAngle) {
    const std::uint32_t count = grid.totalCellCount;
    std::vector<double> perturbationKelvin(count, 0.0);
    if (seed == 0U || !(peakAmplitudeKelvin > 0.0) || count == 0U) {
        return perturbationKelvin;
    }

    // Domain-separated seed mixing (SplitMix64 multiplier; Steele, Lea & Flood 2014).
    const double nyquistAngularWavenumber = computeVoronoiNyquistAngularWavenumber(grid);
    std::uint64_t randomState = seed ^ 0xbf58476d1ce4e5b9ULL;
    std::vector<detail::ZonalHarmonicWave> waves;
    waves.reserve(117U);
    for (std::uint32_t degree = minimumSeedHarmonicDegree; degree <= maximumSeedHarmonicDegree; ++degree) {
        const std::uint32_t modeCount = 2U * degree + 1U;
        const double antiAliasingWeight =
            computeSeedWaveAntiAliasingWeight(static_cast<double>(degree), nyquistAngularWavenumber);
        const double degreeWeight = antiAliasingWeight *
                                    std::pow(static_cast<double>(degree), -seedSpectrumAmplitudeExponent) /
                                    std::sqrt(static_cast<double>(modeCount));
        for (std::uint32_t mode = 0U; mode < modeCount; ++mode) {
            const core::Vector3Double axis = detail::sampleUniformSphereDirection(randomState);
            const double signedSample = detail::sampleUniformSignedUnit(randomState);
            if (antiAliasingWeight > 0.0) {
                waves.push_back(detail::ZonalHarmonicWave{
                    .axis = axis,
                    .degree = degree,
                    .amplitude = signedSample * degreeWeight,
                });
            }
        }
    }

    world::CompensatedSum weightedRawSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const auto& direction = grid.cellDirections[columnIndex];
        double rawValue = 0.0;
        for (const auto& wave : waves) {
            const double cosineAngle = std::clamp(direction.coordinateX * wave.axis.coordinateX +
                                                      direction.coordinateY * wave.axis.coordinateY +
                                                      direction.coordinateZ * wave.axis.coordinateZ,
                                                  -1.0, 1.0);
            rawValue += wave.amplitude * detail::evaluateLegendrePolynomial(wave.degree, cosineAngle);
        }
        perturbationKelvin[columnIndex] = rawValue;
        world::accumulate(weightedRawSum, grid.cellSolidAnglesSteradians[columnIndex] * rawValue);
    }

    const double meanRaw = totalSolidAngle > 0.0 ? (world::combined(weightedRawSum) / totalSolidAngle) : 0.0;
    // Normalize by solid-angle-weighted RMS (rather than discrete sample maximum) so physical field amplitude is
    // resolution-independent across subdivision levels L1..L7; 2.5 * RMS maps typical peaks to +/- peakAmplitudeKelvin.
    world::CompensatedSum weightedSquareSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        perturbationKelvin[columnIndex] -= meanRaw;
        const double value = perturbationKelvin[columnIndex];
        world::accumulate(weightedSquareSum, grid.cellSolidAnglesSteradians[columnIndex] * value * value);
    }
    const double rootMeanSquare =
        totalSolidAngle > 0.0 ? std::sqrt(std::max(0.0, world::combined(weightedSquareSum) / totalSolidAngle)) : 0.0;
    if (rootMeanSquare > 0.0) {
        const double scale = peakAmplitudeKelvin / (2.5 * rootMeanSquare);
        for (double& value : perturbationKelvin) {
            value = std::clamp(value * scale, -1.5 * peakAmplitudeKelvin, 1.5 * peakAmplitudeKelvin);
        }
    }
    return perturbationKelvin;
}

// Position-only isotropic multi-octave power-law spherical fractal fabric (Turcotte 1989; Mandelbrot 1967; Scholz
// 2002) initialized strictly at t = 0 from seed (exact 0.0 for seed == 0, zero mean, normalized to [-1, +1]) and
// advected with moving plates so continental cores, fractal coastlines, and inherited suture weaknesses travel with
// the lithosphere across all scales from ~4,000 km down to ~110 km without mid-run randomness.
[[nodiscard]] inline std::vector<double> buildIsotropicFractalLithosphereFabric(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint64_t seed) {
    const std::uint32_t cellCount = grid.totalCellCount;
    std::vector<double> fabric(cellCount, 0.0);
    if (seed == 0U || cellCount == 0U) {
        return fabric;
    }

    const double nyquistAngularWavenumber = computeVoronoiNyquistAngularWavenumber(grid);
    std::uint64_t randomState = seed ^ 0x94d049bb133111ebULL;
    constexpr std::size_t totalWaveCount =
        static_cast<std::size_t>(fractalFabricOctaveCount) * fractalFabricWavesPerOctave;
    std::vector<detail::EdgeFabricWave> waves;
    waves.reserve(totalWaveCount);
    for (std::uint32_t octave = 0U; octave < fractalFabricOctaveCount; ++octave) {
        const double octaveBaseFrequency =
            fractalFabricBaseAngularFrequency * std::pow(2.0, static_cast<double>(octave));
        const double octaveAmplitude = std::pow(octaveBaseFrequency, -fractalFabricHurstExponent);
        for (std::uint32_t mode = 0U; mode < fractalFabricWavesPerOctave; ++mode) {
            // Always advance PRNG identically across subdivision levels so low-frequency modes stay
            // resolution-invariant while high-frequency modes above the Voronoi Nyquist band-limit are smoothly
            // filtered to exact 0.0.
            const double jitteredFrequency =
                octaveBaseFrequency * (0.75 + 0.50 * detail::sampleUniformUnit(randomState));
            const core::Vector3Double axis = detail::sampleUniformSphereDirection(randomState);
            const double phaseRadians = 2.0 * std::numbers::pi * detail::sampleUniformUnit(randomState);
            const double signedSample = detail::sampleUniformSignedUnit(randomState);
            const double antiAliasingWeight =
                computeSeedWaveAntiAliasingWeight(jitteredFrequency, nyquistAngularWavenumber);
            if (antiAliasingWeight > 0.0) {
                waves.push_back(detail::EdgeFabricWave{
                    .axis = axis,
                    .angularFrequency = jitteredFrequency,
                    .phaseRadians = phaseRadians,
                    .amplitude = antiAliasingWeight * octaveAmplitude * signedSample,
                });
            }
        }
    }
    if (waves.empty()) {
        return fabric;
    }

    world::CompensatedSum weightedSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        double raw = 0.0;
        for (const auto& wave : waves) {
            const double projection = direction.coordinateX * wave.axis.coordinateX +
                                      direction.coordinateY * wave.axis.coordinateY +
                                      direction.coordinateZ * wave.axis.coordinateZ;
            raw += wave.amplitude * std::cos(wave.angularFrequency * projection + wave.phaseRadians);
        }
        fabric[cellIndex] = raw;
        const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
        world::accumulate(weightedSum, solidAngle * raw);
        world::accumulate(solidAngleSum, solidAngle);
    }

    const double totalSolidAngle = world::combined(solidAngleSum);
    const double meanRaw = totalSolidAngle > 0.0 ? (world::combined(weightedSum) / totalSolidAngle) : 0.0;
    world::CompensatedSum weightedSquareSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        fabric[cellIndex] -= meanRaw;
        world::accumulate(weightedSquareSum,
                          grid.cellSolidAnglesSteradians[cellIndex] * fabric[cellIndex] * fabric[cellIndex]);
    }
    const double rootMeanSquare =
        totalSolidAngle > 0.0 ? std::sqrt(std::max(0.0, world::combined(weightedSquareSum) / totalSolidAngle)) : 0.0;
    if (rootMeanSquare > 0.0) {
        const double inverseScale = 1.0 / (2.2 * rootMeanSquare);
        for (double& value : fabric) {
            value = std::clamp(value * inverseScale, -1.0, 1.0);
        }
    }
    return fabric;
}

} // namespace derivean::simulation::planetColumns
