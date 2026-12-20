// Cohesive deterministic spherical initial-field generator (~297 lines): builds zero-mean solid-angle-normalized
// spherical harmonic mantle thermal perturbations, isotropic multi-wave edge strength heterogeneity, and advected
// 6-octave fractal lithospheric fabric (Turcotte 1989; Scholz 2002; exact 0.0 for seed == 0) with zero mesh-index bias.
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
inline constexpr std::size_t edgeFabricWaveCount = 36U;
inline constexpr std::size_t shortWaveEdgeFabricCount = 36U;
// Subtle static deep-mantle texture (+/-15% peak) paired with the primary advected multi-octave fractal
// lithosphereFabric (+/-32%; Turcotte 1989; Scholz 2002) so cracks and rifts follow jagged fractal structures that
// travel with moving continents without mesh-index bias.
inline constexpr double edgeStrengthHeterogeneityAmplitude = 0.15;
inline constexpr std::uint32_t fractalFabricOctaveCount = 6U;
inline constexpr std::uint32_t fractalFabricWavesPerOctave = 18U;
inline constexpr double fractalFabricBaseAngularFrequency = 3.0;
inline constexpr double fractalFabricHurstExponent = 0.70;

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
    std::uint64_t randomState = seed ^ 0xbf58476d1ce4e5b9ULL;
    std::vector<detail::ZonalHarmonicWave> waves;
    waves.reserve(117U);
    for (std::uint32_t degree = minimumSeedHarmonicDegree; degree <= maximumSeedHarmonicDegree; ++degree) {
        const std::uint32_t modeCount = 2U * degree + 1U;
        const double degreeWeight = std::pow(static_cast<double>(degree), -seedSpectrumAmplitudeExponent) /
                                    std::sqrt(static_cast<double>(modeCount));
        for (std::uint32_t mode = 0U; mode < modeCount; ++mode) {
            waves.push_back(detail::ZonalHarmonicWave{
                .axis = detail::sampleUniformSphereDirection(randomState),
                .degree = degree,
                .amplitude = detail::sampleUniformSignedUnit(randomState) * degreeWeight,
            });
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

// Position-only isotropic spherical rock-strength heterogeneity fabric evaluated at Voronoi edge midpoints.
// Intentional simplification: smooth bounded trigonometric superposition on S^2 (exact 1.0 for seed == 0, mean 1.0,
// independent of Voronoi edge ordering and mesh resolution) replaces stochastic micro-crack Weibull sampling.
[[nodiscard]] inline std::vector<double> buildIsotropicEdgeStrengthFactors(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint64_t seed) {
    const std::size_t edgeCount = grid.edges.size();
    std::vector<double> factors(edgeCount, 1.0);
    if (seed == 0U || edgeCount == 0U) {
        return factors;
    }

    // Domain-separated seed mixing (SplitMix64 Weyl increment; Steele, Lea & Flood 2014).
    std::uint64_t randomState = seed ^ 0x9e3779b97f4a7c15ULL;
    std::array<detail::EdgeFabricWave, edgeFabricWaveCount + shortWaveEdgeFabricCount> waves{};
    for (std::size_t waveIndex = 0U; waveIndex < edgeFabricWaveCount; ++waveIndex) {
        const double frequency = 10.0 + 38.0 * detail::sampleUniformUnit(randomState);
        waves[waveIndex] = detail::EdgeFabricWave{
            .axis = detail::sampleUniformSphereDirection(randomState),
            .angularFrequency = frequency,
            .phaseRadians = 2.0 * std::numbers::pi * detail::sampleUniformUnit(randomState),
            .amplitude = 0.55 * detail::sampleUniformSignedUnit(randomState) / std::sqrt(frequency),
        };
    }
    // Cell-scale isotropic rock-toughness octave (~165-670 km wavelength on Earth) breaks 60-degree icosahedral
    // crack-tip alignment on L6 (112 km) while staying strictly position-based and resolution-independent.
    for (std::size_t waveIndex = 0U; waveIndex < shortWaveEdgeFabricCount; ++waveIndex) {
        const double frequency = 60.0 + 180.0 * detail::sampleUniformUnit(randomState);
        waves[edgeFabricWaveCount + waveIndex] = detail::EdgeFabricWave{
            .axis = detail::sampleUniformSphereDirection(randomState),
            .angularFrequency = frequency,
            .phaseRadians = 2.0 * std::numbers::pi * detail::sampleUniformUnit(randomState),
            .amplitude = 0.45 * detail::sampleUniformSignedUnit(randomState) / std::sqrt(frequency * 0.25),
        };
    }

    std::vector<double> rawValues(edgeCount, 0.0);
    world::CompensatedSum weightedRawSum{};
    world::CompensatedSum edgeLengthSum{};
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const auto& midpoint = edge.midpointDirection;
        double sum = 0.0;
        for (const auto& wave : waves) {
            const double projection = midpoint.coordinateX * wave.axis.coordinateX +
                                      midpoint.coordinateY * wave.axis.coordinateY +
                                      midpoint.coordinateZ * wave.axis.coordinateZ;
            sum += wave.amplitude * std::cos(wave.angularFrequency * projection + wave.phaseRadians);
        }
        rawValues[edgeIndex] = sum;
        world::accumulate(weightedRawSum, edge.edgeLengthMeters * sum);
        world::accumulate(edgeLengthSum, edge.edgeLengthMeters);
    }
    const double totalEdgeLength = world::combined(edgeLengthSum);
    const double meanRaw = totalEdgeLength > 0.0 ? (world::combined(weightedRawSum) / totalEdgeLength) : 0.0;
    world::CompensatedSum weightedSquareSum{};
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        rawValues[edgeIndex] -= meanRaw;
        world::accumulate(weightedSquareSum,
                          grid.edges[edgeIndex].edgeLengthMeters * rawValues[edgeIndex] * rawValues[edgeIndex]);
    }
    const double rootMeanSquare =
        totalEdgeLength > 0.0 ? std::sqrt(std::max(0.0, world::combined(weightedSquareSum) / totalEdgeLength)) : 0.0;
    if (rootMeanSquare > 0.0) {
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const double normalized = std::clamp(rawValues[edgeIndex] / (2.5 * rootMeanSquare), -1.0, 1.0);
            factors[edgeIndex] = 1.0 + edgeStrengthHeterogeneityAmplitude * normalized;
        }
    }
    return factors;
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

    std::uint64_t randomState = seed ^ 0x94d049bb133111ebULL;
    constexpr std::size_t totalWaveCount =
        static_cast<std::size_t>(fractalFabricOctaveCount) * fractalFabricWavesPerOctave;
    std::array<detail::EdgeFabricWave, totalWaveCount> waves{};
    std::size_t writeIndex = 0U;
    for (std::uint32_t octave = 0U; octave < fractalFabricOctaveCount; ++octave) {
        const double octaveBaseFrequency =
            fractalFabricBaseAngularFrequency * std::pow(2.0, static_cast<double>(octave));
        const double octaveAmplitude = std::pow(octaveBaseFrequency, -fractalFabricHurstExponent);
        for (std::uint32_t mode = 0U; mode < fractalFabricWavesPerOctave; ++mode) {
            const double jitteredFrequency =
                octaveBaseFrequency * (0.75 + 0.50 * detail::sampleUniformUnit(randomState));
            waves[writeIndex++] = detail::EdgeFabricWave{
                .axis = detail::sampleUniformSphereDirection(randomState),
                .angularFrequency = jitteredFrequency,
                .phaseRadians = 2.0 * std::numbers::pi * detail::sampleUniformUnit(randomState),
                .amplitude = octaveAmplitude * detail::sampleUniformSignedUnit(randomState),
            };
        }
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
