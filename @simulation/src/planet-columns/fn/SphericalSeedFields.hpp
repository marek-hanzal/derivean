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
// Multi-scale crustal fracture-toughness heterogeneity amplitude (+/-35% peak, ~14% RMS; Scholz 2002) spanning both
// regional (800-4,000 km) and cell-scale (165-670 km) isotropic spherical wavelengths so propagating cracks deflect
// organically off the 60-degree icosahedral Voronoi lattice axes across L4..L7 without mesh-index bias.
inline constexpr double edgeStrengthHeterogeneityAmplitude = 0.35;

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

} // namespace derivean::simulation::planetColumns
