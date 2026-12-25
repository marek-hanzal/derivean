#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

inline constexpr std::size_t zonalStreamfunctionLookupSamples = 181U;

// Computes 19-node linear-hat solid-angle-weighted zonal mean temperature profile T_zonal(latitude) [K] across
// [-90 deg, +90 deg] deterministically (bitwise 1T == NT).
[[nodiscard]] inline std::array<double, zonalTemperatureLatitudeNodeCount> computeZonalMeanTemperatureProfile(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> surfaceTemperatureKelvin,
    double fallbackTemperatureKelvin, core::WorkQueue* workQueue) {
    constexpr std::size_t nodeCount = zonalTemperatureLatitudeNodeCount;
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);

    using BinArray = std::array<double, nodeCount>;
    planetColumns::DeterministicChunkBuffer<BinArray> chunkWeightedTemperatures(chunkCount, BinArray{});
    planetColumns::DeterministicChunkBuffer<BinArray> chunkWeights(chunkCount, BinArray{});
    BinArray* weightedPointer = chunkWeightedTemperatures.data();
    BinArray* weightPointer = chunkWeights.data();

    constexpr double inverseLatitudeStep = static_cast<double>(nodeCount - 1U) / std::numbers::pi;
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::array<world::CompensatedSum, nodeCount> localWeighted{};
            std::array<world::CompensatedSum, nodeCount> localWeights{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double sineLatitude = std::clamp(grid.cellDirections[cellIndex].coordinateY, -1.0, 1.0);
                const double latitudeRadians = std::asin(sineLatitude);
                const double fractionalNode =
                    std::clamp((latitudeRadians + 0.5 * std::numbers::pi) * inverseLatitudeStep, 0.0,
                               static_cast<double>(nodeCount - 1U));
                const std::size_t lowerNode = std::min(static_cast<std::size_t>(fractionalNode), nodeCount - 2U);
                const double upperWeight = fractionalNode - static_cast<double>(lowerNode);
                const double lowerWeight = 1.0 - upperWeight;
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                const double temperature = surfaceTemperatureKelvin[cellIndex];
                world::accumulate(localWeighted[lowerNode], solidAngle * lowerWeight * temperature);
                world::accumulate(localWeights[lowerNode], solidAngle * lowerWeight);
                world::accumulate(localWeighted[lowerNode + 1U], solidAngle * upperWeight * temperature);
                world::accumulate(localWeights[lowerNode + 1U], solidAngle * upperWeight);
            }
            for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
                weightedPointer[chunkIndex][nodeIndex] = world::combined(localWeighted[nodeIndex]);
                weightPointer[chunkIndex][nodeIndex] = world::combined(localWeights[nodeIndex]);
            }
        });

    std::array<double, nodeCount> profile{};
    std::array<bool, nodeCount> validNode{};
    for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        world::CompensatedSum totalWeighted{};
        world::CompensatedSum totalWeight{};
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            world::accumulate(totalWeighted, weightedPointer[chunkIndex][nodeIndex]);
            world::accumulate(totalWeight, weightPointer[chunkIndex][nodeIndex]);
        }
        const double denominator = world::combined(totalWeight);
        if (denominator > 1.0e-12) {
            profile[nodeIndex] = world::combined(totalWeighted) / denominator;
            validNode[nodeIndex] = true;
        }
    }
    for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        if (validNode[nodeIndex]) {
            continue;
        }
        double nearestValue = fallbackTemperatureKelvin;
        std::size_t nearestDistance = nodeCount;
        for (std::size_t probeIndex = 0U; probeIndex < nodeCount; ++probeIndex) {
            if (!validNode[probeIndex]) {
                continue;
            }
            const std::size_t distance = (probeIndex > nodeIndex) ? (probeIndex - nodeIndex) : (nodeIndex - probeIndex);
            if (distance < nearestDistance) {
                nearestDistance = distance;
                nearestValue = profile[probeIndex];
            }
        }
        profile[nodeIndex] = nearestValue;
    }
    return profile;
}

[[nodiscard]] inline double sampleZonalMeanTemperature(
    const std::array<double, zonalTemperatureLatitudeNodeCount>& profile, double sineLatitude) noexcept {
    constexpr std::size_t nodeCount = zonalTemperatureLatitudeNodeCount;
    constexpr double inverseLatitudeStep = static_cast<double>(nodeCount - 1U) / std::numbers::pi;
    const double latitudeRadians = std::asin(std::clamp(sineLatitude, -1.0, 1.0));
    const double fractionalNode = std::clamp((latitudeRadians + 0.5 * std::numbers::pi) * inverseLatitudeStep, 0.0,
                                             static_cast<double>(nodeCount - 1U));
    const std::size_t lowerNode = std::min(static_cast<std::size_t>(fractionalNode), nodeCount - 2U);
    const double fraction = fractionalNode - static_cast<double>(lowerNode);
    return profile[lowerNode] + fraction * (profile[lowerNode + 1U] - profile[lowerNode]);
}

[[nodiscard]] inline double sampleZonalTemperatureMeridionalGradientKelvinPerMeter(
    const std::array<double, zonalTemperatureLatitudeNodeCount>& profile, double sineLatitude,
    double planetRadiusMeters) noexcept {
    constexpr std::size_t nodeCount = zonalTemperatureLatitudeNodeCount;
    constexpr double latitudeStepRadians = std::numbers::pi / static_cast<double>(nodeCount - 1U);
    const double latitudeRadians = std::asin(std::clamp(sineLatitude, -1.0, 1.0));
    const double fractionalNode = std::clamp((latitudeRadians + 0.5 * std::numbers::pi) / latitudeStepRadians, 0.0,
                                             static_cast<double>(nodeCount - 1U));
    const std::size_t lowerNode = std::min(static_cast<std::size_t>(fractionalNode), nodeCount - 2U);
    return (profile[lowerNode + 1U] - profile[lowerNode]) / (latitudeStepRadians * std::max(planetRadiusMeters, 1.0));
}

[[nodiscard]] inline double computeZonalBaroclinicEastWindBoostFactor(
    const std::array<double, zonalTemperatureLatitudeNodeCount>& profile, double sineLatitude,
    double planetRadiusMeters) noexcept {
    const double zonalMeridionalGradient =
        sampleZonalTemperatureMeridionalGradientKelvinPerMeter(profile, sineLatitude, planetRadiusMeters);
    const double absoluteGradient = std::abs(zonalMeridionalGradient);
    if (!(absoluteGradient > 1.0e-12)) {
        return 0.0;
    }
    const double hemisphereSign = sineLatitude >= 0.0 ? 1.0 : -1.0;
    const double boost = baroclinicThermalWindVelocityBoostAmplitude * std::abs(sineLatitude) *
                         std::tanh(absoluteGradient / referenceBaroclinicTemperatureGradientKelvinPerMeter);
    return boost * (-hemisphereSign * zonalMeridionalGradient / absoluteGradient);
}

// Integrates -integral_0^latitude u_east_factor(phi) d(phi) over [0, pi/2] via midpoint quadrature so
// psi_zonal(phi) = planetRadius * referenceSpeed * sign(phi) * lookup(|phi|) satisfies u_east = -d(psi)/d(y).
[[nodiscard]] inline std::array<double, zonalStreamfunctionLookupSamples>
buildZonalStreamfunctionIntegralTable() noexcept {
    std::array<double, zonalStreamfunctionLookupSamples> table{};
    constexpr double latitudeStep =
        (0.5 * std::numbers::pi) / static_cast<double>(zonalStreamfunctionLookupSamples - 1U);
    double integral = 0.0;
    table[0U] = 0.0;
    for (std::size_t sampleIndex = 1U; sampleIndex < zonalStreamfunctionLookupSamples; ++sampleIndex) {
        const double midpointLatitude = (static_cast<double>(sampleIndex) - 0.5) * latitudeStep;
        double eastFactor = 0.0;
        double northFactor = 0.0;
        evaluateThreeCellBaseWindFactors(std::sin(midpointLatitude), eastFactor, northFactor);
        integral -= eastFactor * latitudeStep;
        table[sampleIndex] = integral;
    }
    return table;
}

[[nodiscard]] inline double sampleZonalStreamfunctionIntegral(
    const std::array<double, zonalStreamfunctionLookupSamples>& table, double sineLatitude) noexcept {
    const double latitudeRadians = std::asin(std::clamp(sineLatitude, -1.0, 1.0));
    const double sign = latitudeRadians >= 0.0 ? 1.0 : -1.0;
    const double scaled = (std::abs(latitudeRadians) / (0.5 * std::numbers::pi)) *
                          static_cast<double>(zonalStreamfunctionLookupSamples - 1U);
    const std::size_t lowerIndex = std::min(static_cast<std::size_t>(scaled), zonalStreamfunctionLookupSamples - 2U);
    const double fraction = scaled - static_cast<double>(lowerIndex);
    return sign * (table[lowerIndex] + fraction * (table[lowerIndex + 1U] - table[lowerIndex]));
}

// Computes exact divergence-free edge volume fluxes Q_atm[e] = H_adv * (psi_triangle[start] - psi_triangle[end])
// matching u = n x grad_s(psi) so sum_{e in d_i} s_{i,e} Q_atm[e] == 0 to machine precision.
inline void populateAtmosphericEdgeFluxesFromStreamfunction(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                            const VoronoiDualEdgeTopology& topology,
                                                            std::span<const double> streamfunctionSquareMetersPerSecond,
                                                            std::vector<double>& edgeFluxOut,
                                                            core::WorkQueue* workQueue) {
    const std::size_t triangleCount = grid.triangles.size();
    std::vector<double> triangleStreamfunction(triangleCount, 0.0);
    const std::size_t triangleChunkSize = planetColumns::chooseDeterministicColumnChunkSize(triangleCount);
    planetColumns::dispatchDeterministicChunks(
        triangleCount, triangleChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t triangleIndex = beginIndex; triangleIndex < endIndex; ++triangleIndex) {
                const auto& vertices = grid.triangles[triangleIndex].vertexIndices;
                triangleStreamfunction[triangleIndex] = (streamfunctionSquareMetersPerSecond[vertices[0U]] +
                                                         streamfunctionSquareMetersPerSecond[vertices[1U]] +
                                                         streamfunctionSquareMetersPerSecond[vertices[2U]]) /
                                                        3.0;
            }
        });

    const std::size_t edgeCount = grid.edges.size();
    edgeFluxOut.resize(edgeCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t edgeIndex = beginIndex; edgeIndex < endIndex; ++edgeIndex) {
                const auto& dualEdge = topology.edges[edgeIndex];
                edgeFluxOut[edgeIndex] = atmosphericTroposphereAdvectionScaleHeightMeters *
                                         (triangleStreamfunction[dualEdge.counterClockwiseStartTriangleIndex] -
                                          triangleStreamfunction[dualEdge.counterClockwiseEndTriangleIndex]);
            }
        });
}

} // namespace derivean::simulation::columnClimate::detail
