#pragma once

#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <numbers>
#include <span>

namespace derivean::engine::tectonicRelief {

struct ColumnNeighborhoodMetrics {
    double neighborMeanElevationMeters = 0.0;
    double neighborMaximumElevationMeters = -std::numeric_limits<double>::max();
    double neighborMeanTemperatureKelvin = 0.0;
    double minimumNeighborArcRadians = std::numbers::pi;
    glm::dvec3 elevationGradientTangent{0.0, 0.0, 0.0};
    double elevationSlopeMagnitude = 0.0;
};

[[nodiscard]] inline glm::dvec3 toDoubleVector3(const core::Vector3Double& vector) noexcept {
    return {vector.coordinateX, vector.coordinateY, vector.coordinateZ};
}

[[nodiscard]] inline double hashColumnUnitFraction(std::uint64_t seed, std::uint32_t columnIndex,
                                                   std::uint64_t salt) noexcept {
    std::uint64_t mixed = seed ^ (static_cast<std::uint64_t>(columnIndex) * 0xD6E8FEB86659FD93ULL) ^ salt;
    mixed += 0x9E3779B97F4A7C15ULL;
    mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
    mixed ^= mixed >> 31U;
    return static_cast<double>(mixed >> 11U) * (1.0 / static_cast<double>(1ULL << 53U));
}

[[nodiscard]] inline glm::dvec3 projectUnitTangentVector(const glm::dvec3& vector, const glm::dvec3& normalUnit,
                                                         const glm::dvec3& fallbackUnit) noexcept {
    const glm::dvec3 tangent = vector - normalUnit * glm::dot(vector, normalUnit);
    const double length = glm::length(tangent);
    if (length > 1.0e-9) {
        return tangent / length;
    }
    const glm::dvec3 fallbackTangent = fallbackUnit - normalUnit * glm::dot(fallbackUnit, normalUnit);
    const double fallbackLength = glm::length(fallbackTangent);
    return fallbackLength > 1.0e-9 ? (fallbackTangent / fallbackLength) : glm::dvec3{1.0, 0.0, 0.0};
}

[[nodiscard]] inline double computeLogarithmicRateScale(double ratePerSecond, double floorRatePerSecond,
                                                        double decadesSpan) noexcept {
    if (!(ratePerSecond > floorRatePerSecond)) {
        return 0.0;
    }
    return std::clamp(std::log10(ratePerSecond / floorRatePerSecond) / decadesSpan, 0.0, 1.0);
}

[[nodiscard]] inline ColumnNeighborhoodMetrics measureColumnNeighborhood(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint32_t columnIndex, double planetRadiusMeters,
    std::span<const double> columnElevationsMeters, std::span<const double> columnTemperaturesKelvin) noexcept {
    ColumnNeighborhoodMetrics metrics{};
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    if (neighborCount == 0U) {
        return metrics;
    }
    const glm::dvec3 normalUnit = toDoubleVector3(grid.cellDirections[columnIndex]);
    const double centerElevation = columnElevationsMeters[columnIndex];
    const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
    const double inverseAreaRadius =
        (solidAngle > 0.0 && planetRadiusMeters > 0.0) ? (1.0 / (solidAngle * planetRadiusMeters)) : 0.0;

    double elevationSum = 0.0;
    double temperatureSum = 0.0;
    glm::dvec3 gradientAccumulator{0.0, 0.0, 0.0};
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[columnIndex][slot];
        const std::int8_t edgeSign = grid.cellIncidentEdgeSigns[columnIndex][slot];
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t neighborIndex = (edgeSign > 0) ? edge.secondCellIndex : edge.firstCellIndex;
        const double neighborElevation = columnElevationsMeters[neighborIndex];
        elevationSum += neighborElevation;
        metrics.neighborMaximumElevationMeters = std::max(metrics.neighborMaximumElevationMeters, neighborElevation);
        if (neighborIndex < columnTemperaturesKelvin.size()) {
            temperatureSum += columnTemperaturesKelvin[neighborIndex];
        }
        metrics.minimumNeighborArcRadians = std::min(metrics.minimumNeighborArcRadians, edge.centerArcRadians);

        const glm::dvec3 outwardTangent =
            toDoubleVector3(edgeSign > 0 ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond);
        const double midpointDelta = 0.5 * (neighborElevation - centerElevation);
        gradientAccumulator += outwardTangent * (edge.edgeArcRadians * midpointDelta * inverseAreaRadius);
    }

    const double inverseCount = 1.0 / static_cast<double>(neighborCount);
    metrics.neighborMeanElevationMeters = elevationSum * inverseCount;
    metrics.neighborMeanTemperatureKelvin = temperatureSum * inverseCount;
    metrics.elevationGradientTangent = gradientAccumulator - normalUnit * glm::dot(gradientAccumulator, normalUnit);
    metrics.elevationSlopeMagnitude = glm::length(metrics.elevationGradientTangent);
    return metrics;
}

} // namespace derivean::engine::tectonicRelief
