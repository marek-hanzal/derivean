#include "planet-surface-map/fn/ComputeGlobeReliefGradients.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::render::world {
namespace {

[[nodiscard]] glm::dvec3 toDoubleVector(const core::Vector3Double& vector) noexcept {
    return glm::dvec3{vector.coordinateX, vector.coordinateY, vector.coordinateZ};
}

} // namespace

std::vector<glm::vec4> computeGlobeReliefGradients(const derivean::world::voronoiSphere::VoronoiSphereGrid& grid,
                                                   double meanSurfaceRadiusMeters,
                                                   std::span<const double> surfaceElevationsMeters) {
    const std::size_t cellCount = grid.totalCellCount;
    std::vector<glm::vec4> gradients(cellCount, glm::vec4{0.0f});
    if (cellCount == 0U || surfaceElevationsMeters.size() != cellCount || !(meanSurfaceRadiusMeters > 0.0)) {
        return gradients;
    }

    // Resolution-consistent cartographic slope exaggeration (Horn 1981, see docs/credits.md):
    // scales planetary-scale Voronoi slopes so kilometer-scale mountains, continents, and rifts show clear
    // matte 3D relief from orbit while remaining strictly zero on uniform elevations.
    const double characteristicCellSpacingMeters =
        meanSurfaceRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
    const double reliefSlopeExaggeration = std::clamp(characteristicCellSpacingMeters / 14000.0, 4.0, 30.0);
    constexpr double maximumEffectiveSlope = 1.35;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const glm::dvec3 normalUnit = glm::normalize(toDoubleVector(grid.cellDirections[cellIndex]));
        const glm::dvec3 eastUnit = toDoubleVector(grid.cellEastTangents[cellIndex]);
        const glm::dvec3 northUnit = toDoubleVector(grid.cellNorthTangents[cellIndex]);
        const double centerElevationMeters = surfaceElevationsMeters[cellIndex];
        const std::uint32_t neighborCount = std::min<std::uint32_t>(grid.cellPolygonVertexCounts[cellIndex], 6U);

        double matrixEastEast = 0.0;
        double matrixEastNorth = 0.0;
        double matrixNorthNorth = 0.0;
        double rightHandEast = 0.0;
        double rightHandNorth = 0.0;

        for (std::uint32_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            if (edgeIndex >= grid.edges.size()) {
                continue;
            }
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t neighborIndex =
                edge.firstCellIndex == cellIndex ? edge.secondCellIndex : edge.firstCellIndex;
            if (neighborIndex >= cellCount) {
                continue;
            }
            const glm::dvec3 neighborUnit = glm::normalize(toDoubleVector(grid.cellDirections[neighborIndex]));
            const glm::dvec3 tangentOffsetMeters =
                meanSurfaceRadiusMeters * (neighborUnit - normalUnit * glm::dot(neighborUnit, normalUnit));
            const double offsetEastMeters = glm::dot(tangentOffsetMeters, eastUnit);
            const double offsetNorthMeters = glm::dot(tangentOffsetMeters, northUnit);
            const double squaredDistanceMeters =
                offsetEastMeters * offsetEastMeters + offsetNorthMeters * offsetNorthMeters;
            if (!(squaredDistanceMeters > 1.0)) {
                continue;
            }
            const double weight = 1.0 / squaredDistanceMeters;
            const double deltaElevationMeters = surfaceElevationsMeters[neighborIndex] - centerElevationMeters;
            matrixEastEast += weight * offsetEastMeters * offsetEastMeters;
            matrixEastNorth += weight * offsetEastMeters * offsetNorthMeters;
            matrixNorthNorth += weight * offsetNorthMeters * offsetNorthMeters;
            rightHandEast += weight * offsetEastMeters * deltaElevationMeters;
            rightHandNorth += weight * offsetNorthMeters * deltaElevationMeters;
        }

        const double determinant = matrixEastEast * matrixNorthNorth - matrixEastNorth * matrixEastNorth;
        glm::dvec3 finalGradient{0.0};
        if (determinant > 1.0e-18) {
            const double slopeEast =
                (matrixNorthNorth * rightHandEast - matrixEastNorth * rightHandNorth) / determinant;
            const double slopeNorth = (matrixEastEast * rightHandNorth - matrixEastNorth * rightHandEast) / determinant;
            const glm::dvec3 rawGradient = slopeEast * eastUnit + slopeNorth * northUnit;
            const glm::dvec3 scaledGradient = reliefSlopeExaggeration * rawGradient;
            const double scaledMagnitude = glm::length(scaledGradient);
            if (scaledMagnitude > 0.0) {
                const double normalizedRatio = scaledMagnitude / maximumEffectiveSlope;
                finalGradient = scaledGradient / std::sqrt(1.0 + normalizedRatio * normalizedRatio);
            }
        }

        gradients[cellIndex] = glm::vec4{
            static_cast<float>(finalGradient.x),
            static_cast<float>(finalGradient.y),
            static_cast<float>(finalGradient.z),
            static_cast<float>(centerElevationMeters),
        };
    }

    return gradients;
}

} // namespace derivean::render::world
