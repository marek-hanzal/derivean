#include "planetary-autopsy/PlanetaryMorphometryMetrics.hpp"

#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::test::planetaryAutopsy {

ContinentCoastlineMetrics computeContinentCoastlineMetrics(const simulation::planetColumns::PlanetColumns& columns,
                                                           const surfaceExplorer::PlanetarySurfaceRelief& relief) {
    ContinentCoastlineMetrics metrics{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return metrics;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double seaLevelMeters = resolveAutopsyReferenceSeaLevelMeters(relief);
    const double sphereAreaSquareMeters = 4.0 * std::numbers::pi * grid.planetRadiusMeters * grid.planetRadiusMeters;

    std::vector<std::uint8_t> isDryLand(cellCount, 0U);
    std::uint32_t dryLandCellCount = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double relativeElevation = columns.elevationMeters[cellIndex] - seaLevelMeters;
        const double waterDepth = relief.hasAuthoritativeSurfaceWater
                                      ? static_cast<double>(relief.hydrosphere.cellWaterDepthMeters[cellIndex])
                                      : 0.0;
        const bool isDry = waterDepth <= 0.05 && (!relief.hasAuthoritativeSurfaceWater || relativeElevation >= -0.5);
        isDryLand[cellIndex] = isDry ? 1U : 0U;
        dryLandCellCount += isDry ? 1U : 0U;
    }
    if (static_cast<double>(dryLandCellCount) < 0.02 * static_cast<double>(cellCount)) {
        // Early Archean ocean worlds: evaluate felsic continental crust platforms (>= 10 km) directly so
        // circular proto-continent blobs and ring subduction are still detected quantitatively before emergence.
        metrics.measuredOnFelsicPlatforms = true;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            isDryLand[cellIndex] = columns.felsicThicknessMeters[cellIndex] >= 10'000.0 ? 1U : 0U;
        }
    }

    std::vector<std::uint8_t> visited(cellCount, 0U);
    std::vector<std::uint8_t> isMajorContinentCell(cellCount, 0U);
    std::vector<std::uint32_t> traversalQueue;
    traversalQueue.reserve(cellCount / 4U);
    double weightedQuotientSum = 0.0;
    double majorAreaSum = 0.0;
    double weightedDomeRadialitySum = 0.0;
    double domeRadialityAreaSum = 0.0;
    const bool hasTopographicGradients = relief.processFields.valid &&
                                         relief.processFields.deformation.topographicGradientEast.size() == cellCount &&
                                         relief.processFields.deformation.topographicGradientNorth.size() == cellCount;
    metrics.minimumMajorIsoperimetricQuotient = 1.0;

    for (std::uint32_t seedCell = 0U; seedCell < cellCount; ++seedCell) {
        if (isDryLand[seedCell] == 0U || visited[seedCell] != 0U) {
            continue;
        }
        visited[seedCell] = 1U;
        traversalQueue.clear();
        traversalQueue.push_back(seedCell);
        double componentArea = 0.0;
        double componentPerimeter = 0.0;
        glm::dvec3 centroidSum{0.0, 0.0, 0.0};
        for (std::size_t queueOffset = 0U; queueOffset < traversalQueue.size(); ++queueOffset) {
            const std::uint32_t currentCell = traversalQueue[queueOffset];
            const double cellArea = grid.cellAreasSquareMeters[currentCell];
            componentArea += cellArea;
            const auto& cellDirection = grid.cellDirections[currentCell];
            centroidSum +=
                cellArea * glm::dvec3{cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ};
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[currentCell];
            for (std::uint8_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
                const auto& edge = grid.edges[grid.cellIncidentEdgeIndices[currentCell][neighborSlot]];
                const std::uint32_t neighborCell =
                    edge.firstCellIndex == currentCell ? edge.secondCellIndex : edge.firstCellIndex;
                if (neighborCell >= cellCount) {
                    continue;
                }
                if (isDryLand[neighborCell] == 0U) {
                    componentPerimeter += edge.edgeLengthMeters;
                } else if (visited[neighborCell] == 0U) {
                    visited[neighborCell] = 1U;
                    traversalQueue.push_back(neighborCell);
                }
            }
        }
        ++metrics.connectedLandmassCount;
        const double areaFraction = componentArea / std::max(sphereAreaSquareMeters, 1.0);
        metrics.largestContinentAreaFraction = std::max(metrics.largestContinentAreaFraction, areaFraction);
        if (areaFraction >= 0.005 && componentPerimeter > 1.0) {
            // Osserman (1978) spherical isoperimetric quotient on discrete Voronoi cell boundaries (Cauchy-Crofton
            // discrete ceiling ~= (pi / 4)^2 ~= 0.617 for a smooth spherical cap; docs/credits.md).
            const double sphericalCorrection = std::max(1.0 - areaFraction, 1.0e-6);
            const double quotient = std::clamp((4.0 * std::numbers::pi * componentArea * sphericalCorrection) /
                                                   (componentPerimeter * componentPerimeter),
                                               0.0, 1.0);
            ++metrics.majorContinentCount;
            for (const std::uint32_t memberCell : traversalQueue) {
                isMajorContinentCell[memberCell] = 1U;
            }
            weightedQuotientSum += componentArea * quotient;
            majorAreaSum += componentArea;
            metrics.minimumMajorIsoperimetricQuotient = std::min(metrics.minimumMajorIsoperimetricQuotient, quotient);
            metrics.maximumMajorIsoperimetricQuotient = std::max(metrics.maximumMajorIsoperimetricQuotient, quotient);
            const double centroidLength = glm::length(centroidSum);
            if (hasTopographicGradients && centroidLength > 1.0e-9) {
                const glm::dvec3 centroidDirection = centroidSum / centroidLength;
                for (const std::uint32_t memberCell : traversalQueue) {
                    const auto& memberDirection = grid.cellDirections[memberCell];
                    const glm::dvec3 point{memberDirection.coordinateX, memberDirection.coordinateY,
                                           memberDirection.coordinateZ};
                    const glm::dvec3 towardCenter = centroidDirection - point * glm::dot(centroidDirection, point);
                    const double towardLength = glm::length(towardCenter);
                    const double gradientEast =
                        static_cast<double>(relief.processFields.deformation.topographicGradientEast[memberCell]);
                    const double gradientNorth =
                        static_cast<double>(relief.processFields.deformation.topographicGradientNorth[memberCell]);
                    const double gradientMagnitude = std::hypot(gradientEast, gradientNorth);
                    if (towardLength > 1.0e-4 && gradientMagnitude > 1.0e-5) {
                        const auto& eastVector = grid.cellEastTangents[memberCell];
                        const auto& northVector = grid.cellNorthTangents[memberCell];
                        const glm::dvec3 gradientUnit =
                            (gradientEast *
                                 glm::dvec3{eastVector.coordinateX, eastVector.coordinateY, eastVector.coordinateZ} +
                             gradientNorth * glm::dvec3{northVector.coordinateX, northVector.coordinateY,
                                                        northVector.coordinateZ}) /
                            gradientMagnitude;
                        const double alignment = glm::dot(gradientUnit, towardCenter / towardLength);
                        weightedDomeRadialitySum += grid.cellAreasSquareMeters[memberCell] * alignment;
                        domeRadialityAreaSum += grid.cellAreasSquareMeters[memberCell];
                    }
                }
            }
        }
    }
    metrics.areaWeightedIsoperimetricQuotient = majorAreaSum > 0.0 ? (weightedQuotientSum / majorAreaSum) : 0.0;
    metrics.continentalDomeRadialityIndex =
        domeRadialityAreaSum > 0.0 ? (weightedDomeRadialitySum / domeRadialityAreaSum) : 0.0;
    if (majorAreaSum <= 0.0) {
        metrics.minimumMajorIsoperimetricQuotient = 0.0;
    }

    detail::populateActiveMarginsAndCoastlineFractal(columns, relief, isDryLand, isMajorContinentCell, metrics);
    return metrics;
}

} // namespace derivean::engine::test::planetaryAutopsy
