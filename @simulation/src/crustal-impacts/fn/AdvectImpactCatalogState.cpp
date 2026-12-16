// Cohesive impact catalog transport module (~270 lines): owns RK2 semi-Lagrangian advection of material origins,
// surface generations, and intensive crater fields plus conservative antisymmetric advection of baked impact relief.
#include "crustal-impacts/fn/AdvectImpactCatalogState.hpp"

#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::simulation::crustalImpacts {
namespace {

void advectBakedImpactReliefConservatively(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                           double planetRadiusMeters, double stepDurationSeconds,
                                           std::span<const core::Vector3Double> cellVelocities3D,
                                           std::vector<float>& bakedReliefInOut) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (bakedReliefInOut.size() != cellCount) {
        return;
    }
    const bool anyBakedRelief = std::ranges::any_of(bakedReliefInOut, [](float value) noexcept {
        return value != 0.0F;
    });
    if (!anyBakedRelief) {
        return;
    }

    const std::size_t edgeCount = surfaceGrid.edges.size();
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    std::vector<double> edgeNormalSpeeds(edgeCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = surfaceGrid.edges[edgeIndex];
        const auto& velocityFirst = cellVelocities3D[edge.firstCellIndex];
        const auto& velocitySecond = cellVelocities3D[edge.secondCellIndex];
        edgeNormalSpeeds[edgeIndex] = 0.5 * (core::computeDotProduct(velocityFirst, edge.outwardTangentFromFirst) -
                                             core::computeDotProduct(velocitySecond, edge.outwardTangentFromSecond));
    }

    double maximumCourant = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        if (!(cellArea > 0.0)) {
            continue;
        }
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
        double outflowRate = 0.0;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
            const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot]);
            const double outwardSpeed = edgeSign * edgeNormalSpeeds[edgeIndex];
            if (outwardSpeed > 0.0) {
                outflowRate += outwardSpeed * planetRadiusMeters * surfaceGrid.edges[edgeIndex].edgeArcRadians;
            }
        }
        maximumCourant = std::max(maximumCourant, (outflowRate * stepDurationSeconds) / cellArea);
    }
    if (!(maximumCourant > 0.0)) {
        return;
    }

    const auto substepCount = static_cast<std::uint32_t>(std::clamp(std::ceil(maximumCourant / 0.35), 1.0, 32.0));
    const double substepDuration = stepDurationSeconds / static_cast<double>(substepCount);
    std::vector<double> currentRelief(cellCount, 0.0);
    std::vector<double> nextRelief(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        currentRelief[cellIndex] = static_cast<double>(bakedReliefInOut[cellIndex]);
    }

    // Strictly antisymmetric edge-flux conservative upwind update: sum(A_i * z_i) conserved to < 1e-14.
    std::vector<double> cellOutflowScales(cellCount, 1.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
        double requestedFluxArea = 0.0;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
            const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot]);
            const double outwardSpeed = edgeSign * edgeNormalSpeeds[edgeIndex];
            if (outwardSpeed > 0.0) {
                requestedFluxArea +=
                    outwardSpeed * planetRadiusMeters * surfaceGrid.edges[edgeIndex].edgeArcRadians * substepDuration;
            }
        }
        cellOutflowScales[cellIndex] = (requestedFluxArea > 0.9 * cellArea && requestedFluxArea > 0.0)
                                           ? ((0.9 * cellArea) / requestedFluxArea)
                                           : 1.0;
    }

    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        nextRelief = currentRelief;
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const double speed = edgeNormalSpeeds[edgeIndex];
            if (speed == 0.0) {
                continue;
            }
            const auto& edge = surfaceGrid.edges[edgeIndex];
            const std::uint32_t donorCell = speed > 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            const std::uint32_t receiverCell = speed > 0.0 ? edge.secondCellIndex : edge.firstCellIndex;
            const double edgeLength = planetRadiusMeters * edge.edgeArcRadians;
            const double fluxArea = cellOutflowScales[donorCell] * std::abs(speed) * edgeLength * substepDuration;
            const double transferredVolume = fluxArea * currentRelief[donorCell];
            const double donorArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[donorCell];
            const double receiverArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[receiverCell];
            if (donorArea > 0.0 && receiverArea > 0.0) {
                nextRelief[donorCell] -= transferredVolume / donorArea;
                nextRelief[receiverCell] += transferredVolume / receiverArea;
            }
        }
        currentRelief.swap(nextRelief);
    }

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        bakedReliefInOut[cellIndex] = static_cast<float>(currentRelief[cellIndex]);
    }
}

} // namespace

void advectImpactCatalogPerCellState(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                     double planetRadiusMeters, double stepDurationSeconds,
                                     std::span<const float> plateVelocityEastMetersPerSecond,
                                     std::span<const float> plateVelocityNorthMetersPerSecond,
                                     ImpactCraterCatalog& catalogInOut) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || !(planetRadiusMeters > 0.0) || !(stepDurationSeconds > 0.0) ||
        plateVelocityEastMetersPerSecond.size() != cellCount || plateVelocityNorthMetersPerSecond.size() != cellCount) {
        return;
    }

    double maximumSpeedMetersPerSecond = 0.0;
    std::vector<core::Vector3Double> cellVelocities3D(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double speedEast = static_cast<double>(plateVelocityEastMetersPerSecond[cellIndex]);
        const double speedNorth = static_cast<double>(plateVelocityNorthMetersPerSecond[cellIndex]);
        if (speedEast == 0.0 && speedNorth == 0.0) {
            continue;
        }
        maximumSpeedMetersPerSecond = std::max(maximumSpeedMetersPerSecond, std::hypot(speedEast, speedNorth));
        cellVelocities3D[cellIndex] =
            core::addVectors(core::scaleVector(surfaceGrid.cellEastTangents[cellIndex], speedEast),
                             core::scaleVector(surfaceGrid.cellNorthTangents[cellIndex], speedNorth));
    }
    if (!(maximumSpeedMetersPerSecond > 0.0)) {
        return;
    }

    advectBakedImpactReliefConservatively(surfaceGrid, planetRadiusMeters, stepDurationSeconds, cellVelocities3D,
                                          catalogInOut.cellBakedImpactReliefMeters);

    const double characteristicCellSpacingMeters =
        planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
    const double totalDisplacementMeters = maximumSpeedMetersPerSecond * stepDurationSeconds;
    const auto substepCount = static_cast<std::uint32_t>(std::clamp(
        std::ceil(totalDisplacementMeters / std::max(0.25 * characteristicCellSpacingMeters, 1.0)), 1.0, 32.0));
    const double substepDuration = stepDurationSeconds / static_cast<double>(substepCount);
    const double inverseRadius = 1.0 / planetRadiusMeters;

    std::vector<float> nextOriginX(cellCount, 0.0F);
    std::vector<float> nextOriginY(cellCount, 0.0F);
    std::vector<float> nextOriginZ(cellCount, 0.0F);
    std::vector<std::uint32_t> nextGeneration(cellCount, 0U);
    std::vector<float> nextFluence(cellCount, 0.0F);
    std::vector<float> nextBurialDepth(cellCount, 0.0F);
    std::vector<float> nextBurialFloor(cellCount, 0.0F);
    std::vector<float> nextBurialCeiling(cellCount, 0.0F);
    std::vector<float> nextDegradation(cellCount, 0.0F);

    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& cellDirection = surfaceGrid.cellDirections[cellIndex];
            const auto& cellVelocity = cellVelocities3D[cellIndex];
            const core::Vector3Double midpointDirection = core::normalizeVector(core::subtractVectors(
                cellDirection, core::scaleVector(cellVelocity, 0.5 * substepDuration * inverseRadius)));
            const auto midpointLocation =
                world::voronoiSphere::locateDelaunayBarycentricWithHint(surfaceGrid, midpointDirection, triangleHint);

            core::Vector3Double midpointVelocity{};
            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                midpointVelocity = core::addVectors(
                    midpointVelocity, core::scaleVector(cellVelocities3D[midpointLocation.vertexCellIndices[corner]],
                                                        midpointLocation.barycentricWeights[corner]));
            }
            const core::Vector3Double backtracedDirection = core::normalizeVector(core::subtractVectors(
                cellDirection, core::scaleVector(midpointVelocity, substepDuration * inverseRadius)));
            const auto donorLocation =
                world::voronoiSphere::locateDelaunayBarycentricWithHint(surfaceGrid, backtracedDirection, triangleHint);
            const std::uint32_t nearestDonor = donorLocation.nearestCellIndex;
            const std::uint32_t donorGeneration = catalogInOut.cellSurfaceGenerationId[nearestDonor];
            nextGeneration[cellIndex] = donorGeneration;

            double matchingWeightSum = 0.0;
            core::Vector3Double blendedOrigin{};
            double blendedFluence = 0.0;
            double blendedBurialDepth = 0.0;
            double blendedBurialFloor = 0.0;
            double blendedBurialCeiling = 0.0;
            double blendedDegradation = 0.0;
            bool allMatchGeneration = true;

            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                const std::uint32_t vertexCell = donorLocation.vertexCellIndices[corner];
                const double weight = donorLocation.barycentricWeights[corner];
                if (catalogInOut.cellSurfaceGenerationId[vertexCell] != donorGeneration) {
                    allMatchGeneration = false;
                    continue;
                }
                matchingWeightSum += weight;
                const core::Vector3Double vertexOrigin =
                    readCellMaterialOriginDirection(surfaceGrid, catalogInOut, vertexCell);
                blendedOrigin = core::addVectors(blendedOrigin, core::scaleVector(vertexOrigin, weight));
                blendedFluence +=
                    weight * static_cast<double>(catalogInOut.cellImpactFluencePerSquareKilometer[vertexCell]);
                blendedBurialDepth +=
                    weight * static_cast<double>(catalogInOut.cellImpactBurialDepthMeters[vertexCell]);
                blendedBurialFloor +=
                    weight * static_cast<double>(catalogInOut.cellImpactBurialFluenceFloor[vertexCell]);
                blendedBurialCeiling +=
                    weight * static_cast<double>(catalogInOut.cellImpactBurialFluenceCeiling[vertexCell]);
                blendedDegradation += weight * static_cast<double>(catalogInOut.cellImpactDegradation[vertexCell]);
            }

            core::Vector3Double resolvedOrigin = cellDirection;
            if (allMatchGeneration && core::computeDotProduct(blendedOrigin, blendedOrigin) > 1.0e-12) {
                resolvedOrigin = core::normalizeVector(blendedOrigin);
            } else {
                const core::Vector3Double donorOrigin =
                    readCellMaterialOriginDirection(surfaceGrid, catalogInOut, nearestDonor);
                resolvedOrigin =
                    rotateDirectionMinimal(surfaceGrid.cellDirections[nearestDonor], donorOrigin, backtracedDirection);
            }
            nextOriginX[cellIndex] = static_cast<float>(resolvedOrigin.coordinateX);
            nextOriginY[cellIndex] = static_cast<float>(resolvedOrigin.coordinateY);
            nextOriginZ[cellIndex] = static_cast<float>(resolvedOrigin.coordinateZ);

            if (matchingWeightSum > 1.0e-12) {
                const double inverseWeight = 1.0 / matchingWeightSum;
                const double fluenceValue = std::max(blendedFluence * inverseWeight, 0.0);
                const double burialDepthValue = std::max(blendedBurialDepth * inverseWeight, 0.0);
                const double ceilingValue = std::clamp(blendedBurialCeiling * inverseWeight, 0.0, fluenceValue);
                const double floorValue = std::clamp(blendedBurialFloor * inverseWeight, 0.0, ceilingValue);
                nextFluence[cellIndex] = static_cast<float>(fluenceValue);
                nextBurialDepth[cellIndex] = static_cast<float>(burialDepthValue);
                nextBurialFloor[cellIndex] = static_cast<float>(floorValue);
                nextBurialCeiling[cellIndex] = static_cast<float>(ceilingValue);
                nextDegradation[cellIndex] =
                    static_cast<float>(std::clamp(blendedDegradation * inverseWeight, 0.0, 1.0));
            } else {
                nextFluence[cellIndex] = catalogInOut.cellImpactFluencePerSquareKilometer[nearestDonor];
                nextBurialDepth[cellIndex] = catalogInOut.cellImpactBurialDepthMeters[nearestDonor];
                nextBurialFloor[cellIndex] = catalogInOut.cellImpactBurialFluenceFloor[nearestDonor];
                nextBurialCeiling[cellIndex] = catalogInOut.cellImpactBurialFluenceCeiling[nearestDonor];
                nextDegradation[cellIndex] = catalogInOut.cellImpactDegradation[nearestDonor];
            }
        }

        catalogInOut.cellMaterialOriginX.swap(nextOriginX);
        catalogInOut.cellMaterialOriginY.swap(nextOriginY);
        catalogInOut.cellMaterialOriginZ.swap(nextOriginZ);
        catalogInOut.cellSurfaceGenerationId.swap(nextGeneration);
        catalogInOut.cellImpactFluencePerSquareKilometer.swap(nextFluence);
        catalogInOut.cellImpactBurialDepthMeters.swap(nextBurialDepth);
        catalogInOut.cellImpactBurialFluenceFloor.swap(nextBurialFloor);
        catalogInOut.cellImpactBurialFluenceCeiling.swap(nextBurialCeiling);
        catalogInOut.cellImpactDegradation.swap(nextDegradation);
    }
}

} // namespace derivean::simulation::crustalImpacts
