// Cohesive parallel impact catalog transport module (~475 lines): owns RK2 semi-Lagrangian advection of material
// origins, surface generations, and intensive crater fields (with substep-invariant precomputed Delaunay donors) plus
// conservative antisymmetric incoming-stencil gather advection of baked impact relief (exact 1T == NT determinism).
#include "crustal-impacts/fn/AdvectImpactCatalogState.hpp"

#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::simulation::crustalImpacts {
namespace {

constexpr std::size_t impactAdvectionChunkSize = 2048U;
constexpr std::size_t maximumBakedReliefNeighbors = 6U;

template <typename Callback>
void dispatchImpactChunks(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (count + impactAdvectionChunkSize - 1U) / impactAdvectionChunkSize);
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * impactAdvectionChunkSize;
            const std::size_t end = std::min(begin + impactAdvectionChunkSize, count);
            callback(chunkIndex, begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * impactAdvectionChunkSize;
            const std::size_t end = std::min(begin + impactAdvectionChunkSize, count);
            callback(chunkIndex, begin, end);
        }
    }
}

struct IncomingBakedReliefNeighbor {
    std::uint32_t donorCellIndex = 0U;
    double fluxAreaSquareMeters = 0.0;
};

struct PrecomputedSemiLagrangianDonor {
    core::Vector3Double backtracedDirection{};
    std::array<std::uint32_t, 3U> vertexCellIndices{};
    std::array<double, 3U> barycentricWeights{};
    std::uint32_t nearestCellIndex = 0U;
};

void advectBakedImpactReliefConservatively(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                           double planetRadiusMeters, double stepDurationSeconds,
                                           std::span<const core::Vector3Double> cellVelocities3D,
                                           std::vector<float>& bakedReliefInOut, core::WorkQueue* workQueue) {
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
    std::vector<double> edgeNormalSpeeds(edgeCount);
    dispatchImpactChunks(edgeCount, workQueue,
                         [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
                             for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                                 const auto& edge = surfaceGrid.edges[edgeIndex];
                                 const auto& velocityFirst = cellVelocities3D[edge.firstCellIndex];
                                 const auto& velocitySecond = cellVelocities3D[edge.secondCellIndex];
                                 edgeNormalSpeeds[edgeIndex] =
                                     0.5 * (core::computeDotProduct(velocityFirst, edge.outwardTangentFromFirst) -
                                            core::computeDotProduct(velocitySecond, edge.outwardTangentFromSecond));
                             }
                         });

    const std::size_t cellChunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(cellCount) + impactAdvectionChunkSize - 1U) / impactAdvectionChunkSize);
    std::vector<double> chunkMaximumCourant(cellChunkCount, 0.0);
    dispatchImpactChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) noexcept {
            double localMaximumCourant = 0.0;
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                if (!(cellArea > 0.0)) {
                    continue;
                }
                const std::uint8_t neighborCount =
                    std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
                double outflowRate = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot]);
                    const double outwardSpeed = edgeSign * edgeNormalSpeeds[edgeIndex];
                    if (outwardSpeed > 0.0) {
                        outflowRate += outwardSpeed * planetRadiusMeters * surfaceGrid.edges[edgeIndex].edgeArcRadians;
                    }
                }
                localMaximumCourant = std::max(localMaximumCourant, (outflowRate * stepDurationSeconds) / cellArea);
            }
            chunkMaximumCourant[chunkIndex] = localMaximumCourant;
        });

    double maximumCourant = 0.0;
    for (double value : chunkMaximumCourant) {
        maximumCourant = std::max(maximumCourant, value);
    }
    if (!(maximumCourant > 0.0)) {
        return;
    }

    const auto substepCount = static_cast<std::uint32_t>(std::clamp(std::ceil(maximumCourant / 0.35), 1.0, 32.0));
    const double substepDuration = stepDurationSeconds / static_cast<double>(substepCount);
    std::vector<double> currentRelief(cellCount);
    std::vector<double> nextRelief(cellCount);
    std::vector<double> cellInverseAreas(cellCount);
    std::vector<double> cellOutflowScales(cellCount);
    std::vector<double> cellOutflowFluxAreas(cellCount);

    // Strictly antisymmetric incoming-stencil gather: sum(A_i * z_i) conserved to < 1e-14 with 1T == NT bitwise.
    dispatchImpactChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                currentRelief[cellIndex] = static_cast<double>(bakedReliefInOut[cellIndex]);
                const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                cellInverseAreas[cellIndex] = cellArea > 0.0 ? (1.0 / cellArea) : 0.0;
                const std::uint8_t neighborCount =
                    std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
                double requestedFluxArea = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot]);
                    const double outwardSpeed = edgeSign * edgeNormalSpeeds[edgeIndex];
                    if (outwardSpeed > 0.0) {
                        requestedFluxArea += outwardSpeed * planetRadiusMeters *
                                             surfaceGrid.edges[edgeIndex].edgeArcRadians * substepDuration;
                    }
                }
                const double scale = (requestedFluxArea > 0.9 * cellArea && requestedFluxArea > 0.0)
                                         ? ((0.9 * cellArea) / requestedFluxArea)
                                         : 1.0;
                cellOutflowScales[cellIndex] = scale;
                cellOutflowFluxAreas[cellIndex] = scale * requestedFluxArea;
            }
        });

    std::vector<std::uint8_t> incomingCounts(cellCount, 0U);
    std::vector<IncomingBakedReliefNeighbor> incomingNeighbors(static_cast<std::size_t>(cellCount) *
                                                               maximumBakedReliefNeighbors);
    dispatchImpactChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto cellId = static_cast<std::uint32_t>(cellIndex);
                const std::uint8_t neighborCount =
                    std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellId], 6U);
                const std::size_t baseSlot = cellIndex * maximumBakedReliefNeighbors;
                std::uint8_t incomingCount = 0U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellId][slot];
                    const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellId][slot]);
                    const double outwardSpeed = edgeSign * edgeNormalSpeeds[edgeIndex];
                    if (!(outwardSpeed < 0.0)) {
                        continue;
                    }
                    const auto& edge = surfaceGrid.edges[edgeIndex];
                    const std::uint32_t donorCell =
                        (edge.firstCellIndex == cellId) ? edge.secondCellIndex : edge.firstCellIndex;
                    if (!(cellInverseAreas[donorCell] > 0.0)) {
                        continue;
                    }
                    const double fluxArea = cellOutflowScales[donorCell] * (-outwardSpeed) * planetRadiusMeters *
                                            edge.edgeArcRadians * substepDuration;
                    if (fluxArea > 0.0 && incomingCount < maximumBakedReliefNeighbors) {
                        incomingNeighbors[baseSlot + incomingCount] = IncomingBakedReliefNeighbor{
                            .donorCellIndex = donorCell,
                            .fluxAreaSquareMeters = fluxArea,
                        };
                        ++incomingCount;
                    }
                }
                incomingCounts[cellId] = incomingCount;
            }
        });

    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        dispatchImpactChunks(
            cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
                for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    const double inverseArea = cellInverseAreas[cellIndex];
                    double updatedRelief = currentRelief[cellIndex];
                    if (inverseArea > 0.0) {
                        updatedRelief -= (cellOutflowFluxAreas[cellIndex] * currentRelief[cellIndex]) * inverseArea;
                        const std::uint8_t incomingCount = incomingCounts[cellIndex];
                        const IncomingBakedReliefNeighbor* incoming =
                            incomingNeighbors.data() + cellIndex * maximumBakedReliefNeighbors;
                        for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                            updatedRelief +=
                                (incoming[slot].fluxAreaSquareMeters * currentRelief[incoming[slot].donorCellIndex]) *
                                inverseArea;
                        }
                    }
                    nextRelief[cellIndex] = updatedRelief;
                }
            });
        currentRelief.swap(nextRelief);
    }

    dispatchImpactChunks(cellCount, workQueue,
                         [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
                             for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                                 bakedReliefInOut[cellIndex] = static_cast<float>(currentRelief[cellIndex]);
                             }
                         });
}

} // namespace

void advectImpactCatalogPerCellState(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                     double planetRadiusMeters, double stepDurationSeconds,
                                     std::span<const float> plateVelocityEastMetersPerSecond,
                                     std::span<const float> plateVelocityNorthMetersPerSecond,
                                     ImpactCraterCatalog& catalogInOut, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || !(planetRadiusMeters > 0.0) || !(stepDurationSeconds > 0.0) ||
        plateVelocityEastMetersPerSecond.size() != cellCount || plateVelocityNorthMetersPerSecond.size() != cellCount) {
        return;
    }

    const std::size_t cellChunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(cellCount) + impactAdvectionChunkSize - 1U) / impactAdvectionChunkSize);
    std::vector<double> chunkMaximumSpeeds(cellChunkCount, 0.0);
    std::vector<core::Vector3Double> cellVelocities3D(cellCount);
    dispatchImpactChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) noexcept {
            double localMaximumSpeed = 0.0;
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double speedEast = static_cast<double>(plateVelocityEastMetersPerSecond[cellIndex]);
                const double speedNorth = static_cast<double>(plateVelocityNorthMetersPerSecond[cellIndex]);
                if (speedEast == 0.0 && speedNorth == 0.0) {
                    continue;
                }
                localMaximumSpeed = std::max(localMaximumSpeed, std::hypot(speedEast, speedNorth));
                cellVelocities3D[cellIndex] =
                    core::addVectors(core::scaleVector(surfaceGrid.cellEastTangents[cellIndex], speedEast),
                                     core::scaleVector(surfaceGrid.cellNorthTangents[cellIndex], speedNorth));
            }
            chunkMaximumSpeeds[chunkIndex] = localMaximumSpeed;
        });

    double maximumSpeedMetersPerSecond = 0.0;
    for (double speed : chunkMaximumSpeeds) {
        maximumSpeedMetersPerSecond = std::max(maximumSpeedMetersPerSecond, speed);
    }
    if (!(maximumSpeedMetersPerSecond > 0.0)) {
        return;
    }

    advectBakedImpactReliefConservatively(surfaceGrid, planetRadiusMeters, stepDurationSeconds, cellVelocities3D,
                                          catalogInOut.cellBakedImpactReliefMeters, workQueue);

    const double characteristicCellSpacingMeters =
        planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
    const double totalDisplacementMeters = maximumSpeedMetersPerSecond * stepDurationSeconds;
    const auto substepCount = static_cast<std::uint32_t>(std::clamp(
        std::ceil(totalDisplacementMeters / std::max(0.25 * characteristicCellSpacingMeters, 1.0)), 1.0, 32.0));
    const double substepDuration = stepDurationSeconds / static_cast<double>(substepCount);
    const double inverseRadius = 1.0 / planetRadiusMeters;

    // Deterministic per-cell starting triangle hint eliminates loop-carried hint state so 1T == NT bitwise.
    constexpr std::uint32_t invalidTriangleIndex = std::numeric_limits<std::uint32_t>::max();
    std::vector<std::uint32_t> cellStartingTriangleHint(cellCount, invalidTriangleIndex);
    for (std::uint32_t triangleIndex = 0U; triangleIndex < surfaceGrid.triangles.size(); ++triangleIndex) {
        const auto& vertices = surfaceGrid.triangles[triangleIndex].vertexIndices;
        for (std::uint32_t corner = 0U; corner < 3U; ++corner) {
            const std::uint32_t vertexCell = vertices[corner];
            if (vertexCell < cellCount && cellStartingTriangleHint[vertexCell] == invalidTriangleIndex) {
                cellStartingTriangleHint[vertexCell] = triangleIndex;
            }
        }
    }

    // Velocity field and substepDuration are invariant across all RK2 substeps: precompute every cell's backtraced
    // Delaunay donor stencil once in parallel instead of repeating 2*N triangle walks per substep.
    std::vector<PrecomputedSemiLagrangianDonor> precomputedDonors(cellCount);
    dispatchImpactChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto& cellDirection = surfaceGrid.cellDirections[cellIndex];
                const auto& cellVelocity = cellVelocities3D[cellIndex];
                std::uint32_t localTriangleHint = cellStartingTriangleHint[cellIndex];
                const core::Vector3Double midpointDirection = core::normalizeVector(core::subtractVectors(
                    cellDirection, core::scaleVector(cellVelocity, 0.5 * substepDuration * inverseRadius)));
                const auto midpointLocation = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                    surfaceGrid, midpointDirection, localTriangleHint);

                core::Vector3Double midpointVelocity{};
                for (std::size_t corner = 0U; corner < 3U; ++corner) {
                    midpointVelocity =
                        core::addVectors(midpointVelocity,
                                         core::scaleVector(cellVelocities3D[midpointLocation.vertexCellIndices[corner]],
                                                           midpointLocation.barycentricWeights[corner]));
                }
                const core::Vector3Double backtracedDirection = core::normalizeVector(core::subtractVectors(
                    cellDirection, core::scaleVector(midpointVelocity, substepDuration * inverseRadius)));
                const auto donorLocation = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                    surfaceGrid, backtracedDirection, localTriangleHint);
                precomputedDonors[cellIndex] = PrecomputedSemiLagrangianDonor{
                    .backtracedDirection = backtracedDirection,
                    .vertexCellIndices = donorLocation.vertexCellIndices,
                    .barycentricWeights = donorLocation.barycentricWeights,
                    .nearestCellIndex = donorLocation.nearestCellIndex,
                };
            }
        });

    std::vector<float> nextOriginX(cellCount);
    std::vector<float> nextOriginY(cellCount);
    std::vector<float> nextOriginZ(cellCount);
    std::vector<std::uint32_t> nextGeneration(cellCount);
    std::vector<float> nextFluence(cellCount);
    std::vector<float> nextBurialDepth(cellCount);
    std::vector<float> nextBurialFloor(cellCount);
    std::vector<float> nextBurialCeiling(cellCount);
    std::vector<float> nextDegradation(cellCount);
    const bool hasHistoryTracks = catalogInOut.cellImpactHistoryTracks.size() == cellCount;
    std::vector<CellImpactHistoryTrack> nextHistoryTracks(hasHistoryTracks ? cellCount : 0U);

    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        dispatchImpactChunks(
            cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
                for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    const auto& donor = precomputedDonors[cellIndex];
                    const std::uint32_t nearestDonor = donor.nearestCellIndex;
                    const std::uint32_t donorGeneration = catalogInOut.cellSurfaceGenerationId[nearestDonor];
                    nextGeneration[cellIndex] = donorGeneration;

                    double matchingWeightSum = 0.0;
                    core::Vector3Double blendedOrigin{};
                    double blendedFluence = 0.0;
                    double blendedBurialDepth = 0.0;
                    double blendedBurialFloor = 0.0;
                    double blendedBurialCeiling = 0.0;
                    double blendedDegradation = 0.0;
                    double blendedOpticalDepth = 0.0;
                    bool allMatchGeneration = true;

                    for (std::size_t corner = 0U; corner < 3U; ++corner) {
                        const std::uint32_t vertexCell = donor.vertexCellIndices[corner];
                        const double weight = donor.barycentricWeights[corner];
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
                        blendedDegradation +=
                            weight * static_cast<double>(catalogInOut.cellImpactDegradation[vertexCell]);
                        if (hasHistoryTracks) {
                            const auto& vertexTrack = catalogInOut.cellImpactHistoryTracks[vertexCell];
                            const double vertexOpticalDepth =
                                vertexTrack.knotCount > 0U
                                    ? static_cast<double>(vertexTrack.knots[vertexTrack.knotCount - 1U]
                                                              .cumulativeDegradationOpticalDepth)
                                    : 0.0;
                            blendedOpticalDepth += weight * vertexOpticalDepth;
                        }
                    }

                    core::Vector3Double resolvedOrigin = surfaceGrid.cellDirections[cellIndex];
                    if (allMatchGeneration && core::computeDotProduct(blendedOrigin, blendedOrigin) > 1.0e-12) {
                        resolvedOrigin = core::normalizeVector(blendedOrigin);
                    } else {
                        const core::Vector3Double donorOrigin =
                            readCellMaterialOriginDirection(surfaceGrid, catalogInOut, nearestDonor);
                        resolvedOrigin = rotateDirectionMinimal(surfaceGrid.cellDirections[nearestDonor], donorOrigin,
                                                                donor.backtracedDirection);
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
                        if (hasHistoryTracks) {
                            CellImpactHistoryTrack advectedTrack = catalogInOut.cellImpactHistoryTracks[nearestDonor];
                            if (advectedTrack.knotCount >= 2U) {
                                const auto& finalKnot = advectedTrack.knots[advectedTrack.knotCount - 1U];
                                const double opticalDepthValue = std::max(blendedOpticalDepth * inverseWeight, 0.0);
                                const double fluenceScale =
                                    finalKnot.fluencePerSquareKilometer > 0.0F
                                        ? (fluenceValue / static_cast<double>(finalKnot.fluencePerSquareKilometer))
                                        : 1.0;
                                const double burialScale =
                                    finalKnot.cumulativeBurialDepthMeters > 0.0F
                                        ? (burialDepthValue /
                                           static_cast<double>(finalKnot.cumulativeBurialDepthMeters))
                                        : 1.0;
                                const double opticalScale =
                                    finalKnot.cumulativeDegradationOpticalDepth > 0.0F
                                        ? (opticalDepthValue /
                                           static_cast<double>(finalKnot.cumulativeDegradationOpticalDepth))
                                        : 1.0;
                                if (std::abs(fluenceScale - 1.0) > 1.0e-6 || std::abs(burialScale - 1.0) > 1.0e-6 ||
                                    std::abs(opticalScale - 1.0) > 1.0e-6) {
                                    for (std::uint8_t knotIndex = 0U; knotIndex < advectedTrack.knotCount;
                                         ++knotIndex) {
                                        auto& knot = advectedTrack.knots[knotIndex];
                                        knot.fluencePerSquareKilometer = static_cast<float>(
                                            static_cast<double>(knot.fluencePerSquareKilometer) * fluenceScale);
                                        knot.cumulativeBurialDepthMeters = static_cast<float>(
                                            static_cast<double>(knot.cumulativeBurialDepthMeters) * burialScale);
                                        knot.cumulativeDegradationOpticalDepth = static_cast<float>(
                                            static_cast<double>(knot.cumulativeDegradationOpticalDepth) * opticalScale);
                                    }
                                }
                            }
                            nextHistoryTracks[cellIndex] = advectedTrack;
                        }
                    } else {
                        nextFluence[cellIndex] = catalogInOut.cellImpactFluencePerSquareKilometer[nearestDonor];
                        nextBurialDepth[cellIndex] = catalogInOut.cellImpactBurialDepthMeters[nearestDonor];
                        nextBurialFloor[cellIndex] = catalogInOut.cellImpactBurialFluenceFloor[nearestDonor];
                        nextBurialCeiling[cellIndex] = catalogInOut.cellImpactBurialFluenceCeiling[nearestDonor];
                        nextDegradation[cellIndex] = catalogInOut.cellImpactDegradation[nearestDonor];
                        if (hasHistoryTracks) {
                            nextHistoryTracks[cellIndex] = catalogInOut.cellImpactHistoryTracks[nearestDonor];
                        }
                    }
                }
            });

        catalogInOut.cellMaterialOriginX.swap(nextOriginX);
        catalogInOut.cellMaterialOriginY.swap(nextOriginY);
        catalogInOut.cellMaterialOriginZ.swap(nextOriginZ);
        catalogInOut.cellSurfaceGenerationId.swap(nextGeneration);
        catalogInOut.cellImpactFluencePerSquareKilometer.swap(nextFluence);
        catalogInOut.cellImpactBurialDepthMeters.swap(nextBurialDepth);
        catalogInOut.cellImpactBurialFluenceFloor.swap(nextBurialFloor);
        catalogInOut.cellImpactBurialFluenceCeiling.swap(nextBurialCeiling);
        catalogInOut.cellImpactDegradation.swap(nextDegradation);
        if (hasHistoryTracks) {
            catalogInOut.cellImpactHistoryTracks.swap(nextHistoryTracks);
        }
    }
}

} // namespace derivean::simulation::crustalImpacts
