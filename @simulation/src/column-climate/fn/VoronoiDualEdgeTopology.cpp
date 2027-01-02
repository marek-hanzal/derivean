// Cohesive Voronoi dual-edge climate topology cache builder (271 lines): precomputes per-grid dual lengths, tangent
// bases, and static latitude Hadley/Ferrel/snowfall weights once per VoronoiSphereGrid.
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::simulation::columnClimate {
namespace {

void populateDualEdgeGeometry(const world::voronoiSphere::VoronoiSphereGrid& grid, VoronoiDualEdgeTopology& topology) {
    const std::size_t edgeCount = grid.edges.size();
    topology.edges.resize(edgeCount);

    constexpr std::uint32_t invalidTriangleIndex = std::numeric_limits<std::uint32_t>::max();
    std::vector<std::uint32_t> firstTriangle(edgeCount, invalidTriangleIndex);
    std::vector<std::uint32_t> secondTriangle(edgeCount, invalidTriangleIndex);

    const auto triangleCount = static_cast<std::uint32_t>(grid.triangles.size());
    for (std::uint32_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        const auto& vertices = grid.triangles[triangleIndex].vertexIndices;
        for (std::uint32_t edgeSlot = 0U; edgeSlot < 3U; ++edgeSlot) {
            const std::uint32_t firstVertex = std::min(vertices[edgeSlot], vertices[(edgeSlot + 1U) % 3U]);
            const std::uint32_t secondVertex = std::max(vertices[edgeSlot], vertices[(edgeSlot + 1U) % 3U]);
            const std::uint8_t incidentCount = grid.cellPolygonVertexCounts[firstVertex];
            for (std::uint8_t slot = 0U; slot < incidentCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[firstVertex][slot];
                const auto& edge = grid.edges[edgeIndex];
                if (edge.firstCellIndex == firstVertex && edge.secondCellIndex == secondVertex) {
                    if (firstTriangle[edgeIndex] == invalidTriangleIndex) {
                        firstTriangle[edgeIndex] = triangleIndex;
                    } else if (secondTriangle[edgeIndex] == invalidTriangleIndex &&
                               firstTriangle[edgeIndex] != triangleIndex) {
                        secondTriangle[edgeIndex] = triangleIndex;
                    }
                    break;
                }
            }
        }
    }

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t triangleAlpha = firstTriangle[edgeIndex];
        const std::uint32_t triangleBeta = secondTriangle[edgeIndex];
        if (triangleAlpha == invalidTriangleIndex || triangleBeta == invalidTriangleIndex) {
            continue;
        }
        const core::Vector3Double& centerAlpha = grid.triangles[triangleAlpha].circumcenterDirection;
        const core::Vector3Double& centerBeta = grid.triangles[triangleBeta].circumcenterDirection;
        const core::Vector3Double cellChord =
            core::subtractVectors(grid.cellDirections[edge.secondCellIndex], grid.cellDirections[edge.firstCellIndex]);
        const core::Vector3Double counterClockwiseHint = core::computeCrossProduct(edge.midpointDirection, cellChord);
        const core::Vector3Double edgeChord = core::subtractVectors(centerBeta, centerAlpha);
        const bool alphaToBetaIsCounterClockwise = core::computeDotProduct(counterClockwiseHint, edgeChord) >= 0.0;

        const std::uint32_t startIndex = alphaToBetaIsCounterClockwise ? triangleAlpha : triangleBeta;
        const std::uint32_t endIndex = alphaToBetaIsCounterClockwise ? triangleBeta : triangleAlpha;
        const core::Vector3Double& startDirection = grid.triangles[startIndex].circumcenterDirection;
        const core::Vector3Double& endDirection = grid.triangles[endIndex].circumcenterDirection;
        const core::Vector3Double tangentVector = core::normalizeVector(
            core::projectOntoTangentPlane(core::subtractVectors(endDirection, startDirection), edge.midpointDirection));

        const double edgeMidpointAbsoluteSineLatitude =
            std::clamp(std::abs(0.5 * (grid.cellDirections[edge.firstCellIndex].coordinateY +
                                       grid.cellDirections[edge.secondCellIndex].coordinateY)),
                       0.0, 1.0);
        const double edgeLatitudeDegrees = std::asin(edgeMidpointAbsoluteSineLatitude) * (180.0 / std::numbers::pi);
        const double baroclinicScale =
            1.0 + baroclinicExtratropicalEddyDiffusivityBoost *
                      math::evaluateSmoothStep(baroclinicEddyLatitudeLowerDegrees, baroclinicEddyLatitudeUpperDegrees,
                                               edgeLatitudeDegrees);
        const double thermalBaroclinicScale =
            atmosphericThermalEddyTropicalScale +
            (atmosphericThermalEddyExtratropicalScale - atmosphericThermalEddyTropicalScale) *
                math::evaluateSmoothStep(atmosphericThermalEddyLatitudeLowerDegrees,
                                         atmosphericThermalEddyLatitudeUpperDegrees, edgeLatitudeDegrees);

        topology.edges[edgeIndex] = VoronoiDualEdgeGeometry{
            .counterClockwiseStartTriangleIndex = startIndex,
            .counterClockwiseEndTriangleIndex = endIndex,
            .counterClockwiseUnitTangent = tangentVector,
            .deltaSineLatitudeStartMinusEnd = startDirection.coordinateY - endDirection.coordinateY,
            .edgeLengthOverCenterDistance = edge.edgeArcRadians / std::max(edge.centerArcRadians, 1.0e-12),
            .baroclinicEdgeDiffusivityScale = baroclinicScale,
            .baroclinicThermalEdgeDiffusivityScale = thermalBaroclinicScale,
        };
    }
}

void populateCellOperatorWeights(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                 VoronoiDualEdgeTopology& topology) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    topology.cells.resize(cellCount);

    const auto* edgesData = grid.edges.data();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (static_cast<std::size_t>(cellIndex) + voronoiLargeEdgeGatherPrefetchLookahead < cellCount) {
            prefetchCellIncidentLargeEdgesLowLocality(
                grid, static_cast<std::size_t>(cellIndex) + voronoiLargeEdgeGatherPrefetchLookahead, edgesData);
        }
        auto& cellWeights = topology.cells[cellIndex];
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        cellWeights.neighborCount = neighborCount;
        const core::Vector3Double& centerDirection = grid.cellDirections[cellIndex];
        const core::Vector3Double& eastTangent = grid.cellEastTangents[cellIndex];
        const core::Vector3Double& northTangent = grid.cellNorthTangents[cellIndex];
        const double absoluteLatitudeDegrees =
            std::asin(std::clamp(std::abs(centerDirection.coordinateY), 0.0, 1.0)) * (180.0 / std::numbers::pi);
        cellWeights.absoluteLatitudeDegrees = absoluteLatitudeDegrees;
        const double intertropicalOffset = absoluteLatitudeDegrees / 12.0;
        const double stormTrackOffset = (absoluteLatitudeDegrees - 50.0) / 12.0;
        const double subtropicalOffset = (absoluteLatitudeDegrees - 27.0) / 7.5;
        const double hadleyAscent = 0.68 + 0.32 * std::exp(-0.5 * intertropicalOffset * intertropicalOffset) +
                                    0.28 * std::exp(-0.5 * stormTrackOffset * stormTrackOffset);
        const double polarTaper = 0.42 + 0.58 * (1.0 - math::evaluateSmoothStep(66.0, 86.0, absoluteLatitudeDegrees));
        cellWeights.hadleyAscentTimesPolarTaper = hadleyAscent * polarTaper;
        cellWeights.hadleySubtropicalSubsidenceWeight = 0.34 * std::exp(-0.5 * subtropicalOffset * subtropicalOffset);
        const double snowStormBeltOffset = (absoluteLatitudeDegrees - 52.0) / 28.0;
        const double snowTropicalBeltOffset = absoluteLatitudeDegrees / 18.0;
        cellWeights.snowfallLatitudeMoistureWeight =
            0.35 + 0.55 * std::exp(-0.5 * snowStormBeltOffset * snowStormBeltOffset) +
            0.40 * std::exp(-0.5 * snowTropicalBeltOffset * snowTropicalBeltOffset);

        double sumEastEast = 0.0;
        double sumEastNorth = 0.0;
        double sumNorthNorth = 0.0;
        std::array<double, 6U> deltaEastMeters{};
        std::array<double, 6U> deltaNorthMeters{};
        std::array<std::uint8_t, 6U> validNeighbor{};
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
            cellWeights.neighborCellIndices[slot] = neighborIndex < cellCount ? neighborIndex : cellIndex;
            if (neighborIndex >= cellCount) {
                continue;
            }
            validNeighbor[slot] = 1U;
            const core::Vector3Double chord =
                core::subtractVectors(grid.cellDirections[neighborIndex], centerDirection);
            const double deltaEast = core::computeDotProduct(chord, eastTangent) * planetRadiusMeters;
            const double deltaNorth = core::computeDotProduct(chord, northTangent) * planetRadiusMeters;
            deltaEastMeters[slot] = deltaEast;
            deltaNorthMeters[slot] = deltaNorth;
            sumEastEast += deltaEast * deltaEast;
            sumEastNorth += deltaEast * deltaNorth;
            sumNorthNorth += deltaNorth * deltaNorth;
        }
        const double gradientDeterminant = sumEastEast * sumNorthNorth - sumEastNorth * sumEastNorth;
        if (gradientDeterminant > 1.0e-12) {
            const double inverseDeterminant = 1.0 / gradientDeterminant;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                if (validNeighbor[slot] == 0U) {
                    continue;
                }
                cellWeights.gradientWeightEast[slot] =
                    (sumNorthNorth * deltaEastMeters[slot] - sumEastNorth * deltaNorthMeters[slot]) *
                    inverseDeterminant;
                cellWeights.gradientWeightNorth[slot] =
                    (sumEastEast * deltaNorthMeters[slot] - sumEastNorth * deltaEastMeters[slot]) * inverseDeterminant;
            }
        }

        double matrixEastEast = 0.0;
        double matrixEastNorth = 0.0;
        double matrixNorthNorth = 0.0;
        std::array<double, 6U> edgeFactorEast{};
        std::array<double, 6U> edgeFactorNorth{};
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const std::int8_t incidentSign = grid.cellIncidentEdgeSigns[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            cellWeights.incidentEdgeIndices[slot] = edgeIndex;
            const core::Vector3Double& outwardNormal =
                (incidentSign > 0) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
            const double normalEast = core::computeDotProduct(outwardNormal, eastTangent);
            const double normalNorth = core::computeDotProduct(outwardNormal, northTangent);
            const double edgeLengthMeters = std::max(edge.edgeArcRadians * planetRadiusMeters, 1.0e-12);
            const double centerDistanceMeters = std::max(edge.centerArcRadians * planetRadiusMeters, 1.0e-12);
            const double momentWeight = edgeLengthMeters * centerDistanceMeters;
            matrixEastEast += momentWeight * normalEast * normalEast;
            matrixEastNorth += momentWeight * normalEast * normalNorth;
            matrixNorthNorth += momentWeight * normalNorth * normalNorth;
            const double signedCenterDistance = static_cast<double>(incidentSign) * centerDistanceMeters;
            edgeFactorEast[slot] = signedCenterDistance * normalEast;
            edgeFactorNorth[slot] = signedCenterDistance * normalNorth;
        }
        const double transportDeterminant = matrixEastEast * matrixNorthNorth - matrixEastNorth * matrixEastNorth;
        if (transportDeterminant > 1.0e-12) {
            const double inverseDeterminant = 1.0 / transportDeterminant;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                cellWeights.fluxTransportWeightEast[slot] =
                    (matrixNorthNorth * edgeFactorEast[slot] - matrixEastNorth * edgeFactorNorth[slot]) *
                    inverseDeterminant;
                cellWeights.fluxTransportWeightNorth[slot] =
                    (matrixEastEast * edgeFactorNorth[slot] - matrixEastNorth * edgeFactorEast[slot]) *
                    inverseDeterminant;
            }
        }
    }
}

} // namespace

std::shared_ptr<const VoronoiDualEdgeTopology> acquireVoronoiDualEdgeTopology(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    return planetColumns::acquireCachedVoronoiGridGeometry<VoronoiDualEdgeTopology>(grid, [&]() {
        auto topology = std::make_shared<VoronoiDualEdgeTopology>();
        populateDualEdgeGeometry(grid, *topology);
        populateCellOperatorWeights(grid, *topology);
        return topology;
    });
}

void populateDualEdgeFluxesFromStreamfunction(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                              const VoronoiDualEdgeTopology& topology,
                                              std::span<const double> cellStreamfunction,
                                              std::span<const std::uint8_t> activeCellMask, double fluxScaleFactor,
                                              std::vector<double>& edgeFluxOut, core::WorkQueue* workQueue) {
    const std::size_t triangleCount = grid.triangles.size();
    scratchMemory::ScopedPooledVector<double> triangleStreamfunctionScratch(triangleCount);
    auto& triangleStreamfunction = triangleStreamfunctionScratch.get();
    triangleStreamfunction.assign(triangleCount, 0.0);
    double* triangleStreamfunctionData = triangleStreamfunction.data();
    const bool useMask = activeCellMask.size() == grid.totalCellCount;
    const std::size_t triangleChunkSize = planetColumns::chooseDeterministicColumnChunkSize(triangleCount);
    planetColumns::dispatchDeterministicChunks(
        triangleCount, triangleChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t triangleIndex = beginIndex; triangleIndex < endIndex; ++triangleIndex) {
                const auto& vertices = grid.triangles[triangleIndex].vertexIndices;
                if (useMask && (activeCellMask[vertices[0U]] == 0U || activeCellMask[vertices[1U]] == 0U ||
                                activeCellMask[vertices[2U]] == 0U)) {
                    continue;
                }
                triangleStreamfunctionData[triangleIndex] =
                    (cellStreamfunction[vertices[0U]] + cellStreamfunction[vertices[1U]] +
                     cellStreamfunction[vertices[2U]]) /
                    3.0;
            }
        });

    const std::size_t edgeCount = grid.edges.size();
    edgeFluxOut.resize(edgeCount);
    double* edgeFluxData = edgeFluxOut.data();
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t edgeIndex = beginIndex; edgeIndex < endIndex; ++edgeIndex) {
                const auto& dualEdge = topology.edges[edgeIndex];
                edgeFluxData[edgeIndex] =
                    fluxScaleFactor * (triangleStreamfunctionData[dualEdge.counterClockwiseStartTriangleIndex] -
                                       triangleStreamfunctionData[dualEdge.counterClockwiseEndTriangleIndex]);
            }
        });
}

} // namespace derivean::simulation::columnClimate
