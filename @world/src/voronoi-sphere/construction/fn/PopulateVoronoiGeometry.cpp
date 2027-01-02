#include "voronoi-sphere/construction/fn/PopulateVoronoiGeometry.hpp"

#include "vector/fn/SphericalGeometry.hpp"
#include "voronoi-sphere/construction/fn/ParallelChunkDispatch.hpp"
#include "voronoi-sphere/construction/fn/PopulateVoronoiDualEdges.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::world::voronoiSphere {

namespace {

constexpr std::size_t geometryParallelChunkSize = 4096U;

struct CellGeometryChunkMetrics {
    double minimumCellArea = std::numeric_limits<double>::max();
    double maximumCellArea = 0.0;
    double maximumCentroidOffsetMeters = 0.0;
};

} // namespace

void populateVoronoiGeometry(VoronoiSphereGrid& grid,
                             const std::vector<std::array<std::uint32_t, 6>>& orderedIncidentTriangles,
                             core::WorkQueue* workQueue) {
    const double planetRadiusMeters = grid.planetRadiusMeters;
    const double planetRadiusSquared = planetRadiusMeters * planetRadiusMeters;

    grid.cellEastTangents.resize(grid.totalCellCount);
    grid.cellNorthTangents.resize(grid.totalCellCount);
    grid.cellSolidAnglesSteradians.resize(grid.totalCellCount);
    grid.cellAreasSquareMeters.resize(grid.totalCellCount);
    grid.cellNormalIntegrals.resize(grid.totalCellCount);
    grid.cellInverseAreasPerSquareMeter.resize(grid.totalCellCount);
    grid.cellPolygonCornerDirections.resize(grid.totalCellCount);
    grid.cellNeighborIndices.assign(grid.totalCellCount, std::array<std::uint32_t, 6>{0U, 0U, 0U, 0U, 0U, 0U});

    const std::size_t cellChunkCount =
        (static_cast<std::size_t>(grid.totalCellCount) + geometryParallelChunkSize - 1U) / geometryParallelChunkSize;
    std::vector<CellGeometryChunkMetrics> cellChunkMetrics(std::max<std::size_t>(cellChunkCount, 1U));

    runParallelIndexChunks(
        workQueue, grid.totalCellCount, geometryParallelChunkSize, [&](std::size_t beginIndex, std::size_t endIndex) {
            CellGeometryChunkMetrics localMetrics{};
            for (std::size_t cellSlot = beginIndex; cellSlot < endIndex; ++cellSlot) {
                const auto cellIndex = static_cast<std::uint32_t>(cellSlot);
                const core::Vector3Double& centerDirection = grid.cellDirections[cellIndex];
                computeLocalEastNorthTangents(centerDirection, grid.cellEastTangents[cellIndex],
                                              grid.cellNorthTangents[cellIndex]);

                const std::uint8_t vertexCount = grid.cellPolygonVertexCounts[cellIndex];
                double polygonSolidAngle = 0.0;
                core::Vector3Double normalIntegral{};
                core::Vector3Double weightedCentroidSum{0.0, 0.0, 0.0};
                for (std::uint8_t cornerIndex = 0; cornerIndex < vertexCount; ++cornerIndex) {
                    const std::uint8_t nextCornerIndex = static_cast<std::uint8_t>((cornerIndex + 1U) % vertexCount);
                    const core::Vector3Double& cornerA =
                        grid.triangles[orderedIncidentTriangles[cellIndex][cornerIndex]].circumcenterDirection;
                    const core::Vector3Double& cornerB =
                        grid.triangles[orderedIncidentTriangles[cellIndex][nextCornerIndex]].circumcenterDirection;
                    grid.cellPolygonCornerDirections[cellIndex][cornerIndex] = cornerA;
                    normalIntegral = addVectors(normalIntegral, sphericalArcMoment(cornerA, cornerB));
                    const double subSolidAngle = computeSphericalTriangleSolidAngle(centerDirection, cornerA, cornerB);
                    polygonSolidAngle += subSolidAngle;
                    const core::Vector3Double subCentroid =
                        normalizeVector(addVectors(addVectors(centerDirection, cornerA), cornerB));
                    weightedCentroidSum = addVectors(weightedCentroidSum, scaleVector(subCentroid, subSolidAngle));
                }

                const core::Vector3Double exactAreaCentroid = normalizeVector(weightedCentroidSum);
                const double centroidOffsetMeters =
                    computeGreatCircleArcLengthMeters(centerDirection, exactAreaCentroid, planetRadiusMeters);
                localMetrics.maximumCentroidOffsetMeters =
                    std::max(localMetrics.maximumCentroidOffsetMeters, centroidOffsetMeters);

                const double cellArea = polygonSolidAngle * planetRadiusSquared;
                grid.cellSolidAnglesSteradians[cellIndex] = polygonSolidAngle;
                grid.cellNormalIntegrals[cellIndex] = normalIntegral;
                grid.cellAreasSquareMeters[cellIndex] = cellArea;
                grid.cellInverseAreasPerSquareMeter[cellIndex] = 1.0 / cellArea;
                localMetrics.minimumCellArea = std::min(localMetrics.minimumCellArea, cellArea);
                localMetrics.maximumCellArea = std::max(localMetrics.maximumCellArea, cellArea);
            }
            cellChunkMetrics[beginIndex / geometryParallelChunkSize] = localMetrics;
        });

    double minimumCellArea = std::numeric_limits<double>::max();
    double maximumCellArea = 0.0;
    double maximumCentroidOffsetMeters = 0.0;
    for (const CellGeometryChunkMetrics& metrics : cellChunkMetrics) {
        minimumCellArea = std::min(minimumCellArea, metrics.minimumCellArea);
        maximumCellArea = std::max(maximumCellArea, metrics.maximumCellArea);
        maximumCentroidOffsetMeters = std::max(maximumCentroidOffsetMeters, metrics.maximumCentroidOffsetMeters);
    }
    // Accumulate total surface area sequentially in ascending cell index order to keep IEEE-754 parity.
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        grid.totalSurfaceAreaSquareMeters += grid.cellAreasSquareMeters[cellIndex];
    }
    grid.maximumToMinimumAreaRatio = (minimumCellArea > 0.0) ? (maximumCellArea / minimumCellArea) : 1.0;

    populateVoronoiDualEdges(grid, workQueue);

    const double meanCellAreaSquareMeters =
        grid.totalSurfaceAreaSquareMeters / static_cast<double>(grid.totalCellCount);
    grid.meanCellSpacingKilometers = std::sqrt(meanCellAreaSquareMeters) * 1.0e-3;
    grid.maximumCentroidOffsetFraction =
        (grid.minimumCellWidthMeters > 0.0) ? (maximumCentroidOffsetMeters / grid.minimumCellWidthMeters) : 0.0;
}

} // namespace derivean::world::voronoiSphere
