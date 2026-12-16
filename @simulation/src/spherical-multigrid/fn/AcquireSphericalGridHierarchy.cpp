#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"

#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <mutex>
#include <unordered_map>

namespace derivean::simulation::sphericalMultigrid {
namespace {

[[nodiscard]] core::Vector3Double parallelTransportVector(const core::Vector3Double& tangentVector,
                                                          const core::Vector3Double& sourceNormalUnit,
                                                          const core::Vector3Double& targetNormalUnit) noexcept {
    // Rodrigues minimal geodesic rotation mapping sourceNormalUnit onto targetNormalUnit (exact orthogonal transport).
    const double cosineAngle = std::clamp(core::computeDotProduct(sourceNormalUnit, targetNormalUnit), -1.0, 1.0);
    const double onePlusCosine = 1.0 + cosineAngle;
    if (onePlusCosine <= 1.0e-12) {
        return core::scaleVector(tangentVector, -1.0);
    }
    const core::Vector3Double normalSum = core::addVectors(sourceNormalUnit, targetNormalUnit);
    const double projection = core::computeDotProduct(tangentVector, targetNormalUnit);
    return core::subtractVectors(tangentVector, core::scaleVector(normalSum, projection / onePlusCosine));
}

struct HierarchyCacheStorage {
    std::mutex cacheMutex;
    std::unordered_map<std::uint32_t, std::shared_ptr<const SphericalGridHierarchy>> hierarchies;
    std::unordered_map<std::uint64_t, std::shared_ptr<const MantleToSurfaceGridMapping>> mappings;
};

HierarchyCacheStorage& getHierarchyCacheStorage() {
    static HierarchyCacheStorage storage{};
    return storage;
}

} // namespace

std::array<double, 4> computeParallelTransportRotation2x2(const core::Vector3Double& sourceNormalUnit,
                                                          const core::Vector3Double& sourceEastUnit,
                                                          const core::Vector3Double& sourceNorthUnit,
                                                          const core::Vector3Double& targetNormalUnit,
                                                          const core::Vector3Double& targetEastUnit,
                                                          const core::Vector3Double& targetNorthUnit) noexcept {
    const core::Vector3Double transportedEast =
        parallelTransportVector(sourceEastUnit, sourceNormalUnit, targetNormalUnit);
    const core::Vector3Double transportedNorth =
        parallelTransportVector(sourceNorthUnit, sourceNormalUnit, targetNormalUnit);
    const double entry00 = core::computeDotProduct(targetEastUnit, transportedEast);
    const double entry01 = core::computeDotProduct(targetEastUnit, transportedNorth);
    const double entry10 = core::computeDotProduct(targetNorthUnit, transportedEast);
    const double entry11 = core::computeDotProduct(targetNorthUnit, transportedNorth);
    // Exact polar orthonormalization to remove floating-point drift at machine epsilon.
    const double cosineAverage = 0.5 * (entry00 + entry11);
    const double sineAverage = 0.5 * (entry10 - entry01);
    const double norm = std::hypot(cosineAverage, sineAverage);
    if (!(norm > 0.0)) {
        return {1.0, 0.0, 0.0, 1.0};
    }
    const double cosine = cosineAverage / norm;
    const double sine = sineAverage / norm;
    return {cosine, -sine, sine, cosine};
}

std::shared_ptr<const SphericalGridHierarchy> acquireSphericalGridHierarchy(std::uint32_t finestSubdivisionLevel) {
    const std::uint32_t clampedLevel =
        std::clamp(finestSubdivisionLevel, world::voronoiSphere::minimumPlanetarySubdivisionLevel,
                   world::voronoiSphere::maximumPlanetarySubdivisionLevel);
    {
        auto& storage = getHierarchyCacheStorage();
        std::scoped_lock lock(storage.cacheMutex);
        if (const auto iterator = storage.hierarchies.find(clampedLevel); iterator != storage.hierarchies.end()) {
            return iterator->second;
        }
    }

    auto hierarchy = std::make_shared<SphericalGridHierarchy>();
    hierarchy->finestSubdivisionLevel = clampedLevel;
    hierarchy->gridsByLevel.reserve(clampedLevel);
    for (std::uint32_t level = 1U; level <= clampedLevel; ++level) {
        auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(level, 1.0);
        if (!grid) {
            return nullptr;
        }
        hierarchy->gridsByLevel.push_back(std::move(grid));
    }

    if (clampedLevel >= 2U) {
        hierarchy->transfersToCoarser.resize(static_cast<std::size_t>(clampedLevel) - 1U);
        for (std::uint32_t levelIndex = 1U; levelIndex < clampedLevel; ++levelIndex) {
            const auto& coarseGrid = *hierarchy->gridsByLevel[levelIndex - 1U];
            const auto& fineGrid = *hierarchy->gridsByLevel[levelIndex];
            auto& transfer = hierarchy->transfersToCoarser[levelIndex - 1U];
            transfer.coarseCellCount = coarseGrid.totalCellCount;
            transfer.fineCellCount = fineGrid.totalCellCount;
            transfer.parentCoarseCellByFineCell.resize(fineGrid.totalCellCount, 0U);
            transfer.barycentricCoarseCells.resize(fineGrid.totalCellCount);
            transfer.barycentricWeights.resize(fineGrid.totalCellCount);
            transfer.coarseToFineTangentRotations.resize(fineGrid.totalCellCount);

            std::vector<std::uint32_t> childCounts(coarseGrid.totalCellCount, 0U);
            std::uint32_t hintTriangle = 0U;
            for (std::uint32_t fineCell = 0U; fineCell < fineGrid.totalCellCount; ++fineCell) {
                const auto& fineDirection = fineGrid.cellDirections[fineCell];
                const auto location =
                    world::voronoiSphere::locateDelaunayBarycentricWithHint(coarseGrid, fineDirection, hintTriangle);
                const std::uint32_t coarseCell = location.nearestCellIndex;
                transfer.parentCoarseCellByFineCell[fineCell] = coarseCell;
                ++childCounts[coarseCell];
                transfer.barycentricCoarseCells[fineCell] = location.vertexCellIndices;
                transfer.barycentricWeights[fineCell] = location.barycentricWeights;
                transfer.coarseToFineTangentRotations[fineCell] = computeParallelTransportRotation2x2(
                    coarseGrid.cellDirections[coarseCell], coarseGrid.cellEastTangents[coarseCell],
                    coarseGrid.cellNorthTangents[coarseCell], fineDirection, fineGrid.cellEastTangents[fineCell],
                    fineGrid.cellNorthTangents[fineCell]);
            }
            transfer.fineChildrenOffsetsByCoarseCell.assign(static_cast<std::size_t>(coarseGrid.totalCellCount) + 1U,
                                                            0U);
            for (std::uint32_t coarseCell = 0U; coarseCell < coarseGrid.totalCellCount; ++coarseCell) {
                transfer.fineChildrenOffsetsByCoarseCell[static_cast<std::size_t>(coarseCell) + 1U] =
                    transfer.fineChildrenOffsetsByCoarseCell[coarseCell] + childCounts[coarseCell];
            }
            transfer.fineChildrenByCoarseCell.resize(fineGrid.totalCellCount, 0U);
            std::vector<std::uint32_t> writeCursors = transfer.fineChildrenOffsetsByCoarseCell;
            for (std::uint32_t fineCell = 0U; fineCell < fineGrid.totalCellCount; ++fineCell) {
                const std::uint32_t parentCell = transfer.parentCoarseCellByFineCell[fineCell];
                transfer.fineChildrenByCoarseCell[writeCursors[parentCell]++] = fineCell;
            }
        }
    }

    std::shared_ptr<const SphericalGridHierarchy> immutableHierarchy = std::move(hierarchy);
    auto& storage = getHierarchyCacheStorage();
    std::scoped_lock lock(storage.cacheMutex);
    const auto [iterator, inserted] = storage.hierarchies.emplace(clampedLevel, immutableHierarchy);
    return iterator->second;
}

std::shared_ptr<const MantleToSurfaceGridMapping> acquireMantleToSurfaceGridMapping(
    std::uint32_t mantleSubdivisionLevel, std::uint32_t surfaceSubdivisionLevel) {
    const std::uint32_t clampedMantle =
        std::clamp(mantleSubdivisionLevel, world::voronoiSphere::minimumPlanetarySubdivisionLevel,
                   world::voronoiSphere::maximumPlanetarySubdivisionLevel);
    const std::uint32_t clampedSurface =
        std::clamp(surfaceSubdivisionLevel, clampedMantle, world::voronoiSphere::maximumPlanetarySubdivisionLevel);
    const std::uint64_t cacheKey = (static_cast<std::uint64_t>(clampedMantle) << 32U) | clampedSurface;
    {
        auto& storage = getHierarchyCacheStorage();
        std::scoped_lock lock(storage.cacheMutex);
        if (const auto iterator = storage.mappings.find(cacheKey); iterator != storage.mappings.end()) {
            return iterator->second;
        }
    }

    auto mantleGrid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(clampedMantle, 1.0);
    auto surfaceGrid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(clampedSurface, 1.0);
    if (!mantleGrid || !surfaceGrid) {
        return nullptr;
    }

    auto mapping = std::make_shared<MantleToSurfaceGridMapping>();
    mapping->mantleSubdivisionLevel = clampedMantle;
    mapping->surfaceSubdivisionLevel = clampedSurface;
    mapping->mantleColumnCount = mantleGrid->totalCellCount;
    mapping->surfaceCellCount = surfaceGrid->totalCellCount;
    mapping->parentMantleColumnBySurfaceCell.resize(surfaceGrid->totalCellCount, 0U);
    mapping->barycentricMantleColumns.resize(surfaceGrid->totalCellCount);
    mapping->barycentricMantleWeights.resize(surfaceGrid->totalCellCount);

    std::vector<std::uint32_t> childCounts(mantleGrid->totalCellCount, 0U);
    std::uint32_t hintTriangle = 0U;
    for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceGrid->totalCellCount; ++surfaceCell) {
        const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
            *mantleGrid, surfaceGrid->cellDirections[surfaceCell], hintTriangle);
        mapping->parentMantleColumnBySurfaceCell[surfaceCell] = location.nearestCellIndex;
        mapping->barycentricMantleColumns[surfaceCell] = location.vertexCellIndices;
        mapping->barycentricMantleWeights[surfaceCell] = location.barycentricWeights;
        ++childCounts[location.nearestCellIndex];
    }

    mapping->surfaceChildrenOffsetsByMantleColumn.assign(static_cast<std::size_t>(mantleGrid->totalCellCount) + 1U, 0U);
    for (std::uint32_t column = 0U; column < mantleGrid->totalCellCount; ++column) {
        mapping->surfaceChildrenOffsetsByMantleColumn[static_cast<std::size_t>(column) + 1U] =
            mapping->surfaceChildrenOffsetsByMantleColumn[column] + childCounts[column];
    }
    mapping->surfaceChildrenByMantleColumn.resize(surfaceGrid->totalCellCount, 0U);
    std::vector<std::uint32_t> writeCursors = mapping->surfaceChildrenOffsetsByMantleColumn;
    for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceGrid->totalCellCount; ++surfaceCell) {
        const std::uint32_t parentColumn = mapping->parentMantleColumnBySurfaceCell[surfaceCell];
        mapping->surfaceChildrenByMantleColumn[writeCursors[parentColumn]++] = surfaceCell;
    }

    std::shared_ptr<const MantleToSurfaceGridMapping> immutableMapping = std::move(mapping);
    auto& storage = getHierarchyCacheStorage();
    std::scoped_lock lock(storage.cacheMutex);
    const auto [iterator, inserted] = storage.mappings.emplace(cacheKey, immutableMapping);
    return iterator->second;
}

} // namespace derivean::simulation::sphericalMultigrid
