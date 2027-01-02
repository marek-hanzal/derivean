#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include "voronoi-sphere/construction/fn/BuildIcosahedralSubdivision.hpp"
#include "voronoi-sphere/construction/fn/OrderVoronoiCellsSpatially.hpp"
#include "voronoi-sphere/construction/fn/PopulateVoronoiGeometry.hpp"
#include "voronoi-sphere/construction/fn/RelaxVoronoiCellDirections.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

namespace derivean::world::voronoiSphere {

namespace {

constexpr double baseIcosahedronEdgeArcRadians = 1.1071487177940905;
constexpr std::uint32_t parallelConstructionMinimumSubdivisionLevel = 6U;
constexpr std::size_t maximumConstructionWorkerThreads = 16U;

// Strongly pin L1..L7 grids within a bounded byte/entry budget; L8..L9 grids (0.67-2.61 GiB each)
// are shared via weak references while alive and released immediately once no caller holds them.
constexpr std::uint32_t maximumStrongCachedSubdivisionLevel = 7U;
constexpr std::size_t maximumStrongCachedGridCount = 16U;
constexpr std::size_t maximumStrongCacheBytes = 512ULL * 1024ULL * 1024ULL;

[[nodiscard]] double computeNominalSpacingKilometers(std::uint32_t subdivisionLevel,
                                                     double planetRadiusMeters) noexcept {
    const std::uint32_t clampedLevel =
        std::clamp(subdivisionLevel, minimumPlanetarySubdivisionLevel, maximumPlanetarySubdivisionLevel);
    const double baseEdgeKilometers = baseIcosahedronEdgeArcRadians * (planetRadiusMeters * 1.0e-3);
    return baseEdgeKilometers / std::ldexp(1.0, static_cast<int>(clampedLevel));
}

template <typename Element>
[[nodiscard]] std::size_t vectorAllocatedBytes(const std::vector<Element>& values) noexcept {
    return values.capacity() * sizeof(Element);
}

struct VoronoiGridCacheKey {
    std::uint32_t refinementPasses = 0U;
    std::uint64_t radiusBits = 0ULL;
    std::uint32_t lloydIterations = 0U;

    bool operator==(const VoronoiGridCacheKey& other) const noexcept = default;
};

struct VoronoiGridCacheKeyHash {
    std::size_t operator()(const VoronoiGridCacheKey& key) const noexcept {
        std::size_t hashValue = std::hash<std::uint32_t>{}(key.refinementPasses);
        hashValue ^=
            std::hash<std::uint64_t>{}(key.radiusBits) + 0x9E3779B97F4A7C15ULL + (hashValue << 6U) + (hashValue >> 2U);
        hashValue ^= std::hash<std::uint32_t>{}(key.lloydIterations) + 0x9E3779B97F4A7C15ULL + (hashValue << 6U) +
                     (hashValue >> 2U);
        return hashValue;
    }
};

struct StrongCachedGridEntry {
    VoronoiGridCacheKey key{};
    std::shared_ptr<const VoronoiSphereGrid> grid;
    std::size_t estimatedBytes = 0U;
};

struct VoronoiGridCacheStorage {
    std::mutex cacheMutex;
    std::unordered_map<VoronoiGridCacheKey, std::weak_ptr<const VoronoiSphereGrid>, VoronoiGridCacheKeyHash>
        weakEntries;
    std::vector<StrongCachedGridEntry> strongEntries;
    std::size_t totalStrongBytes = 0U;
};

VoronoiGridCacheStorage& getVoronoiGridCacheStorage() {
    static VoronoiGridCacheStorage storage{};
    return storage;
}

void touchStrongCachedEntry(VoronoiGridCacheStorage& storage, const VoronoiGridCacheKey& key) {
    const auto foundIterator = std::find_if(storage.strongEntries.begin(), storage.strongEntries.end(),
                                            [&](const StrongCachedGridEntry& entry) {
                                                return entry.key == key;
                                            });
    if (foundIterator != storage.strongEntries.end() && foundIterator + 1 != storage.strongEntries.end()) {
        std::rotate(foundIterator, foundIterator + 1, storage.strongEntries.end());
    }
}

void insertStrongCachedEntry(VoronoiGridCacheStorage& storage, const VoronoiGridCacheKey& key,
                             const std::shared_ptr<const VoronoiSphereGrid>& grid,
                             std::vector<std::shared_ptr<const VoronoiSphereGrid>>& evictedGridsOut) {
    if (key.refinementPasses > maximumStrongCachedSubdivisionLevel) {
        return;
    }
    const std::size_t estimatedBytes = estimateVoronoiSphereGridMemoryBytes(*grid);
    if (estimatedBytes > maximumStrongCacheBytes) {
        return;
    }
    const auto existingIterator = std::find_if(storage.strongEntries.begin(), storage.strongEntries.end(),
                                               [&](const StrongCachedGridEntry& entry) {
                                                   return entry.key == key;
                                               });
    if (existingIterator != storage.strongEntries.end()) {
        touchStrongCachedEntry(storage, key);
        return;
    }
    while (!storage.strongEntries.empty() && (storage.strongEntries.size() >= maximumStrongCachedGridCount ||
                                              storage.totalStrongBytes + estimatedBytes > maximumStrongCacheBytes)) {
        storage.totalStrongBytes -= storage.strongEntries.front().estimatedBytes;
        evictedGridsOut.push_back(std::move(storage.strongEntries.front().grid));
        storage.strongEntries.erase(storage.strongEntries.begin());
    }
    storage.strongEntries.push_back(StrongCachedGridEntry{
        .key = key,
        .grid = grid,
        .estimatedBytes = estimatedBytes,
    });
    storage.totalStrongBytes += estimatedBytes;
}

} // namespace

std::size_t estimateVoronoiSphereGridMemoryBytes(const VoronoiSphereGrid& grid) noexcept {
    return sizeof(VoronoiSphereGrid) + vectorAllocatedBytes(grid.cellDirections) +
           vectorAllocatedBytes(grid.cellEastTangents) + vectorAllocatedBytes(grid.cellNorthTangents) +
           vectorAllocatedBytes(grid.cellSolidAnglesSteradians) + vectorAllocatedBytes(grid.cellAreasSquareMeters) +
           vectorAllocatedBytes(grid.cellNormalIntegrals) + vectorAllocatedBytes(grid.cellInverseAreasPerSquareMeter) +
           vectorAllocatedBytes(grid.cellPolygonVertexCounts) + vectorAllocatedBytes(grid.cellPolygonCornerDirections) +
           vectorAllocatedBytes(grid.cellNeighborIndices) + vectorAllocatedBytes(grid.cellIncidentEdgeIndices) +
           vectorAllocatedBytes(grid.cellIncidentEdgeSigns) + vectorAllocatedBytes(grid.edges) +
           vectorAllocatedBytes(grid.triangles) + vectorAllocatedBytes(grid.hierarchyNodes);
}

std::shared_ptr<const VoronoiSphereGrid> acquireSharedVoronoiSphereGridForSubdivisionLevel(
    std::uint32_t subdivisionLevel, double planetRadiusMeters, std::uint32_t lloydRelaxationIterations) {
    if (!std::isfinite(planetRadiusMeters) || planetRadiusMeters <= 0.0) {
        return nullptr;
    }
    const std::uint32_t clampedPasses =
        std::clamp(subdivisionLevel, minimumPlanetarySubdivisionLevel, maximumPlanetarySubdivisionLevel);
    const VoronoiGridCacheKey cacheKey{
        clampedPasses,
        std::bit_cast<std::uint64_t>(planetRadiusMeters),
        lloydRelaxationIterations,
    };
    {
        auto& storage = getVoronoiGridCacheStorage();
        std::scoped_lock lock(storage.cacheMutex);
        const auto cachedIterator = storage.weakEntries.find(cacheKey);
        if (cachedIterator != storage.weakEntries.end()) {
            if (auto liveGrid = cachedIterator->second.lock(); liveGrid != nullptr) {
                touchStrongCachedEntry(storage, cacheKey);
                return liveGrid;
            }
            storage.weakEntries.erase(cachedIterator);
        }
    }

    auto grid = std::make_shared<VoronoiSphereGrid>();
    grid->subdivisionLevel = clampedPasses;
    grid->targetCellSpacingKilometers = computeNominalSpacingKilometers(clampedPasses, planetRadiusMeters);
    grid->lloydRelaxationIterations = lloydRelaxationIterations;
    grid->planetRadiusMeters = planetRadiusMeters;
    grid->minimumCellWidthMeters = std::numeric_limits<double>::max();

    {
        std::optional<core::WorkQueue> constructionWorkQueue;
        if (clampedPasses >= parallelConstructionMinimumSubdivisionLevel) {
            const std::size_t hardwareThreads = std::thread::hardware_concurrency();
            const std::size_t workerThreadCount = std::clamp<std::size_t>(hardwareThreads == 0U ? 1U : hardwareThreads,
                                                                          1U, maximumConstructionWorkerThreads);
            if (workerThreadCount > 1U) {
                constructionWorkQueue.emplace(workerThreadCount);
            }
        }
        core::WorkQueue* workQueue = constructionWorkQueue ? &*constructionWorkQueue : nullptr;

        buildIcosahedralSubdivision(*grid, clampedPasses, workQueue);
        auto orderedIncidentTriangles = relaxVoronoiCellDirections(*grid, lloydRelaxationIterations, workQueue);
        orderVoronoiCellsSpatially(*grid, orderedIncidentTriangles, workQueue);
        populateVoronoiGeometry(*grid, orderedIncidentTriangles, workQueue);
    }

    std::shared_ptr<const VoronoiSphereGrid> immutableGrid = std::move(grid);
    std::shared_ptr<const VoronoiSphereGrid> canonicalGrid = immutableGrid;
    std::vector<std::shared_ptr<const VoronoiSphereGrid>> evictedGrids;
    {
        auto& storage = getVoronoiGridCacheStorage();
        std::scoped_lock lock(storage.cacheMutex);
        std::erase_if(storage.weakEntries, [](const auto& entry) {
            return entry.second.expired();
        });
        const auto existingIterator = storage.weakEntries.find(cacheKey);
        if (existingIterator != storage.weakEntries.end()) {
            if (auto liveGrid = existingIterator->second.lock(); liveGrid != nullptr) {
                touchStrongCachedEntry(storage, cacheKey);
                canonicalGrid = std::move(liveGrid);
            }
        }
        if (canonicalGrid == immutableGrid) {
            storage.weakEntries.insert_or_assign(cacheKey, immutableGrid);
            insertStrongCachedEntry(storage, cacheKey, immutableGrid, evictedGrids);
        }
    }
    return canonicalGrid;
}

VoronoiSphereGrid buildVoronoiSphereGridForSubdivisionLevel(std::uint32_t subdivisionLevel, double planetRadiusMeters,
                                                            std::uint32_t lloydRelaxationIterations) {
    const auto cachedGrid = acquireSharedVoronoiSphereGridForSubdivisionLevel(subdivisionLevel, planetRadiusMeters,
                                                                              lloydRelaxationIterations);
    return cachedGrid != nullptr ? *cachedGrid : VoronoiSphereGrid{};
}

} // namespace derivean::world::voronoiSphere
