#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include "sphere/construction/fn/BuildIcosahedralSubdivision.hpp"
#include "sphere/construction/fn/OrderVoronoiCellsSpatially.hpp"
#include "sphere/construction/fn/PopulateVoronoiGeometry.hpp"
#include "sphere/construction/fn/RelaxVoronoiCellDirections.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <mutex>
#include <unordered_map>

namespace derivean::simulation::sphere {

namespace {

std::uint32_t resolveGeodesicRefinementPasses(double targetCellSpacingKilometers, double planetRadiusMeters) noexcept {
    // Base icosahedron edge arc length on a sphere of radius R is ~1.10715 * R (~7,054 km for Earth).
    // Each geodesic bisection halves the cell spacing cleanly.
    const double baseEdgeKilometers = 1.1071487177940905 * (planetRadiusMeters * 1.0e-3);
    const double safeTargetKilometers = std::clamp(targetCellSpacingKilometers, 40.0, baseEdgeKilometers);
    const double exactPasses = std::log2(baseEdgeKilometers / safeTargetKilometers);
    return static_cast<std::uint32_t>(std::clamp(std::round(exactPasses), 1.0, 7.0));
}

struct VoronoiGridCacheKey {
    std::uint64_t spacingBits = 0ULL;
    std::uint64_t radiusBits = 0ULL;
    std::uint32_t lloydIterations = 0U;

    bool operator==(const VoronoiGridCacheKey& other) const noexcept = default;
};

struct VoronoiGridCacheKeyHash {
    std::size_t operator()(const VoronoiGridCacheKey& key) const noexcept {
        std::size_t hashValue = std::hash<std::uint64_t>{}(key.spacingBits);
        hashValue ^= std::hash<std::uint64_t>{}(key.radiusBits) + 0x9E3779B97F4A7C15ULL + (hashValue << 6U) + (hashValue >> 2U);
        hashValue ^= std::hash<std::uint32_t>{}(key.lloydIterations) + 0x9E3779B97F4A7C15ULL + (hashValue << 6U) + (hashValue >> 2U);
        return hashValue;
    }
};

struct VoronoiGridCacheStorage {
    std::mutex cacheMutex;
    std::unordered_map<VoronoiGridCacheKey, VoronoiSphereGrid, VoronoiGridCacheKeyHash> entries;
};

VoronoiGridCacheStorage& getVoronoiGridCacheStorage() {
    static VoronoiGridCacheStorage storage{};
    return storage;
}

} // namespace

VoronoiSphereGrid buildVoronoiSphereGrid(
    double targetCellSpacingKilometers,
    double planetRadiusMeters,
    std::uint32_t lloydRelaxationIterations
) {
    const VoronoiGridCacheKey cacheKey{
        std::bit_cast<std::uint64_t>(targetCellSpacingKilometers),
        std::bit_cast<std::uint64_t>(planetRadiusMeters),
        lloydRelaxationIterations,
    };
    {
        auto& storage = getVoronoiGridCacheStorage();
        std::scoped_lock lock(storage.cacheMutex);
        const auto cachedIterator = storage.entries.find(cacheKey);
        if (cachedIterator != storage.entries.end()) {
            return cachedIterator->second;
        }
    }

    const std::uint32_t refinementPasses =
        resolveGeodesicRefinementPasses(targetCellSpacingKilometers, planetRadiusMeters);

    VoronoiSphereGrid grid{};
    grid.targetCellSpacingKilometers = targetCellSpacingKilometers;
    grid.lloydRelaxationIterations = lloydRelaxationIterations;
    grid.planetRadiusMeters = planetRadiusMeters;
    grid.minimumCellWidthMeters = std::numeric_limits<double>::max();

    buildIcosahedralSubdivision(grid, refinementPasses);
    auto orderedIncidentTriangles = relaxVoronoiCellDirections(grid, lloydRelaxationIterations);
    orderVoronoiCellsSpatially(grid, orderedIncidentTriangles);
    populateVoronoiGeometry(grid, orderedIncidentTriangles);

    {
        auto& storage = getVoronoiGridCacheStorage();
        std::scoped_lock lock(storage.cacheMutex);
        if (storage.entries.size() >= 16U) {
            storage.entries.clear();
        }
        storage.entries.emplace(cacheKey, grid);
    }
    return grid;
}

} // namespace derivean::simulation::sphere
