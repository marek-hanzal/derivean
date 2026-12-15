#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include "voronoi-sphere/construction/fn/BuildIcosahedralSubdivision.hpp"
#include "voronoi-sphere/construction/fn/OrderVoronoiCellsSpatially.hpp"
#include "voronoi-sphere/construction/fn/PopulateVoronoiGeometry.hpp"
#include "voronoi-sphere/construction/fn/RelaxVoronoiCellDirections.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <memory>
#include <mutex>
#include <unordered_map>

namespace derivean::world::voronoiSphere {

namespace {

constexpr double baseIcosahedronEdgeArcRadians = 1.1071487177940905;

[[nodiscard]] double computeNominalSpacingKilometers(std::uint32_t subdivisionLevel,
                                                     double planetRadiusMeters) noexcept {
    const std::uint32_t clampedLevel =
        std::clamp(subdivisionLevel, minimumPlanetarySubdivisionLevel, maximumPlanetarySubdivisionLevel);
    const double baseEdgeKilometers = baseIcosahedronEdgeArcRadians * (planetRadiusMeters * 1.0e-3);
    return baseEdgeKilometers / std::ldexp(1.0, static_cast<int>(clampedLevel));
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

struct VoronoiGridCacheStorage {
    std::mutex cacheMutex;
    std::unordered_map<VoronoiGridCacheKey, std::shared_ptr<const VoronoiSphereGrid>, VoronoiGridCacheKeyHash> entries;
};

VoronoiGridCacheStorage& getVoronoiGridCacheStorage() {
    static VoronoiGridCacheStorage storage{};
    return storage;
}

} // namespace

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
        const auto cachedIterator = storage.entries.find(cacheKey);
        if (cachedIterator != storage.entries.end()) {
            return cachedIterator->second;
        }
    }

    auto grid = std::make_shared<VoronoiSphereGrid>();
    grid->subdivisionLevel = clampedPasses;
    grid->targetCellSpacingKilometers = computeNominalSpacingKilometers(clampedPasses, planetRadiusMeters);
    grid->lloydRelaxationIterations = lloydRelaxationIterations;
    grid->planetRadiusMeters = planetRadiusMeters;
    grid->minimumCellWidthMeters = std::numeric_limits<double>::max();

    buildIcosahedralSubdivision(*grid, clampedPasses);
    auto orderedIncidentTriangles = relaxVoronoiCellDirections(*grid, lloydRelaxationIterations);
    orderVoronoiCellsSpatially(*grid, orderedIncidentTriangles);
    populateVoronoiGeometry(*grid, orderedIncidentTriangles);

    std::shared_ptr<const VoronoiSphereGrid> immutableGrid = std::move(grid);
    {
        auto& storage = getVoronoiGridCacheStorage();
        std::scoped_lock lock(storage.cacheMutex);
        if (storage.entries.size() >= 16U) {
            storage.entries.clear();
        }
        const auto [iterator, inserted] = storage.entries.emplace(cacheKey, immutableGrid);
        return iterator->second;
    }
}

VoronoiSphereGrid buildVoronoiSphereGridForSubdivisionLevel(std::uint32_t subdivisionLevel, double planetRadiusMeters,
                                                            std::uint32_t lloydRelaxationIterations) {
    const auto cachedGrid = acquireSharedVoronoiSphereGridForSubdivisionLevel(subdivisionLevel, planetRadiusMeters,
                                                                              lloydRelaxationIterations);
    return cachedGrid != nullptr ? *cachedGrid : VoronoiSphereGrid{};
}

} // namespace derivean::world::voronoiSphere
