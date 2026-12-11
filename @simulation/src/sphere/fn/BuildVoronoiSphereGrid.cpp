#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include "sphere/construction/fn/BuildIcosahedralSubdivision.hpp"
#include "sphere/construction/fn/OrderVoronoiCellsSpatially.hpp"
#include "sphere/construction/fn/PopulateVoronoiGeometry.hpp"
#include "sphere/construction/fn/RelaxVoronoiCellDirections.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <memory>
#include <mutex>
#include <unordered_map>

namespace derivean::simulation::sphere {

namespace {

constexpr double baseIcosahedronEdgeArcRadians = 1.1071487177940905;

[[nodiscard]] double computeBaseEdgeKilometers(double planetRadiusMeters) noexcept {
    return baseIcosahedronEdgeArcRadians * (planetRadiusMeters * 1.0e-3);
}

[[nodiscard]] double computeNominalSpacingKilometers(std::uint32_t subdivisionLevel,
                                                     double planetRadiusMeters) noexcept {
    const std::uint32_t clampedLevel =
        std::clamp(subdivisionLevel, minimumPlanetarySubdivisionLevel, maximumPlanetarySubdivisionLevel);
    return computeBaseEdgeKilometers(planetRadiusMeters) / std::ldexp(1.0, static_cast<int>(clampedLevel));
}

std::uint32_t resolveGeodesicRefinementPasses(double targetCellSpacingKilometers, double planetRadiusMeters) noexcept {
    // Base icosahedron edge arc length on a sphere of radius R is ~1.10715 * R (~7,054 km for Earth).
    // Each geodesic bisection halves the cell spacing cleanly.
    if (!std::isfinite(planetRadiusMeters) || planetRadiusMeters <= 0.0 ||
        !std::isfinite(targetCellSpacingKilometers) || targetCellSpacingKilometers <= 0.0) {
        return minimumPlanetarySubdivisionLevel;
    }
    const double baseEdgeKilometers = computeBaseEdgeKilometers(planetRadiusMeters);
    const double safeTargetKilometers =
        std::clamp(targetCellSpacingKilometers, 40.0, std::max(40.0, baseEdgeKilometers));
    const double ratio = baseEdgeKilometers / safeTargetKilometers;
    const double exactPasses = (std::isfinite(ratio) && ratio > 0.0) ? std::log2(ratio) : 0.0;
    const double clampedPasses =
        std::clamp(std::round(exactPasses), static_cast<double>(minimumPlanetarySubdivisionLevel),
                   static_cast<double>(maximumPlanetarySubdivisionLevel));
    return static_cast<std::uint32_t>(clampedPasses);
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

[[nodiscard]] std::shared_ptr<const VoronoiSphereGrid> acquireCachedGridByRefinementPasses(
    std::uint32_t refinementPasses, double planetRadiusMeters, std::uint32_t lloydRelaxationIterations) {
    if (!std::isfinite(planetRadiusMeters) || planetRadiusMeters <= 0.0) {
        return nullptr;
    }
    const std::uint32_t clampedPasses =
        std::clamp(refinementPasses, minimumPlanetarySubdivisionLevel, maximumPlanetarySubdivisionLevel);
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

} // namespace

VoronoiSphereGrid buildVoronoiSphereGrid(double targetCellSpacingKilometers, double planetRadiusMeters,
                                         std::uint32_t lloydRelaxationIterations) {
    if (!std::isfinite(planetRadiusMeters) || planetRadiusMeters <= 0.0 ||
        !std::isfinite(targetCellSpacingKilometers) || targetCellSpacingKilometers <= 0.0) {
        return VoronoiSphereGrid{};
    }
    const std::uint32_t refinementPasses =
        resolveGeodesicRefinementPasses(targetCellSpacingKilometers, planetRadiusMeters);
    const auto cachedGrid =
        acquireCachedGridByRefinementPasses(refinementPasses, planetRadiusMeters, lloydRelaxationIterations);
    if (cachedGrid == nullptr) {
        return VoronoiSphereGrid{};
    }
    VoronoiSphereGrid grid = *cachedGrid;
    grid.targetCellSpacingKilometers = targetCellSpacingKilometers;
    return grid;
}

VoronoiSphereGrid buildVoronoiSphereGridForSubdivisionLevel(std::uint32_t subdivisionLevel, double planetRadiusMeters,
                                                            std::uint32_t lloydRelaxationIterations) {
    const auto cachedGrid = acquireSharedVoronoiSphereGridForSubdivisionLevel(subdivisionLevel, planetRadiusMeters,
                                                                              lloydRelaxationIterations);
    return cachedGrid != nullptr ? *cachedGrid : VoronoiSphereGrid{};
}

std::shared_ptr<const VoronoiSphereGrid> acquireSharedVoronoiSphereGridForSubdivisionLevel(
    std::uint32_t subdivisionLevel, double planetRadiusMeters, std::uint32_t lloydRelaxationIterations) {
    return acquireCachedGridByRefinementPasses(subdivisionLevel, planetRadiusMeters, lloydRelaxationIterations);
}

} // namespace derivean::simulation::sphere
