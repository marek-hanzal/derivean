#pragma once

#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <bit>
#include <cstdint>
#include <memory>
#include <mutex>
#include <unordered_map>

namespace derivean::simulation::planetColumns {

// Deterministic topology-and-radius cache key for immutable per-grid solver geometry tables.
[[nodiscard]] inline std::uint64_t computeVoronoiGridGeometryCacheKey(
    const world::voronoiSphere::VoronoiSphereGrid& grid) noexcept {
    const std::uint64_t radiusBits = std::bit_cast<std::uint64_t>(grid.planetRadiusMeters);
    return (static_cast<std::uint64_t>(grid.subdivisionLevel) << 48U) ^
           (static_cast<std::uint64_t>(grid.lloydRelaxationIterations) << 32U) ^
           static_cast<std::uint64_t>(grid.totalCellCount) ^ (radiusBits * 0x9E3779B97F4A7C15ULL);
}

// Thread-safe bounded cache of immutable derived geometry tables keyed on VoronoiSphereGrid topology and radius.
template <typename GeometryType, typename Builder>
[[nodiscard]] inline std::shared_ptr<const GeometryType> acquireCachedVoronoiGridGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid, Builder&& buildGeometry) {
    static std::mutex cacheMutex;
    static std::unordered_map<std::uint64_t, std::shared_ptr<const GeometryType>> geometryCache;
    const std::uint64_t cacheKey = computeVoronoiGridGeometryCacheKey(grid);
    {
        std::scoped_lock lock(cacheMutex);
        if (const auto found = geometryCache.find(cacheKey); found != geometryCache.end()) {
            return found->second;
        }
    }

    std::shared_ptr<GeometryType> geometry = buildGeometry();
    std::scoped_lock lock(cacheMutex);
    if (geometryCache.size() >= 16U) {
        geometryCache.clear();
    }
    auto [iterator, inserted] = geometryCache.emplace(cacheKey, std::move(geometry));
    return iterator->second;
}

} // namespace derivean::simulation::planetColumns
