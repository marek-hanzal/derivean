#pragma once

#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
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

namespace detail {

template <typename GeometryType> struct CachedVoronoiGridGeometryStorage {
    std::mutex cacheMutex;
    std::unordered_map<std::uint64_t, std::shared_ptr<const GeometryType>> geometryCache;
};

template <typename GeometryType>
[[nodiscard]] inline CachedVoronoiGridGeometryStorage<GeometryType>& acquireGeometryCacheStorage() {
    static CachedVoronoiGridGeometryStorage<GeometryType> storage{};
    [[maybe_unused]] static const bool registered = []() noexcept {
        scratchMemory::detail::registerProcessScratchReleaseCallback([]() noexcept {
            std::unordered_map<std::uint64_t, std::shared_ptr<const GeometryType>> releasedEntries;
            {
                std::scoped_lock lock(storage.cacheMutex);
                releasedEntries.swap(storage.geometryCache);
            }
        });
        return true;
    }();
    return storage;
}

} // namespace detail

// Thread-safe bounded cache of immutable derived geometry tables keyed on VoronoiSphereGrid topology and radius.
template <typename GeometryType, typename Builder>
[[nodiscard]] inline std::shared_ptr<const GeometryType> acquireCachedVoronoiGridGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid, Builder&& buildGeometry) {
    auto& storage = detail::acquireGeometryCacheStorage<GeometryType>();
    const std::uint64_t cacheKey = computeVoronoiGridGeometryCacheKey(grid);
    {
        std::scoped_lock lock(storage.cacheMutex);
        if (const auto found = storage.geometryCache.find(cacheKey); found != storage.geometryCache.end()) {
            return found->second;
        }
    }

    std::shared_ptr<GeometryType> geometry = buildGeometry();
    std::scoped_lock lock(storage.cacheMutex);
    if (storage.geometryCache.size() >= 16U) {
        storage.geometryCache.clear();
    }
    auto [iterator, inserted] = storage.geometryCache.emplace(cacheKey, std::move(geometry));
    return iterator->second;
}

} // namespace derivean::simulation::planetColumns
