#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"

#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "spherical-multigrid/fn/SphericalHierarchyBuilderInternal.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <unordered_map>
#include <utility>

namespace derivean::simulation::sphericalMultigrid {
namespace {

struct HierarchyCacheStorage {
    std::mutex cacheMutex;
    std::unordered_map<std::uint32_t, std::shared_ptr<const SphericalGridHierarchy>> hierarchies;
};

HierarchyCacheStorage& getHierarchyCacheStorage() {
    static HierarchyCacheStorage storage{};
    [[maybe_unused]] static const bool registered = []() noexcept {
        scratchMemory::detail::registerProcessScratchReleaseCallback([]() noexcept {
            std::unordered_map<std::uint32_t, std::shared_ptr<const SphericalGridHierarchy>> releasedHierarchies;
            {
                std::scoped_lock lock(storage.cacheMutex);
                releasedHierarchies.swap(storage.hierarchies);
            }
        });
        return true;
    }();
    return storage;
}

} // namespace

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
            hierarchy->transfersToCoarser[levelIndex - 1U] = detail::buildSphericalHierarchyLevelTransfer(
                *hierarchy->gridsByLevel[levelIndex - 1U], *hierarchy->gridsByLevel[levelIndex]);
        }
    }

    std::shared_ptr<const SphericalGridHierarchy> immutableHierarchy = std::move(hierarchy);
    auto& storage = getHierarchyCacheStorage();
    std::scoped_lock lock(storage.cacheMutex);
    const auto [iterator, inserted] = storage.hierarchies.emplace(clampedLevel, immutableHierarchy);
    return iterator->second;
}

} // namespace derivean::simulation::sphericalMultigrid
