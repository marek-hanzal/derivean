#include "archetype-instances/fn/StreamNearFieldArchetypeInstances.hpp"

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/fn/CompileTileArchetypeInstances.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <vector>

namespace derivean::render::archetypeInstances {
namespace {

constexpr std::int32_t nearFieldTileEdgeMeters = 64;
constexpr double nearFieldMaximumAltitudeMeters = 180.0;
constexpr double nearFieldMaximumHorizontalDistanceMeters = 140.0;
constexpr std::size_t nearFieldMaximumCachedTiles = 64U;

void evictOldestNearFieldTilesIfNeeded(NearFieldArchetypeInstanceCache& cacheInOut) noexcept {
    while (cacheInOut.tiles.size() > nearFieldMaximumCachedTiles) {
        auto oldestIterator = cacheInOut.tiles.end();
        for (auto iterator = cacheInOut.tiles.begin(); iterator != cacheInOut.tiles.end(); ++iterator) {
            if (oldestIterator == cacheInOut.tiles.end() ||
                iterator->second.lastUsedFrame < oldestIterator->second.lastUsedFrame) {
                oldestIterator = iterator;
            }
        }
        if (oldestIterator == cacheInOut.tiles.end()) {
            break;
        }
        cacheInOut.tiles.erase(oldestIterator);
    }
}

} // namespace

bool streamAndUploadNearFieldArchetypeInstances(SDL_GPUCommandBuffer* commandBuffer,
                                                const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                const engine::surfaceExplorer::SurfaceRelief* relief,
                                                double planetRadiusMeters,
                                                const sparseSdf::ColumnContextClipmapState& columnContextClipmap,
                                                const world::SurfaceFrameIdentity& currentFrameIdentity,
                                                core::WorkQueue* workQueue, NearFieldArchetypeInstanceCache& cacheInOut,
                                                ArchetypeInstanceRenderer& rendererInOut) {
    cacheInOut.lastCompileMilliseconds = 0.0;
    cacheInOut.scratchCameraTiles.clear();
    if (commandBuffer == nullptr) {
        return false;
    }

    const glm::vec2 observerChart{static_cast<float>(explorer.chartMeters.x),
                                  static_cast<float>(explorer.chartMeters.y)};
    const float observerAltitude = static_cast<float>(explorer.altitudeMeters);
    const bool nearFieldEligible = relief != nullptr && relief->planetaryCells && relief->planetaryCells->grid &&
                                   explorer.altitudeMeters <= nearFieldMaximumAltitudeMeters &&
                                   columnContextClipmap.rings[1U].initialized;
    if (!nearFieldEligible) {
        return rendererInOut.uploadFrameTileInstances(commandBuffer, {}, {}, observerChart, observerAltitude);
    }

    const bool identityChanged =
        !cacheInOut.activeFrameIdentity.initialized || cacheInOut.activeFrameIdentity != currentFrameIdentity;
    if (identityChanged) {
        cacheInOut.tiles.clear();
        cacheInOut.activeFrameIdentity = currentFrameIdentity;
    }

    ++cacheInOut.frameCounter;
    const double edgeDouble = static_cast<double>(nearFieldTileEdgeMeters);
    const std::int32_t minimumGridX = static_cast<std::int32_t>(
        std::floor((explorer.chartMeters.x - nearFieldMaximumHorizontalDistanceMeters) / edgeDouble));
    const std::int32_t maximumGridX = static_cast<std::int32_t>(
        std::floor((explorer.chartMeters.x + nearFieldMaximumHorizontalDistanceMeters) / edgeDouble));
    const std::int32_t minimumGridZ = static_cast<std::int32_t>(
        std::floor((explorer.chartMeters.y - nearFieldMaximumHorizontalDistanceMeters) / edgeDouble));
    const std::int32_t maximumGridZ = static_cast<std::int32_t>(
        std::floor((explorer.chartMeters.y + nearFieldMaximumHorizontalDistanceMeters) / edgeDouble));

    std::vector<NearFieldInstanceTileKey> missingKeys;
    std::vector<NearFieldInstanceTileKey> activeKeys;
    for (std::int32_t gridZ = minimumGridZ; gridZ <= maximumGridZ; ++gridZ) {
        for (std::int32_t gridX = minimumGridX; gridX <= maximumGridX; ++gridX) {
            const double centerX = (static_cast<double>(gridX) + 0.5) * edgeDouble;
            const double centerZ = (static_cast<double>(gridZ) + 0.5) * edgeDouble;
            const double deltaX = centerX - explorer.chartMeters.x;
            const double deltaZ = centerZ - explorer.chartMeters.y;
            const double maximumDistance = nearFieldMaximumHorizontalDistanceMeters + 0.75 * edgeDouble;
            if (deltaX * deltaX + deltaZ * deltaZ > maximumDistance * maximumDistance) {
                continue;
            }
            const NearFieldInstanceTileKey key{gridX, gridZ};
            activeKeys.push_back(key);
            if (auto found = cacheInOut.tiles.find(key); found != cacheInOut.tiles.end()) {
                found->second.lastUsedFrame = cacheInOut.frameCounter;
            } else {
                missingKeys.push_back(key);
            }
        }
    }

    if (!missingKeys.empty()) {
        const auto compileStarted = std::chrono::steady_clock::now();
        std::vector<std::shared_ptr<CompiledTileArchetypeInstances>> compiledBatch(missingKeys.size());
        const auto compileAtIndex = [&](std::size_t taskIndex) {
            const NearFieldInstanceTileKey key = missingKeys[taskIndex];
            auto compiled = std::make_shared<CompiledTileArchetypeInstances>();
            compileClipmapTileArchetypeInstances(
                key.tileGridX * nearFieldTileEdgeMeters, key.tileGridZ * nearFieldTileEdgeMeters,
                nearFieldTileEdgeMeters, 0U, explorer, *relief, planetRadiusMeters, columnContextClipmap, *compiled);
            compiledBatch[taskIndex] = std::move(compiled);
        };
        if (workQueue != nullptr && missingKeys.size() > 1U) {
            workQueue->runBatch(missingKeys.size(), compileAtIndex);
        } else {
            for (std::size_t taskIndex = 0U; taskIndex < missingKeys.size(); ++taskIndex) {
                compileAtIndex(taskIndex);
            }
        }
        for (std::size_t taskIndex = 0U; taskIndex < missingKeys.size(); ++taskIndex) {
            cacheInOut.tiles.insert_or_assign(
                missingKeys[taskIndex],
                NearFieldInstanceTileEntry{std::move(compiledBatch[taskIndex]), cacheInOut.frameCounter});
        }
        evictOldestNearFieldTilesIfNeeded(cacheInOut);
        cacheInOut.lastCompileMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - compileStarted).count();
    }

    for (const NearFieldInstanceTileKey& key : activeKeys) {
        if (const auto found = cacheInOut.tiles.find(key); found != cacheInOut.tiles.end() &&
                                                           found->second.compiledInstances &&
                                                           !found->second.compiledInstances->empty()) {
            cacheInOut.scratchCameraTiles.push_back(found->second.compiledInstances.get());
        }
    }
    return rendererInOut.uploadFrameTileInstances(commandBuffer, cacheInOut.scratchCameraTiles, {}, observerChart,
                                                  observerAltitude);
}

} // namespace derivean::render::archetypeInstances
