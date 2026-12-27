#include "regional-landscape/service/RegionalLandscapeCache.hpp"

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalCubeProjection.hpp"
#include "regional-landscape/fn/RegionalTileBlendSet.hpp"
#include "regional-landscape/fn/SampleRegionalLandscapeTile.hpp"
#include "regional-landscape/fn/SolveRegionalLandscapeTile.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileData.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileKey.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <exception>
#include <list>
#include <memory>
#include <mutex>
#include <unordered_map>
#include <utility>

namespace derivean::engine::regionalLandscape {

struct RegionalLandscapeCache::Implementation {
    struct InFlightTileSolve {
        std::condition_variable completedCondition;
        std::shared_ptr<const RegionalLandscapeTileData> solvedTile;
        std::exception_ptr failureException;
        bool completed = false;
    };

    using ActiveCacheEntry = std::pair<RegionalLandscapeTileKey, std::shared_ptr<const RegionalLandscapeTileData>>;
    using ActiveCacheList = std::list<ActiveCacheEntry>;
    using UniformZeroKeyList = std::list<RegionalLandscapeTileKey>;

    RegionalLandscapeCacheConfiguration configuration{};
    bool valid = false;
    std::uint32_t tilesPerCubeFace = referenceEarthTilesPerCubeFace;
    double approximateNodeSpacingMeters = 0.0;
    std::size_t maximumActiveTiles = defaultMaximumCachedActiveTiles;
    std::shared_ptr<const RegionalLandscapeTileData> sharedUniformZeroTile;

    mutable std::mutex cacheMutex;
    mutable ActiveCacheList activeCacheList;
    mutable std::unordered_map<RegionalLandscapeTileKey, ActiveCacheList::iterator, RegionalLandscapeTileKeyHash>
        activeTileMap;
    mutable UniformZeroKeyList uniformZeroKeyList;
    mutable std::unordered_map<RegionalLandscapeTileKey, UniformZeroKeyList::iterator, RegionalLandscapeTileKeyHash>
        uniformZeroMap;
    mutable std::unordered_map<RegionalLandscapeTileKey, std::shared_ptr<InFlightTileSolve>,
                               RegionalLandscapeTileKeyHash>
        inFlightSolves;
    mutable RegionalLandscapeCacheStatistics statistics{};

    explicit Implementation(RegionalLandscapeCacheConfiguration inputConfiguration)
        : configuration(std::move(inputConfiguration)),
          sharedUniformZeroTile(std::make_shared<RegionalLandscapeTileData>(RegionalLandscapeTileData{
              .uniformZero = true,
              .gridSide = regionalTileGridSide,
              .coreOffset = regionalTileApronCells,
              .coreCells = regionalTileCoreCells,
              .nodeSpacingMeters = 0.0,
              .nodes = {},
          })) {
        valid = configuration.grid != nullptr && configuration.sourceColumns != nullptr &&
                configuration.grid->totalCellCount > 0U &&
                configuration.sourceColumns->columnCount() == configuration.grid->totalCellCount &&
                std::isfinite(configuration.planetRadiusMeters) && configuration.planetRadiusMeters > 0.0;
        const double radiusMeters = valid ? configuration.planetRadiusMeters : referenceEarthRadiusMeters;
        tilesPerCubeFace = computeRegionalTilesPerCubeFace(radiusMeters);
        approximateNodeSpacingMeters = computeApproximateRegionalNodeSpacingMeters(radiusMeters, tilesPerCubeFace);
        maximumActiveTiles = std::max<std::size_t>(configuration.maximumCachedActiveTiles, 1U);
    }

    [[nodiscard]] std::shared_ptr<const RegionalLandscapeTileData> acquireTile(
        const RegionalLandscapeTileKey& tileKey, const RegionalLandscapeQueryContext& context) const {
        std::shared_ptr<InFlightTileSolve> ownedInFlight;
        {
            std::unique_lock<std::mutex> lock(cacheMutex);
            const auto activeIterator = activeTileMap.find(tileKey);
            if (activeIterator != activeTileMap.end()) {
                activeCacheList.splice(activeCacheList.begin(), activeCacheList, activeIterator->second);
                ++statistics.cacheHits;
                return activeIterator->second->second;
            }
            const auto uniformZeroIterator = uniformZeroMap.find(tileKey);
            if (uniformZeroIterator != uniformZeroMap.end()) {
                uniformZeroKeyList.splice(uniformZeroKeyList.begin(), uniformZeroKeyList, uniformZeroIterator->second);
                ++statistics.cacheHits;
                return sharedUniformZeroTile;
            }
            const auto inFlightIterator = inFlightSolves.find(tileKey);
            if (inFlightIterator != inFlightSolves.end()) {
                auto sharedInFlight = inFlightIterator->second;
                ++statistics.cacheMisses;
                sharedInFlight->completedCondition.wait(lock, [&]() noexcept {
                    return sharedInFlight->completed;
                });
                if (sharedInFlight->failureException) {
                    std::rethrow_exception(sharedInFlight->failureException);
                }
                return sharedInFlight->solvedTile ? sharedInFlight->solvedTile : sharedUniformZeroTile;
            }
            ++statistics.cacheMisses;
            ownedInFlight = std::make_shared<InFlightTileSolve>();
            inFlightSolves.emplace(tileKey, ownedInFlight);
        }

        // Solve tile strictly outside cacheMutex so concurrent worker threads scale linearly without contention.
        std::shared_ptr<const RegionalLandscapeTileData> solvedTilePointer = sharedUniformZeroTile;
        double solveMilliseconds = 0.0;
        bool solvedActiveTile = false;
        try {
            const auto solveStart = std::chrono::steady_clock::now();
            RegionalLandscapeTileData solvedTile =
                solveRegionalLandscapeTile(tileKey, RegionalTileSolveInputs{
                                                        .grid = configuration.grid.get(),
                                                        .sourceColumns = configuration.sourceColumns.get(),
                                                        .queryContext = &context,
                                                        .planetRadiusMeters = configuration.planetRadiusMeters,
                                                        .planetSeed = configuration.planetSeed,
                                                        .tilesPerCubeFace = tilesPerCubeFace,
                                                    });
            const auto solveEnd = std::chrono::steady_clock::now();
            solveMilliseconds = std::chrono::duration<double, std::milli>(solveEnd - solveStart).count();
            if (!solvedTile.uniformZero) {
                solvedActiveTile = true;
                solvedTilePointer = std::make_shared<const RegionalLandscapeTileData>(std::move(solvedTile));
            }
        } catch (...) {
            std::lock_guard<std::mutex> lock(cacheMutex);
            inFlightSolves.erase(tileKey);
            ownedInFlight->failureException = std::current_exception();
            ownedInFlight->completed = true;
            ownedInFlight->completedCondition.notify_all();
            throw;
        }

        {
            std::lock_guard<std::mutex> lock(cacheMutex);
            inFlightSolves.erase(tileKey);
            if (solvedActiveTile) {
                ++statistics.activeTilesSolved;
                statistics.lastActiveTileSolveMilliseconds = solveMilliseconds;
                const auto existingActive = activeTileMap.find(tileKey);
                if (existingActive != activeTileMap.end()) {
                    existingActive->second->second = solvedTilePointer;
                    activeCacheList.splice(activeCacheList.begin(), activeCacheList, existingActive->second);
                } else {
                    activeCacheList.emplace_front(tileKey, solvedTilePointer);
                    activeTileMap.emplace(tileKey, activeCacheList.begin());
                    while (activeCacheList.size() > maximumActiveTiles) {
                        const RegionalLandscapeTileKey evictedKey = activeCacheList.back().first;
                        activeTileMap.erase(evictedKey);
                        activeCacheList.pop_back();
                    }
                }
                statistics.residentActiveTileCount = activeCacheList.size();
            } else {
                ++statistics.uniformZeroTilesSolved;
                if (uniformZeroMap.find(tileKey) == uniformZeroMap.end()) {
                    uniformZeroKeyList.push_front(tileKey);
                    uniformZeroMap.emplace(tileKey, uniformZeroKeyList.begin());
                    while (uniformZeroKeyList.size() > maximumCachedUniformZeroTiles) {
                        const RegionalLandscapeTileKey evictedKey = uniformZeroKeyList.back();
                        uniformZeroMap.erase(evictedKey);
                        uniformZeroKeyList.pop_back();
                    }
                }
            }
            ownedInFlight->solvedTile = solvedTilePointer;
            ownedInFlight->completed = true;
            ownedInFlight->completedCondition.notify_all();
        }
        return solvedTilePointer;
    }
};

RegionalLandscapeCache::RegionalLandscapeCache(RegionalLandscapeCacheConfiguration configuration)
    : implementation_(std::make_unique<Implementation>(std::move(configuration))) {
}

RegionalLandscapeCache::~RegionalLandscapeCache() = default;

bool RegionalLandscapeCache::isValid() const noexcept {
    if (const Implementation* implementation = implementation_.get(); implementation != nullptr) {
        return implementation->valid;
    }
    return false;
}

std::uint32_t RegionalLandscapeCache::tilesPerCubeFace() const noexcept {
    if (const Implementation* implementation = implementation_.get(); implementation != nullptr) {
        return implementation->tilesPerCubeFace;
    }
    return referenceEarthTilesPerCubeFace;
}

double RegionalLandscapeCache::approximateNodeSpacingMeters() const noexcept {
    if (const Implementation* implementation = implementation_.get(); implementation != nullptr) {
        return implementation->approximateNodeSpacingMeters;
    }
    return 0.0;
}

RegionalLandscapeSample RegionalLandscapeCache::sample(const glm::dvec3& unitDirection,
                                                       const RegionalLandscapeQueryContext& context) const {
    if (!isValid() || context.processFields == nullptr || !context.processFields->valid) {
        return {};
    }
    const double filterAttenuation = computeRegionalFilterWidthAttenuation(context.filterWidthMeters);
    if (!(filterAttenuation > 0.0)) {
        return {};
    }
    const RegionalTileBlendSet blendSet = evaluateRegionalTileBlendSet(
        unitDirection, implementation_->configuration.planetRadiusMeters, implementation_->tilesPerCubeFace);
    if (blendSet.count == 0U) {
        return {};
    }

    std::array<std::shared_ptr<const RegionalLandscapeTileData>, 12U> tileHandles{};
    std::array<const RegionalLandscapeTileData*, 12U> tilePointers{};
    for (std::uint32_t entryIndex = 0U; entryIndex < blendSet.count; ++entryIndex) {
        tileHandles[entryIndex] = implementation_->acquireTile(blendSet.entries[entryIndex].tileKey, context);
        tilePointers[entryIndex] = tileHandles[entryIndex].get();
    }
    return combineRegionalLandscapeTileSamples(blendSet, tilePointers, filterAttenuation);
}

RegionalLandscapeCacheStatistics RegionalLandscapeCache::statistics() const noexcept {
    if (implementation_ == nullptr) {
        return {};
    }
    std::lock_guard<std::mutex> lock(implementation_->cacheMutex);
    return implementation_->statistics;
}

} // namespace derivean::engine::regionalLandscape
