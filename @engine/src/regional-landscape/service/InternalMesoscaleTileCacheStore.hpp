#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileKey.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <list>
#include <memory>
#include <mutex>
#include <unordered_map>
#include <utility>

namespace derivean::engine::regionalLandscape::detail {

// Thread-safe single-flight LRU tile cache shared by both the ~500 m regional solver and the ~16 m mesoscale
// stratified solver, eliminating lock re-entrancy across tiers and preserving zero code duplication.
template <typename TileData> class SingleFlightLruTileStore {
  public:
    SingleFlightLruTileStore(std::size_t maximumActiveTiles, TileData uniformZeroPrototype)
        : maximumActiveTiles_(std::max<std::size_t>(maximumActiveTiles, 1U)),
          sharedUniformZeroTile_(std::make_shared<TileData>(std::move(uniformZeroPrototype))) {
    }

    template <typename SolveCallable>
    [[nodiscard]] std::shared_ptr<const TileData> acquireTile(const RegionalLandscapeTileKey& tileKey,
                                                              SolveCallable&& solveTile) const {
        std::shared_ptr<InFlightSolve> ownedInFlight;
        {
            std::unique_lock<std::mutex> lock(cacheMutex_);
            if (const auto activeIterator = activeTileMap_.find(tileKey); activeIterator != activeTileMap_.end()) {
                activeCacheList_.splice(activeCacheList_.begin(), activeCacheList_, activeIterator->second);
                ++statistics_.cacheHits;
                return activeIterator->second->second;
            }
            if (const auto zeroIterator = uniformZeroMap_.find(tileKey); zeroIterator != uniformZeroMap_.end()) {
                uniformZeroKeyList_.splice(uniformZeroKeyList_.begin(), uniformZeroKeyList_, zeroIterator->second);
                ++statistics_.cacheHits;
                return sharedUniformZeroTile_;
            }
            if (const auto inFlightIterator = inFlightSolves_.find(tileKey);
                inFlightIterator != inFlightSolves_.end()) {
                auto sharedInFlight = inFlightIterator->second;
                ++statistics_.cacheMisses;
                sharedInFlight->completedCondition.wait(lock, [&]() noexcept {
                    return sharedInFlight->completed;
                });
                if (sharedInFlight->failureException) {
                    std::rethrow_exception(sharedInFlight->failureException);
                }
                return sharedInFlight->solvedTile ? sharedInFlight->solvedTile : sharedUniformZeroTile_;
            }
            ++statistics_.cacheMisses;
            ownedInFlight = std::make_shared<InFlightSolve>();
            inFlightSolves_.emplace(tileKey, ownedInFlight);
        }

        // Solve tile strictly outside cacheMutex_ so concurrent workers scale linearly without lock contention.
        std::shared_ptr<const TileData> solvedTilePointer = sharedUniformZeroTile_;
        double solveMilliseconds = 0.0;
        bool solvedActive = false;
        try {
            const auto solveStart = std::chrono::steady_clock::now();
            TileData solvedTile = solveTile();
            const auto solveEnd = std::chrono::steady_clock::now();
            solveMilliseconds = std::chrono::duration<double, std::milli>(solveEnd - solveStart).count();
            if (!solvedTile.uniformZero) {
                solvedActive = true;
                solvedTilePointer = std::make_shared<const TileData>(std::move(solvedTile));
            }
        } catch (...) {
            std::lock_guard<std::mutex> lock(cacheMutex_);
            inFlightSolves_.erase(tileKey);
            ownedInFlight->failureException = std::current_exception();
            ownedInFlight->completed = true;
            ownedInFlight->completedCondition.notify_all();
            throw;
        }

        {
            std::lock_guard<std::mutex> lock(cacheMutex_);
            inFlightSolves_.erase(tileKey);
            if (solvedActive) {
                ++statistics_.activeTilesSolved;
                statistics_.lastActiveTileSolveMilliseconds = solveMilliseconds;
                if (const auto existing = activeTileMap_.find(tileKey); existing != activeTileMap_.end()) {
                    existing->second->second = solvedTilePointer;
                    activeCacheList_.splice(activeCacheList_.begin(), activeCacheList_, existing->second);
                } else {
                    activeCacheList_.emplace_front(tileKey, solvedTilePointer);
                    activeTileMap_.emplace(tileKey, activeCacheList_.begin());
                    while (activeCacheList_.size() > maximumActiveTiles_) {
                        const RegionalLandscapeTileKey evictedKey = activeCacheList_.back().first;
                        activeTileMap_.erase(evictedKey);
                        activeCacheList_.pop_back();
                    }
                }
                statistics_.residentActiveTileCount = activeCacheList_.size();
            } else {
                ++statistics_.uniformZeroTilesSolved;
                if (uniformZeroMap_.find(tileKey) == uniformZeroMap_.end()) {
                    uniformZeroKeyList_.push_front(tileKey);
                    uniformZeroMap_.emplace(tileKey, uniformZeroKeyList_.begin());
                    while (uniformZeroKeyList_.size() > maximumCachedUniformZeroTiles) {
                        const RegionalLandscapeTileKey evictedKey = uniformZeroKeyList_.back();
                        uniformZeroMap_.erase(evictedKey);
                        uniformZeroKeyList_.pop_back();
                    }
                }
            }
            ownedInFlight->solvedTile = solvedTilePointer;
            ownedInFlight->completed = true;
            ownedInFlight->completedCondition.notify_all();
        }
        return solvedTilePointer;
    }

    [[nodiscard]] RegionalLandscapeCacheStatistics statistics() const noexcept {
        std::lock_guard<std::mutex> lock(cacheMutex_);
        return statistics_;
    }

  private:
    struct InFlightSolve {
        std::condition_variable completedCondition;
        std::shared_ptr<const TileData> solvedTile;
        std::exception_ptr failureException;
        bool completed = false;
    };

    using ActiveEntry = std::pair<RegionalLandscapeTileKey, std::shared_ptr<const TileData>>;
    using ActiveList = std::list<ActiveEntry>;
    using ZeroList = std::list<RegionalLandscapeTileKey>;

    std::size_t maximumActiveTiles_ = 1U;
    std::shared_ptr<const TileData> sharedUniformZeroTile_;
    mutable std::mutex cacheMutex_;
    mutable ActiveList activeCacheList_;
    mutable std::unordered_map<RegionalLandscapeTileKey, typename ActiveList::iterator, RegionalLandscapeTileKeyHash>
        activeTileMap_;
    mutable ZeroList uniformZeroKeyList_;
    mutable std::unordered_map<RegionalLandscapeTileKey, typename ZeroList::iterator, RegionalLandscapeTileKeyHash>
        uniformZeroMap_;
    mutable std::unordered_map<RegionalLandscapeTileKey, std::shared_ptr<InFlightSolve>, RegionalLandscapeTileKeyHash>
        inFlightSolves_;
    mutable RegionalLandscapeCacheStatistics statistics_{};
};

} // namespace derivean::engine::regionalLandscape::detail
