#pragma once

#include "globe-tiles/schema/BakedGlobeTileData.hpp"
#include "globe-tiles/schema/GlobeTileKey.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"

#include <condition_variable>
#include <cstdint>
#include <deque>
#include <memory>
#include <mutex>
#include <optional>
#include <span>
#include <stop_token>
#include <thread>
#include <vector>

namespace derivean::render::world {

// Asynchronous background baker for equiangular cubed-sphere LOD tiles. Owns a single Utility-QoS coordinator
// jthread that leases the shared Utility WorkQueue so interactive orbital rendering never blocks or oversubscribes.
class GlobeTileBakeWorker final {
  public:
    GlobeTileBakeWorker();
    ~GlobeTileBakeWorker();

    GlobeTileBakeWorker(const GlobeTileBakeWorker&) = delete;
    GlobeTileBakeWorker& operator=(const GlobeTileBakeWorker&) = delete;
    GlobeTileBakeWorker(GlobeTileBakeWorker&&) = delete;
    GlobeTileBakeWorker& operator=(GlobeTileBakeWorker&&) = delete;

    // Resets pending/completed queues for a new authoritative relief revision and returns the new generation token.
    [[nodiscard]] std::uint64_t resetForRelief(
        std::shared_ptr<const engine::surfaceExplorer::AuthoritativeCrustalReliefData> authoritativeRelief,
        std::uint64_t sourceRevision, double meanSurfaceRadiusMeters);

    // Replaces the ordered missing-tile queue for expectedGeneration (highest priority first; never blocks).
    void replacePendingQueue(std::uint64_t expectedGeneration, std::span<const GlobeTileKey> orderedMissingKeys);

    // Non-blocking drain of baked tiles belonging to expectedGeneration.
    [[nodiscard]] std::vector<BakedGlobeTileData> drainCompleted(std::uint64_t expectedGeneration);

    // Non-blocking check whether any tile is queued, baking, or awaiting drain.
    [[nodiscard]] bool hasPendingWork() const noexcept;

    // Blocks until the current pending queue and in-flight tile finish (used strictly by headless convergence).
    void waitForIdle() noexcept;

  private:
    void runCoordinatorLoop();

    mutable std::mutex mutex_;
    std::condition_variable wakeCondition_;
    std::condition_variable idleCondition_;
    bool stopRequested_ = false;
    std::uint64_t activeGeneration_ = 0U;
    std::shared_ptr<const engine::surfaceExplorer::AuthoritativeCrustalReliefData> activeRelief_;
    std::uint64_t activeSourceRevision_ = 0U;
    double activeMeanSurfaceRadiusMeters_ = 6.371e6;
    std::deque<GlobeTileKey> pendingQueue_;
    std::optional<GlobeTileKey> inFlightTileKey_;
    std::uint64_t inFlightGeneration_ = 0U;
    std::vector<BakedGlobeTileData> completedTiles_;
    std::stop_source activeJobStopSource_{};
    std::jthread coordinatorThread_;
};

} // namespace derivean::render::world
