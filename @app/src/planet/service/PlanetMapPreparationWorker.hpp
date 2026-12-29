#pragma once

#include "planet-poi/schema/PlanetPointOfInterestCatalog.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapBuildOptions.hpp"
#include "terrain-archetypes/schema/PlanetArchetypeCatalog.hpp"

#include <condition_variable>
#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <thread>
#include <vector>

namespace derivean::application {

// Dedicated asynchronous background worker that builds PlanetSurfaceMap (leasing the shared Utility WorkQueue),
// PlanetPointOfInterestCatalog, and PlanetArchetypeCatalog off the main UI thread, with latest-pending request
// coalescing so Deep-Time stepping never stalls desktop rendering.
class PlanetMapPreparationWorker final {
  public:
    PlanetMapPreparationWorker();
    ~PlanetMapPreparationWorker();

    PlanetMapPreparationWorker(const PlanetMapPreparationWorker&) = delete;
    PlanetMapPreparationWorker& operator=(const PlanetMapPreparationWorker&) = delete;
    PlanetMapPreparationWorker(PlanetMapPreparationWorker&&) = delete;
    PlanetMapPreparationWorker& operator=(PlanetMapPreparationWorker&&) = delete;

    // Enqueues or coalesces the latest snapshot revision for asynchronous background preparation (never blocks).
    void requestLatest(std::uint64_t runIdentity, std::uint64_t revision, std::uint64_t planetSeed,
                       std::shared_ptr<const engine::planetRun::Snapshot> snapshot,
                       const render::world::PlanetSurfaceMapBuildOptions& buildOptions = {});

    // Non-blocking poll that retrieves the newest completed results for runIdentity when available.
    [[nodiscard]] bool pollCompleted(
        std::uint64_t runIdentity, std::uint64_t& revisionOut, std::uint64_t& publicationSerialOut,
        std::shared_ptr<const render::world::PlanetSurfaceMap>& surfaceMapOut,
        std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>& catalogOut,
        std::uint64_t& pointOfInterestRevisionOut,
        std::shared_ptr<const engine::terrainArchetypes::PlanetArchetypeCatalog>* archetypeCatalogOut = nullptr,
        std::uint64_t* archetypeCatalogRevisionOut = nullptr);

    // Non-blocking check whether a newer completed result (revision or build-option upgrade) is ready for runIdentity.
    [[nodiscard]] bool hasCompletedNewerThan(std::uint64_t runIdentity, std::uint64_t cachedRevision,
                                             std::uint64_t cachedPublicationSerial, bool hasCachedMap) const noexcept;

    // Non-blocking check whether a background map preparation job is currently queued or running.
    [[nodiscard]] bool isWorkInFlight() const noexcept;

    // Ensures the exact (runIdentity, revision) bundle is built on the parallel worker pool (used when paused).
    void waitForExact(
        std::uint64_t runIdentity, std::uint64_t revision, std::uint64_t planetSeed,
        std::shared_ptr<const engine::planetRun::Snapshot> snapshot,
        std::shared_ptr<const render::world::PlanetSurfaceMap>& surfaceMapOut,
        std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>& catalogOut,
        std::uint64_t* publicationSerialOut = nullptr,
        const render::world::PlanetSurfaceMapBuildOptions& buildOptions = {},
        std::shared_ptr<const engine::terrainArchetypes::PlanetArchetypeCatalog>* archetypeCatalogOut = nullptr);

    // Discards any pending or stale completed results when resetting to a new planet run.
    void cancelAndReset();

    // Drops any queued non-immediate live preview request when Fast Generation mode is active.
    void cancelPendingLiveRequest() noexcept;

    // Moves superseded heavy shared objects (snapshots, maps, frames) to the Utility worker thread for deallocation.
    void retireObject(std::shared_ptr<const void> object) noexcept;

  private:
    struct PreparationRequest {
        std::uint64_t generation = 0U;
        std::uint64_t runIdentity = 0U;
        std::uint64_t revision = 0U;
        std::uint64_t planetSeed = 0U;
        std::shared_ptr<const engine::planetRun::Snapshot> snapshot;
        render::world::PlanetSurfaceMapBuildOptions buildOptions{};
        bool immediate = false;
    };

    struct CompletedPreparation {
        std::uint64_t generation = 0U;
        std::uint64_t runIdentity = 0U;
        std::uint64_t revision = 0U;
        std::uint64_t pointOfInterestRevision = 0U;
        std::uint64_t archetypeCatalogRevision = 0U;
        std::uint64_t publicationSerial = 0U;
        std::shared_ptr<const render::world::PlanetSurfaceMap> surfaceMap;
        std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> pointOfInterestCatalog;
        std::shared_ptr<const engine::terrainArchetypes::PlanetArchetypeCatalog> archetypeCatalog;
    };

    [[nodiscard]] std::uint64_t enqueueRequest(std::uint64_t runIdentity, std::uint64_t revision,
                                               std::uint64_t planetSeed,
                                               std::shared_ptr<const engine::planetRun::Snapshot> snapshot,
                                               const render::world::PlanetSurfaceMapBuildOptions& buildOptions,
                                               bool immediate);
    void runWorkerLoop();

    mutable std::mutex mutex_;
    std::condition_variable wakeCondition_;
    std::condition_variable completedCondition_;
    bool stopRequested_ = false;
    bool busy_ = false;
    std::uint64_t generation_ = 0U;
    std::uint64_t nextPublicationSerial_ = 1U;
    std::uint64_t activeGeneration_ = 0U;
    std::uint64_t activeRunIdentity_ = 0U;
    std::uint64_t activeRevision_ = 0U;
    render::world::PlanetSurfaceMapBuildOptions activeBuildOptions_{};
    std::optional<PreparationRequest> pendingRequest_;
    std::optional<CompletedPreparation> completedResult_;
    std::vector<std::shared_ptr<const void>> retiredObjects_;
    std::jthread workerThread_;
};

} // namespace derivean::application
