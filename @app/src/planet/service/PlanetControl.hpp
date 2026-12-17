// Cohesive PlanetControl application controller (279 lines): declares authoritative planet run lifecycle,
// orbital/flat-map navigation, 3D surface exploration, local surface flow, live bolides, and physical seismics.
#pragma once

#include "planet-poi/schema/PlanetPointOfInterestCatalog.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "planet-storage/service/PlanetStorage.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/fn/PlanetSlot.hpp"
#include "planet/schema/PendingSurfaceFlowSidecar.hpp"
#include "planet/schema/PlanetFrame.hpp"
#include "planet/service/PlanetMapPreparationWorker.hpp"
#include "seismic-mechanics/schema/LiveSeismicSystem.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/schema/ActiveSurfaceBolideState.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"
#include "surface-explorer/schema/SurfaceMotion.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>

namespace derivean::application {

class PlanetControl final {
  public:
    using Result = engine::planetRun::CommandResult;
    using Status = engine::planetRun::Status;
    using StorageStatus = engine::planetStorage::StorageStatus<engine::planetRun::Snapshot>;
    using Frame = std::shared_ptr<const PlanetFrame>;

    PlanetControl();
    ~PlanetControl();

    void prepareStorage(std::expected<PlanetSlotDirectories, std::string> directories = preparePlanetSlotDirectories());
    [[nodiscard]] bool storageAvailable() const noexcept;
    [[nodiscard]] bool hasSavedPlanet() const noexcept;
    void refreshSavedPlanetAvailability();

    [[nodiscard]] Status read() const;
    [[nodiscard]] StorageStatus readWithStorage() const;
    [[nodiscard]] std::uint64_t pumpStorage();

    [[nodiscard]] Result start(engine::planetRun::Configuration configuration);
    [[nodiscard]] Result play();
    [[nodiscard]] Result advance(engine::planetRun::StepInput steps, std::optional<std::uint64_t> runIdentity = {},
                                 std::optional<std::uint64_t> revision = {});
    [[nodiscard]] Result runTo(engine::planetRun::StepInput targetStep);
    [[nodiscard]] Result pause();
    [[nodiscard]] Result resume();
    [[nodiscard]] Result enterDayTime();
    [[nodiscard]] Result returnToDeepTime();
    [[nodiscard]] Result advanceDayTime(simulation::time::ExactSeconds durationSeconds,
                                        std::optional<std::uint64_t> runIdentity = {},
                                        std::optional<std::uint64_t> revision = {});
    [[nodiscard]] Result savePlanet(std::optional<std::string_view> slot = {});
    [[nodiscard]] Result loadPlanet(std::optional<std::string_view> slot = {});
    void holdStorageForQuit(bool held) noexcept;

    [[nodiscard]] engine::planetView::View view() const;
    void showInspector(bool visible);
    [[nodiscard]] bool inspectorVisible() const;

    void resizeViewport(std::uint32_t widthPixels, std::uint32_t heightPixels, float pixelDensity,
                        bool guideVisible = false);

    [[nodiscard]] Result rotate(double deltaHorizontalRadians, double deltaVerticalRadians);
    [[nodiscard]] Result panFlatMapPixels(double deltaHorizontalPixels, double deltaVerticalPixels);
    [[nodiscard]] Result zoom(double factor);
    [[nodiscard]] Result resetCamera();
    [[nodiscard]] Result setDaylight(bool daylight);
    [[nodiscard]] Result setFlatMap(bool enabled);
    [[nodiscard]] Result toggleFlatMap();
    [[nodiscard]] Result setShowGrid(bool showGrid);
    [[nodiscard]] Result toggleShowGrid();
    [[nodiscard]] Result setLayer(engine::planetView::Layer layer);
    [[nodiscard]] Result cycleLayer();
    [[nodiscard]] Result setDepth(double depthMeters);
    [[nodiscard]] Result selectPosition(core::Vector3Double positionMeters);
    [[nodiscard]] Result pick(double normalizedHorizontal, double normalizedVertical);
    [[nodiscard]] Result pickPixel(double horizontal, double vertical);
    [[nodiscard]] Result landAtPixel(double horizontal, double vertical);
    [[nodiscard]] Result focusPointOfInterest(
        const engine::planetPointOfInterest::PlanetPointOfInterest& pointOfInterest, bool zoomCloser = false);
    [[nodiscard]] Result travelToPointOfInterest(
        const engine::planetPointOfInterest::PlanetPointOfInterest& pointOfInterest);
    [[nodiscard]] Result watchUpcomingBolideImpact(const engine::surfaceBolides::UpcomingBolideForecast& forecast);
    [[nodiscard]] Result watchNextUpcomingBolide();
    [[nodiscard]] Result triggerLocalSeismicEvent(double momentMagnitude, double strikeAzimuthRadians = 0.0,
                                                  bool allowGroundFissure = true, bool allowNewmarkRockfall = true);
    [[nodiscard]] Result applyView(engine::planetView::View nextView);

    // 3D surface landing, walking/flying navigation, and chunk streaming controls.
    [[nodiscard]] Result enterLocalSurface(std::optional<core::Vector3Double> targetDirection = {},
                                           bool startFlying = false, double startAltitudeMeters = 0.0,
                                           std::optional<double> yawRadians = {},
                                           std::optional<double> pitchRadians = {});
    [[nodiscard]] Result leaveLocalSurface();
    [[nodiscard]] Result setSurfaceMapOverlay(bool open);
    [[nodiscard]] Result toggleSurfaceMapOverlay();
    [[nodiscard]] Result setSurfaceFlatMap(bool enabled);
    [[nodiscard]] Result toggleSurfaceFlatMap();
    [[nodiscard]] Result teleportSurface(core::Vector3Double unitDirection);
    [[nodiscard]] Result teleportSurfacePixel(double horizontal, double vertical);
    [[nodiscard]] Result turnSurface(double deltaYawRadians, double deltaPitchRadians);
    [[nodiscard]] Result setSurfaceOrientation(double yawRadians, double pitchRadians);
    [[nodiscard]] Result setSurfaceFlying(bool flying);
    [[nodiscard]] Result toggleSurfaceFlight();
    [[nodiscard]] Result adjustSurfaceCruiseSpeed(double wheelNotches);
    [[nodiscard]] Result setSurfaceCruiseSpeed(double speedMetersPerSecond);
    [[nodiscard]] Result setSurfaceVoxelGrid(bool visible);
    [[nodiscard]] Result toggleSurfaceVoxelGrid();
    [[nodiscard]] Result setSurfaceFlashlightMode(render::world::SurfaceFlashlightMode mode);
    [[nodiscard]] Result cycleSurfaceFlashlightMode();
    [[nodiscard]] Result setSurfaceLiveTimePlaying(bool playing);
    [[nodiscard]] Result toggleSurfaceLiveTime();
    [[nodiscard]] Result stepSurfaceLiveTime(double deltaSeconds);
    [[nodiscard]] Result stepSurfaceMotion(const engine::surfaceExplorer::SurfaceMotion& motion, double deltaSeconds);

    [[nodiscard]] bool surfaceActive() const noexcept {
        return surface_.active;
    }

    [[nodiscard]] bool surfaceMapOverlayOpen() const noexcept {
        return surface_.active && surface_.mapOverlayOpen;
    }

    [[nodiscard]] bool surfaceFlatMap() const noexcept {
        return surface_.active && surface_.mapOverlayOpen && view_.flatMap;
    }

    [[nodiscard]] bool isFlatMapActive() const noexcept {
        return (!surface_.active || surface_.mapOverlayOpen) && view_.flatMap;
    }

    [[nodiscard]] const PlanetSurfaceFrame& surfaceState() const noexcept {
        return surface_;
    }

    void recordSurfaceRenderStats(std::size_t visibleChunkCount, std::uint32_t mixedChunkCount,
                                  std::uint32_t wallCount) noexcept {
        lastVisibleChunkCount_ = visibleChunkCount;
        lastMixedChunkCount_ = mixedChunkCount;
        lastWallCount_ = wallCount;
    }

    [[nodiscard]] std::size_t surfaceVisibleChunkCount() const noexcept {
        return lastVisibleChunkCount_;
    }

    [[nodiscard]] std::uint32_t surfaceMixedChunkCount() const noexcept {
        return lastMixedChunkCount_;
    }

    [[nodiscard]] std::uint32_t surfaceWallCount() const noexcept {
        return lastWallCount_;
    }

    [[nodiscard]] double lastSurfaceFlowMilliseconds() const noexcept {
        return lastSurfaceFlowMilliseconds_;
    }

    [[nodiscard]] double lastSurfaceCollisionMilliseconds() const noexcept {
        return lastSurfaceCollisionMilliseconds_;
    }

    [[nodiscard]] bool surfaceFlowCatchUpPending() const noexcept;
    [[nodiscard]] bool hasCompletedMapPreparation() const noexcept;
    [[nodiscard]] bool hasMapPreparationInFlight() const noexcept;

    [[nodiscard]] std::expected<Frame, std::string> prepare(bool allowAsynchronousPreparation = false);
    [[nodiscard]] const PlanetFrame* presented() const;
    [[nodiscard]] std::optional<std::uint64_t> presentedFrameNumber() const;
    void invalidatePresentation() noexcept;

    template <typename Submit>
    [[nodiscard]] std::optional<std::uint64_t> publish(const Frame& frame, bool visible, Submit&& submit) {
        const bool accepted = authorizePresentation(frame, visible);
        if (!submit(accepted) || !accepted) {
            return std::nullopt;
        }
        return recordSubmission(frame, visible);
    }

  private:
    [[nodiscard]] Result requestStorage(engine::planetStorage::OperationKind kind,
                                        std::optional<std::string_view> slot);
    [[nodiscard]] Result verifyBoundary(std::optional<std::uint64_t> runIdentity,
                                        std::optional<std::uint64_t> revision) const;
    [[nodiscard]] SDL_Rect currentPlanetViewport() const noexcept;
    [[nodiscard]] double currentViewportAspectRatio() const noexcept;
    void resetView(std::uint64_t runIdentity);
    void resetSurfaceState();
    void cancelAsynchronousSurfaceFlowCatchUp() noexcept;
    [[nodiscard]] bool pollAsynchronousSurfaceFlowCatchUp();
    void refreshLocalSurfaceFlowPatch(const engine::planetRun::Snapshot& snapshot, bool forceReinitialize);
    void synchronizeSurfaceWithSnapshot(const engine::planetRun::Snapshot& snapshot);
    void refreshSurfaceSelection(const engine::planetRun::Snapshot& snapshot);
    [[nodiscard]] engine::surfaceBolides::ExactBolideTimestamp computeEffectiveBolideTimestamp(
        const engine::planetRun::Snapshot& snapshot) const noexcept;
    void refreshUpcomingBolideForecast(const engine::planetRun::Snapshot& snapshot, std::uint64_t configurationSeed);
    void synchronizeLiveBolideState(const engine::planetRun::Snapshot& snapshot);
    void advanceLiveBolideStateForStep(const engine::planetRun::Snapshot& snapshot, double deltaSeconds,
                                       bool& craterExcavatedOut);
    void synchronizeLiveSeismicState(const engine::planetRun::Snapshot& snapshot);
    void coupleBolideImpactsToSeismicsAndFlow(const engine::planetRun::Snapshot& snapshot,
                                              const engine::surfaceBolides::LiveSurfaceBolideStepOutcome& outcome);
    void advanceLiveSeismicStateForStep(const engine::planetRun::Snapshot& snapshot, double deltaSeconds,
                                        bool& seismicTerrainChangedOut);
    void refreshSurfaceDynamicBolidePresentation(const engine::planetRun::Snapshot& snapshot);
    [[nodiscard]] bool authorizePresentation(const Frame& frame, bool visible);
    [[nodiscard]] std::uint64_t recordSubmission(Frame frame, bool visible);

    engine::planetRun::PlanetRun run_;
    engine::planetStorage::PlanetStorage storage_;
    std::expected<PlanetSlotDirectories, std::string> directories_ = std::unexpected("Planet storage unavailable.");
    bool hasSavedPlanet_ = false;
    std::optional<std::pair<std::uint64_t, engine::planetStorage::OperationPhase>> lastObservedStorageState_;
    PendingSurfaceFlowSidecar pendingSurfaceFlowSidecar_{};
    std::optional<std::pair<std::uint64_t, std::string>> sidecarStorageError_;
    bool storageHeldForQuit_ = false;

    engine::planetView::View view_{};
    std::uint64_t viewRunIdentity_ = 0U;
    bool inspectorVisible_ = false;
    bool guideVisible_ = false;
    std::uint32_t widthPixels_ = 1440U;
    std::uint32_t heightPixels_ = 900U;
    float pixelDensity_ = 1.0f;

    std::uint64_t cachedMapRunIdentity_ = 0U;
    std::uint64_t cachedMapRevision_ = 0U;
    std::uint64_t cachedMapPublicationSerial_ = 0U;
    std::shared_ptr<const render::world::PlanetSurfaceMap> cachedSurfaceMap_;
    std::uint64_t cachedPointOfInterestRunIdentity_ = 0U;
    std::uint64_t cachedPointOfInterestRevision_ = 0U;
    std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> cachedPointOfInterestCatalog_;
    std::unique_ptr<PlanetMapPreparationWorker> mapPreparationWorker_;

    PlanetSurfaceFrame surface_{};
    std::unique_ptr<engine::surfaceExplorer::SurfacePlayerCollision> surfaceCollision_;
    std::unique_ptr<engine::surfaceFlowPatch::PersistentSurfaceFlowStore> surfaceFlowStore_;
    std::unique_ptr<core::WorkQueue> surfaceFlowWorkQueue_;
    std::unique_ptr<engine::surfaceFlowPatch::SurfaceFlowTileCatchUpWorker> surfaceFlowCatchUpWorker_;
    std::unique_ptr<engine::surfaceBolides::LiveSurfaceBolideSystem> liveBolideSystem_;
    std::unique_ptr<engine::seismicMechanics::LiveSeismicSystem> liveSeismicSystem_;
    std::uint64_t cachedBolideForecastRunIdentity_ = 0U;
    std::uint64_t cachedBolideForecastMatterRevision_ = 0U;
    engine::surfaceBolides::ExactBolideTimestamp cachedBolideForecastTimestamp_{};
    std::optional<engine::surfaceBolides::UpcomingBolideForecast> cachedUpcomingBolide_;
    std::uint64_t surfaceRevision_ = 0U;
    std::size_t lastVisibleChunkCount_ = 0U;
    std::uint32_t lastMixedChunkCount_ = 0U;
    std::uint32_t lastWallCount_ = 0U;
    double lastSurfaceFlowMilliseconds_ = 0.0;
    double lastSurfaceCollisionMilliseconds_ = 0.0;
    bool surfaceMotionSteppedSinceLiveStep_ = false;
    double lastSurfaceHorizontalSpeedMetersPerSecond_ = 0.0;
    std::chrono::steady_clock::time_point lastSurfaceHorizontalMotionTimestamp_{};
    bool hasSurfaceHorizontalMotionTimestamp_ = false;

    Frame prepared_;
    Frame submitted_;
    bool planetVisible_ = false;
    std::uint64_t submittedFrameNumber_ = 0U;
};

} // namespace derivean::application
