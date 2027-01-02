// Cohesive application-layer PlanetControl facade (351 lines): owns PlanetRun plus viewport, map-cache, surface,
// flow, hazard, storage, frame-pacing, display output, and presentation states behind one synchronized boundary.
#pragma once

#include "live-surface-time/schema/DayNightTimeScalePreset.hpp"
#include "planet-run/schema/SurfaceLandingAvailability.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "planet-storage/schema/DiscoveredPlanetArchive.hpp"
#include "planet-storage/schema/PlanetStorageOutcome.hpp"
#include "planet-storage/schema/PlanetStorageTarget.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/schema/PlanetLiveHazardSession.hpp"
#include "planet/schema/PlanetMapCacheState.hpp"
#include "planet/schema/PlanetPresentationState.hpp"
#include "planet/schema/PlanetStorageState.hpp"
#include "planet/schema/PlanetSurfaceFlowSession.hpp"
#include "planet/schema/PlanetSurfaceSessionState.hpp"
#include "planet/schema/PlanetViewportState.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-explorer/schema/SurfaceMotion.hpp"
#include "surface-inspection/constant/SurfaceInspectionConstants.hpp"
#include "surface-inspection/schema/LiveMesoInspectionSampler.hpp"
#include "surface-inspection/schema/SurfacePointInspectionReport.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <functional>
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
    using Frame = std::shared_ptr<const PlanetFrame>;

    PlanetControl();
    ~PlanetControl();

    [[nodiscard]] Status read() const;
    [[nodiscard]] std::uint64_t pollBackgroundState();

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
    [[nodiscard]] std::expected<PlanetStorageOutcome, std::string> savePlanetArchive(
        const PlanetStorageTarget& target = {});
    [[nodiscard]] std::expected<PlanetStorageOutcome, std::string> loadPlanetArchive(
        const PlanetStorageTarget& target = {});
    [[nodiscard]] std::vector<DiscoveredPlanetArchive> listSavedPlanetArchives() const;
    void setStorageDirectoryOverride(std::optional<std::filesystem::path> directory);

    [[nodiscard]] std::uint64_t storageGeneration() const noexcept {
        return storage_.storageGeneration;
    }

    [[nodiscard]] engine::planetView::View view() const;
    void showInspector(bool visible);
    [[nodiscard]] bool inspectorVisible() const;
    void setPerformanceOverlayVisible(bool visible);
    [[nodiscard]] bool performanceOverlayVisible() const;
    void setClayGeometryMode(bool enabled);
    [[nodiscard]] bool clayGeometryMode() const;
    void setTemporalResolutionMode(render::temporalSuperResolution::TemporalResolutionMode mode);
    [[nodiscard]] render::temporalSuperResolution::TemporalResolutionMode temporalResolutionMode() const noexcept;
    void setTemporalFixedRenderScale(float renderScale);
    [[nodiscard]] float temporalFixedRenderScale() const noexcept;
    void cycleTemporalResolutionMode();
    void setFramePacingPolicy(render::device::FramePacingPolicy policy);
    [[nodiscard]] render::device::FramePacingPolicy framePacingPolicy() const noexcept;
    void setQuietLaptopModeSetting(render::device::QuietLaptopModeSetting setting);
    [[nodiscard]] render::device::QuietLaptopModeSetting quietLaptopModeSetting() const noexcept;
    void setHighDynamicRangePreference(render::device::HighDynamicRangePreference preference);
    [[nodiscard]] render::device::HighDynamicRangePreference highDynamicRangePreference() const noexcept;
    void setAudioEnabled(bool enabled);
    [[nodiscard]] bool audioEnabled() const noexcept;
    [[nodiscard]] const PlanetPresentationPreferences& presentationPreferences() const noexcept;
    void updateDesktopFramePacingTelemetry(const DesktopFramePacingTelemetry& telemetry) noexcept;
    [[nodiscard]] DesktopFramePacingTelemetry desktopFramePacingTelemetry() const noexcept;
    void updateDesktopDisplayOutputTelemetry(const DesktopDisplayOutputTelemetry& telemetry) noexcept;
    [[nodiscard]] DesktopDisplayOutputTelemetry desktopDisplayOutputTelemetry() const noexcept;
    void updateFrameProfilerSnapshot(const engine::frameProfiler::FrameProfilerSnapshot& snapshot) noexcept;
    [[nodiscard]] engine::frameProfiler::FrameProfilerSnapshot frameProfilerSnapshot() const noexcept;

    [[nodiscard]] bool fastGenerationMode() const noexcept {
        return viewport_.fastGenerationMode;
    }

    [[nodiscard]] Result setFastGenerationMode(bool enabled);
    [[nodiscard]] Result toggleFastGenerationMode();
    void retireOffMainThread(std::shared_ptr<const void> object) noexcept;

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
    [[nodiscard]] Result setShowContours(bool showContours);
    [[nodiscard]] Result toggleShowContours();
    [[nodiscard]] Result setLayer(engine::planetView::Layer layer);
    [[nodiscard]] Result setVectorOverlay(engine::planetView::VectorOverlayMode vectorOverlay);
    [[nodiscard]] Result cycleVectorOverlay();
    [[nodiscard]] Result setDepth(double depthMeters);
    [[nodiscard]] Result selectCenter();
    [[nodiscard]] Result selectPosition(core::Vector3Double positionMeters);
    [[nodiscard]] Result pick(double normalizedHorizontal, double normalizedVertical);
    [[nodiscard]] Result pickPixel(double horizontal, double vertical);
    [[nodiscard]] Result clearSelection();
    [[nodiscard]] Result landAtPixel(double horizontal, double vertical);
    [[nodiscard]] Result focusPointOfInterest(
        const engine::planetPointOfInterest::PlanetPointOfInterest& pointOfInterest, bool zoomCloser = false);
    [[nodiscard]] Result travelToPointOfInterest(
        const engine::planetPointOfInterest::PlanetPointOfInterest& pointOfInterest);
    [[nodiscard]] Result travelToArchetypePin(const engine::terrainArchetypes::PlanetArchetypePin& archetypePin);
    [[nodiscard]] Result watchUpcomingBolideImpact(const engine::surfaceBolides::UpcomingBolideForecast& forecast);
    [[nodiscard]] Result watchNextUpcomingBolide();
    [[nodiscard]] Result requestWatchUpcomingBolideImpact(
        const engine::surfaceBolides::UpcomingBolideForecast& forecast);
    [[nodiscard]] Result applyView(engine::planetView::View nextView);

    // 3D surface landing, walking/flying navigation, and chunk streaming controls.
    [[nodiscard]] engine::planetRun::SurfaceLandingAvailability surfaceLandingAvailability() const;
    [[nodiscard]] bool isSurfaceLandingUnlocked() const;
    [[nodiscard]] Result enterLocalSurface(std::optional<core::Vector3Double> targetDirection = {},
                                           bool startFlying = false, double startAltitudeMeters = 0.0,
                                           std::optional<double> yawRadians = {},
                                           std::optional<double> pitchRadians = {},
                                           std::optional<double> requestedLocalElapsedSeconds = {});
    [[nodiscard]] Result leaveLocalSurface();
    [[nodiscard]] Result setSurfaceMapOverlay(bool open);
    [[nodiscard]] Result toggleSurfaceMapOverlay();
    [[nodiscard]] Result setSurfaceFlatMap(bool enabled);
    [[nodiscard]] Result toggleSurfaceFlatMap();
    [[nodiscard]] Result teleportSurface(core::Vector3Double unitDirection);
    [[nodiscard]] Result teleportSurfaceAim();
    [[nodiscard]] Result teleportSurfacePixel(double horizontal, double vertical);
    [[nodiscard]] Result turnSurface(double deltaYawRadians, double deltaPitchRadians);
    [[nodiscard]] Result setSurfaceOrientation(double yawRadians, double pitchRadians);
    [[nodiscard]] Result setSurfaceFlying(bool flying);
    [[nodiscard]] Result toggleSurfaceFlight();
    [[nodiscard]] Result adjustSurfaceCruiseSpeed(double wheelNotches);
    [[nodiscard]] Result setSurfaceCruiseSpeed(double speedMetersPerSecond);
    [[nodiscard]] Result setSurfaceFlashlightMode(render::world::SurfaceFlashlightMode mode);
    [[nodiscard]] Result cycleSurfaceFlashlightMode();
    [[nodiscard]] Result setSurfaceLiveTimePlaying(bool playing);
    [[nodiscard]] Result toggleSurfaceLiveTime();
    [[nodiscard]] Result setSurfaceDayNightTimeScalePreset(engine::liveSurfaceTime::DayNightTimeScalePreset preset);
    [[nodiscard]] Result stepSurfaceDayNightTimeScalePreset(int deltaSteps);
    [[nodiscard]] Result stepSurfaceLiveTime(double deltaSeconds);
    [[nodiscard]] Result stepSurfaceWallClockLiveTime(double wallClockDeltaSeconds);
    [[nodiscard]] Result stepSurfaceDayTimeJumpPreset(int deltaSteps);
    [[nodiscard]] Result requestJumpSurfaceDayTime();
    [[nodiscard]] Result jumpSurfaceDayTime();
    [[nodiscard]] Result stepSurfaceMotion(const engine::surfaceExplorer::SurfaceMotion& motion, double deltaSeconds);

    void setLiveMesoInspectionSamplerProvider(
        std::function<engine::surfaceInspection::LiveMesoInspectionSampler()> provider) noexcept;
    [[nodiscard]] std::expected<engine::surfaceInspection::SurfacePointInspectionReport, std::string>
    inspectSurfaceScreenPoint(
        double screenNormalizedX, double screenNormalizedY,
        double maximumDistanceMeters = engine::surfaceInspection::defaultSurfaceInspectionMaximumDistanceMeters,
        std::optional<bool> showOverlay = std::nullopt);
    [[nodiscard]] std::expected<engine::surfaceInspection::SurfacePointInspectionReport, std::string>
    inspectSurfaceGeographicPoint(
        double latitudeDegrees, double longitudeDegrees,
        double maximumDistanceMeters = engine::surfaceInspection::defaultSurfaceInspectionMaximumDistanceMeters,
        std::optional<bool> showOverlay = std::nullopt);
    void setSurfaceInspectorVisible(bool visible);

    [[nodiscard]] bool surfaceInspectorVisible() const noexcept {
        return surfaceSession_.surface.surfaceInspectorVisible;
    }

    [[nodiscard]] std::shared_ptr<const engine::surfaceInspection::SurfacePointInspectionReport>
    surfaceInspectionReport() const noexcept {
        return surfaceSession_.surface.surfaceInspectionReport;
    }

    [[nodiscard]] bool hasPendingSurfaceTimeTransition() const noexcept;
    [[nodiscard]] std::optional<std::string> takePendingSurfaceTimeTransitionError();
    [[nodiscard]] std::shared_ptr<core::WorkQueue> sharedInteractiveWorkQueue();

    [[nodiscard]] core::WorkQueue* interactiveWorkQueue() const noexcept {
        return surfaceFlow_.workQueue.get();
    }

    [[nodiscard]] bool surfaceActive() const noexcept {
        return surfaceSession_.surface.active;
    }

    [[nodiscard]] bool surfaceMapOverlayOpen() const noexcept {
        return surfaceSession_.surface.active && surfaceSession_.surface.mapOverlayOpen;
    }

    [[nodiscard]] bool surfaceFlatMap() const noexcept {
        return surfaceSession_.surface.active && surfaceSession_.surface.mapOverlayOpen && viewport_.view.flatMap;
    }

    [[nodiscard]] bool isFlatMapActive() const noexcept {
        return (!surfaceSession_.surface.active || surfaceSession_.surface.mapOverlayOpen) && viewport_.view.flatMap;
    }

    [[nodiscard]] const PlanetSurfaceFrame& surfaceState() const noexcept {
        return surfaceSession_.surface;
    }

    void recordSurfaceRenderStatistics(const SurfaceRenderStatistics& renderStatistics) noexcept {
        surfaceSession_.renderStatistics = renderStatistics;
    }

    void updateLocalSignedDistanceCollisionField(
        std::shared_ptr<const engine::surfaceExplorer::LocalSignedDistanceCollisionField> field) noexcept {
        const bool validAuthoritativeGpuField =
            field != nullptr && field->isReady() && field->authoritativeGpuVolumetricField;
        surfaceSession_.latestBandASignedDistanceField = field;
        if (surfaceSession_.surfaceCollision != nullptr) {
            surfaceSession_.surfaceCollision->setLocalSignedDistanceField(std::move(field));
        }
        if (validAuthoritativeGpuField && surfaceSession_.pendingInitialVolumetricSettle &&
            surfaceSession_.surface.active && !surfaceSession_.surface.explorer.flying) {
            surfaceSession_.pendingInitialVolumetricSettle = false;
            surfaceSession_.surface.explorer.grounded = false;
        }
    }

    [[nodiscard]] std::shared_ptr<const engine::surfaceExplorer::LocalSignedDistanceCollisionField>
    latestBandASignedDistanceField() const noexcept {
        return surfaceSession_.latestBandASignedDistanceField;
    }

    [[nodiscard]] const SurfaceRenderStatistics& surfaceRenderStatistics() const noexcept {
        return surfaceSession_.renderStatistics;
    }

    [[nodiscard]] std::size_t surfaceVisibleChunkCount() const noexcept {
        return surfaceSession_.renderStatistics.visibleChunkCount;
    }

    [[nodiscard]] std::uint32_t surfaceHeightfieldChunkCount() const noexcept {
        return surfaceSession_.renderStatistics.heightfieldChunkCount;
    }

    [[nodiscard]] double lastSurfaceFlowMilliseconds() const noexcept {
        return surfaceFlow_.lastStepMilliseconds;
    }

    [[nodiscard]] double lastSurfaceCollisionMilliseconds() const noexcept {
        return surfaceSession_.lastSurfaceCollisionMilliseconds;
    }

    [[nodiscard]] engine::surfaceExplorer::AsyncCollisionMeshTelemetry surfaceCollisionAsyncTelemetry() const noexcept {
        return surfaceSession_.surfaceCollision != nullptr
                   ? surfaceSession_.surfaceCollision->asyncCollisionMeshTelemetry()
                   : engine::surfaceExplorer::AsyncCollisionMeshTelemetry{};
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
    [[nodiscard]] Result verifyBoundary(std::optional<std::uint64_t> runIdentity,
                                        std::optional<std::uint64_t> revision) const;
    [[nodiscard]] SDL_Rect currentPlanetViewport() const noexcept;
    [[nodiscard]] double currentViewportAspectRatio() const noexcept;
    void resetView(std::uint64_t runIdentity);
    void invalidatePreparedFrame() noexcept;
    void resetSurfaceState();
    void cancelPendingSurfaceTimeTransition() noexcept;
    [[nodiscard]] bool pollPendingSurfaceTimeTransition();
    [[nodiscard]] Result waitForPendingSurfaceTimeTransition();
    [[nodiscard]] Result finalizePendingDayTimeJump(const engine::planetRun::Snapshot& snapshot,
                                                    double targetSubSecondRemainder);
    [[nodiscard]] Result finalizePendingWatchBolide(const engine::surfaceBolides::UpcomingBolideForecast& forecast,
                                                    double targetSubSecondRemainder);
    void cancelAsynchronousSurfaceFlowCatchUp() noexcept;
    [[nodiscard]] bool pollAsynchronousSurfaceFlowCatchUp();
    [[nodiscard]] core::WorkQueue* ensureInteractiveWorkQueue();
    void refreshLocalSurfaceFlowPatch(const engine::planetRun::Snapshot& snapshot, bool forceReinitialize);
    [[nodiscard]] bool isSurfaceSynchronizedWithSnapshot(const engine::planetRun::Snapshot& snapshot) const noexcept;
    void markSurfaceSynchronizedWithSnapshot(const engine::planetRun::Snapshot& snapshot) noexcept;
    void synchronizeSurfaceWithSnapshot(const engine::planetRun::Snapshot& snapshot, bool refreshFlowPatch = true);
    void refreshSurfaceSelection(const engine::planetRun::Snapshot& snapshot);
    [[nodiscard]] engine::surfaceBolides::ExactBolideTimestamp computeEffectiveBolideTimestamp(
        const engine::planetRun::Snapshot& snapshot) const noexcept;
    void refreshUpcomingBolideForecast(const engine::planetRun::Snapshot& snapshot, std::uint64_t configurationSeed);
    void synchronizeLiveBolideState(const engine::planetRun::Snapshot& snapshot);
    [[nodiscard]] Result advanceSurfaceLiveTimeInternal(double astronomicalDeltaSeconds,
                                                        double localSurfacePhysicsDeltaSeconds,
                                                        double playerPhysicsDeltaSeconds);
    [[nodiscard]] Result advanceLiveBolideStateForStep(const engine::planetRun::Snapshot& snapshot, double deltaSeconds,
                                                       bool& craterExcavatedOut);
    void synchronizeLiveSeismicState(const engine::planetRun::Snapshot& snapshot);
    [[nodiscard]] Result advanceLiveSeismicStateForStep(const engine::planetRun::Snapshot& snapshot,
                                                        double deltaSeconds, double playerImpulseDeltaSeconds,
                                                        bool& seismicTerrainChangedOut);
    void advanceLiveStratifiedDaytimeForStep(const engine::planetRun::Snapshot& snapshot, double deltaSeconds,
                                             bool& stratifiedTerrainChangedOut);
    void refreshSurfaceDynamicBolidePresentation(const engine::planetRun::Snapshot& snapshot);
    [[nodiscard]] bool authorizePresentation(const Frame& frame, bool visible);
    [[nodiscard]] std::uint64_t recordSubmission(Frame frame, bool visible);

    PlanetStorageState storage_{};
    engine::planetRun::PlanetRun run_;
    PlanetViewportState viewport_{};
    PlanetMapCacheState mapCache_{};
    PlanetSurfaceSessionState surfaceSession_{};
    PlanetSurfaceFlowSession surfaceFlow_{};
    PlanetLiveHazardSession liveHazards_{};
    PlanetPresentationState presentation_{};
};

} // namespace derivean::application
