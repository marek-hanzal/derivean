#pragma once

#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "scene/constant/SandboxSceneCatalog.hpp"
#include "scene/schema/SandboxLightingPreset.hpp"
#include "scene/schema/SandboxRenderStatistics.hpp"
#include "scene/schema/SandboxRuntimeOptions.hpp"
#include "scene/schema/SandboxWeatherPreset.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceMotion.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-thermal-cycle/schema/SurfaceThermalCycleContext.hpp"
#include "surface-thermal-cycle/schema/SurfaceThermalCycleState.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world/schema/PlanetAtmosphericRenderingState.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <memory>
#include <optional>
#include <string>

namespace derivean::sandbox {

// Owns the deterministic Sandbox showcase planet, prebuilt SurfaceRelief, 3D explorer, collision, and solar clock.
class SandboxWorldController final {
  public:
    using Result = std::expected<void, std::string>;

    SandboxWorldController() = default;
    ~SandboxWorldController() = default;
    SandboxWorldController(const SandboxWorldController&) = delete;
    SandboxWorldController& operator=(const SandboxWorldController&) = delete;

    [[nodiscard]] Result initialize(const SandboxRuntimeOptions& options);

    [[nodiscard]] Result selectScene(std::size_t sceneIndex, std::optional<SandboxLightingPreset> lightingOverride = {},
                                     std::optional<bool> flyingOverride = {},
                                     std::optional<double> altitudeOverrideMeters = {},
                                     std::optional<double> yawOverrideRadians = {},
                                     std::optional<double> pitchOverrideRadians = {});
    [[nodiscard]] Result resetActiveScenePose();
    [[nodiscard]] Result teleportGeographic(double latitudeDegrees, double longitudeDegrees,
                                            std::optional<double> altitudeOverrideMeters = {});

    [[nodiscard]] Result setLightingPreset(SandboxLightingPreset preset);
    [[nodiscard]] Result setWeatherPreset(SandboxWeatherPreset preset);
    [[nodiscard]] Result advanceSolarTimeSeconds(double deltaSeconds);
    void stepLiveTime(double deltaSeconds) noexcept;

    [[nodiscard]] Result stepMotion(const engine::surfaceExplorer::SurfaceMotion& motion, double deltaSeconds);
    [[nodiscard]] Result turn(double deltaYawRadians, double deltaPitchRadians);
    [[nodiscard]] Result setOrientation(double yawRadians, double pitchRadians);
    [[nodiscard]] Result setFlying(bool flying);
    [[nodiscard]] Result toggleFlight();
    [[nodiscard]] Result setAltitudeMeters(double altitudeMeters);
    [[nodiscard]] Result setCruiseSpeed(double speedMetersPerSecond);
    [[nodiscard]] Result adjustCruiseSpeed(double wheelNotches);
    [[nodiscard]] Result setFlashlightMode(render::world::SurfaceFlashlightMode mode);
    [[nodiscard]] Result cycleFlashlightMode();
    [[nodiscard]] Result setClayGeometryMode(bool enabled);
    [[nodiscard]] Result toggleClayGeometryMode();
    [[nodiscard]] Result setLiveTimePlaying(bool playing);
    [[nodiscard]] Result toggleLiveTime();

    void updateLocalSignedDistanceCollisionField(
        std::shared_ptr<const engine::surfaceExplorer::LocalSignedDistanceCollisionField> field) noexcept;

    void recordRenderStatistics(const SandboxRenderStatistics& statistics) noexcept {
        renderStatistics_ = statistics;
    }

    [[nodiscard]] bool isInitialized() const noexcept {
        return snapshot_ != nullptr && relief_ != nullptr;
    }

    [[nodiscard]] std::shared_ptr<core::WorkQueue> sharedWorkQueue() const noexcept {
        return workQueue_;
    }

    [[nodiscard]] const engine::planetRun::Configuration& configuration() const noexcept {
        return configuration_;
    }

    [[nodiscard]] const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot() const noexcept {
        return snapshot_;
    }

    [[nodiscard]] const std::shared_ptr<const engine::surfaceExplorer::SurfaceRelief>& relief() const noexcept {
        return relief_;
    }

    [[nodiscard]] const engine::surfaceExplorer::SurfaceExplorer& explorer() const noexcept {
        return explorer_;
    }

    [[nodiscard]] std::size_t activeSceneIndex() const noexcept {
        return activeSceneIndex_;
    }

    [[nodiscard]] const SandboxSceneDescriptor& activeSceneDescriptor() const noexcept {
        return lookupSandboxScene(activeSceneIndex_);
    }

    [[nodiscard]] SandboxLightingPreset activeLightingPreset() const noexcept {
        return activeLightingPreset_;
    }

    [[nodiscard]] SandboxWeatherPreset activeWeatherPreset() const noexcept {
        return activeWeatherPreset_;
    }

    [[nodiscard]] double localElapsedSeconds() const noexcept {
        return localElapsedSeconds_;
    }

    [[nodiscard]] bool liveTimePlaying() const noexcept {
        return liveTimePlaying_;
    }

    [[nodiscard]] double cruiseMetersPerSecond() const noexcept {
        return cruiseMetersPerSecond_;
    }

    [[nodiscard]] render::world::SurfaceFlashlightMode flashlightMode() const noexcept {
        return flashlightMode_;
    }

    [[nodiscard]] bool clayGeometryMode() const noexcept {
        return clayGeometryMode_;
    }

    [[nodiscard]] std::uint64_t surfaceLandingGeneration() const noexcept {
        return surfaceLandingGeneration_;
    }

    [[nodiscard]] double planetRadiusMeters() const noexcept {
        return snapshot_ ? snapshot_->reference.meanSurfaceRadiusMeters : 6.371e6;
    }

    [[nodiscard]] double groundElevationMeters() const noexcept {
        return groundElevationMeters_;
    }

    [[nodiscard]] double surfaceSkinTemperatureKelvin() const noexcept {
        return surfaceSkinTemperatureKelvin_;
    }

    [[nodiscard]] double surfaceWaterDepthMeters() const noexcept {
        return surfaceWaterDepthMeters_;
    }

    [[nodiscard]] double surfaceSeaIceFraction() const noexcept {
        return surfaceSeaIceFraction_;
    }

    [[nodiscard]] bool thermalCycleActive() const noexcept {
        return thermalCycleActive_;
    }

    [[nodiscard]] const engine::surfaceThermalCycle::SurfaceThermalCycleState& thermalCycle() const noexcept {
        return thermalCycle_;
    }

    [[nodiscard]] std::optional<engine::surfaceThermalCycle::SurfaceThermalCycleContext> buildThermalCycleContext()
        const noexcept;

    [[nodiscard]] const render::world::PlanetAtmosphericRenderingState& atmosphericRendering() const noexcept {
        return atmosphericRendering_;
    }

    [[nodiscard]] const SandboxRenderStatistics& renderStatistics() const noexcept {
        return renderStatistics_;
    }

    [[nodiscard]] double solarElevationDegrees() const noexcept;
    [[nodiscard]] render::world::SpaceSkyLayout buildSpaceSkyLayout() const noexcept;

  private:
    void refreshGroundReadings() noexcept;
    void refreshAtmosphericRendering() noexcept;

    std::shared_ptr<core::WorkQueue> workQueue_;
    engine::planetRun::Configuration configuration_{};
    std::shared_ptr<const engine::planetRun::Snapshot> snapshot_;
    std::shared_ptr<const engine::surfaceExplorer::SurfaceRelief> relief_;
    std::unique_ptr<engine::surfaceExplorer::SurfacePlayerCollision> surfaceCollision_;
    engine::surfaceExplorer::SurfaceExplorer explorer_{};
    std::size_t activeSceneIndex_ = 0U;
    SandboxLightingPreset activeLightingPreset_ = SandboxLightingPreset::Morning;
    SandboxWeatherPreset activeWeatherPreset_ = SandboxWeatherPreset::CumulusHigh;
    double localElapsedSeconds_ = 0.0;
    bool liveTimePlaying_ = true;
    double cruiseMetersPerSecond_ = engine::surfaceExplorer::flightMetersPerSecond;
    render::world::SurfaceFlashlightMode flashlightMode_ = render::world::SurfaceFlashlightMode::Off;
    bool clayGeometryMode_ = false;
    std::uint64_t surfaceLandingGeneration_ = 0U;
    bool pendingInitialVolumetricSettle_ = false;
    double localGravityMetersPerSecondSquared_ = 9.81;
    double meanSurfaceTemperatureKelvin_ = 288.0;
    double groundElevationMeters_ = 0.0;
    double surfaceSkinTemperatureKelvin_ = 288.0;
    double surfaceWaterDepthMeters_ = 0.0;
    double surfaceSeaIceFraction_ = 0.0;
    bool thermalCycleActive_ = false;
    engine::surfaceThermalCycle::SurfaceThermalCycleState thermalCycle_{};
    render::world::PlanetAtmosphericRenderingState baseAtmosphericRendering_{};
    render::world::PlanetAtmosphericRenderingState atmosphericRendering_{};
    SandboxRenderStatistics renderStatistics_{};
};

} // namespace derivean::sandbox
