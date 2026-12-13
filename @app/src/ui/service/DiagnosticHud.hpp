#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "orbit/time/schema/DesktopTimeControl.hpp"
#include "planet-event-map/service/PlanetEventMapControls.hpp"
#include "planet-grid-controls/service/PlanetGridControls.hpp"
#include "planet-landing-controls/service/PlanetLandingControls.hpp"
#include "planet-seed-controls/service/PlanetSeedControls.hpp"
#include "planet-session/schema/PlanetLaunchMode.hpp"
#include "planet-session/schema/PlanetSessionStage.hpp"
#include "planet-surface-inspector/service/PlanetSurfaceInspectorControls.hpp"
#include "ui/schema/HudClockTelemetry.hpp"
#include "ui/service/InterfaceFileBackend.hpp"
#include "ui/service/InterfaceRenderBackend.hpp"
#include "ui/service/InterfaceSystemBackend.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/EventListener.h>
#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace derivean::application {
struct PlanetGenerationDiagnosticsReading;
struct PlanetSurfaceInspectorReading;
struct SurfaceSkyObservation;
} // namespace derivean::application

namespace derivean::world {
struct MaterialInventory;
}

namespace derivean::render::world {
struct PlanetSurfaceMap;
}

namespace derivean::simulation::planet {
struct HydrostaticProfile;
struct FaultSurvey;
struct MantleFlow;
struct PlanetMaterials;
} // namespace derivean::simulation::planet

namespace derivean::simulation::astronomy {
struct PlanetaryAstronomyState;
struct LunarObservation;
} // namespace derivean::simulation::astronomy

namespace derivean::application::ui {

// RAII owner for the embedded RmlUi context and planetary desktop HUD.
class DiagnosticHud {
  public:
    DiagnosticHud() = default;
    ~DiagnosticHud();

    DiagnosticHud(const DiagnosticHud&) = delete;
    DiagnosticHud& operator=(const DiagnosticHud&) = delete;

    bool initialize(const render::device::GraphicsDevice& graphicsDevice, std::uint32_t viewportWidthPixels,
                    std::uint32_t viewportHeightPixels, float displayDensityScale,
                    const char* documentPath = "ui/planet-surface.rml");
    void shutdown() noexcept;

    [[nodiscard]] bool visible() const noexcept {
        return visible_;
    }

    void setVisible(bool visible);

    void resizeViewport(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                        float displayDensityScale);
    void processMouseMotion(float logicalPositionX, float logicalPositionY);
    bool processMouseButtonDown(float logicalPositionX, float logicalPositionY, int buttonIndex);
    bool processMouseButtonUp(float logicalPositionX, float logicalPositionY, int buttonIndex);
    bool processPlanetSurfaceHudWheel(float logicalPositionX, float logicalPositionY, float wheelDelta);
    std::optional<orbit::DesktopTimeControl> consumePendingTimeControl() noexcept;
    std::optional<engine::camera::OrbitalDiagnosticOverlayMode> consumePendingOrbitalDiagnosticOverlayMode() noexcept;

    bool initializePlanetEventControls();
    void publishPlanetEvents(bool opened, const engine::camera::CameraState& camera,
                             std::span<const engine::planetEvent::PlanetEvent> events, double frameDeltaSeconds = 0.0);
    std::optional<PlanetEventMapAction> takePlanetEventMapAction() noexcept;

    void updateTelemetry(const HudClockTelemetry& telemetry);
    bool initializePlanetSurfaceInspector();
    void togglePlanetSurfaceInspector();
    [[nodiscard]] std::optional<std::size_t> planetInspectorPage() const noexcept;
    void selectPlanetInspectorPage(std::size_t selection);
    [[nodiscard]] bool planetSurfaceInspectorVisible() const noexcept;
    [[nodiscard]] std::optional<bool> takePlanetSurfaceInspectorVisibilityChange() noexcept;
    void publishPlanetSurfaceReadings(const PlanetSurfaceInspectorReading& reading);
    void publishSurfaceSolarClock(const simulation::time::SimulationClock& elapsedClock, double longitudeDegrees,
                                  const simulation::astronomy::PlanetaryAstronomyState& astronomy);
    void publishSurfaceMoon(const simulation::astronomy::LunarObservation& moon);
    void publishSurfaceEclipse(const SurfaceSkyObservation& observation, bool observingFromSurface);
    void publishPlanetSurfaceOverlay(bool navigationOpen, bool lookCaptured, bool running, bool computing, bool failed,
                                     bool livePlay = false, double fastForwardSeconds = 0.0,
                                     PlanetSessionStage sessionStage = PlanetSessionStage::LivePlay,
                                     PlanetLaunchMode launchMode = PlanetLaunchMode::Player,
                                     std::optional<double> pendingStepProgressFraction = std::nullopt);
    bool initializePlanetLandingControls();
    [[nodiscard]] bool takeContinueGenerationRequested() noexcept;
    bool initializePlanetGridControls();
    [[nodiscard]] std::optional<PlanetGridControlAction> takePlanetGridControlAction() noexcept;
    void publishPlanetGridControls(bool visible, std::uint32_t activePanelWidth, std::size_t cellCount,
                                   bool showRegionGrid);
    void publishPlanetGenerationDiagnostics(const PlanetGenerationDiagnosticsReading& reading);
    bool initializePlanetSeedControls();
    std::optional<PlanetSeedStep> takePlanetSeedStep() noexcept;
    void publishPlanetSize(double planetRadiusMeters);
    void publishPlanetMap(bool navigationOpen, engine::camera::OrbitalDiagnosticOverlayMode mode,
                          const render::world::PlanetSurfaceMap& map, std::size_t localCellIndex,
                          bool hasPlanetEvents = false,
                          const std::shared_ptr<const simulation::planet::PlanetMaterials>& materials = {});
    void renderOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture);
    void finishFrameSubmission(bool wasSubmitted) noexcept;

  private:
    class TimeControlButtonListener final : public Rml::EventListener {
      public:
        TimeControlButtonListener(std::optional<orbit::DesktopTimeControl>& pendingControl,
                                  orbit::DesktopTimeControl control) noexcept
            : pendingControl_(pendingControl), control_(control) {
        }

        void ProcessEvent(Rml::Event& event) override;

      private:
        std::optional<orbit::DesktopTimeControl>& pendingControl_;
        orbit::DesktopTimeControl control_;
    };

    class OverlayModeButtonListener final : public Rml::EventListener {
      public:
        OverlayModeButtonListener(std::optional<engine::camera::OrbitalDiagnosticOverlayMode>& pendingOverlayMode,
                                  engine::camera::OrbitalDiagnosticOverlayMode targetOverlayMode) noexcept
            : pendingOverlayMode_(pendingOverlayMode), targetOverlayMode_(targetOverlayMode) {
        }

        void ProcessEvent(Rml::Event& event) override;

      private:
        std::optional<engine::camera::OrbitalDiagnosticOverlayMode>& pendingOverlayMode_;
        engine::camera::OrbitalDiagnosticOverlayMode targetOverlayMode_ =
            engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    };

    void publishReliefReadings(const render::world::PlanetSurfaceMap& map, std::size_t cell,
                               const std::shared_ptr<const simulation::planet::PlanetMaterials>& materials);
    void publishLavaReadings(const render::world::PlanetSurfaceMap& map, std::optional<std::uint32_t> cell);
    void publishMagmaReadings(const render::world::PlanetSurfaceMap& map, std::optional<std::uint32_t> cell);
    void publishPlateReadings(const render::world::PlanetSurfaceMap& map, std::size_t cell);
    void publishFaultReadings(const render::world::PlanetSurfaceMap& map, std::size_t cell);
    void publishSupportReadings(const render::world::PlanetSurfaceMap& map, std::size_t cell);
    void attachTimeControlButton(const char* elementIdentifier, orbit::DesktopTimeControl control);
    void attachOverlayModeButton(const char* elementIdentifier,
                                 engine::camera::OrbitalDiagnosticOverlayMode targetOverlayMode);
    bool isHoveringInteractiveElement() const noexcept;

    InterfaceSystemBackend systemBackend_;
    InterfaceFileBackend fileBackend_;
    InterfaceRenderBackend renderBackend_;
    bool visible_ = true;
    Rml::Context* context_ = nullptr;
    Rml::ElementDocument* document_ = nullptr;
    std::weak_ptr<const simulation::planet::HydrostaticProfile> displayedProfile_;
    double displayedProfileDepthMeters_{};
    std::weak_ptr<const world::MaterialInventory> displayedShellInventory_;
    std::weak_ptr<const simulation::planet::HydrostaticProfile> displayedShellProfile_;
    std::size_t displayedShellCell_{};
    bool displayedShellFromLayer_ = false;
    std::weak_ptr<const simulation::planet::PlanetMaterials> displayedReliefMaterials_;
    std::size_t displayedReliefCell_{};
    std::weak_ptr<const world::MaterialInventory> displayedLavaInventory_;
    std::weak_ptr<const simulation::planet::MantleFlow> displayedLavaFlow_;
    std::optional<std::uint32_t> displayedLavaCell_;
    std::weak_ptr<const simulation::planet::MantleFlow> displayedMagmaFlow_;
    std::optional<std::uint32_t> displayedMagmaCell_;
    std::weak_ptr<const simulation::planet::MantleFlow> displayedPlateFlow_;
    std::size_t displayedPlateCell_{};
    double displayedPlateDepthMeters_{};
    std::weak_ptr<const simulation::planet::FaultSurvey> displayedFaultSurvey_;
    std::size_t displayedFaultCell_{};
    double displayedFaultDepthMeters_{};
    double displayedFaultHeightMeters_{};
    std::weak_ptr<const world::MaterialInventory> displayedInventory_;
    std::size_t displayedVoxelCell_{};
    double displayedVoxelDepthMeters_{};
    std::unique_ptr<PlanetSurfaceInspectorControls> planetSurfaceInspector_;
    std::unique_ptr<PlanetEventMapControls> planetEventControls_;
    std::unique_ptr<PlanetSeedControls> planetSeedControls_;
    std::unique_ptr<PlanetLandingControls> planetLandingControls_;
    std::unique_ptr<PlanetGridControls> planetGridControls_;
    std::vector<std::unique_ptr<TimeControlButtonListener>> timeControlListeners_;
    std::vector<std::unique_ptr<OverlayModeButtonListener>> overlayModeListeners_;
    bool interfaceLibraryInitialized_ = false;
    std::uint32_t viewportWidthPixels_ = 1280;
    std::uint32_t viewportHeightPixels_ = 720;
    float displayDensityScale_ = 1.0f;
    std::optional<orbit::DesktopTimeControl> pendingTimeControl_;
    std::optional<engine::camera::OrbitalDiagnosticOverlayMode> pendingOrbitalDiagnosticOverlayMode_;
};

} // namespace derivean::application::ui
