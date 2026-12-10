#pragma once

#include "camera/type/OrbitalDiagnosticOverlayMode.hpp"
#include "connected-column-inspector/service/ConnectedColumnControls.hpp"
#include "cooling-settling-inspector/fn/ApplyCoolingSettlingReadings.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "elastic-sample-inspector/service/ElasticSampleControls.hpp"
#include "free-surface-bending-inspector/service/FreeSurfaceBendingControls.hpp"
#include "free-surface-crack-contact-inspector/service/FreeSurfaceCrackContactControls.hpp"
#include "granular-pile-inspector/service/GranularPileControls.hpp"
#include "granular-slope-inspector/service/GranularSlopeControls.hpp"
#include "granular-surface-inspector/service/GranularSurfaceControls.hpp"
#include "inclined-shear-inspector/service/InclinedShearControls.hpp"
#include "mixture-inspector/fn/ApplyMixtureReadings.hpp"
#include "mixture-inspector/schema/MixtureHeatControl.hpp"
#include "orbit/time/type/DesktopTimeControl.hpp"
#include "planet-event-map/service/PlanetEventMapControls.hpp"
#include "plastic-shear-inspector/service/PlasticShearControls.hpp"
#include "post-impact-origin-inspector/service/ImpactSeedControls.hpp"
#include "closed-settling-inspector/fn/ApplyClosedSettlingReadings.hpp"
#include "segregation-inspector/fn/ApplySegregationComparison.hpp"
#include "settled-cooling-inspector/fn/ApplySettledCoolingReadings.hpp"
#include "settling-enthalpy-inspector/fn/ApplyCoupledSettlingReadings.hpp"
#include "settling-interface-inspector/fn/ApplySettlingInterfaceReadings.hpp"
#include "thermal-buoyancy-inspector/service/ThermalBuoyancyControls.hpp"
#include "thermal-circulation-inspector/service/ThermalCirculationControls.hpp"
#include "thermal-column-pair-inspector/service/ThermalColumnPairControls.hpp"
#include "ui/service/InterfaceFileBackend.hpp"
#include "ui/service/InterfaceRenderBackend.hpp"
#include "ui/service/InterfaceSystemBackend.hpp"
#include "viscous-momentum-inspector/service/ViscousMomentumControls.hpp"
#include "world/type/FrameDiagnosticReport.hpp"

#include "planet-surface-heating/service/SurfaceHeatingControls.hpp"
#include "planet-melt-transfer-inspector/service/PlanetMeltTransferControls.hpp"
#include "planet-covered-melt-inspector/service/PlanetCoveredMeltControls.hpp"
#include "planet-surface-inspector/service/PlanetSurfaceInspectorControls.hpp"
#include "post-impact-ledge/schema/PostImpactLedgeReading.hpp"
#include "planet-surface-shear/service/SurfaceShearControls.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/EventListener.h>
#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

namespace derivean::application { struct SurfaceCoolingReadings; struct PlanetSurfaceInspectorReading; struct SurfaceShearTrial; struct FreeSurfaceLabReading; struct FreeSurfaceBendingTrial; struct SurfaceSkyObservation; }
namespace derivean::application::freeSurfaceThermalOnset { struct FreeSurfaceThermalOnsetHistory; }
namespace derivean::engine::surfaceExplorer { struct SurfaceRelief; }
namespace derivean::render::world { struct PlanetSurfaceMap; }
namespace derivean::simulation::liveCoolingLid { struct LiveCoolingLidState; }
namespace derivean::simulation::postImpact { struct PostImpactPlanetCooling; struct PostImpactPlanetOrigin; }

namespace derivean::simulation::astronomy { struct PlanetaryAstronomyState; struct LunarObservation; }

namespace derivean::application::ui {

// RAII owner for the embedded RmlUi context and real-time scientific diagnostic HUD.
class DiagnosticHud {
public:
    DiagnosticHud() = default;
    ~DiagnosticHud();

    DiagnosticHud(const DiagnosticHud&) = delete;
    DiagnosticHud& operator=(const DiagnosticHud&) = delete;

    bool initialize(
        const render::device::GraphicsDevice& graphicsDevice,
        std::uint32_t viewportWidthPixels,
        std::uint32_t viewportHeightPixels,
        float displayDensityScale,
        const char* documentPath = "ui/hud.rml"
    );
    void shutdown() noexcept;

    void resizeViewport(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels, float displayDensityScale);
    void processMouseMotion(float logicalPositionX, float logicalPositionY);
    bool processMouseButtonDown(float logicalPositionX, float logicalPositionY, int buttonIndex);
    bool processMouseButtonUp(float logicalPositionX, float logicalPositionY, int buttonIndex);
    bool processPlanetSurfaceHudWheel(float logicalPositionX, float logicalPositionY, float wheelDelta);
    std::optional<orbit::DesktopTimeControl> consumePendingTimeControl() noexcept;
    std::optional<MixtureHeatControl> consumePendingMixtureHeatControl() noexcept;
    std::optional<engine::camera::OrbitalDiagnosticOverlayMode> consumePendingOrbitalDiagnosticOverlayMode() noexcept;

    bool initializePlanetEventControls();
    void publishPlanetEvents(bool opened, const engine::camera::CameraState& camera,
        std::span<const engine::planetEvent::PlanetEvent> events);
    std::optional<PlanetEventMapAction> takePlanetEventMapAction() noexcept;

    void updateTelemetry(const engine::world::FrameDiagnosticReport& report, double wallClockSeconds = 0.0);
    void updateSegregation(const simulation::radialSegregation::RadialSegregationState& uniform,
        const simulation::radialSegregation::RadialSegregationState& seeded);
    void updateMixtureCooling(const simulation::mixtureCooling::MixtureCoolingState& state);
    void updateClosedSettling(const simulation::settlingEnthalpy::SettlingRegion& region);
    void updateSettledCooling(const simulation::mixtureRadialCooling::MixtureRadialCoolingState& cooling);
    void setCoolingSettlingPending(bool pending);
    void updateCoolingSettlingSphere(const simulation::coolingSettlingSphere::CoupledSphereState& state);
    void updateCoolingSettlingComparison(const simulation::coolingSettlingSphere::CoupledSphereState& conductive,
        const simulation::coolingSettlingSphere::CoupledSphereState& convecting);
    bool publishPostImpactState();
    bool initializeSurfaceHeatingControls();
    std::optional<simulation::postImpact::MantleConvection> takeSurfaceHeatingSelection() noexcept;
    void publishSurfaceHeating(const SurfaceCoolingReadings& readings, const engine::surfaceExplorer::SurfaceRelief& relief);
    bool initializeSurfaceShearControls();
    std::optional<SurfaceShearRun> takeSurfaceShearRunRequest() noexcept;
    void publishSurfaceShear(const SurfaceShearTrial& trial);
    void publishSurfaceLedge(const simulation::postImpact::PostImpactLedgeReading& ledge);
    bool initializePlanetSurfaceInspector();
    bool initializePlanetMeltTransferControls(simulation::postImpact::PostImpactMeltTransferTrial& trial);
    PlanetMeltTransferControls& planetMeltTransferControls() noexcept { return *planetMeltTransferControls_; }
    bool initializePlanetCoveredMeltControls(std::optional<simulation::postImpact::PostImpactCoveredMeltFlow>& flow);
    PlanetCoveredMeltControls& planetCoveredMeltControls() noexcept { return *planetCoveredMeltControls_; }
    void togglePlanetSurfaceInspector();
    [[nodiscard]] bool planetSurfaceInspectorVisible() const noexcept;
    [[nodiscard]] std::optional<bool> takePlanetSurfaceInspectorVisibilityChange() noexcept;
    void publishPlanetSurfaceReadings(const PlanetSurfaceInspectorReading& reading);
    void publishSurfaceSolarClock(const simulation::time::SimulationClock& ageSinceImpact,
        double longitudeDegrees, const simulation::astronomy::PlanetaryAstronomyState& astronomy);
    void publishSurfaceMoon(const simulation::astronomy::LunarObservation& moon);
    void publishSurfaceEclipse(const SurfaceSkyObservation& observation, bool observingFromSurface);
    void publishPlanetSurfaceOverlay(bool navigationOpen, bool lookCaptured, bool running, bool computing, bool failed,
        bool livePlay = false, double fastForwardRemainingSeconds = 0.0);
    bool initializeImpactSeedControls();
    std::optional<ImpactSeedStep> takeImpactSeedStep() noexcept;
    void publishPostImpactPlanetOrigin(const simulation::postImpact::PostImpactPlanetOrigin& origin);
    void publishPlanetSize(const simulation::postImpact::PostImpactPlanetCooling& cooling);
    void publishPlanetMeltConnection(const simulation::postImpact::PostImpactPlanetCooling& cooling);
    void publishPlanetMap(bool navigationOpen, engine::camera::OrbitalDiagnosticOverlayMode mode,
        const render::world::PlanetSurfaceMap& map, std::size_t localRegion);
    std::optional<double> publishPostImpactCooling(double elapsedSeconds);
    bool initializeElasticSamplePreview(ElasticSampleMode mode = ElasticSampleMode::Compression);
    bool initializeViscousMomentumPreview();
    bool initializeConnectedColumnPreview();
    void publishFreeSurfaceLab(const FreeSurfaceLabReading& reading);
    bool initializeFreeSurfaceBendingControls();
    bool initializeFreeSurfaceCrackContactControls();
    bool handleFreeSurfaceCrackContactKey(SDL_Keycode key);
    std::optional<FreeSurfaceBendingAction> takeFreeSurfaceBendingAction() noexcept;
    void publishFreeSurfaceBending(const FreeSurfaceBendingTrial& trial);
    void publishFreeSurfaceThermalOnset(const freeSurfaceThermalOnset::FreeSurfaceThermalOnsetHistory& history,
        const simulation::liveCoolingLid::LiveCoolingLidState& liveLid, double elapsedSeconds);
    bool initializePlasticShearPreview();
    bool initializeInclinedShearPreview();
    bool initializeGranularSlopePreview();
    bool initializeGranularPilePreview();
    bool initializeGranularSurfacePreview();
    bool initializeThermalColumnPairPreview();
    bool initializeThermalBuoyancyPreview();
    bool initializeThermalCirculationPreview();
    void updateSettlingInterface(const simulation::settlingInterface::SettlingInterfaceCoolingState& state);
    void updateCoupledSettling(const simulation::settlingEnthalpy::CoupledSettlingState& state);
    void renderOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture);
    void finishFrameSubmission(bool wasSubmitted) noexcept;

private:
    class TimeControlButtonListener final : public Rml::EventListener {
    public:
        TimeControlButtonListener(
            std::optional<orbit::DesktopTimeControl>& pendingControl, orbit::DesktopTimeControl control
        ) noexcept : pendingControl_(pendingControl), control_(control) {}
        void ProcessEvent(Rml::Event& event) override;

    private:
        std::optional<orbit::DesktopTimeControl>& pendingControl_;
        orbit::DesktopTimeControl control_;
    };

    class MixtureHeatButtonListener final : public Rml::EventListener {
    public:
        MixtureHeatButtonListener(std::optional<MixtureHeatControl>& pending, MixtureHeatControl control) noexcept
            : pending_(pending), control_(control) {}
        void ProcessEvent(Rml::Event&) override;

    private:
        std::optional<MixtureHeatControl>& pending_;
        MixtureHeatControl control_;
    };

    class OverlayModeButtonListener final : public Rml::EventListener {
    public:
        OverlayModeButtonListener(
            std::optional<engine::camera::OrbitalDiagnosticOverlayMode>& pendingOverlayMode,
            engine::camera::OrbitalDiagnosticOverlayMode targetOverlayMode
        ) noexcept
            : pendingOverlayMode_(pendingOverlayMode), targetOverlayMode_(targetOverlayMode) {}
        void ProcessEvent(Rml::Event& event) override;

    private:
        std::optional<engine::camera::OrbitalDiagnosticOverlayMode>& pendingOverlayMode_;
        engine::camera::OrbitalDiagnosticOverlayMode targetOverlayMode_ =
            engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    };

    void attachTimeControlButton(const char* elementIdentifier, orbit::DesktopTimeControl control);
    void attachMixtureHeatButton(const char* elementIdentifier, MixtureHeatControl control);
    void attachOverlayModeButton(
        const char* elementIdentifier,
        engine::camera::OrbitalDiagnosticOverlayMode targetOverlayMode
    );
    bool isHoveringInteractiveElement() const noexcept;

    InterfaceSystemBackend systemBackend_;
    InterfaceFileBackend fileBackend_;
    InterfaceRenderBackend renderBackend_;
    Rml::Context* context_ = nullptr;
    Rml::ElementDocument* document_ = nullptr;
    std::unique_ptr<ElasticSampleControls> elasticSampleControls_;
    std::unique_ptr<ViscousMomentumControls> viscousMomentumControls_;
    std::unique_ptr<ConnectedColumnControls> connectedColumnControls_;
    std::unique_ptr<FreeSurfaceBendingControls> freeSurfaceBendingControls_;
    std::unique_ptr<FreeSurfaceCrackContactControls> freeSurfaceCrackContactControls_;
    std::unique_ptr<PlasticShearControls> plasticShearControls_;
    std::unique_ptr<InclinedShearControls> inclinedShearControls_;
    std::unique_ptr<GranularSlopeControls> granularSlopeControls_;
    std::unique_ptr<GranularPileControls> granularPileControls_;
    std::unique_ptr<GranularSurfaceControls> granularSurfaceControls_;
    std::unique_ptr<ThermalColumnPairControls> thermalColumnPairControls_;
    std::unique_ptr<SurfaceHeatingControls> surfaceHeatingControls_;
    std::unique_ptr<PlanetSurfaceInspectorControls> planetSurfaceInspector_;
    std::unique_ptr<PlanetMeltTransferControls> planetMeltTransferControls_;
    std::unique_ptr<PlanetCoveredMeltControls> planetCoveredMeltControls_;
    std::unique_ptr<PlanetEventMapControls> planetEventControls_;
    std::unique_ptr<SurfaceShearControls> surfaceShearControls_;
    std::unique_ptr<ImpactSeedControls> impactSeedControls_;
    std::unique_ptr<ThermalBuoyancyControls> thermalBuoyancyControls_;
    std::unique_ptr<ThermalCirculationControls> thermalCirculationControls_;
    std::vector<std::unique_ptr<TimeControlButtonListener>> timeControlListeners_;
    std::vector<std::unique_ptr<MixtureHeatButtonListener>> mixtureHeatListeners_;
    std::vector<std::unique_ptr<OverlayModeButtonListener>> overlayModeListeners_;
    bool interfaceLibraryInitialized_ = false;
    std::uint32_t viewportWidthPixels_ = 1280;
    std::uint32_t viewportHeightPixels_ = 720;
    float displayDensityScale_ = 1.0f;
    std::optional<orbit::DesktopTimeControl> pendingTimeControl_;
    std::optional<MixtureHeatControl> pendingMixtureHeatControl_;
    std::optional<engine::world::OrbitalTimeJump> observedOrbitalTimeJump_;
    double firstObservedJumpWallSeconds_ = 0.0;
    double firstObservedJumpCompletedSeconds_ = 0.0;
    std::optional<engine::camera::OrbitalDiagnosticOverlayMode> pendingOrbitalDiagnosticOverlayMode_;
};

} // namespace derivean::application::ui
