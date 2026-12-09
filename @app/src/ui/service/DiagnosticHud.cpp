// 258 lines. Owns the RmlUi context and resource lifetimes shared by every diagnostic view.
#include "ui/service/DiagnosticHud.hpp"

#include "chronology/fn/CanonicalOrbitalWarpQuantum.hpp"
#include "granular-surface-view/service/GranularSurfaceView.hpp"
#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/fn/ApplyHudTelemetry.hpp"
#include "ui/overlay/constant/OrbitalOverlaySelectors.hpp"

#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/Element.h>
#include <cstdio>

namespace derivean::application::ui {

namespace {

bool isInterfaceLibraryActive = false;

} // namespace

DiagnosticHud::~DiagnosticHud() {
    shutdown();
}

bool DiagnosticHud::initialize(
    const render::device::GraphicsDevice& graphicsDevice,
    std::uint32_t viewportWidthPixels,
    std::uint32_t viewportHeightPixels,
    float displayDensityScale,
    const char* documentPath
) {
    viewportWidthPixels_ = viewportWidthPixels;
    viewportHeightPixels_ = viewportHeightPixels;
    displayDensityScale_ = (displayDensityScale > 0.0f) ? displayDensityScale : 1.0f;

    if (isInterfaceLibraryActive) {
        std::fprintf(stderr, "[interface] DiagnosticHud::initialize rejected while another RmlUi instance is active.\n");
        return false;
    }

    if (!renderBackend_.initialize(graphicsDevice)) {
        return false;
    }

    Rml::SetSystemInterface(&systemBackend_);
    Rml::SetFileInterface(&fileBackend_);
    Rml::SetRenderInterface(&renderBackend_);

    if (!Rml::Initialise()) {
        std::fprintf(stderr, "[interface] Rml::Initialise failed.\n");
        renderBackend_.shutdown();
        return false;
    }
    interfaceLibraryInitialized_ = true;
    isInterfaceLibraryActive = true;

    Rml::LoadFontFace("fonts/Inter.ttf", true);
    Rml::LoadFontFace("fonts/JetBrainsMono-Medium.ttf", false);

    context_ = Rml::CreateContext(
        "derivean-diagnostics-overlay",
        Rml::Vector2i(static_cast<int>(viewportWidthPixels_), static_cast<int>(viewportHeightPixels_))
    );
    if (context_ == nullptr) {
        shutdown();
        return false;
    }
    context_->SetDensityIndependentPixelRatio(displayDensityScale_);

    registerGranularSurfaceView();
    document_ = context_->LoadDocument(documentPath);
    if (document_ == nullptr) {
        std::fprintf(stderr, "[interface] Failed to load embedded %s.\n", documentPath);
        shutdown();
        return false;
    }
    using TimeAction = orbit::DesktopTimeControl::Action;
    attachTimeControlButton("live-time", {TimeAction::Live});
    attachTimeControlButton("pause-time", {TimeAction::Pause});
    attachTimeControlButton("stop-time-jump", {TimeAction::Stop});
    attachTimeControlButton("reset-time", {TimeAction::Reset});
    for (const auto& preset : orbit::desktopTimeJumpPresets) {
        attachTimeControlButton(preset.elementIdentifier, {TimeAction::Jump, preset.durationSeconds});
    }
    for (const auto& preset : orbit::desktopShortTimeJumpPresets) {
        attachTimeControlButton(preset.elementIdentifier, {TimeAction::Jump, preset.durationSeconds});
    }
    for (const auto& selector : orbitalOverlaySelectors) {
        attachOverlayModeButton(selector.elementIdentifier, selector.overlayMode);
    }
    using HeatAction = MixtureHeatControl::Action;
    attachMixtureHeatButton("reset-mixture", {HeatAction::Reset});
    attachMixtureHeatButton("withdraw-heat-25-kilojoules", {HeatAction::Remove, 25'000.0});
    attachMixtureHeatButton("withdraw-heat-100-kilojoules", {HeatAction::Remove, 100'000.0});
    document_->Show();
    return true;
}

void DiagnosticHud::shutdown() noexcept {
    surfaceHeatingControls_.reset();
    planetMeltTransferControls_.reset();
    planetCoveredMeltControls_.reset();
    surfaceShearControls_.reset();
    impactSeedControls_.reset();
    thermalCirculationControls_.reset();
    thermalBuoyancyControls_.reset();
    thermalColumnPairControls_.reset();
    granularSurfaceControls_.reset();
    granularSlopeControls_.reset();
    granularPileControls_.reset();
    inclinedShearControls_.reset();
    plasticShearControls_.reset();
    connectedColumnControls_.reset();
    freeSurfaceBendingControls_.reset();
    freeSurfaceCrackContactControls_.reset();
    viscousMomentumControls_.reset();
    elasticSampleControls_.reset();
    planetEventControls_.reset();
    planetSurfaceInspector_.reset();
    if (document_ != nullptr) {
        document_->Close();
        document_ = nullptr;
    }
    if (context_ != nullptr) {
        Rml::RemoveContext(context_->GetName());
        context_ = nullptr;
    }
    if (interfaceLibraryInitialized_) {
        Rml::Shutdown();
        interfaceLibraryInitialized_ = false;
        isInterfaceLibraryActive = false;
    }
    timeControlListeners_.clear();
    pendingTimeControl_.reset();
    mixtureHeatListeners_.clear();
    pendingMixtureHeatControl_.reset();
    observedOrbitalTimeJump_.reset();
    overlayModeListeners_.clear();
    renderBackend_.shutdown();
}

void DiagnosticHud::resizeViewport(
    std::uint32_t viewportWidthPixels,
    std::uint32_t viewportHeightPixels,
    float displayDensityScale
) {
    viewportWidthPixels_ = viewportWidthPixels;
    viewportHeightPixels_ = viewportHeightPixels;
    displayDensityScale_ = (displayDensityScale > 0.0f) ? displayDensityScale : 1.0f;
    if (context_ != nullptr) {
        context_->SetDimensions(Rml::Vector2i(static_cast<int>(viewportWidthPixels_), static_cast<int>(viewportHeightPixels_)));
        context_->SetDensityIndependentPixelRatio(displayDensityScale_);
    }
    if (planetSurfaceInspector_) {
        planetSurfaceInspector_->updateLayout(static_cast<float>(viewportWidthPixels_) / displayDensityScale_);
    }
}

void DiagnosticHud::updateTelemetry(const engine::world::FrameDiagnosticReport& report, double wallClockSeconds) {
    if (document_ == nullptr) {
        return;
    }
    std::optional<double> estimatedWaitSeconds;
    if (const auto& jump = report.orbitalTimeJump) {
        using simulation::time::areSimulationClocksEqual;
        using simulation::time::computeSimulationClockDifferenceSeconds;
        const double completedSeconds = computeSimulationClockDifferenceSeconds(
            report.worldElapsedSimulationClock, jump->startClock
        );
        const double remainingSeconds = computeSimulationClockDifferenceSeconds(
            jump->targetClock, report.worldElapsedSimulationClock
        );
        using simulation::astronomy::computeCanonicalGeologicalEpochQuantumSeconds;
        const double targetQuantumSeconds = computeCanonicalGeologicalEpochQuantumSeconds(jump->targetClock);
        const double currentQuantumSeconds =
            computeCanonicalGeologicalEpochQuantumSeconds(report.worldElapsedSimulationClock);
        // Early geological epochs advance at smaller quanta. Their throughput cannot predict a long later epoch.
        if (remainingSeconds >= targetQuantumSeconds && currentQuantumSeconds < targetQuantumSeconds) {
            observedOrbitalTimeJump_.reset();
        } else if (!observedOrbitalTimeJump_ ||
                   !areSimulationClocksEqual(jump->startClock, observedOrbitalTimeJump_->startClock) ||
                   !areSimulationClocksEqual(jump->targetClock, observedOrbitalTimeJump_->targetClock)) {
            observedOrbitalTimeJump_ = jump;
            firstObservedJumpCompletedSeconds_ = completedSeconds;
            firstObservedJumpWallSeconds_ = wallClockSeconds;
        } else {
            const double measuredSimulationSeconds = completedSeconds - firstObservedJumpCompletedSeconds_;
            const double measuredWallSeconds = wallClockSeconds - firstObservedJumpWallSeconds_;
            if (measuredSimulationSeconds > 0.0 && measuredWallSeconds > 0.0) {
                estimatedWaitSeconds = remainingSeconds * measuredWallSeconds / measuredSimulationSeconds;
            }
        }
    } else {
        observedOrbitalTimeJump_.reset();
    }
    applyTelemetryReportToDocument(*document_, report, estimatedWaitSeconds);
}

void DiagnosticHud::updateSegregation(const simulation::radialSegregation::RadialSegregationState& uniform,
    const simulation::radialSegregation::RadialSegregationState& seeded) {
    if (document_ != nullptr) {
        applySegregationComparison(*document_, uniform, seeded);
    }
}

void DiagnosticHud::updateMixtureCooling(const simulation::mixtureCooling::MixtureCoolingState& state) {
    if (document_ != nullptr) {
        applyMixtureReadings(*document_, state);
    }
}

void DiagnosticHud::updateClosedSettling(const simulation::settlingEnthalpy::SettlingRegion& region) {
    if (document_ != nullptr) {
        applyClosedSettlingReadings(*document_, region);
    }
}

void DiagnosticHud::updateSettledCooling(const simulation::mixtureRadialCooling::MixtureRadialCoolingState& cooling) {
    if (document_ != nullptr) {
        applySettledCoolingReadings(*document_, cooling);
    }
}

void DiagnosticHud::updateCoolingSettlingSphere(const simulation::coolingSettlingSphere::CoupledSphereState& state) {
    if (document_ != nullptr) {
        applyCoolingSettlingReadings(*document_, state);
    }
}

void DiagnosticHud::updateSettlingInterface(const simulation::settlingInterface::SettlingInterfaceCoolingState& state) {
    if (document_ != nullptr) {
        applySettlingInterfaceReadings(*document_, state);
    }
}

void DiagnosticHud::updateCoupledSettling(const simulation::settlingEnthalpy::CoupledSettlingState& state) {
    if (document_ != nullptr) {
        applyCoupledSettlingReadings(*document_, state);
    }
}

void DiagnosticHud::renderOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture) {
    if (context_ == nullptr) {
        return;
    }
    context_->Update();
    renderBackend_.beginFrameRecording(viewportWidthPixels_, viewportHeightPixels_);
    context_->Render();
    renderBackend_.uploadAndDrawFrame(commandBuffer, colorTargetTexture);
}

void DiagnosticHud::finishFrameSubmission(bool wasSubmitted) noexcept {
    renderBackend_.finishFrameSubmission(wasSubmitted);
}

} // namespace derivean::application::ui
