#include "ui/service/DiagnosticHud.hpp"

#include "orbit/time/constant/DesktopWarpRatePresets.hpp"
#include "ui/fn/ApplyHudTelemetry.hpp"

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
    float displayDensityScale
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

    document_ = context_->LoadDocument("ui/hud.rml");
    if (document_ == nullptr) {
        std::fprintf(stderr, "[interface] Failed to load embedded ui/hud.rml.\n");
        shutdown();
        return false;
    }
    for (const auto& preset : orbit::desktopWarpRatePresets) {
        attachWarpRateButton(preset.elementIdentifier, preset.rateSecondsPerRealSecond);
    }
    attachTimeJumpButton("jump-1d", orbit::secondsPerDay);
    attachTimeJumpButton("jump-10d", 10.0 * orbit::secondsPerDay);
    attachTimeJumpButton("jump-100d", 100.0 * orbit::secondsPerDay);
    attachTimeJumpButton("jump-1y", orbit::secondsPerJulianYear);
    attachTimeJumpButton("jump-10y", 10.0 * orbit::secondsPerJulianYear);
    attachTimeJumpButton("jump-100y", 100.0 * orbit::secondsPerJulianYear);
    attachTimeJumpButton("jump-1ky", 1000.0 * orbit::secondsPerJulianYear);
    attachTimeJumpButton("jump-100ky", 100000.0 * orbit::secondsPerJulianYear);
    attachTimeJumpButton("jump-1My", 1000000.0 * orbit::secondsPerJulianYear);
    using engine::camera::OrbitalDiagnosticOverlayMode;
    attachOverlayModeButton("overlay-natural-surface", OrbitalDiagnosticOverlayMode::NaturalSurface);
    attachOverlayModeButton("overlay-crust-lithosphere", OrbitalDiagnosticOverlayMode::CrustAndLithosphereThickness);
    attachOverlayModeButton("overlay-thermal-state", OrbitalDiagnosticOverlayMode::ThermalState);
    attachOverlayModeButton("overlay-bulk-density", OrbitalDiagnosticOverlayMode::BulkDensity);
    attachOverlayModeButton("overlay-crust-age", OrbitalDiagnosticOverlayMode::CrustAge);
    attachOverlayModeButton("overlay-geothermal-flux", OrbitalDiagnosticOverlayMode::GeothermalFlux);
    document_->Show();
    return true;
}

void DiagnosticHud::shutdown() noexcept {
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
    timeJumpListeners_.clear();
    warpRateListeners_.clear();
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
}

void DiagnosticHud::updateTelemetry(const engine::world::FrameDiagnosticReport& report) {
    if (document_ != nullptr) {
        applyTelemetryReportToDocument(*document_, report);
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
