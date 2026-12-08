// Cohesive RAII owner for the embedded RmlUi context, event listeners, and diagnostic HUD rendering (274 lines).
#include "ui/service/DiagnosticHud.hpp"

#include "ui/fn/ApplyHudTelemetry.hpp"

#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/Event.h>
#include <cmath>
#include <cstdio>

namespace derivean::application::ui {

namespace {

constexpr double kSecondsPerDay = 86400.0;
constexpr double kSecondsPerJulianYear = 365.25 * 86400.0;
bool isInterfaceLibraryActive = false;

} // namespace

void DiagnosticHud::TimeJumpButtonListener::ProcessEvent(Rml::Event& /*event*/) {
    pendingTargetSeconds_ += jumpDurationSeconds_;
}

void DiagnosticHud::WarpRateButtonListener::ProcessEvent(Rml::Event& /*event*/) {
    pendingRate_ = warpRateSecondsPerRealSecond_;
}

void DiagnosticHud::OverlayModeButtonListener::ProcessEvent(Rml::Event& /*event*/) {
    pendingOverlayMode_ = targetOverlayMode_;
}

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
    attachWarpRateButton("warp-1x", 0.0);
    attachWarpRateButton("warp-1d", kSecondsPerDay);
    attachWarpRateButton("warp-1mo", kSecondsPerJulianYear / 12.0);
    attachWarpRateButton("warp-1y", kSecondsPerJulianYear);
    attachWarpRateButton("warp-10y", 10.0 * kSecondsPerJulianYear);
    attachWarpRateButton("warp-100y", 100.0 * kSecondsPerJulianYear);
    attachWarpRateButton("warp-1ky", 1000.0 * kSecondsPerJulianYear);
    attachWarpRateButton("warp-100ky", 100000.0 * kSecondsPerJulianYear);
    attachWarpRateButton("warp-1My", 1000000.0 * kSecondsPerJulianYear);
    attachTimeJumpButton("jump-1d", kSecondsPerDay);
    attachTimeJumpButton("jump-10d", 10.0 * kSecondsPerDay);
    attachTimeJumpButton("jump-100d", 100.0 * kSecondsPerDay);
    attachTimeJumpButton("jump-1y", kSecondsPerJulianYear);
    attachTimeJumpButton("jump-10y", 10.0 * kSecondsPerJulianYear);
    attachTimeJumpButton("jump-100y", 100.0 * kSecondsPerJulianYear);
    attachTimeJumpButton("jump-1ky", 1000.0 * kSecondsPerJulianYear);
    attachTimeJumpButton("jump-100ky", 100000.0 * kSecondsPerJulianYear);
    attachTimeJumpButton("jump-1My", 1000000.0 * kSecondsPerJulianYear);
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

void DiagnosticHud::attachTimeJumpButton(const char* elementIdentifier, double jumpDurationSeconds) {
    if (document_ == nullptr) {
        return;
    }
    if (Rml::Element* buttonElement = document_->GetElementById(elementIdentifier)) {
        auto listener = std::make_unique<TimeJumpButtonListener>(pendingTimeJumpSeconds_, jumpDurationSeconds);
        buttonElement->AddEventListener(Rml::EventId::Click, listener.get());
        timeJumpListeners_.push_back(std::move(listener));
    }
}

void DiagnosticHud::attachWarpRateButton(const char* elementIdentifier, double warpRateSecondsPerRealSecond) {
    if (document_ == nullptr) {
        return;
    }
    if (Rml::Element* buttonElement = document_->GetElementById(elementIdentifier)) {
        auto listener = std::make_unique<WarpRateButtonListener>(
            pendingWarpRateSecondsPerRealSecond_, warpRateSecondsPerRealSecond
        );
        buttonElement->AddEventListener(Rml::EventId::Click, listener.get());
        warpRateListeners_.push_back(std::move(listener));
    }
}

void DiagnosticHud::attachOverlayModeButton(
    const char* elementIdentifier,
    engine::camera::OrbitalDiagnosticOverlayMode targetOverlayMode
) {
    if (document_ == nullptr) {
        return;
    }
    if (Rml::Element* buttonElement = document_->GetElementById(elementIdentifier)) {
        auto listener = std::make_unique<OverlayModeButtonListener>(
            pendingOrbitalDiagnosticOverlayMode_, targetOverlayMode
        );
        buttonElement->AddEventListener(Rml::EventId::Click, listener.get());
        overlayModeListeners_.push_back(std::move(listener));
    }
}

std::optional<double> DiagnosticHud::consumePendingWarpRateSecondsPerRealSecond() noexcept {
    const std::optional<double> rate = pendingWarpRateSecondsPerRealSecond_;
    pendingWarpRateSecondsPerRealSecond_.reset();
    return rate;
}

std::optional<engine::camera::OrbitalDiagnosticOverlayMode>
DiagnosticHud::consumePendingOrbitalDiagnosticOverlayMode() noexcept {
    const std::optional<engine::camera::OrbitalDiagnosticOverlayMode> overlayMode =
        pendingOrbitalDiagnosticOverlayMode_;
    pendingOrbitalDiagnosticOverlayMode_.reset();
    return overlayMode;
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

bool DiagnosticHud::isHoveringInteractiveElement() const noexcept {
    if (context_ == nullptr) {
        return false;
    }
    Rml::Element* hoveredElement = context_->GetHoverElement();
    while (hoveredElement != nullptr) {
        if (hoveredElement->GetTagName() == "button") {
            return true;
        }
        hoveredElement = hoveredElement->GetParentNode();
    }
    return false;
}

void DiagnosticHud::processMouseMotion(float logicalPositionX, float logicalPositionY) {
    if (context_ == nullptr) {
        return;
    }
    const int pixelX = static_cast<int>(std::lround(logicalPositionX * displayDensityScale_));
    const int pixelY = static_cast<int>(std::lround(logicalPositionY * displayDensityScale_));
    context_->ProcessMouseMove(pixelX, pixelY, 0);
}

bool DiagnosticHud::processMouseButtonDown(float logicalPositionX, float logicalPositionY, int buttonIndex) {
    if (context_ == nullptr) {
        return false;
    }
    processMouseMotion(logicalPositionX, logicalPositionY);
    const bool hoveringButton = isHoveringInteractiveElement();
    context_->ProcessMouseButtonDown(buttonIndex, 0);
    return hoveringButton;
}

bool DiagnosticHud::processMouseButtonUp(float logicalPositionX, float logicalPositionY, int buttonIndex) {
    if (context_ == nullptr) {
        return false;
    }
    processMouseMotion(logicalPositionX, logicalPositionY);
    const bool hoveringButton = isHoveringInteractiveElement();
    context_->ProcessMouseButtonUp(buttonIndex, 0);
    return hoveringButton;
}

double DiagnosticHud::consumePendingTimeJumpSeconds() noexcept {
    const double queuedSeconds = pendingTimeJumpSeconds_;
    pendingTimeJumpSeconds_ = 0.0;
    return queuedSeconds;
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
