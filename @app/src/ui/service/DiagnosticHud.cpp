#include "ui/service/DiagnosticHud.hpp"

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "ui/fn/ApplyHudTelemetry.hpp"
#include "ui/overlay/constant/OrbitalOverlaySelectors.hpp"

#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/Element.h>
#include <cstdio>
#include <format>
#include <string>

namespace derivean::application::ui {

namespace {

bool isInterfaceLibraryActive = false;

} // namespace

DiagnosticHud::~DiagnosticHud() {
    shutdown();
}

bool DiagnosticHud::initialize(const render::device::GraphicsDevice& graphicsDevice, std::uint32_t viewportWidthPixels,
                               std::uint32_t viewportHeightPixels, float displayDensityScale,
                               const char* documentPath) {
    viewportWidthPixels_ = viewportWidthPixels;
    viewportHeightPixels_ = viewportHeightPixels;
    displayDensityScale_ = (displayDensityScale > 0.0f) ? displayDensityScale : 1.0f;

    if (isInterfaceLibraryActive) {
        std::fprintf(stderr,
                     "[interface] DiagnosticHud::initialize rejected while another RmlUi instance is active.\n");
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

    context_ =
        Rml::CreateContext("derivean-diagnostics-overlay", Rml::Vector2i(static_cast<int>(viewportWidthPixels_),
                                                                         static_cast<int>(viewportHeightPixels_)));
    if (context_ == nullptr) {
        shutdown();
        return false;
    }
    context_->SetDensityIndependentPixelRatio(displayDensityScale_);

    document_ = context_->LoadDocument(documentPath);
    if (document_ == nullptr) {
        std::fprintf(stderr, "[interface] Failed to load embedded %s.\n", documentPath);
        shutdown();
        return false;
    }
    using TimeAction = orbit::DesktopTimeControl::Action;
    attachTimeControlButton("live-time", {TimeAction::Live});
    attachTimeControlButton("pause-time", {TimeAction::Pause});
    attachTimeControlButton("reset-time", {TimeAction::Reset});
    attachTimeControlButton("jump-solar-day", {TimeAction::SolarDay});
    for (const auto& preset : orbit::desktopTimeJumpPresets) {
        attachTimeControlButton(preset.elementIdentifier, {TimeAction::Jump, preset.durationSeconds});
    }
    if (auto* panel = document_->GetElementById("surface-layer-buttons")) {
        std::string buttons;
        for (const auto& selector : orbitalOverlaySelectors) {
            buttons +=
                std::format(R"(<button id="{}" class="time-jump-button map-layer-button{}">{}</button>)",
                            selector.elementIdentifier, selector.halfWidth ? " half-width" : "", selector.buttonLabel);
        }
        panel->SetInnerRML(buttons);
    }
    for (const auto& selector : orbitalOverlaySelectors) {
        attachOverlayModeButton(selector.elementIdentifier, selector.overlayMode);
    }
    document_->Show();
    return true;
}

void DiagnosticHud::shutdown() noexcept {
    displayedProfile_.reset();
    displayedShellInventory_.reset();
    displayedShellProfile_.reset();
    displayedInventory_.reset();
    displayedFaultSurvey_.reset();
    displayedLavaFlow_.reset();
    displayedLavaInventory_.reset();
    displayedLavaCell_.reset();
    displayedMagmaFlow_.reset();
    displayedMagmaCell_.reset();
    displayedPlateFlow_.reset();
    displayedReliefMaterials_.reset();
    planetGridControls_.reset();
    planetLandingControls_.reset();
    planetSeedControls_.reset();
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
    overlayModeListeners_.clear();
    renderBackend_.shutdown();
}

void DiagnosticHud::resizeViewport(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                   float displayDensityScale) {
    viewportWidthPixels_ = viewportWidthPixels;
    viewportHeightPixels_ = viewportHeightPixels;
    displayDensityScale_ = (displayDensityScale > 0.0f) ? displayDensityScale : 1.0f;
    if (context_ != nullptr) {
        context_->SetDimensions(
            Rml::Vector2i(static_cast<int>(viewportWidthPixels_), static_cast<int>(viewportHeightPixels_)));
        context_->SetDensityIndependentPixelRatio(displayDensityScale_);
    }
    if (planetSurfaceInspector_) {
        planetSurfaceInspector_->updateLayout(static_cast<float>(viewportWidthPixels_) / displayDensityScale_);
    }
}

void DiagnosticHud::updateTelemetry(const HudClockTelemetry& telemetry) {
    if (document_ == nullptr) {
        return;
    }
    applyClockTelemetryToDocument(*document_, telemetry);
}

void DiagnosticHud::renderOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture) {
    if (!visible_ || !context_) {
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
