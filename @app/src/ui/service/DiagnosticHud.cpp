#include "ui/service/DiagnosticHud.hpp"

#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/PlanetForm.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/Event.h>
#include <RmlUi/Core/ScrollTypes.h>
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
                               std::uint32_t viewportHeightPixels, float displayDensityScale, bool inspectorVisible,
                               bool /*localControl*/) {
    constexpr auto documentPath = "ui/desktop.rml";
    surfaceStatusCache_ = {};
    surfaceInspectorOverlayCache_ = {};
    performanceOverlay_.hasCachedResolutionModeControls = false;
    performanceOverlay_.hasCachedFramePacingControls = false;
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

    window_ = graphicsDevice.windowHandle();
    const auto displayMetrics = graphicsDevice.displayRefreshMetrics();
    const auto swapchainConfiguration = graphicsDevice.swapchainPacingConfiguration();
    const auto colorSpaceConfiguration = graphicsDevice.swapchainColorSpaceConfiguration();
    const auto colorSpaceCapabilities = graphicsDevice.swapchainColorSpaceCapabilities();
    performanceOverlay_.framePacingTelemetry.presentMode = swapchainConfiguration.presentMode;
    performanceOverlay_.framePacingTelemetry.allowedFramesInFlight = swapchainConfiguration.allowedFramesInFlight;
    performanceOverlay_.framePacingTelemetry.detectedDisplayRefreshHertz = displayMetrics.refreshRateHertz;
    performanceOverlay_.framePacingTelemetry.activeTargetFrameRateHertz = displayMetrics.refreshRateHertz;
    performanceOverlay_.framePacingTelemetry.displayRefreshDetectedFromOperatingSystem =
        displayMetrics.detectedFromOperatingSystem;
    performanceOverlay_.displayOutputTelemetry = DesktopDisplayOutputTelemetry{
        .preference = graphicsDevice.highDynamicRangePreference(),
        .activeOutputMode = colorSpaceConfiguration.activeOutputMode,
        .swapchainComposition = colorSpaceConfiguration.swapchainComposition,
        .swapchainTextureFormat = colorSpaceConfiguration.swapchainTextureFormat,
        .displayHdrHeadroom = colorSpaceConfiguration.displayHdrHeadroom,
        .sdrPaperWhiteNits = colorSpaceConfiguration.sdrPaperWhiteNits,
        .displayPeakLuminanceNits = colorSpaceConfiguration.displayPeakLuminanceNits,
        .displayHdrCapable = colorSpaceConfiguration.displayHdrCapable,
        .supportsHdrExtendedLinear = colorSpaceCapabilities.supportsHdrExtendedLinear,
        .supportsHdr10St2084 = colorSpaceCapabilities.supportsHdr10St2084,
    };
    panelVisibility_.interactive = window_ != nullptr;
    systemBackend_.setWindow(window_);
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

    if (!Rml::LoadFontFace("fonts/Inter.ttf", true) || !Rml::LoadFontFace("fonts/JetBrainsMono-Medium.ttf", false)) {
        shutdown();
        return false;
    }

    context_ =
        Rml::CreateContext("derivean-diagnostics-overlay", Rml::Vector2i(static_cast<int>(viewportWidthPixels_),
                                                                         static_cast<int>(viewportHeightPixels_)));
    if (context_ == nullptr) {
        shutdown();
        return false;
    }
    context_->SetDensityIndependentPixelRatio(displayDensityScale_);
    context_->SetDefaultScrollBehavior(Rml::ScrollBehavior::Instant, 1);

    document_ = context_->LoadDocument(documentPath);
    if (document_ == nullptr) {
        std::fprintf(stderr, "[interface] Failed to load embedded %s.\n", documentPath);
        shutdown();
        return false;
    }
    if (panelVisibility_.interactive) {
        document_->AddEventListener(Rml::EventId::Click, this);
        document_->AddEventListener(Rml::EventId::Change, this);
        openForm(*document_, {}, false);
    }
    panelVisibility_.inspectorVisible = inspectorVisible;
    panelVisibility_.setupVisible = panelVisibility_.interactive;
    updateLayout();
    updateFeedback();
    updateStorageButtons();
    clearStorageNotice();
    document_->Show();
    context_->Update();
    if (panelVisibility_.interactive) {
        element(*document_, "play").Focus(true);
    }
    return true;
}

void DiagnosticHud::bindPlanet(PlanetControl& planet) {
    planet_ = &planet;
    if (panelVisibility_.performanceOverlayVisible) {
        planet_->setPerformanceOverlayVisible(true);
    } else if (planet_->performanceOverlayVisible()) {
        applyPerformanceOverlayVisibility(true, false);
    }
    if (panelVisibility_.clayGeometryMode) {
        planet_->setClayGeometryMode(true);
    } else if (planet_->clayGeometryMode()) {
        applyClayGeometryMode(true, false);
    }
    if (document_ != nullptr) {
        performanceOverlay_.hasCachedResolutionModeControls = false;
        performanceOverlay_.hasCachedFramePacingControls = false;
        updateStorageButtons();
        refreshResolutionModeControls();
        refreshFramePacingControls();
        if (context_ != nullptr) {
            context_->Update();
        }
    }
}

void DiagnosticHud::shutdown() noexcept {
    releaseSurfacePointerLock();
    surfaceStatusCache_ = {};
    surfaceInspectorOverlayCache_ = {};
    performanceOverlay_.hasCachedResolutionModeControls = false;
    performanceOverlay_.hasCachedFramePacingControls = false;
    window_ = nullptr;
    if (document_ != nullptr) {
        document_->Close();
        systemBackend_.DeactivateKeyboard();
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
    renderBackend_.shutdown();
}

void DiagnosticHud::resizeViewport(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                   float displayDensityScale) {
    if (viewportWidthPixels_ == viewportWidthPixels && viewportHeightPixels_ == viewportHeightPixels &&
        displayDensityScale_ == displayDensityScale) {
        return;
    }
    viewportWidthPixels_ = viewportWidthPixels;
    viewportHeightPixels_ = viewportHeightPixels;
    displayDensityScale_ = (displayDensityScale > 0.0f) ? displayDensityScale : 1.0f;
    if (context_ != nullptr) {
        context_->SetDensityIndependentPixelRatio(displayDensityScale_);
        context_->SetDimensions(
            Rml::Vector2i(static_cast<int>(viewportWidthPixels_), static_cast<int>(viewportHeightPixels_)));
        cancelPointerInteractions(true);
    }
    updateLayout();
}

bool DiagnosticHud::renderOverlay(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* target) {
    if (context_ == nullptr || document_ == nullptr) {
        return true;
    }
    if (!context_->Update()) {
        return false;
    }
    renderBackend_.beginFrameRecording(viewportWidthPixels_, viewportHeightPixels_);
    const bool rendered = context_->Render();
    if (renderBackend_.textureGenerationFailed()) {
        // RmlUi retains a failed glyph callback. Recreate font resources so the next frame can request it again.
        Rml::ReleaseFontResources();
        return false;
    }
    if (!rendered) {
        return false;
    }
    return renderBackend_.uploadAndDrawFrame(commands, target);
}

void DiagnosticHud::finishFrameSubmission(bool wasSubmitted) noexcept {
    renderBackend_.finishFrameSubmission(wasSubmitted);
}

} // namespace derivean::application::ui
