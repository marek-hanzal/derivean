#include "ui/service/DiagnosticHud.hpp"

#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/PlanetForm.hpp"

#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/Event.h>
#include <RmlUi/Core/ScrollTypes.h>
#include <cmath>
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
                               bool localControl) {
    constexpr auto documentPath = "ui/desktop.rml";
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

    interactive_ = graphicsDevice.windowHandle() != nullptr;
    if (auto* window = graphicsDevice.windowHandle()) {
        flightWindow_ = SDL_GetWindowID(window);
        if (!flightWindow_) {
            return false;
        }
        flightFocused_ = (SDL_GetWindowFlags(window) & SDL_WINDOW_INPUT_FOCUS) != 0;
    }
    systemBackend_.setWindow(graphicsDevice.windowHandle());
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

    // A paused planet redraws on input only, so a wheel tick must finish scrolling in one update.
    context_->SetDefaultScrollBehavior(Rml::ScrollBehavior::Instant, 1);
    document_ = context_->LoadDocument(documentPath);
    if (document_ == nullptr) {
        std::fprintf(stderr, "[interface] Failed to load embedded %s.\n", documentPath);
        shutdown();
        return false;
    }
    const auto* driver = SDL_GetGPUDeviceDriver(graphicsDevice.deviceHandle());
    label(*document_, "setupSystem",
          std::format("Graphics driver   {}     /     Local MCP   {}", driver ? driver : "Unknown",
                      localControl ? "Listening" : "Off"));
    label(*document_, "renderer", driver ? driver : "Unknown");
    label(*document_, "connection", localControl ? "Listening" : "Off");
    if (interactive_) {
        document_->AddEventListener(Rml::EventId::Click, this);
        document_->AddEventListener(Rml::EventId::Change, this);
        openForm(*document_, {}, false);
    }
    inspectorVisible_ = inspectorVisible;
    setupVisible_ = interactive_;
    updateLayout();
    updateFeedback();
    updateStorageButtons(false);
    show(*document_, "storageNotice", false);
    document_->Show();
    if (interactive_) {
        element(*document_, "play").Focus(true);
    }
    return true;
}

void DiagnosticHud::shutdown() noexcept {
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
    displayDensityScale_ = displayDensityScale;
    if (context_ != nullptr) {
        context_->SetDimensions(
            Rml::Vector2i(static_cast<int>(viewportWidthPixels_), static_cast<int>(viewportHeightPixels_)));
        context_->SetDensityIndependentPixelRatio(displayDensityScale_);
        updateLayout();
    }
}

bool DiagnosticHud::renderOverlay(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* target) {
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
