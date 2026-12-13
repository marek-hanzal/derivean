#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/Event.h>
#include <cmath>
#include <cstdio>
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

    document_ = context_->LoadDocument(documentPath);
    if (document_ == nullptr) {
        std::fprintf(stderr, "[interface] Failed to load embedded %s.\n", documentPath);
        shutdown();
        return false;
    }
    for (const auto* identifier : {"inspect", "quit", "details", "connection", "renderer", "actions"}) {
        if (!document_->GetElementById(identifier)) {
            shutdown();
            return false;
        }
    }
    const auto* driver = SDL_GetGPUDeviceDriver(graphicsDevice.deviceHandle());
    document_->GetElementById("renderer")->SetInnerRML(driver ? driver : "Unknown");
    document_->GetElementById("connection")->SetInnerRML(localControl ? "Listening" : "Off");
    if (graphicsDevice.windowHandle()) {
        for (const auto* identifier : {"inspect", "quit"}) {
            document_->GetElementById(identifier)->AddEventListener(Rml::EventId::Click, this);
        }
    } else {
        document_->GetElementById("actions")->SetProperty("display", "none");
    }
    showInspector(inspectorVisible);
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
    }
}

void DiagnosticHud::showInspector(bool visible) {
    inspectorVisible_ = visible;
    document_->GetElementById("details")->SetProperty("display", visible ? "block" : "none");
    document_->GetElementById("inspect")->SetInnerRML(visible ? "Hide inspector   [I]" : "Open inspector   [I]");
}

void DiagnosticHud::ProcessEvent(Rml::Event& event) {
    if (event.GetCurrentElement()->GetId() == "inspect") {
        showInspector(!inspectorVisible_);
    } else {
        running_ = false;
    }
}

void DiagnosticHud::movePointer(float horizontal, float vertical) {
    context_->ProcessMouseMove(static_cast<int>(std::lround(horizontal * displayDensityScale_)),
                               static_cast<int>(std::lround(vertical * displayDensityScale_)), 0);
}

void DiagnosticHud::handleEvent(const SDL_Event& event) {
    switch (event.type) {
    case SDL_EVENT_QUIT:
    case SDL_EVENT_WINDOW_CLOSE_REQUESTED:
        running_ = false;
        break;
    case SDL_EVENT_KEY_DOWN:
        if (!event.key.repeat) {
            if (event.key.key == SDLK_I) {
                showInspector(!inspectorVisible_);
            } else if (event.key.key == SDLK_ESCAPE) {
                running_ = false;
            }
        }
        break;
    case SDL_EVENT_MOUSE_MOTION:
        movePointer(event.motion.x, event.motion.y);
        break;
    case SDL_EVENT_MOUSE_BUTTON_DOWN:
    case SDL_EVENT_MOUSE_BUTTON_UP:
        if (event.button.button == SDL_BUTTON_LEFT) {
            movePointer(event.button.x, event.button.y);
            if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
                context_->ProcessMouseButtonDown(0, 0);
            } else {
                context_->ProcessMouseButtonUp(0, 0);
            }
        }
        break;
    case SDL_EVENT_WINDOW_MOUSE_LEAVE:
        context_->ProcessMouseLeave();
        break;
    case SDL_EVENT_WINDOW_FOCUS_LOST:
        context_->ProcessMouseMove(-1, -1, 0);
        context_->ProcessMouseButtonUp(0, 0);
        context_->ProcessMouseLeave();
        break;
    default:
        break;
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
