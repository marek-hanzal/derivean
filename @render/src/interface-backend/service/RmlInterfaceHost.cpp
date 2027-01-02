#include "interface-backend/service/RmlInterfaceHost.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/EventListener.h>
#include <RmlUi/Core/FileInterface.h>
#include <RmlUi/Core/ScrollTypes.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

namespace derivean::render::interfaceBackend {

RmlInterfaceHost::~RmlInterfaceHost() {
    shutdown();
}

bool RmlInterfaceHost::initialize(const device::GraphicsDevice& graphicsDevice, Rml::FileInterface* fileInterface,
                                  std::string_view contextName, std::string_view documentPath,
                                  std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                  float displayDensityScale, Rml::EventListener* eventListener,
                                  bool listenForChangeEvents) {
    shutdown();
    viewportWidthPixels_ = std::max(viewportWidthPixels, 1U);
    viewportHeightPixels_ = std::max(viewportHeightPixels, 1U);
    displayDensityScale_ = displayDensityScale > 0.0f ? displayDensityScale : 1.0f;
    eventListener_ = eventListener;
    listenForChangeEvents_ = listenForChangeEvents;

    if (!renderBackend_.initialize(graphicsDevice)) {
        return false;
    }

    systemBackend_.setWindow(graphicsDevice.windowHandle());
    Rml::SetSystemInterface(&systemBackend_);
    Rml::SetFileInterface(fileInterface);
    Rml::SetRenderInterface(&renderBackend_);

    if (!Rml::Initialise()) {
        std::fprintf(stderr, "[interface] Rml::Initialise failed.\n");
        renderBackend_.shutdown();
        return false;
    }
    libraryInitialized_ = true;
    if (!Rml::LoadFontFace("fonts/Inter.ttf", true) || !Rml::LoadFontFace("fonts/JetBrainsMono-Medium.ttf", false)) {
        std::fprintf(stderr, "[interface] Failed to load embedded Inter / JetBrainsMono fonts.\n");
        shutdown();
        return false;
    }

    context_ = Rml::CreateContext(std::string(contextName), Rml::Vector2i(static_cast<int>(viewportWidthPixels_),
                                                                          static_cast<int>(viewportHeightPixels_)));
    if (context_ == nullptr) {
        shutdown();
        return false;
    }
    context_->SetDensityIndependentPixelRatio(displayDensityScale_);
    context_->SetDefaultScrollBehavior(Rml::ScrollBehavior::Instant, 1);

    document_ = context_->LoadDocument(std::string(documentPath));
    if (document_ == nullptr) {
        std::fprintf(stderr, "[interface] Failed to load %.*s.\n", static_cast<int>(documentPath.size()),
                     documentPath.data());
        shutdown();
        return false;
    }
    if (eventListener_ != nullptr) {
        document_->AddEventListener(Rml::EventId::Click, eventListener_);
        if (listenForChangeEvents_) {
            document_->AddEventListener(Rml::EventId::Change, eventListener_);
        }
    }
    document_->Show();
    context_->Update();
    return true;
}

void RmlInterfaceHost::shutdown() noexcept {
    if (document_ != nullptr) {
        if (eventListener_ != nullptr) {
            document_->RemoveEventListener(Rml::EventId::Click, eventListener_);
            if (listenForChangeEvents_) {
                document_->RemoveEventListener(Rml::EventId::Change, eventListener_);
            }
        }
        document_->Close();
        document_ = nullptr;
    }
    if (context_ != nullptr) {
        Rml::RemoveContext(context_->GetName());
        context_ = nullptr;
    }
    if (libraryInitialized_) {
        Rml::Shutdown();
        libraryInitialized_ = false;
    }
    renderBackend_.shutdown();
    eventListener_ = nullptr;
    listenForChangeEvents_ = false;
}

void RmlInterfaceHost::resizeViewport(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                      float displayDensityScale) {
    viewportWidthPixels_ = std::max(viewportWidthPixels, 1U);
    viewportHeightPixels_ = std::max(viewportHeightPixels, 1U);
    displayDensityScale_ = displayDensityScale > 0.0f ? displayDensityScale : 1.0f;
    if (context_ != nullptr) {
        context_->SetDensityIndependentPixelRatio(displayDensityScale_);
        context_->SetDimensions(
            Rml::Vector2i(static_cast<int>(viewportWidthPixels_), static_cast<int>(viewportHeightPixels_)));
    }
}

void RmlInterfaceHost::processPointerMotion(float logicalCoordinateX, float logicalCoordinateY) {
    if (context_ != nullptr) {
        context_->ProcessMouseMove(static_cast<int>(std::lround(logicalCoordinateX * displayDensityScale_)),
                                   static_cast<int>(std::lround(logicalCoordinateY * displayDensityScale_)), 0);
    }
}

void RmlInterfaceHost::processMouseButton(int buttonIndex, bool pressed) {
    if (context_ == nullptr) {
        return;
    }
    if (pressed) {
        context_->ProcessMouseButtonDown(buttonIndex, 0);
    } else {
        context_->ProcessMouseButtonUp(buttonIndex, 0);
    }
}

void RmlInterfaceHost::processMouseWheel(float wheelDeltaY) {
    if (context_ != nullptr) {
        context_->ProcessMouseWheel(-wheelDeltaY, 0);
    }
}

bool RmlInterfaceHost::renderOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture) {
    if (context_ == nullptr || document_ == nullptr) {
        return true;
    }
    if (!context_->Update()) {
        return false;
    }
    renderBackend_.beginFrameRecording(viewportWidthPixels_, viewportHeightPixels_);
    const bool rendered = context_->Render();
    if (renderBackend_.textureGenerationFailed()) {
        Rml::ReleaseFontResources();
        return false;
    }
    return rendered && renderBackend_.uploadAndDrawFrame(commandBuffer, colorTargetTexture);
}

void RmlInterfaceHost::finishFrameSubmission(bool wasSubmitted) noexcept {
    renderBackend_.finishFrameSubmission(wasSubmitted);
}

} // namespace derivean::render::interfaceBackend
