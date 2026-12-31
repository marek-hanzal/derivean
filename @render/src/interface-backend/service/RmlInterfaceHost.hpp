#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "interface-backend/service/InterfaceRenderBackend.hpp"
#include "interface-backend/service/InterfaceSystemBackend.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/EventListener.h>
#include <RmlUi/Core/FileInterface.h>
#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <string_view>

namespace derivean::render::interfaceBackend {

// Reusable RAII host for a single-document RmlUi 6.3 overlay backed by SDL_GPU and embedded fonts.
class RmlInterfaceHost final {
  public:
    RmlInterfaceHost() = default;
    ~RmlInterfaceHost();

    RmlInterfaceHost(const RmlInterfaceHost&) = delete;
    RmlInterfaceHost& operator=(const RmlInterfaceHost&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice, Rml::FileInterface* fileInterface,
                                  std::string_view contextName, std::string_view documentPath,
                                  std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                  float displayDensityScale, Rml::EventListener* eventListener,
                                  bool listenForChangeEvents);
    void shutdown() noexcept;

    void resizeViewport(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                        float displayDensityScale);

    void processPointerMotion(float logicalCoordinateX, float logicalCoordinateY);
    void processMouseButton(int buttonIndex, bool pressed);
    void processMouseWheel(float wheelDeltaY);

    [[nodiscard]] bool renderOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture);
    void finishFrameSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] Rml::ElementDocument* document() const noexcept {
        return document_;
    }

    [[nodiscard]] std::uint32_t viewportWidthPixels() const noexcept {
        return viewportWidthPixels_;
    }

    [[nodiscard]] std::uint32_t viewportHeightPixels() const noexcept {
        return viewportHeightPixels_;
    }

    [[nodiscard]] float displayDensityScale() const noexcept {
        return displayDensityScale_;
    }

  private:
    InterfaceSystemBackend systemBackend_{};
    InterfaceRenderBackend renderBackend_{};
    Rml::Context* context_ = nullptr;
    Rml::ElementDocument* document_ = nullptr;
    Rml::EventListener* eventListener_ = nullptr;
    bool listenForChangeEvents_ = false;
    bool libraryInitialized_ = false;
    std::uint32_t viewportWidthPixels_ = 1440U;
    std::uint32_t viewportHeightPixels_ = 900U;
    float displayDensityScale_ = 1.0f;
};

} // namespace derivean::render::interfaceBackend
