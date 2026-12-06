#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "ui/service/InterfaceFileBackend.hpp"
#include "ui/service/InterfaceRenderBackend.hpp"
#include "ui/service/InterfaceSystemBackend.hpp"
#include "world/type/FrameDiagnosticReport.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/ElementDocument.h>
#include <SDL3/SDL_gpu.h>
#include <cstdint>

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
        float displayDensityScale
    );
    void shutdown() noexcept;

    void resizeViewport(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels, float displayDensityScale);
    void updateTelemetry(const engine::world::FrameDiagnosticReport& report);
    void renderOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture);

private:
    void setElementText(const char* elementIdentifier, const char* textValue);

    InterfaceSystemBackend systemBackend_;
    InterfaceFileBackend fileBackend_;
    InterfaceRenderBackend renderBackend_;
    Rml::Context* context_ = nullptr;
    Rml::ElementDocument* document_ = nullptr;
    bool interfaceLibraryInitialized_ = false;
    std::uint32_t viewportWidthPixels_ = 1280;
    std::uint32_t viewportHeightPixels_ = 720;
};

} // namespace derivean::application::ui
