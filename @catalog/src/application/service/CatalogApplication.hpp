#pragma once

#include "application/schema/CatalogRuntimeOptions.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "device/service/OffscreenColorTarget.hpp"
#include "interface/schema/CatalogToastState.hpp"
#include "interface/service/CatalogUserInterface.hpp"
#include "macro-landscape/service/CatalogMacroLandscapeRenderer.hpp"
#include "shader-reload/service/CatalogShaderCompiler.hpp"
#include "specimen/schema/CatalogSpecimenKind.hpp"
#include "turntable/schema/CatalogCameraState.hpp"
#include "turntable/schema/CatalogLightingState.hpp"
#include "turntable/service/CatalogTurntableRenderer.hpp"

#include <SDL3/SDL.h>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <string_view>

namespace derivean::catalog {

// Lightweight zero-planet Archetype & Material Lookdev Turntable application controller.
class CatalogApplication {
  public:
    explicit CatalogApplication(std::chrono::steady_clock::time_point processStartClock);

    [[nodiscard]] int runInteractive(const CatalogRuntimeOptions& options);
    [[nodiscard]] int runHeadlessRenderAll(const CatalogRuntimeOptions& options);

  private:
    enum class DragMode : std::uint8_t {
        None = 0U,
        Orbit = 1U,
        Pan = 2U,
    };

    [[nodiscard]] bool initializeGraphicsAndSubsystems(SDL_Window* window, std::uint32_t viewportWidthPixels,
                                                       std::uint32_t viewportHeightPixels, float displayDensityScale,
                                                       bool hideUserInterface);
    void shutdownSubsystems() noexcept;
    void selectSpecimen(CatalogSpecimenKind kind);
    void toggleClayGeometryMode();
    void applyRuntimeCameraAndLightingOverrides(const CatalogRuntimeOptions& options);
    void showToast(std::string_view message, bool isError, double durationSeconds = 3.5);
    void updateToastExpiry();
    void triggerHotReload(bool forceAllStages);
    void captureCurrentWindowScreenshot();
    void triggerInteractiveScreenshot(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                      bool hideUserInterface);
    [[nodiscard]] bool recordTurntableAndOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget,
                                                 std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
                                                 bool hideUserInterface);
    [[nodiscard]] bool renderToOffscreenFrame(render::device::OffscreenColorTarget& colorTarget,
                                              std::uint32_t widthPixels, std::uint32_t heightPixels,
                                              bool hideUserInterface);
    [[nodiscard]] bool renderToSwapchain(SDL_Window* window, bool hideUserInterface);
    void releasePointerCaptureState() noexcept;
    void handleInteractiveEvent(const SDL_Event& event, SDL_Window* window, bool hideUserInterface, bool& runningInOut);

    std::chrono::steady_clock::time_point processStartClock_{};
    double startupMilliseconds_ = 0.0;
    double smoothedFramesPerSecond_ = 60.0;
    double smoothedFrameMilliseconds_ = 16.6;

    render::device::GraphicsDevice graphicsDevice_{};
    CatalogTurntableRenderer turntableRenderer_{};
    CatalogMacroLandscapeRenderer macroLandscapeRenderer_{};
    CatalogUserInterface userInterface_{};
    CatalogShaderCompiler shaderCompiler_{};

    CatalogSpecimenKind activeSpecimen_ = CatalogSpecimenKind::RockBoulder;
    CatalogCameraState cameraState_{};
    CatalogLightingState lightingState_{};
    CatalogToastState toastState_{};

    SDL_Window* activeWindow_ = nullptr;
    bool activeHideUserInterface_ = false;
    DragMode activeDragMode_ = DragMode::None;
    std::uint8_t activeDragButton_ = 0U;
    std::uint8_t sidebarCapturedButton_ = 0U;
    float lastPointerLogicalX_ = 0.0f;
    float lastPointerLogicalY_ = 0.0f;
};

} // namespace derivean::catalog
