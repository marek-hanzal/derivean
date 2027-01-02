#pragma once

#include "application/schema/CatalogRuntimeOptions.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "device/service/OffscreenColorTarget.hpp"
#include "interface/schema/CatalogToastState.hpp"
#include "interface/service/CatalogUserInterface.hpp"
#include "macro-landscape/service/CatalogMacroLandscapeRenderer.hpp"
#include "reference-grid/service/CatalogReferenceGridRenderer.hpp"
#include "specimen/schema/CatalogSpecimenKind.hpp"
#include "turntable/schema/CatalogCameraState.hpp"
#include "turntable/schema/CatalogLightingState.hpp"
#include "turntable/service/CatalogTurntableRenderer.hpp"

#include <SDL3/SDL.h>
#include <chrono>
#include <cstdint>
#include <optional>
#include <string_view>

namespace derivean::catalog {

// Lightweight zero-planet Archetype & Material Lookdev Turntable application controller.
class CatalogApplication {
  public:
    explicit CatalogApplication(std::chrono::steady_clock::time_point processStartClock);

    ~CatalogApplication() noexcept {
        shutdownSubsystems();
    }

    CatalogApplication(const CatalogApplication&) = delete;
    CatalogApplication& operator=(const CatalogApplication&) = delete;

    [[nodiscard]] int runInteractive(const CatalogRuntimeOptions& options);
    [[nodiscard]] int runHeadlessCapture(const CatalogRuntimeOptions& options);

  private:
    enum class DragMode : std::uint8_t {
        None = 0U,
        Orbit = 1U,
        Pan = 2U,
    };

    [[nodiscard]] bool initializeGraphicsAndSubsystems(SDL_Window* window, std::uint32_t viewportWidthPixels,
                                                       std::uint32_t viewportHeightPixels, float displayDensityScale,
                                                       const CatalogRuntimeOptions& options);
    void shutdownSubsystems() noexcept;
    void selectSpecimen(CatalogSpecimenKind kind);
    void toggleClayGeometryMode();
    void toggleReferenceGrid();
    void toggleSidebarVisibility();
    void applyRuntimeCameraAndLightingOverrides(const CatalogRuntimeOptions& options);
    void showToast(std::string_view message, double durationSeconds = 2.0);
    void updateToastExpiry();
    [[nodiscard]] bool recordTurntableAndOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget,
                                                 std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
                                                 bool hideUserInterface, bool acquiredSwapchainTexture);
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
    CatalogReferenceGridRenderer referenceGridRenderer_{};
    CatalogUserInterface userInterface_{};

    CatalogSpecimenKind activeSpecimen_ = CatalogSpecimenKind::RockBoulder;
    std::optional<std::uint32_t> matterClassOverride_{};
    CatalogCameraState cameraState_{};
    CatalogLightingState lightingState_{};
    CatalogToastState toastState_{};
    bool referenceGridEnabled_ = true;

    DragMode activeDragMode_ = DragMode::None;
    std::uint8_t activeDragButton_ = 0U;
    std::uint8_t sidebarCapturedButton_ = 0U;
    float lastPointerLogicalX_ = 0.0f;
    float lastPointerLogicalY_ = 0.0f;
};

} // namespace derivean::catalog
