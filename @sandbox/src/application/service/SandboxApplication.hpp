#pragma once

#include "checklist/schema/SandboxChecklistStatus.hpp"
#include "device/schema/DisplayOutputMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "device/service/OffscreenColorTarget.hpp"
#include "interface/schema/SandboxDrawerTab.hpp"
#include "interface/schema/SandboxToastState.hpp"
#include "interface/service/SandboxUserInterface.hpp"
#include "mcp/schema/SandboxMcpTools.hpp"
#include "mcp/service/SandboxMcpServer.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "scene/schema/SandboxRuntimeOptions.hpp"
#include "scene/service/SandboxWorldController.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-inspection/schema/SurfacePointInspectionReport.hpp"

#include <SDL3/SDL.h>
#include <bitset>
#include <chrono>
#include <cstdint>
#include <deque>
#include <expected>
#include <filesystem>
#include <nlohmann/json_fwd.hpp>
#include <optional>
#include <string>

namespace derivean::sandbox {

// Top-level coordinator for standalone derivean-sandbox (interactive 3D window or headless MCP server).
class SandboxApplication final {
  public:
    explicit SandboxApplication(std::chrono::steady_clock::time_point processStartClock) noexcept;
    ~SandboxApplication();

    SandboxApplication(const SandboxApplication&) = delete;
    SandboxApplication& operator=(const SandboxApplication&) = delete;

    [[nodiscard]] int run(const SandboxRuntimeOptions& options);

  private:
    [[nodiscard]] int runHeadlessMcp(const SandboxRuntimeOptions& options);
    [[nodiscard]] int runInteractive(const SandboxRuntimeOptions& options);

    [[nodiscard]] bool initializeGraphicsAndSubsystems(SDL_Window* window, std::uint32_t viewportWidthPixels,
                                                       std::uint32_t viewportHeightPixels, float displayDensityScale,
                                                       bool hideUserInterface);
    [[nodiscard]] bool initializeUserInterface(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                               float displayDensityScale);
    void resolveActiveTargetPixelDimensions(std::uint32_t& widthPixelsOut,
                                            std::uint32_t& heightPixelsOut) const noexcept;
    void shutdownGraphicsAndSubsystems() noexcept;
    static void installTerminationSignalHandlers() noexcept;
    [[nodiscard]] static bool isTerminationSignalRequested() noexcept;

    [[nodiscard]] bool recordSurfaceAndOverlayCommands(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget,
                                                       std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                       bool hideUserInterface, bool allowProgressiveStreaming);
    [[nodiscard]] bool submitCommandBufferAndFinalize(SDL_GPUCommandBuffer* commandBuffer, bool drawSucceeded,
                                                      bool acquiredSwapchainTexture);
    [[nodiscard]] bool renderFrameToTexture(SDL_GPUTexture* colorTarget, std::uint32_t widthPixels,
                                            std::uint32_t heightPixels, bool hideUserInterface,
                                            bool allowProgressiveStreaming);
    [[nodiscard]] bool renderToSwapchain(SDL_Window* window, bool hideUserInterface);
    [[nodiscard]] nlohmann::json captureMcpScreenshot(bool hideUserInterface);
    void triggerInteractiveScreenshot(bool hideUserInterface);
    [[nodiscard]] bool captureChecklistBugScreenshot(std::size_t itemIndex, std::filesystem::path& outputPathOut);

    [[nodiscard]] SandboxMcpTools buildMcpTools(bool headlessMode);
    void synchronizeInterface();
    [[nodiscard]] render::device::HighDynamicRangePreference effectiveHighDynamicRangePreference() const noexcept;
    [[nodiscard]] render::device::SwapchainColorSpaceConfiguration effectiveDisplayColorSpaceConfiguration()
        const noexcept;
    void synchronizeEffectiveHighDynamicRangePreference();
    void applyHighDynamicRangePreference(render::device::HighDynamicRangePreference preference);
    void toggleHighDynamicRangePreference();
    void selectSceneInteractive(std::size_t sceneIndex);
    void resetActivePoseAndSynchronize();
    [[nodiscard]] SandboxWorldController::Result selectChecklistItem(std::size_t itemIndex, std::size_t variantIndex,
                                                                     bool switchToChecklistTab);
    [[nodiscard]] SandboxWorldController::Result applyChecklistItemStatus(std::size_t itemIndex,
                                                                          SandboxChecklistStatus status,
                                                                          bool captureBugArtifacts);
    void navigateChecklistByDelta(int delta);
    void reportWorldOutcome(const SandboxWorldController::Result& outcome);
    void showToast(std::string message, bool isError = false);
    void updateToastExpiry();

    void acquirePointerLock(SDL_Window* window) noexcept;
    void releasePointerLock(SDL_Window* window) noexcept;
    void toggleSurfaceInspector(SDL_Window* window);
    void closeSurfaceInspector();
    void copySurfaceInspectionReport();
    void inspectSurfaceAtLogicalPoint(float logicalCoordinateX, float logicalCoordinateY, bool hideUserInterface);
    [[nodiscard]] std::expected<engine::surfaceInspection::SurfacePointInspectionReport, std::string>
    inspectSurfacePoint(bool geographicMode, double firstCoordinate, double secondCoordinate,
                        double maximumDistanceMeters, std::optional<bool> showOverlay);
    [[nodiscard]] std::expected<nlohmann::json, std::string> handleInspectSurfacePointMcp(
        const nlohmann::json& arguments);
    [[nodiscard]] engine::surfaceExplorer::SurfaceMotion buildActiveSurfaceMotion() const noexcept;
    void handleInteractiveEvent(const SDL_Event& event, SDL_Window* window, bool hideUserInterface, bool& runningInOut);
    void handleInteractiveKeyDown(const SDL_KeyboardEvent& keyEvent, SDL_Window* window, bool hideUserInterface,
                                  bool& runningInOut);

    std::chrono::steady_clock::time_point processStartClock_{};
    SandboxRuntimeOptions activeOptions_{};
    SandboxWorldController world_{};
    SandboxMcpServer mcpServer_{};
    render::device::GraphicsDevice graphicsDevice_{};
    render::device::OffscreenColorTarget offscreenTarget_{};
    render::world::SpaceSkyTextures skyTextures_{};
    render::world::PlanetSurfaceRenderer surfaceRenderer_{};
    SandboxUserInterface userInterface_{};

    SDL_Window* activeWindow_ = nullptr;
    bool graphicsInitialized_ = false;
    bool userInterfaceInitialized_ = false;
    bool pointerLocked_ = false;
    bool drawerCapturedPointer_ = false;
    bool surfaceInspectorVisible_ = false;
    std::optional<engine::surfaceInspection::SurfacePointInspectionReport> surfaceInspectionReport_{};
    std::uint64_t surfaceInspectionReportRevision_ = 0U;
    bool pendingSurfaceJump_ = false;
    std::uint64_t lastSpacePressNanoseconds_ = 0U;
    std::bitset<SDL_SCANCODE_COUNT> heldScancodes_{};

    SandboxToastState toastState_{};
    double startupMilliseconds_ = 0.0;
    double smoothedFrameMilliseconds_ = 16.6;
    double smoothedFramesPerSecond_ = 60.0;

    std::uint64_t mcpScreenshotSequence_ = 0U;
    std::uint64_t checklistBugScreenshotSequence_ = 0U;
    render::device::HighDynamicRangePreference userHighDynamicRangePreference_ =
        render::device::HighDynamicRangePreference::Automatic;
    bool pendingImmediateExposureSnap_ = true;
    std::deque<std::filesystem::path> archivedMcpScreenshots_{};
};

} // namespace derivean::sandbox
