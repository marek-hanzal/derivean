#pragma once

#include "device/schema/SwapchainColorSpaceConfiguration.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "interface-backend/schema/SurfaceInspectorOverlayCacheState.hpp"
#include "interface-backend/service/EmbeddedInterfaceFileBackend.hpp"
#include "interface-backend/service/RmlInterfaceHost.hpp"
#include "interface/fn/SynchronizeSandboxChecklistUserInterface.hpp"
#include "interface/schema/SandboxDrawerTab.hpp"
#include "interface/schema/SandboxInterfaceCallbacks.hpp"
#include "interface/schema/SandboxToastState.hpp"
#include "resource/fn/SandboxResources.hpp"
#include "scene/service/SandboxWorldController.hpp"
#include "surface-inspection/schema/SurfacePointInspectionReport.hpp"

#include <RmlUi/Core/EventListener.h>
#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstddef>
#include <cstdint>

namespace derivean::sandbox {

// RmlUi 6.3 overlay for @sandbox: collapsible island/checklist drawer, lighting/explorer chips, telemetry & reticle.
class SandboxUserInterface final : public Rml::EventListener {
  public:
    static constexpr float drawerWidthDensityPixels = 312.0f;

    SandboxUserInterface() noexcept : fileBackend_(&findEmbeddedSandboxResource, &render::findEmbeddedRenderResource) {
    }

    ~SandboxUserInterface() override;
    SandboxUserInterface(const SandboxUserInterface&) = delete;
    SandboxUserInterface& operator=(const SandboxUserInterface&) = delete;

    [[nodiscard]] bool initialize(const render::device::GraphicsDevice& graphicsDevice,
                                  std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                  float displayDensityScale, SandboxInterfaceCallbacks callbacks);
    void shutdown() noexcept;

    void resizeViewport(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                        float displayDensityScale);
    void setDrawerVisible(bool visible);
    void setActiveDrawerTab(SandboxDrawerTab tab);
    void setPointerLockActive(bool locked);
    void synchronizeWorldState(const SandboxWorldController& world,
                               const render::device::SwapchainColorSpaceConfiguration& displayColorSpace);
    void updatePerformanceMetrics(double framesPerSecond, double frameMilliseconds,
                                  const SandboxRenderStatistics& renderStatistics);
    void updateToast(const SandboxToastState& toastState);
    void updateSurfaceInspector(const engine::surfaceInspection::SurfacePointInspectionReport* report, bool visible,
                                std::uint64_t reportRevision, const SandboxWorldController& world,
                                bool hideUserInterface);

    [[nodiscard]] SDL_Rect computeSurfaceViewportPixels(std::uint32_t targetWidthPixels,
                                                        std::uint32_t targetHeightPixels,
                                                        bool hideUserInterface) const noexcept;
    [[nodiscard]] bool isPointInsideDrawer(float logicalCoordinateX, bool hideUserInterface) const noexcept;
    [[nodiscard]] bool isPointInsideSurfaceInspector(float logicalCoordinateX, float logicalCoordinateY,
                                                     bool hideUserInterface) const;

    [[nodiscard]] float displayDensityScale() const noexcept {
        return host_.displayDensityScale();
    }

    void processPointerMotion(float logicalCoordinateX, float logicalCoordinateY) {
        host_.processPointerMotion(logicalCoordinateX, logicalCoordinateY);
    }

    void processMouseButton(int buttonIndex, bool pressed) {
        host_.processMouseButton(buttonIndex, pressed);
    }

    void processMouseWheel(float wheelDeltaY) {
        host_.processMouseWheel(wheelDeltaY);
    }

    [[nodiscard]] bool renderOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture) {
        return host_.renderOverlay(commandBuffer, colorTargetTexture);
    }

    void finishFrameSubmission(bool wasSubmitted) noexcept {
        host_.finishFrameSubmission(wasSubmitted);
    }

    void ProcessEvent(Rml::Event& event) override;

    [[nodiscard]] bool drawerVisible() const noexcept {
        return drawerVisible_;
    }

    [[nodiscard]] SandboxDrawerTab activeDrawerTab() const noexcept {
        return activeDrawerTab_;
    }

    [[nodiscard]] std::uint32_t viewportWidthPixels() const noexcept {
        return host_.viewportWidthPixels();
    }

    [[nodiscard]] std::uint32_t viewportHeightPixels() const noexcept {
        return host_.viewportHeightPixels();
    }

  private:
    [[nodiscard]] int computeDrawerPixels(std::uint32_t targetWidthPixels) const noexcept;

    render::interfaceBackend::EmbeddedInterfaceFileBackend fileBackend_;
    render::interfaceBackend::RmlInterfaceHost host_{};
    render::interfaceBackend::SurfaceInspectorOverlayCacheState surfaceInspectorOverlayCache_{};
    detail::SandboxChecklistUserInterfaceCache checklistUserInterfaceCache_{};
    bool drawerVisible_ = true;
    SandboxDrawerTab activeDrawerTab_ = SandboxDrawerTab::ShowcaseIslands;
    std::size_t activeChecklistItemIndex_ = 0U;
    SandboxInterfaceCallbacks callbacks_{};
};

} // namespace derivean::sandbox
