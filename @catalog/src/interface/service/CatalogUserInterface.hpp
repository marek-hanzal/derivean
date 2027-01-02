#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "interface-backend/service/EmbeddedInterfaceFileBackend.hpp"
#include "interface-backend/service/RmlInterfaceHost.hpp"
#include "interface/schema/CatalogSidebarTabKind.hpp"
#include "interface/schema/CatalogToastState.hpp"
#include "resource/fn/CatalogResources.hpp"
#include "specimen/schema/CatalogSpecimenKind.hpp"
#include "turntable/schema/CatalogLightingState.hpp"

#include <RmlUi/Core/EventListener.h>
#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <functional>

namespace derivean::catalog {

struct CatalogUserInterfaceCallbacks {
    std::function<void(CatalogSpecimenKind)> onSelectSpecimen{};
    std::function<void(CatalogLightingPreset)> onSelectLightingPreset{};
    std::function<void(float)> onChangeSunAzimuthDegrees{};
    std::function<void(float)> onChangeSunElevationDegrees{};
    std::function<void(float)> onChangeSurfaceWetness{};
};

// Minimalist RmlUi 6.3 tabbed sidebar + turntable HUD overlay backed by @render's SDL_GPU interface host.
class CatalogUserInterface final : public Rml::EventListener {
  public:
    CatalogUserInterface() noexcept : fileBackend_(&findEmbeddedCatalogResource, &render::findEmbeddedRenderResource) {
    }

    ~CatalogUserInterface() override;

    CatalogUserInterface(const CatalogUserInterface&) = delete;
    CatalogUserInterface& operator=(const CatalogUserInterface&) = delete;

    [[nodiscard]] bool initialize(const render::device::GraphicsDevice& graphicsDevice,
                                  std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                  float displayDensityScale, CatalogUserInterfaceCallbacks callbacks);
    void shutdown() noexcept;

    void resizeViewport(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                        float displayDensityScale);
    void setActiveTab(CatalogSidebarTabKind activeTabKind);
    void setSidebarVisible(bool sidebarVisible);
    void synchronizeControls(CatalogSpecimenKind activeSpecimen, const CatalogLightingState& lightingState,
                             bool referenceGridEnabled);
    void updateTelemetry(double framesPerSecond, double frameMilliseconds, double startupMilliseconds);
    void updateToast(const CatalogToastState& toastState);

    [[nodiscard]] CatalogSidebarTabKind activeTab() const noexcept {
        return activeTabKind_;
    }

    [[nodiscard]] bool sidebarVisible() const noexcept {
        return sidebarVisible_;
    }

    [[nodiscard]] std::uint32_t viewportWidthPixels() const noexcept {
        return host_.viewportWidthPixels();
    }

    [[nodiscard]] std::uint32_t viewportHeightPixels() const noexcept {
        return host_.viewportHeightPixels();
    }

    [[nodiscard]] float displayDensityScale() const noexcept {
        return host_.displayDensityScale();
    }

    [[nodiscard]] SDL_Rect computeTurntableViewportPixelsForTarget(std::uint32_t targetWidthPixels,
                                                                   std::uint32_t targetHeightPixels,
                                                                   bool hideUserInterface) const noexcept;
    [[nodiscard]] SDL_Rect computeTurntableViewportPixels(bool hideUserInterface) const noexcept;
    [[nodiscard]] bool isPointInsideSidebar(float logicalX) const noexcept;

    void processPointerMotion(float logicalX, float logicalY);
    void processMouseButton(int buttonIndex, bool pressed);
    void processMouseWheel(float wheelDeltaY);

    [[nodiscard]] bool renderOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture);
    void finishFrameSubmission(bool wasSubmitted) noexcept;

    void ProcessEvent(Rml::Event& event) override;

  private:
    void applySidebarPresentation();

    static constexpr float sidebarWidthDensityPixels = 312.0f;

    render::interfaceBackend::EmbeddedInterfaceFileBackend fileBackend_;
    render::interfaceBackend::RmlInterfaceHost host_{};
    CatalogUserInterfaceCallbacks callbacks_{};
    CatalogSidebarTabKind activeTabKind_ = CatalogSidebarTabKind::Catalogue;
    bool sidebarVisible_ = true;
    bool suppressingElementEvents_ = false;
};

} // namespace derivean::catalog
