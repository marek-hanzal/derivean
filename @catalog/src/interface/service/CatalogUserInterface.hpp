#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "interface-backend/service/RmlInterfaceHost.hpp"
#include "interface/schema/CatalogToastState.hpp"
#include "interface/service/CatalogFileBackend.hpp"
#include "specimen/schema/CatalogSpecimenKind.hpp"
#include "turntable/schema/CatalogLightingState.hpp"

#include <RmlUi/Core/EventListener.h>
#include <SDL3/SDL.h>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>

namespace derivean::catalog {

struct CatalogUserInterfaceCallbacks {
    std::function<void(CatalogSpecimenKind)> onSelectSpecimen{};
    std::function<void(CatalogLightingPreset)> onSelectLightingPreset{};
    std::function<void(float)> onChangeSunAzimuthDegrees{};
    std::function<void(float)> onChangeSunElevationDegrees{};
    std::function<void(float)> onChangeSurfaceWetness{};
    std::function<void(std::uint32_t)> onSelectMaterialOverride{};
    std::function<void()> onRequestHotReload{};
    std::function<void()> onRequestScreenshot{};
    std::function<void()> onRequestFrameCamera{};
    std::function<void()> onToggleClayGeometryMode{};
};

// Minimalist RmlUi 6.3 sidebar + turntable HUD overlay backed by @render's SDL_GPU interface host.
class CatalogUserInterface final : public Rml::EventListener {
  public:
    CatalogUserInterface() = default;
    ~CatalogUserInterface() override;

    CatalogUserInterface(const CatalogUserInterface&) = delete;
    CatalogUserInterface& operator=(const CatalogUserInterface&) = delete;

    [[nodiscard]] bool initialize(const render::device::GraphicsDevice& graphicsDevice,
                                  const std::filesystem::path& interfaceDirectory, std::uint32_t viewportWidthPixels,
                                  std::uint32_t viewportHeightPixels, float displayDensityScale,
                                  CatalogUserInterfaceCallbacks callbacks);
    void shutdown() noexcept;

    void resizeViewport(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                        float displayDensityScale);
    void synchronizeControls(CatalogSpecimenKind activeSpecimen, const CatalogLightingState& lightingState);
    void updateTelemetry(double framesPerSecond, double frameMilliseconds, double startupMilliseconds);
    void updateToast(const CatalogToastState& toastState);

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
    static constexpr float sidebarWidthDensityPixels = 292.0f;

    std::unique_ptr<CatalogFileBackend> fileBackend_{};
    render::interfaceBackend::RmlInterfaceHost host_{};
    CatalogUserInterfaceCallbacks callbacks_{};
    bool suppressingElementEvents_ = false;
};

} // namespace derivean::catalog
