// Cohesive RmlUi desktop HUD service header (302 lines): owns RmlUi context/document lifecycle, input routing,
// panel visibility, map overlays, notices, frame-pacing controls, and the F3 performance diagnostics overlay.
#pragma once

#include "interface-backend/schema/InterfaceResourceFunctions.hpp"
#include "interface-backend/schema/SurfaceInspectorOverlayCacheState.hpp"
#include "interface-backend/service/EmbeddedInterfaceFileBackend.hpp"
#include "interface-backend/service/InterfaceRenderBackend.hpp"
#include "interface-backend/service/InterfaceSystemBackend.hpp"
#include "planet-surface/schema/PlanetSurfaceRendererTelemetry.hpp"
#include "planet/fn/PlanetViewport.hpp"
#include "resource/fn/ApplicationResources.hpp"
#include "surface-explorer/schema/SurfaceMotion.hpp"
#include "ui/diagnostics/schema/PerformanceOverlayState.hpp"
#include "ui/planet/schema/DeepTimeProgressEstimateState.hpp"
#include "ui/schema/HudArchiveBrowserState.hpp"
#include "ui/schema/HudMapOverlayState.hpp"
#include "ui/schema/HudNoticeBannerState.hpp"
#include "ui/schema/HudPanelVisibilityState.hpp"
#include "ui/schema/HudPointerInputState.hpp"
#include "ui/schema/HudSurfaceStatusCacheState.hpp"

#include <RmlUi/Core/EventListener.h>
#include <SDL3/SDL_events.h>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>

struct SDL_Window;

namespace Rml {
class Context;
class ElementDocument;
} // namespace Rml

namespace derivean::application {
class PlanetControl;
struct PlanetFrame;

namespace ui {

class DiagnosticHud final : public Rml::EventListener {
  public:
    explicit DiagnosticHud(render::interfaceBackend::InterfaceResourceFunctions resources = {}) noexcept
        : fileBackend_(&lookupApplicationEmbeddedResource, &render::findEmbeddedRenderResource),
          renderBackend_(resources) {
    }

    ~DiagnosticHud() override;
    DiagnosticHud(const DiagnosticHud&) = delete;
    DiagnosticHud& operator=(const DiagnosticHud&) = delete;

    [[nodiscard]] bool initialize(const render::device::GraphicsDevice& graphicsDevice, std::uint32_t width,
                                  std::uint32_t height, float displayDensityScale, bool inspectorVisible,
                                  bool localControl);
    void resizeViewport(std::uint32_t width, std::uint32_t height, float displayDensityScale);

    void bindPlanet(PlanetControl& planet);

    [[nodiscard]] SDL_Rect planetViewport() const noexcept;
    void updatePlanet(const PlanetFrame& frame);
    [[nodiscard]] bool renderOverlay(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* target);
    void finishFrameSubmission(bool wasSubmitted) noexcept;
    [[nodiscard]] bool pollNotices(std::optional<std::uint64_t> nowNanoseconds = {});
    [[nodiscard]] int noticeWaitTimeoutMilliseconds(int maximumWaitMilliseconds,
                                                    std::optional<std::uint64_t> nowNanoseconds = {}) const noexcept;
    void handleEvent(const SDL_Event& event);
    void ProcessEvent(Rml::Event& event) override;
    [[nodiscard]] engine::surfaceExplorer::SurfaceMotion consumeSurfaceMotion() noexcept;
    void acquireSurfacePointerLock(bool allowWithInspector = false) noexcept;
    void releaseSurfacePointerLock() noexcept;

    [[nodiscard]] Rml::ElementDocument* document() noexcept {
        return document_;
    }

    [[nodiscard]] Rml::Context* context() noexcept {
        return context_;
    }

    [[nodiscard]] bool running() const noexcept {
        return running_;
    }

    [[nodiscard]] bool inspectorVisible() const noexcept {
        return panelVisibility_.inspectorVisible && !panelVisibility_.helpVisible &&
               !(panelVisibility_.setupVisible && panelVisibility_.displayedRun);
    }

    [[nodiscard]] bool performanceOverlayVisible() const noexcept {
        return panelVisibility_.performanceOverlayVisible;
    }

    void setPerformanceOverlayVisible(bool visible);
    void togglePerformanceOverlay();

    [[nodiscard]] bool clayGeometryMode() const noexcept {
        return panelVisibility_.clayGeometryMode;
    }

    void setClayGeometryMode(bool enabled);
    void toggleClayGeometryMode();
    void recordPerformanceOverlayFrame(const PlanetFrame* frame,
                                       const render::world::PlanetSurfaceRendererTelemetry& surfaceTelemetry,
                                       std::uint32_t renderWidthPixels, std::uint32_t renderHeightPixels,
                                       double cpuWorkMilliseconds, double gpuEncodeMilliseconds,
                                       std::chrono::steady_clock::time_point sampleClock);
    void recordPerformanceOverlaySubmissionTail(double overlayAndSubmitMilliseconds,
                                                std::chrono::steady_clock::time_point submittedClock) noexcept;
    void setFramePacingTelemetry(const DesktopFramePacingTelemetry& telemetry) noexcept;
    void setDisplayOutputTelemetry(const DesktopDisplayOutputTelemetry& telemetry) noexcept;
    void setFrameProfilerSnapshot(const engine::frameProfiler::FrameProfilerSnapshot& snapshot) noexcept;

    [[nodiscard]] double lastPerformanceOverlaySubmissionTailMilliseconds() const noexcept {
        return performanceOverlay_.lastOverlayAndSubmitMilliseconds;
    }

    [[nodiscard]] bool setupVisible() const noexcept {
        return panelVisibility_.setupVisible;
    }

    [[nodiscard]] bool homeMenuVisible() const noexcept {
        return panelVisibility_.homeMenuVisible;
    }

    [[nodiscard]] bool archiveBrowserVisible() const noexcept {
        return archiveBrowser_.visible;
    }

    [[nodiscard]] bool hasBlockingModalOpen() const noexcept {
        return panelVisibility_.setupVisible || panelVisibility_.helpVisible || panelVisibility_.homeMenuVisible ||
               archiveBrowser_.visible;
    }

    [[nodiscard]] bool helpVisible(std::optional<std::uint64_t> runIdentity = {}) const noexcept {
        return panelVisibility_.helpVisible && (!runIdentity || *runIdentity == panelVisibility_.displayedRun);
    }

    [[nodiscard]] bool legendPanelVisible() const noexcept {
        return panelVisibility_.legendPanelVisible;
    }

    [[nodiscard]] bool mapLayersPanelVisible() const noexcept {
        return panelVisibility_.mapLayersPanelVisible;
    }

    [[nodiscard]] bool archetypesPanelVisible() const noexcept {
        return panelVisibility_.archetypesPanelVisible;
    }

    [[nodiscard]] bool archetypePinsVisible() const noexcept {
        return mapOverlay_.archetypePinsVisible ||
               (panelVisibility_.archetypesPanelVisible && !mapOverlay_.archetypePinsMutedInPanel);
    }

    [[nodiscard]] bool archetypePopoverVisible() const noexcept {
        return mapOverlay_.openArchetypePopoverPinIdentifier.isValid();
    }

    [[nodiscard]] bool atlasLabelsVisible() const noexcept {
        return panelVisibility_.atlasLabelsVisible;
    }

    [[nodiscard]] bool pointOfInterestPopoverVisible() const noexcept {
        return mapOverlay_.openPopoverPointIdentifier.isValid();
    }

    [[nodiscard]] bool bolidePopoverVisible() const noexcept {
        return mapOverlay_.bolidePopoverOpen;
    }

    [[nodiscard]] bool bolideMarkersVisible() const noexcept {
        return mapOverlay_.bolideMarkersVisible;
    }

    [[nodiscard]] bool incomingBolideMarkerVisible() const noexcept {
        return mapOverlay_.incomingBolideMarkerVisible;
    }

    [[nodiscard]] bool inspectionPinVisible() const noexcept {
        return mapOverlay_.inspectionPinVisible;
    }

    [[nodiscard]] std::size_t visiblePointOfInterestClusterCount() const noexcept {
        return mapOverlay_.visibleClusters.size();
    }

    [[nodiscard]] std::size_t visibleAtlasLabelCount() const noexcept {
        return mapOverlay_.visibleAtlasLabels.size();
    }

    [[nodiscard]] std::size_t visibleArchetypePinCount() const noexcept {
        return mapOverlay_.visibleArchetypePins.size();
    }

    [[nodiscard]] float displayDensityScale() const noexcept {
        return displayDensityScale_;
    }

    [[nodiscard]] std::uint32_t widthPixels() const noexcept {
        return viewportWidthPixels_;
    }

    [[nodiscard]] std::uint32_t heightPixels() const noexcept {
        return viewportHeightPixels_;
    }

  private:
    void shutdown() noexcept;
    void showInspector(bool visible);
    void toggleSurfaceInspector();
    void closeSurfaceInspector();
    void copySurfaceInspectionReport();
    void inspectSurfaceAtLogicalPoint(float horizontalLogical, float verticalLogical);
    void applyPerformanceOverlayVisibility(bool visible, bool notifyPlanet);
    void applyClayGeometryMode(bool enabled, bool notifyPlanet);
    void refreshResolutionModeControls();
    void refreshFramePacingControls();
    void refreshPerformanceOverlayDom(const PlanetFrame* frame,
                                      const render::world::PlanetSurfaceRendererTelemetry& surfaceTelemetry,
                                      std::uint32_t renderWidthPixels, std::uint32_t renderHeightPixels,
                                      bool forceRefresh);
    void movePointer(float horizontal, float vertical);
    [[nodiscard]] bool isPointerOverPlanetCanvas(float horizontal, float vertical) const noexcept;
    void handleInterfaceLeftButtonDown(const SDL_MouseButtonEvent& button);
    void handleInterfaceLeftButtonUp(const SDL_MouseButtonEvent& button);
    void cancelPointerInteractions(bool releaseContextPointer);
    void activate(const std::string& action);
    void showSetup(bool visible);
    void showHomeMenu(bool visible);
    void showHelp(bool visible);
    void updateLayout();
    void updateFeedback();
    void setFeedback(std::string message);
    void dismissBanner(std::string_view bannerIdentifier);
    void clearTransientNotices();
    void requestQuit();
    void clearStorageNotice();
    void showStorageNotice(const std::string& message, bool isError);
    void updateStorageButtons(bool refreshDirectoryListing = false);
    void openArchiveBrowser();
    void closeArchiveBrowser();
    void refreshArchiveBrowser();
    [[nodiscard]] bool handleStorageAction(const std::string& action);
    void handleKeyboard(const SDL_KeyboardEvent& event);
    void handleSurfaceKeyboard(const SDL_KeyboardEvent& event);
    void handlePointer(const SDL_Event& event);
    void handleSurfacePointer(const SDL_Event& event);
    void rotate(double horizontalRadians, double verticalRadians);
    void zoom(double factor);
    void selectPlace(float horizontal, float vertical);
    void landOrTeleportAtPlace(float horizontal, float vertical);
    void updateSurfaceStatus(const PlanetFrame& frame);
    void updateMapOverlays(const PlanetFrame& frame);
    void refreshMapOverlays(bool updateContext = true);
    void refreshArchetypeMapOverlays(double stageWidthLogical, double stageHeightLogical, bool inMapOrOrbital);
    [[nodiscard]] bool handleMapOverlayAction(const std::string& action);
    [[nodiscard]] bool handleArchetypeMapOverlayAction(const std::string& action);
    void toggleLegendPanel();
    void toggleMapLayersPanel();
    void toggleArchetypesPanel();
    void toggleAtlasLabels();
    void closePointOfInterestPopover();
    void closeArchetypePopover();
    void closeBolidePopover();
    void closeAllMapOverlays();

    [[nodiscard]] static terrain::EmbeddedResourceView lookupApplicationEmbeddedResource(
        std::string_view resourcePath) noexcept {
        const ApplicationResourceView resourceView = findApplicationResource(resourcePath);
        return terrain::EmbeddedResourceView{resourceView.dataPointer, resourceView.byteCount};
    }

    HudPanelVisibilityState panelVisibility_{};
    HudArchiveBrowserState archiveBrowser_{};
    HudMapOverlayState mapOverlay_{};
    HudPointerInputState pointerInput_{};
    HudNoticeBannerState noticeBanner_{};
    DeepTimeProgressEstimateState deepTimeProgressEstimate_{};
    PerformanceOverlayState performanceOverlay_{};
    HudSurfaceStatusCacheState surfaceStatusCache_{};
    render::interfaceBackend::SurfaceInspectorOverlayCacheState surfaceInspectorOverlayCache_{};

    SDL_Window* window_ = nullptr;
    PlanetControl* planet_ = nullptr;
    render::interfaceBackend::InterfaceSystemBackend systemBackend_;
    render::interfaceBackend::EmbeddedInterfaceFileBackend fileBackend_;
    render::interfaceBackend::InterfaceRenderBackend renderBackend_;
    Rml::Context* context_ = nullptr;
    Rml::ElementDocument* document_ = nullptr;
    bool interfaceLibraryInitialized_ = false;
    bool running_ = true;
    std::uint32_t viewportWidthPixels_ = 0U;
    std::uint32_t viewportHeightPixels_ = 0U;
    float displayDensityScale_ = 1.0f;
};

} // namespace ui
} // namespace derivean::application
