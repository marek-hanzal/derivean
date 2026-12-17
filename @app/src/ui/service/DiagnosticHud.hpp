// Cohesive DiagnosticHud desktop UI controller (~265 lines): owns RmlUi document lifecycle, pointer/keyboard
// dispatch, orbital/map POI and incoming bolide overlays, inspector panels, and 3D surface HUD telemetry.
#pragma once

#include "planet-poi/schema/PlacedAtlasLabel.hpp"
#include "planet-poi/schema/PlanetPointOfInterestCatalog.hpp"
#include "planet-poi/schema/PointOfInterestCluster.hpp"
#include "planet-poi/schema/PointOfInterestFilter.hpp"
#include "planet-storage/schema/Operation.hpp"
#include "planet-view/schema/View.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"
#include "surface-explorer/schema/SurfaceMotion.hpp"
#include "ui/planet/fn/PlanetViewport.hpp"
#include "ui/schema/InterfaceResourceFunctions.hpp"
#include "ui/schema/SaveBeforeQuit.hpp"
#include "ui/service/InterfaceFileBackend.hpp"
#include "ui/service/InterfaceRenderBackend.hpp"
#include "ui/service/InterfaceSystemBackend.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/EventListener.h>
#include <SDL3/SDL.h>
#include <bitset>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace derivean::application {
class PlanetControl;
struct PlanetFrame;

namespace ui {

class DiagnosticHud final : public Rml::EventListener {
  public:
    explicit DiagnosticHud(InterfaceResourceFunctions resources = {}) noexcept : renderBackend_(resources) {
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
    [[nodiscard]] bool windowFramePresented(const PlanetFrame& frame);
    void pollQuitAfterSave();
    [[nodiscard]] bool quitFailureNeedsPresentation() const;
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
        return inspectorVisible_ && !helpVisible_ && !(setupVisible_ && displayedRun_);
    }

    [[nodiscard]] bool setupVisible() const noexcept {
        return setupVisible_;
    }

    [[nodiscard]] bool homeMenuVisible() const noexcept {
        return homeMenuVisible_;
    }

    [[nodiscard]] bool helpVisible(std::optional<std::uint64_t> runIdentity = {}) const noexcept {
        return helpVisible_ && (!runIdentity || *runIdentity == displayedRun_);
    }

    [[nodiscard]] bool legendPanelVisible() const noexcept {
        return legendPanelVisible_;
    }

    [[nodiscard]] bool mapLayersPanelVisible() const noexcept {
        return mapLayersPanelVisible_;
    }

    [[nodiscard]] bool atlasLabelsVisible() const noexcept {
        return atlasLabelsVisible_;
    }

    [[nodiscard]] bool pointOfInterestPopoverVisible() const noexcept {
        return !openPopoverPointIdentifier_.empty();
    }

    [[nodiscard]] bool bolidePopoverVisible() const noexcept {
        return bolidePopoverOpen_;
    }

    [[nodiscard]] bool bolideMarkersVisible() const noexcept {
        return bolideMarkersVisible_;
    }

    [[nodiscard]] bool incomingBolideMarkerVisible() const noexcept {
        return incomingBolideMarkerVisible_;
    }

    [[nodiscard]] std::size_t visiblePointOfInterestClusterCount() const noexcept {
        return visibleClusters_.size();
    }

    [[nodiscard]] std::size_t visibleAtlasLabelCount() const noexcept {
        return visibleAtlasLabels_.size();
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
    void requestStorage(engine::planetStorage::OperationKind kind);
    void showStorageNotice(const std::string& message, bool error, bool dismissible, std::uint64_t durationNanoseconds);
    void clearStorageNotice();
    void showStorageFailure(const engine::planetStorage::Operation& operation, bool previousPlanet);
    void updateStorage(const PlanetFrame& frame, bool runChanged);
    void updateStorageButtons(bool pending);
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
    void refreshMapOverlays();
    [[nodiscard]] bool handleMapOverlayAction(const std::string& action);
    void toggleLegendPanel();
    void toggleMapLayersPanel();
    void toggleAtlasLabels();
    void closePointOfInterestPopover();
    void closeBolidePopover();
    void closeAllMapOverlays();

    bool interactive_ = false;
    bool setupVisible_ = false;
    bool customSetup_ = false;
    bool homeMenuVisible_ = false;
    bool helpVisible_ = false;
    bool globeAvailable_ = false;
    bool surfaceModeActive_ = false;
    bool surfaceMapOverlayOpen_ = false;
    bool surfaceLookCaptured_ = false;
    bool legendPanelVisible_ = false;
    bool mapLayersPanelVisible_ = false;
    bool atlasLabelsVisible_ = true;
    engine::planetPointOfInterest::PointOfInterestFilter pointOfInterestFilter_{};
    std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> lastPointOfInterestCatalog_;
    engine::planetView::View lastOverlayView_{};
    std::optional<std::uint32_t> lastSelectedColumnIndex_;
    std::vector<engine::planetPointOfInterest::PointOfInterestCluster> visibleClusters_;
    std::vector<engine::planetPointOfInterest::PlacedAtlasLabel> visibleAtlasLabels_;
    std::string openPopoverPointIdentifier_;
    std::optional<std::size_t> lastFocusedPopoverCatalogIndex_;
    std::uint64_t lastFocusedPopoverNanoseconds_ = 0U;
    std::optional<engine::surfaceBolides::UpcomingBolideForecast> lastUpcomingBolide_;
    engine::surfaceBolides::ExactBolideTimestamp lastEffectiveBolideTimestamp_{};
    bool incomingBolideMarkerVisible_ = false;
    bool bolideMarkersVisible_ = true;
    bool bolidePopoverOpen_ = false;
    std::uint64_t lastBolidePinClickNanoseconds_ = 0U;
    bool dragging_ = false;
    std::optional<std::uint8_t> dragButton_;
    std::optional<SDL_FPoint> dragOrigin_;
    std::uint8_t dragClickCount_ = 0U;
    SDL_FPoint lastPosition_{};
    std::uint64_t lastCanvasClickNanoseconds_ = 0U;
    SDL_FPoint lastCanvasClickPosition_{};
    std::string pressedButtonIdentifier_;
    std::string pressedBannerIdentifier_;
    bool buttonCommandHandled_ = false;
    bool dispatchingMouseButtonUp_ = false;
    bool pendingPointerRelease_ = false;
    std::bitset<SDL_SCANCODE_COUNT> heldKeys_{};
    bool pendingSurfaceJump_ = false;
    std::uint64_t lastSurfaceSpaceNanoseconds_ = 0U;
    std::uint64_t displayedRun_ = 0U;
    std::optional<std::uint64_t> displayedTarget_;
    std::optional<std::pair<std::uint64_t, engine::planetStorage::OperationPhase>> displayedStorageState_;
    std::optional<std::uint64_t> dismissedStorageOperationNumber_;
    std::optional<std::uint64_t> saveFailureInNotice_;
    bool storageNoticeDismissible_ = false;
    bool storageNoticePending_ = false;
    std::optional<std::uint64_t> storageNoticeDeadlineNanoseconds_;
    SaveBeforeQuit saveBeforeQuit_;
    std::string feedback_;
    std::optional<std::uint64_t> feedbackDeadlineNanoseconds_;
    std::string calculationError_;
    bool calculationErrorDismissed_ = false;
    std::optional<std::uint64_t> calculationErrorDeadlineNanoseconds_;

    SDL_Window* window_ = nullptr;
    PlanetControl* planet_ = nullptr;
    InterfaceSystemBackend systemBackend_;
    InterfaceFileBackend fileBackend_;
    InterfaceRenderBackend renderBackend_;
    Rml::Context* context_ = nullptr;
    Rml::ElementDocument* document_ = nullptr;
    bool interfaceLibraryInitialized_ = false;
    bool inspectorVisible_ = false;
    bool running_ = true;
    std::uint32_t viewportWidthPixels_ = 0U;
    std::uint32_t viewportHeightPixels_ = 0U;
    float displayDensityScale_ = 1.0f;
};

} // namespace ui
} // namespace derivean::application
