#pragma once

#include "input/flight/schema/FlightInput.hpp"
#include "input/flight/service/FlightMouse.hpp"
#include "planet-storage/schema/Operation.hpp"
#include "ui/planet/fn/PlanetViewport.hpp"
#include "ui/schema/SaveBeforeQuit.hpp"
#include "ui/service/InterfaceFileBackend.hpp"
#include "ui/service/InterfaceRenderBackend.hpp"
#include "ui/service/InterfaceSystemBackend.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/EventListener.h>
#include <SDL3/SDL.h>
#include <optional>
#include <utility>

namespace derivean::engine::camera {
struct FlightMotion;
}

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

    void bindPlanet(PlanetControl& planet) noexcept {
        planet_ = &planet;
    }

    // Drawable pixels from the top left. Use this same rectangle for projection, rendering and picking.
    [[nodiscard]] SDL_Rect planetViewport() const noexcept;
    void updatePlanet(const PlanetFrame& frame);
    [[nodiscard]] bool renderOverlay(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* target);
    void finishFrameSubmission(bool wasSubmitted) noexcept;
    [[nodiscard]] bool windowFramePresented(const PlanetFrame& frame);
    void pollQuitAfterSave();
    [[nodiscard]] bool expireFlightFeedback(std::uint64_t nowMilliseconds = SDL_GetTicks());
    [[nodiscard]] bool quitFailureNeedsPresentation() const;
    void handleEvent(const SDL_Event& event);
    void resetFlightInput() noexcept;
    void synchronizeFlightInput();
    void resumeFlight(std::uint64_t submittedNanoseconds) noexcept;
    [[nodiscard]] bool advanceFlight(std::uint64_t nowNanoseconds);
    void ProcessEvent(Rml::Event& event) override;

    [[nodiscard]] bool running() const noexcept {
        return running_;
    }

    [[nodiscard]] bool inspectorVisible() const noexcept {
        return inspectorVisible_ && !helpVisible_ && !(setupVisible_ && displayedRun_);
    }

    [[nodiscard]] bool setupVisible() const noexcept {
        return setupVisible_;
    }

    [[nodiscard]] bool helpVisible(std::optional<std::uint64_t> runIdentity = {}) const noexcept {
        return helpVisible_ && (!runIdentity || *runIdentity == displayedRun_);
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
    void activate(const std::string& action);
    void showSetup(bool visible);
    void showHelp(bool visible);
    void updateLayout();
    void updateFeedback();
    void requestQuit();
    void requestStorage(engine::planetStorage::OperationKind kind);
    void showStorageFailure(const engine::planetStorage::Operation& operation, bool previousPlanet);
    void updateStorage(const PlanetFrame& frame, bool runChanged);
    void updateStorageButtons(bool pending);
    void handleKeyboard(const SDL_KeyboardEvent& event);
    [[nodiscard]] bool acceptsFlightInput() const;
    [[nodiscard]] bool handleFlightEvent(const SDL_Event& event);
    void applyFlightMotion(engine::camera::FlightMotion motion);
    void handlePointer(const SDL_Event& event);
    void rotate(double horizontalRadians, double verticalRadians);
    void panLocalTerrain(double horizontalPixels, double verticalPixels);
    void zoom(double factor);
    void selectPlace(float horizontal, float vertical);

    input::FlightInput flightInput_;
    input::FlightMouse flightMouse_;
    SDL_WindowID flightWindow_ = 0;
    std::uint64_t captureNanoseconds_ = 0;
    bool flightFocused_ = false;
    bool captureFailed_ = false;
    bool shiftHeld_ = false;
    bool interactive_ = false;
    bool setupVisible_ = false;
    bool customSetup_ = false;
    bool flightVisible_ = false;
    bool helpVisible_ = false;
    bool globeAvailable_ = false;
    bool localTerrainVisible_ = false;
    bool dragging_ = false;
    bool panning_ = false;
    std::optional<SDL_FPoint> dragOrigin_;
    SDL_FPoint lastPosition_{};
    std::uint64_t displayedRun_ = 0;
    std::optional<std::uint64_t> displayedTarget_;
    std::optional<std::pair<std::uint64_t, engine::planetStorage::OperationPhase>> displayedStorageState_;
    std::optional<std::uint64_t> saveFailureInNotice_;
    SaveBeforeQuit saveBeforeQuit_;
    std::string inactiveDepth_;
    bool mapDepthActive_ = false;
    std::optional<std::uint64_t> depthVisit_;
    std::string feedback_;
    std::string lastFlightFeedback_;
    std::uint64_t flightFeedbackDeadline_ = 0;
    std::string calculationError_;

    PlanetControl* planet_ = nullptr;
    InterfaceSystemBackend systemBackend_;
    InterfaceFileBackend fileBackend_;
    InterfaceRenderBackend renderBackend_;
    Rml::Context* context_ = nullptr;
    Rml::ElementDocument* document_ = nullptr;
    bool interfaceLibraryInitialized_ = false;
    bool inspectorVisible_ = false;
    bool running_ = true;
    std::uint32_t viewportWidthPixels_ = 0;
    std::uint32_t viewportHeightPixels_ = 0;
    float displayDensityScale_ = 1.0f;
};

} // namespace ui
} // namespace derivean::application
