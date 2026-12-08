#pragma once

#include "camera/type/OrbitalDiagnosticOverlayMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "ui/service/InterfaceFileBackend.hpp"
#include "ui/service/InterfaceRenderBackend.hpp"
#include "ui/service/InterfaceSystemBackend.hpp"
#include "world/type/FrameDiagnosticReport.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/EventListener.h>
#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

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
    void processMouseMotion(float logicalPositionX, float logicalPositionY);
    bool processMouseButtonDown(float logicalPositionX, float logicalPositionY, int buttonIndex);
    bool processMouseButtonUp(float logicalPositionX, float logicalPositionY, int buttonIndex);
    double consumePendingTimeJumpSeconds() noexcept;
    std::optional<double> consumePendingWarpRateSecondsPerRealSecond() noexcept;
    std::optional<engine::camera::OrbitalDiagnosticOverlayMode> consumePendingOrbitalDiagnosticOverlayMode() noexcept;

    void updateTelemetry(const engine::world::FrameDiagnosticReport& report);
    void renderOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture);
    void finishFrameSubmission(bool wasSubmitted) noexcept;

private:
    class TimeJumpButtonListener final : public Rml::EventListener {
    public:
        TimeJumpButtonListener(double& pendingTargetSeconds, double jumpDurationSeconds) noexcept
            : pendingTargetSeconds_(pendingTargetSeconds), jumpDurationSeconds_(jumpDurationSeconds) {}
        void ProcessEvent(Rml::Event& event) override;

    private:
        double& pendingTargetSeconds_;
        double jumpDurationSeconds_ = 0.0;
    };

    class WarpRateButtonListener final : public Rml::EventListener {
    public:
        WarpRateButtonListener(std::optional<double>& pendingRate, double warpRateSecondsPerRealSecond) noexcept
            : pendingRate_(pendingRate), warpRateSecondsPerRealSecond_(warpRateSecondsPerRealSecond) {}
        void ProcessEvent(Rml::Event& event) override;

    private:
        std::optional<double>& pendingRate_;
        double warpRateSecondsPerRealSecond_ = 0.0;
    };

    class OverlayModeButtonListener final : public Rml::EventListener {
    public:
        OverlayModeButtonListener(
            std::optional<engine::camera::OrbitalDiagnosticOverlayMode>& pendingOverlayMode,
            engine::camera::OrbitalDiagnosticOverlayMode targetOverlayMode
        ) noexcept
            : pendingOverlayMode_(pendingOverlayMode), targetOverlayMode_(targetOverlayMode) {}
        void ProcessEvent(Rml::Event& event) override;

    private:
        std::optional<engine::camera::OrbitalDiagnosticOverlayMode>& pendingOverlayMode_;
        engine::camera::OrbitalDiagnosticOverlayMode targetOverlayMode_ =
            engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    };

    void attachTimeJumpButton(const char* elementIdentifier, double jumpDurationSeconds);
    void attachWarpRateButton(const char* elementIdentifier, double warpRateSecondsPerRealSecond);
    void attachOverlayModeButton(
        const char* elementIdentifier,
        engine::camera::OrbitalDiagnosticOverlayMode targetOverlayMode
    );
    bool isHoveringInteractiveElement() const noexcept;

    InterfaceSystemBackend systemBackend_;
    InterfaceFileBackend fileBackend_;
    InterfaceRenderBackend renderBackend_;
    Rml::Context* context_ = nullptr;
    Rml::ElementDocument* document_ = nullptr;
    std::vector<std::unique_ptr<TimeJumpButtonListener>> timeJumpListeners_;
    std::vector<std::unique_ptr<WarpRateButtonListener>> warpRateListeners_;
    std::vector<std::unique_ptr<OverlayModeButtonListener>> overlayModeListeners_;
    bool interfaceLibraryInitialized_ = false;
    std::uint32_t viewportWidthPixels_ = 1280;
    std::uint32_t viewportHeightPixels_ = 720;
    float displayDensityScale_ = 1.0f;
    double pendingTimeJumpSeconds_ = 0.0;
    std::optional<double> pendingWarpRateSecondsPerRealSecond_;
    std::optional<engine::camera::OrbitalDiagnosticOverlayMode> pendingOrbitalDiagnosticOverlayMode_;
};

} // namespace derivean::application::ui
