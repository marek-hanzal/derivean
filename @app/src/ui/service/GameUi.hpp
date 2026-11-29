#pragma once

#include "game/type/Frame.hpp"
#include "input/type/InputState.hpp"
#include "scene/type/AcousticState.hpp"
#include "service/WorldRenderer.hpp"
#include "ui/service/RmlGpuBackend.hpp"

#include <RmlUi/Core.h>
#include <SDL3/SDL.h>

#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace derivean::app {

struct UiCallbacks {
    std::function<void()> onResume;
    std::function<void()> onNewWorld;
    std::function<void(double)> onTimeJump;
    std::function<void(double)> onSetTimeRate;
    std::function<void()> onToggleMute;
    std::function<void()> onTogglePlain;
    std::function<void()> onTogglePerf;
    std::function<void()> onQuit;
    std::function<void(int)> onSetGlobeLens;
    std::function<void()> onToggleGlobePlates;
    std::function<void()> onToggleGlobeScale;
    std::function<void()> onToggleGlobeGrid;
    std::function<void()> onToggleGlobeUnlit;
    std::function<void()> onGlobeCentre;
};

// Manages the embedded RmlUi HUD, loading overlay, F3 diagnostics, and Pause/World/Clock menu.
class GameUi {
public:
    bool init(SDL_GPUDevice* device, SDL_GPUTextureFormat swapchainFormat, uint32_t pxW, uint32_t pxH,
              float pixelScale, UiCallbacks callbacks);
    void destroy();

    void handleEvent(const SDL_Event& ev, float pixelScale);
    void update(const derivean::Frame* frame, const derivean::sim::SphereWorld* sphereWorld,
                const InputState& input,
                const derivean::render::RenderDiagnostics& diag,
                const derivean::audio::AudioStats& audio,
                uint64_t worldSeed, float fps, float frameMs,
                uint32_t pxW, uint32_t pxH, float pixelScale);
    void render(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* swapchain, uint32_t pxW, uint32_t pxH);

private:
    class ClickListener final : public Rml::EventListener {
    public:
        explicit ClickListener(std::function<void()> fn) : fn_(std::move(fn)) {}
        void ProcessEvent(Rml::Event&) override { if (fn_) fn_(); }
    private:
        std::function<void()> fn_;
    };

    void bindClick(const char* id, std::function<void()> fn);
    void setText(const char* id, const std::string& text);
    void setVisible(const char* id, bool visible);

    RmlSdlSystem sys_;
    RmlEmbeddedFiles files_;
    RmlGpuRenderer renderer_;
    Rml::Context* ctx_{};
    Rml::ElementDocument* doc_{};
    bool rmlInitialised_{false};
    std::vector<std::unique_ptr<ClickListener>> listeners_;
    std::unordered_map<std::string, std::string> textCache_;
    std::unordered_map<std::string, bool> visCache_;
    std::optional<derivean::GlobalWeatherMap> cachedWeather_;
    UiCallbacks callbacks_{};

    uint32_t lastW_{};
    uint32_t lastH_{};
    float lastScale_{1.0f};
    double lastHudRefresh_{};
};

} // namespace derivean::app
