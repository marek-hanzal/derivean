#include "ui/service/GameUi.hpp"
#include "calendar/type/Clock.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::app {
namespace {

const char* flashlightLabel(derivean::render::FlashlightMode m) {
    switch (m) {
        case derivean::render::FlashlightMode::Off:         return "LIGHT OFF";
        case derivean::render::FlashlightMode::Pocket:      return "LED";
        case derivean::render::FlashlightMode::Searchlight: return "SEARCHLIGHT";
        case derivean::render::FlashlightMode::Flood:       return "FLOOD";
    }
    return "LIGHT OFF";
}

const char* skyConditionLabel(const derivean::LocalWeather& w) {
    if (w.snow > 0.2) return "Snowing";
    if (w.rain > 0.3) return "Raining";
    if (w.cloudCover > 0.78) return "Overcast";
    if (w.cloudCover > 0.38) return "Partly Cloudy";
    return "Clear";
}

} // namespace

bool GameUi::init(SDL_GPUDevice* device, SDL_GPUTextureFormat swapchainFormat, uint32_t pxW, uint32_t pxH,
                  float pixelScale, UiCallbacks callbacks) {
    callbacks_ = std::move(callbacks);
    if (!renderer_.init(device, swapchainFormat)) return false;

    Rml::SetSystemInterface(&sys_);
    Rml::SetFileInterface(&files_);
    Rml::SetRenderInterface(&renderer_);
    if (!Rml::Initialise()) {
        std::fprintf(stderr, "[ui] Rml::Initialise failed\n");
        renderer_.destroy();
        return false;
    }
    rmlInitialised_ = true;

    // Load both embedded TrueType fonts directly through RmlEmbeddedFiles (zero disk reads!).
    Rml::LoadFontFace("fonts/Inter.ttf", "Inter", Rml::Style::FontStyle::Normal, Rml::Style::FontWeight::Normal, false);
    Rml::LoadFontFace("fonts/JetBrainsMono-Medium.ttf", "JetBrainsMono", Rml::Style::FontStyle::Normal, Rml::Style::FontWeight::Normal, true);

    lastW_ = pxW;
    lastH_ = pxH;
    lastScale_ = pixelScale;
    ctx_ = Rml::CreateContext("hud", Rml::Vector2i(int(pxW), int(pxH)));
    if (!ctx_) {
        destroy();
        return false;
    }
    ctx_->SetDensityIndependentPixelRatio(pixelScale);

    doc_ = ctx_->LoadDocument("ui/hud.rml");
    if (!doc_) {
        std::fprintf(stderr, "[ui] Failed to load embedded ui/hud.rml\n");
        destroy();
        return false;
    }

    bindClick("btn-resume", [this] { if (callbacks_.onResume) callbacks_.onResume(); });
    bindClick("btn-new-world", [this] { if (callbacks_.onNewWorld) callbacks_.onNewWorld(); });
    bindClick("btn-jump-1h", [this] { if (callbacks_.onTimeJump) callbacks_.onTimeJump(3600.0); });
    bindClick("btn-jump-6h", [this] { if (callbacks_.onTimeJump) callbacks_.onTimeJump(21600.0); });
    bindClick("btn-jump-day", [this] { if (callbacks_.onTimeJump) callbacks_.onTimeJump(86400.0); });
    bindClick("btn-jump-month", [this] { if (callbacks_.onTimeJump) callbacks_.onTimeJump(30.0 * 86400.0); });
    bindClick("btn-rate-0", [this] { if (callbacks_.onSetTimeRate) callbacks_.onSetTimeRate(0.0); });
    bindClick("btn-rate-1", [this] { if (callbacks_.onSetTimeRate) callbacks_.onSetTimeRate(1.0); });
    bindClick("btn-rate-60", [this] { if (callbacks_.onSetTimeRate) callbacks_.onSetTimeRate(60.0); });
    bindClick("btn-rate-600", [this] { if (callbacks_.onSetTimeRate) callbacks_.onSetTimeRate(600.0); });
    bindClick("btn-rate-3600", [this] { if (callbacks_.onSetTimeRate) callbacks_.onSetTimeRate(3600.0); });
    bindClick("btn-toggle-audio", [this] { if (callbacks_.onToggleMute) callbacks_.onToggleMute(); });
    bindClick("btn-toggle-plain", [this] { if (callbacks_.onTogglePlain) callbacks_.onTogglePlain(); });
    bindClick("btn-toggle-perf", [this] { if (callbacks_.onTogglePerf) callbacks_.onTogglePerf(); });
    bindClick("btn-quit", [this] { if (callbacks_.onQuit) callbacks_.onQuit(); });

    doc_->Show();
    return true;
}

void GameUi::destroy() {
    if (doc_) { doc_->Close(); doc_ = nullptr; }
    if (ctx_) { Rml::RemoveContext("hud"); ctx_ = nullptr; }
    if (rmlInitialised_) {
        Rml::Shutdown();
        rmlInitialised_ = false;
    }
    listeners_.clear();
    textCache_.clear();
    visCache_.clear();
    renderer_.destroy();
}

void GameUi::bindClick(const char* id, std::function<void()> fn) {
    if (!doc_) return;
    if (auto* el = doc_->GetElementById(id)) {
        auto listener = std::make_unique<ClickListener>(std::move(fn));
        el->AddEventListener(Rml::EventId::Click, listener.get());
        listeners_.push_back(std::move(listener));
    }
}

void GameUi::setText(const char* id, const std::string& text) {
    if (!doc_) return;
    auto& cached = textCache_[id];
    if (cached == text) return;
    if (auto* el = doc_->GetElementById(id)) {
        el->SetInnerRML(text);
        cached = text;
    }
}

void GameUi::setVisible(const char* id, bool visible) {
    if (!doc_) return;
    auto it = visCache_.find(id);
    if (it != visCache_.end() && it->second == visible) return;
    if (auto* el = doc_->GetElementById(id)) {
        el->SetClass("hidden", !visible);
        if (visible) el->RemoveProperty("display");
        else el->SetProperty("display", "none");
        visCache_[id] = visible;
    }
}

void GameUi::handleEvent(const SDL_Event& ev, float pixelScale) {
    if (!ctx_) return;
    if (ev.type == SDL_EVENT_MOUSE_MOTION) {
        ctx_->ProcessMouseMove(int(ev.motion.x * pixelScale), int(ev.motion.y * pixelScale), 0);
    } else if (ev.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
        const int btn = (ev.button.button == SDL_BUTTON_LEFT) ? 0 : (ev.button.button == SDL_BUTTON_RIGHT ? 1 : 2);
        ctx_->ProcessMouseButtonDown(btn, 0);
    } else if (ev.type == SDL_EVENT_MOUSE_BUTTON_UP) {
        const int btn = (ev.button.button == SDL_BUTTON_LEFT) ? 0 : (ev.button.button == SDL_BUTTON_RIGHT ? 1 : 2);
        ctx_->ProcessMouseButtonUp(btn, 0);
    } else if (ev.type == SDL_EVENT_MOUSE_WHEEL) {
        ctx_->ProcessMouseWheel(-ev.wheel.y, 0);
    }
}

void GameUi::update(const derivean::Frame* frame, const InputState& input,
                    const derivean::render::RenderDiagnostics& diag,
                    const derivean::audio::AudioStats& audio,
                    uint64_t worldSeed, float fps, float frameMs,
                    uint32_t pxW, uint32_t pxH, float pixelScale) {
    if (!ctx_ || !doc_) return;
    if (pxW != lastW_ || pxH != lastH_ || std::abs(pixelScale - lastScale_) > 0.01f) {
        lastW_ = pxW;
        lastH_ = pxH;
        lastScale_ = pixelScale;
        ctx_->SetDimensions(Rml::Vector2i(int(pxW), int(pxH)));
        ctx_->SetDensityIndependentPixelRatio(pixelScale);
    }

    const bool ready = frame != nullptr;
    setVisible("loading-overlay", !ready);
    setVisible("topbar", ready);
    setVisible("crosshair", ready && !input.menuOpen && !input.globeOpen);
    setVisible("hint-bar", ready && !input.menuOpen);
    setVisible("menu-overlay", ready && input.menuOpen);
    setVisible("perf-panel", ready && input.showPerf);
    if (ready) {
        setText("hint-bar", input.globeOpen
            ? "3D Orbital Globe · Drag to Orbit · Scroll to Zoom · Click Anywhere on Planet to Teleport · M / Esc Return"
            : "WASD Move · Space Jump/Up · F Fly · M Globe · L Light · C Zoom · [ / ] Time · F3 Perf · Esc Menu");
    }

    const double now = sys_.GetElapsedTime();
    if (ready && (now - lastHudRefresh_ >= 0.08 || input.menuOpen)) {
        lastHudRefresh_ = now;
        constexpr double kRadToDeg = 180.0 / 3.14159265358979323846;
        const double lat = frame->sphere.latitude * kRadToDeg;
        const double lon = frame->sphere.longitude * kRadToDeg;
        const double alt = frame->sphere.altitude - frame->sphere.seaLevel;

        char buf[256];
        setText("hud-mode", frame->flying ? "FLY" : "WALK");
        std::snprintf(buf, sizeof(buf), "%.2f°%c %.2f°%c",
                      std::abs(lat), lat >= 0.0 ? 'N' : 'S',
                      std::abs(lon), lon >= 0.0 ? 'E' : 'W');
        setText("hud-coords", buf);

        std::snprintf(buf, sizeof(buf), "%.0f m", alt);
        setText("hud-alt", buf);

        const FormattedClock clk = formatWorldClock(*frame);
        setText("hud-clock", clk.display);
        setText("hud-rate", formatTimeRate(input.timeRate));

        const double wind = std::hypot(frame->weather.windX, frame->weather.windZ);
        std::snprintf(buf, sizeof(buf), "%.1f°C · %s · %.1f m/s",
                      frame->weather.temperature, skyConditionLabel(frame->weather), wind);
        setText("hud-weather", buf);

        setText("hud-light", flashlightLabel(input.flashlight));
        std::snprintf(buf, sizeof(buf), "%u", unsigned(frame->buildStock));
        setText("hud-stock", buf);

        std::snprintf(buf, sizeof(buf), "Seed %llu · Native Single-Binary (%s)",
                      static_cast<unsigned long long>(worldSeed), diag.gpuDriver);
        setText("menu-world-info", buf);

        setText("btn-toggle-audio", audio.muted ? "Audio: Muted" : "Audio: On");

        if (input.showPerf) {
            const double sunDeg = std::asin(std::clamp(frame->sun[1], -1.0, 1.0)) * kRadToDeg;
            const double moonDeg = std::asin(std::clamp(frame->moon[1], -1.0, 1.0)) * kRadToDeg;
            char pbuf[640];
            std::snprintf(pbuf, sizeof(pbuf),
                          "FPS: %.0f (%.2f ms)<br/>"
                          "Engine tick: %.2f ms<br/>"
                          "GPU driver: %s<br/>"
                          "Terrain faces: %llu | Water: %llu<br/>"
                          "Draws: %u | Exp: %.2f | SkyL: %.3f<br/>"
                          "Sun: %+.1f° | Moon: %+.1f° (%.0f%%)<br/>"
                          "Audio: %s (%zu clips, %u voices, %u thunder)<br/>"
                          "Pending chunks: %zu | cubes: %zu",
                          fps, frameMs, frame->nativeMs, diag.gpuDriver,
                          static_cast<unsigned long long>(diag.terrainFaces),
                          static_cast<unsigned long long>(diag.waterFaces),
                          diag.drawCalls, diag.exposure, diag.skyLuminance,
                          sunDeg, moonDeg, frame->celestial.moonIllumination * 100.0,
                          audio.muted ? "MUTED" : (audio.deviceOpen ? "LIVE" : "SILENT"),
                          audio.loadedClips, audio.activeOneShots, audio.pendingThunders,
                          frame->pendingChunks, frame->pendingCubes);
            setText("perf-body", pbuf);
        }
    }

    ctx_->Update();
}

void GameUi::render(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* swapchain, uint32_t pxW, uint32_t pxH) {
    if (!ctx_) return;
    SDL_GPUColorTargetInfo target{};
    target.texture = swapchain;
    target.load_op = SDL_GPU_LOADOP_LOAD;
    target.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
    renderer_.beginFrame(cmd, pass, pxW, pxH);
    ctx_->Render();
    renderer_.endFrame();
    SDL_EndGPURenderPass(pass);
}

} // namespace derivean::app
