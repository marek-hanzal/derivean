// Cohesive RmlUi HUD, pause/world/clock menu, F3 perf overlay, and 3D globe inspector/telemetry controller (376 lines).
#include "ui/service/GameUi.hpp"
#include "calendar/type/Clock.hpp"
#include "map/service/GlobeRenderer.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "voxel/constant/Materials.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::app {
namespace {

constexpr const char* kLensNames[7] = {
    "Natural", "Sub-Sea / Elev", "Slope / Mtns", "Holes / Ridges",
    "Climate Belts", "Crust / Plates", "Weather / Radar"
};
constexpr const char* kLensHints[7] = {
    "Biomes, snowline &amp; ocean bathymetry",
    "Hypsometry: orange = dry sub-0 · magenta = shelf · green/gold = land",
    "Steep mountain walls vs flat plains (18° hill / 35°+ cliff)",
    "Regional TPI: cyan/violet = canyon · orange = dry sub-0 · gold = ridge",
    "Climate belts + 0°C isotherm + ±23.5°/±66.5° circles",
    "Felsic crust thickness (0-64 km) + red/gold/cyan plate seams",
    "Live Doppler radar, lightning, dust storms, isobars &amp; LIC wind streams"
};

struct DecodedWx {
    float cloud{}, precipMmH{}, presHpa{1013.0f}, rh{}, windMs{}, tempC{15.0f};
};

DecodedWx sampleGlobalWeather(const derivean::GlobalWeatherMap& wx, derivean::sim::Vec3 dir) {
    DecodedWx out{};
    if (wx.width <= 0 || wx.height <= 0 || wx.data.size() < size_t(wx.width) * size_t(wx.height) * 4u) return out;
    constexpr double kPi = 3.14159265358979323846;
    const double lon = std::atan2(dir.y, dir.x);
    const double lat = std::asin(std::clamp(dir.z, -1.0, 1.0));
    double u = (lon + kPi) / (2.0 * kPi);
    u -= std::floor(u);
    const double v = std::clamp((kPi * 0.5 - lat) / kPi, 0.008, 0.992);
    const int x = std::clamp(int(std::floor(u * wx.width)), 0, wx.width - 1);
    const int yTop = std::clamp(int(std::floor(v * 0.5 * wx.height)), 0, wx.height - 1);
    const int yBot = std::clamp(int(std::floor((0.5 + v * 0.5) * wx.height)), 0, wx.height - 1);
    const size_t oTop = (size_t(yTop) * size_t(wx.width) + size_t(x)) * 4u;
    const size_t oBot = (size_t(yBot) * size_t(wx.width) + size_t(x)) * 4u;
    out.cloud = float(wx.data[oTop + 0]) / 255.0f;
    const float pSq = float(wx.data[oTop + 1]) / 255.0f;
    out.precipMmH = pSq * pSq * 24.0f;
    out.presHpa = 930.0f + (float(wx.data[oTop + 2]) / 255.0f) * 120.0f;
    out.rh = float(wx.data[oTop + 3]) / 255.0f;
    const float wE = (float(wx.data[oBot + 0]) / 255.0f - 0.5f) * 130.0f;
    const float wN = (float(wx.data[oBot + 1]) / 255.0f - 0.5f) * 130.0f;
    out.windMs = std::hypot(wE, wN);
    out.tempC = (float(wx.data[oBot + 2]) / 255.0f) * 90.0f - 45.0f;
    return out;
}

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

    lastW_ = pxW; lastH_ = pxH; lastScale_ = pixelScale;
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

    for (int l = 0; l < 7; ++l) {
        char id[24];
        std::snprintf(id, sizeof(id), "btn-lens-%d", l);
        bindClick(id, [this, l] { if (callbacks_.onSetGlobeLens) callbacks_.onSetGlobeLens(l); });
    }
    bindClick("btn-globe-plates", [this] { if (callbacks_.onToggleGlobePlates) callbacks_.onToggleGlobePlates(); });
    bindClick("btn-globe-scale", [this] { if (callbacks_.onToggleGlobeScale) callbacks_.onToggleGlobeScale(); });
    bindClick("btn-globe-grid", [this] { if (callbacks_.onToggleGlobeGrid) callbacks_.onToggleGlobeGrid(); });
    bindClick("btn-globe-unlit", [this] { if (callbacks_.onToggleGlobeUnlit) callbacks_.onToggleGlobeUnlit(); });
    bindClick("btn-globe-centre", [this] { if (callbacks_.onGlobeCentre) callbacks_.onGlobeCentre(); });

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

void GameUi::update(const derivean::Frame* frame, const derivean::sim::SphereWorld* sphereWorld,
                    const InputState& input,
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
    if (ready && frame->globalWeather) {
        cachedWeather_ = *frame->globalWeather;
    } else if (!ready) {
        cachedWeather_.reset();
    }
    setVisible("loading-overlay", !ready);
    setVisible("topbar", ready);
    setVisible("crosshair", ready && !input.menuOpen && !input.globeOpen);
    setVisible("hint-bar", ready && !input.menuOpen);
    setVisible("menu-overlay", ready && input.menuOpen);
    setVisible("perf-panel", ready && input.showPerf);
    setVisible("globe-panel", ready && input.globeOpen && !input.menuOpen);
    setVisible("globe-scale", ready && input.globeOpen && !input.menuOpen && input.globeView.showScale);
    if (ready) {
        setText("hint-bar", input.globeOpen
            ? "CLICK Teleport · DRAG Rotate · WHEEL Zoom · 1-7 Lenses · T Plates · R Scale · G Grid · F Unlit · C Centre · M/Esc Back"
            : "WASD Move · F Fly · Ctrl Turbo · Shift Down/Sprint · M Globe · L Light · Z Zoom · F3 Perf · Esc Menu");
    }

    const double now = sys_.GetElapsedTime();
    if (ready && (now - lastHudRefresh_ >= 0.08 || input.menuOpen || input.globeOpen)) {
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

        if (input.globeOpen) {
            const int lens = std::clamp(input.globeView.lens, 0, 6);
            setText("globe-lens-name", kLensNames[lens]);
            setText("globe-lens-hint", kLensHints[lens]);
            for (int l = 0; l < 7; ++l) {
                char lid[24];
                std::snprintf(lid, sizeof(lid), "btn-lens-%d", l);
                if (auto* el = doc_->GetElementById(lid)) el->SetClass("active", l == lens);
            }
            if (auto* el = doc_->GetElementById("btn-globe-plates")) el->SetClass("active", input.globeView.showPlates);
            if (auto* el = doc_->GetElementById("btn-globe-scale")) el->SetClass("active", input.globeView.showScale);
            if (auto* el = doc_->GetElementById("btn-globe-grid")) el->SetClass("active", input.globeView.showGrid);
            if (auto* el = doc_->GetElementById("btn-globe-unlit")) el->SetClass("active", input.globeView.unlit);

            // Central 3-segment geodesic scale bar (1:1 with Electron WorldMap.ts ScaleStepsKm projection).
            if (input.globeView.showScale) {
                static constexpr double kScaleStepsKm[] = {
                    0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 25.0, 50.0, 100.0, 200.0, 250.0, 500.0, 1000.0, 1500.0, 2000.0
                };
                const double radiusKm = std::max(frame->sphere.radius * 0.001, 100.0);
                const double dist = std::clamp(double(input.globeView.distance), 1.18, 5.5);
                const double dpW = double(std::max(pxW, 1u)) / std::max(double(pixelScale), 0.5);
                const double dpH = double(std::max(pxH, 1u)) / std::max(double(pixelScale), 0.5);
                const double maxBarDp = std::min(340.0, dpW * 0.34);
                const double minBarDp = std::min(140.0, maxBarDp * 0.5);
                double chosenKm = kScaleStepsKm[0];
                double barDp = 0.0;
                for (double stepKm : kScaleStepsKm) {
                    const double halfAng = (1.5 * stepKm) / radiusKm;
                    if (halfAng > 0.52) break;
                    const double zView = dist - std::cos(halfAng);
                    if (zView <= 0.05) break;
                    const double widthDp = (std::sin(halfAng) / (zView * double(derivean::render::GlobeRenderer::kTanHalfFov))) * dpH;
                    if (barDp > 0.0 && widthDp > maxBarDp) break;
                    chosenKm = stepKm;
                    barDp = widthDp;
                    if (widthDp >= minBarDp) break;
                }
                if (barDp <= 4.0) {
                    setVisible("globe-scale", false);
                } else {
                    auto fmtTick = [](double km, bool withUnit) {
                        char tbuf[32];
                        if (km < 1.0) {
                            std::snprintf(tbuf, sizeof(tbuf), "%.0f m", std::round(km * 1000.0));
                        } else if (withUnit) {
                            std::snprintf(tbuf, sizeof(tbuf), "%.0f km", km);
                        } else {
                            std::snprintf(tbuf, sizeof(tbuf), "%.0f", km);
                        }
                        return std::string(tbuf);
                    };
                    char wbuf[32], twbuf[32];
                    std::snprintf(wbuf, sizeof(wbuf), "%.1fdp", barDp);
                    std::snprintf(twbuf, sizeof(twbuf), "%.1fdp", barDp + 24.0);
                    if (auto* barEl = doc_->GetElementById("globe-scale-bar")) barEl->SetProperty("width", wbuf);
                    if (auto* ticksEl = doc_->GetElementById("globe-scale-ticks")) ticksEl->SetProperty("width", twbuf);
                    setText("globe-tick-0", "0");
                    setText("globe-tick-1", fmtTick(chosenKm, false));
                    setText("globe-tick-2", fmtTick(chosenKm * 2.0, false));
                    setText("globe-tick-3", fmtTick(chosenKm * 3.0, true));
                }
            }

            const float aspect = float(std::max(pxW, 1u)) / float(std::max(pxH, 1u));
            std::optional<derivean::sim::Vec3> hit;
            if (input.globeMouseX >= 0.0f && input.globeMouseX <= 1.0f && input.globeMouseY >= 0.0f && input.globeMouseY <= 1.0f) {
                hit = derivean::render::GlobeRenderer::raycast(input.globeMouseX, input.globeMouseY, aspect, input.globeView);
            }
            const bool hovered = hit.has_value();
            const derivean::sim::Vec3 dir = hovered
                ? *hit
                : derivean::sim::Vec3{frame->sphere.up[0], frame->sphere.up[1], frame->sphere.up[2]};
            setText("globe-subject", hovered ? "CURSOR" : "PLAYER");

            const double gLat = std::asin(std::clamp(dir.z, -1.0, 1.0)) * kRadToDeg;
            const double gLon = std::atan2(dir.y, dir.x) * kRadToDeg;
            double gElevAsl = alt;
            const char* surfName = "Terrain";
            if (sphereWorld) {
                const auto col = derivean::sim::sampleSphereTerrain(sphereWorld->planet, dir, nullptr, 25000.0);
                gElevAsl = col.ground - sphereWorld->planet.seaLevel;
                surfName = (col.oceanConnected && col.ground < sphereWorld->planet.seaLevel)
                    ? "Ocean"
                    : derivean::materialInfo(col.surface).name.data();
            }
            DecodedWx dw{};
            const derivean::GlobalWeatherMap* wxPtr = frame->globalWeather
                ? &(*frame->globalWeather)
                : (cachedWeather_ ? &(*cachedWeather_) : nullptr);
            if (wxPtr) {
                dw = sampleGlobalWeather(*wxPtr, dir);
            }
            const size_t nStorms = wxPtr ? wxPtr->storms.size() : 0u;
            char gbuf[512];
            std::snprintf(gbuf, sizeof(gbuf),
                          "Pos: %.2f°%c %.2f°%c<br/>"
                          "Elev: %+.0f m ASL (%s)<br/>"
                          "Temp: %.1f°C · RH: %.0f%%<br/>"
                          "Wind: %.1f m/s · %.0f hPa<br/>"
                          "Cloud: %.0f%% · Rain: %.1f mm/h<br/>"
                          "Active storms: %zu",
                          std::abs(gLat), gLat >= 0.0 ? 'N' : 'S',
                          std::abs(gLon), gLon >= 0.0 ? 'E' : 'W',
                          gElevAsl, surfName,
                          dw.tempC, dw.rh * 100.0f,
                          dw.windMs, dw.presHpa,
                          dw.cloud * 100.0f, dw.precipMmH,
                          nStorms);
            setText("globe-readout", gbuf);
        }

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
