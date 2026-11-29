// Cohesive RmlUi HUD, pause/world/clock/epoch menu, F3 perf overlay, Field Inspector (I), and 3D globe weather/geology controller (~740 lines).
#include "ui/service/GameUi.hpp"
#include "calendar/type/Clock.hpp"
#include "game/fn/MaterialExplain.hpp"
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
    "Live Doppler rain/snow radar, lightning, storms, isobars &amp; LIC wind"
};

struct LensLegend {
    const char* colors[6];
    const char* ticks[3];
};
constexpr LensLegend kLensLegends[7] = {
    {{"#0b2244", "#1b5978", "#2d6e43", "#8c7a4b", "#998f84", "#eef5ff"}, {"Abyss", "Coast", "Peaks"}},
    {{"#0d1e42", "#226596", "#c24ba8", "#348a46", "#d9a938", "#f0ece6"}, {"-6 km", "0 m", "+6 km"}},
    {{"#18324c", "#2d7558", "#7da842", "#d9a234", "#d94f2b", "#f7f3eb"}, {"Flat", "18° Hill", "35°+ Cliff"}},
    {{"#321c5e", "#2b87a8", "#3f4d57", "#d46a2c", "#d9a838", "#fff0b3"}, {"Canyon", "Basin", "Ridge"}},
    {{"#dbeeff", "#1b8896", "#5ab854", "#e8b84b", "#e05a2b", "#0a6e38"}, {"Polar", "Temperate", "Tropical"}},
    {{"#0d1c38", "#2298a8", "#3f7c58", "#e0962a", "#f23828", "#ff9e80"}, {"0 km", "25 km", "64 km"}},
    {{"#24d6ff", "#3deb6b", "#ffc724", "#ff2eae", "#bfe4ff", "#db802e"}, {"Rain", "T-Storm", "Snow / Dust"}},
};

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
    for (int e = 0; e < int(kEpochPresets.size()); ++e) {
        char eid[24];
        std::snprintf(eid, sizeof(eid), "btn-epoch-%d", e);
        bindClick(eid, [this, e] { stagedAge_ = kEpochPresets[size_t(e)].ageYears; });
    }
    bindClick("btn-seed-prev", [this] { stagedSeed_ = (stagedSeed_ > 1) ? (stagedSeed_ - 1) : 1; });
    bindClick("btn-seed-next", [this] { stagedSeed_ = (stagedSeed_ == UINT64_MAX) ? 1 : (stagedSeed_ + 1); });
    bindClick("btn-seed-42", [this] { stagedSeed_ = 42; });
    bindClick("btn-seed-rand", [this] {
        // Deterministic splitmix step mixed with elapsed clock so repeated clicks produce fresh seeds.
        uint64_t x = stagedSeed_ ^ uint64_t(sys_.GetElapsedTime() * 1e6) ^ 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        stagedSeed_ = ((x ^ (x >> 31)) & 0xFFFFFFULL);
        if (stagedSeed_ == 0) stagedSeed_ = 1;
    });
    bindClick("btn-evolve-world", [this] {
        if (callbacks_.onBuildWorld) callbacks_.onBuildWorld(stagedSeed_, stagedAge_);
    });
    bindClick("btn-season-spring", [this] { if (callbacks_.onJumpToSeasonDay) callbacks_.onJumpToSeasonDay(80.0); });
    bindClick("btn-season-summer", [this] { if (callbacks_.onJumpToSeasonDay) callbacks_.onJumpToSeasonDay(172.0); });
    bindClick("btn-season-autumn", [this] { if (callbacks_.onJumpToSeasonDay) callbacks_.onJumpToSeasonDay(266.0); });
    bindClick("btn-season-winter", [this] { if (callbacks_.onJumpToSeasonDay) callbacks_.onJumpToSeasonDay(355.0); });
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
    bindClick("btn-toggle-inspect", [this] { if (callbacks_.onToggleInspect) callbacks_.onToggleInspect(); });
    bindClick("btn-toggle-plain", [this] { if (callbacks_.onTogglePlain) callbacks_.onTogglePlain(); });
    bindClick("btn-toggle-perf", [this] { if (callbacks_.onTogglePerf) callbacks_.onTogglePerf(); });
    bindClick("btn-quit", [this] { if (callbacks_.onQuit) callbacks_.onQuit(); });

    for (int l = 0; l < 7; ++l) {
        char id[24];
        std::snprintf(id, sizeof(id), "btn-lens-%d", l);
        bindClick(id, [this, l] { if (callbacks_.onSetGlobeLens) callbacks_.onSetGlobeLens(l); });
    }
    bindClick("btn-globe-plates", [this] { if (callbacks_.onToggleGlobePlates) callbacks_.onToggleGlobePlates(); });
    bindClick("btn-globe-pins", [this] { if (callbacks_.onToggleGlobePins) callbacks_.onToggleGlobePins(); });
    bindClick("btn-globe-scale", [this] { if (callbacks_.onToggleGlobeScale) callbacks_.onToggleGlobeScale(); });
    bindClick("btn-globe-grid", [this] { if (callbacks_.onToggleGlobeGrid) callbacks_.onToggleGlobeGrid(); });
    bindClick("btn-globe-unlit", [this] { if (callbacks_.onToggleGlobeUnlit) callbacks_.onToggleGlobeUnlit(); });
    bindClick("btn-globe-centre", [this] { if (callbacks_.onGlobeCentre) callbacks_.onGlobeCentre(); });

    bindClick("btn-wx-all", [this] { wxFilter_ = 0; });
    bindClick("btn-wx-severe", [this] { wxFilter_ = 1; });
    bindClick("btn-wx-precip", [this] { wxFilter_ = 2; });
    bindClick("btn-wx-geo", [this] { wxFilter_ = 3; });
    for (int i = 0; i < 6; ++i) {
        char fid[28], gid[28];
        std::snprintf(fid, sizeof(fid), "globe-wx-focus-%d", i);
        std::snprintf(gid, sizeof(gid), "globe-wx-go-%d", i);
        bindClick(fid, [this, i] {
            if (trackerHasTarget_[i] && callbacks_.onFocusGlobeTarget) callbacks_.onFocusGlobeTarget(trackerTargets_[i]);
        });
        bindClick(gid, [this, i] {
            if (trackerHasTarget_[i] && callbacks_.onTeleportGlobeTarget) callbacks_.onTeleportGlobeTarget(trackerTargets_[i]);
        });
    }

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
    classCache_.clear();
    visCache_.clear();
    pinPosCache_.fill({});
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

void GameUi::setClassAttr(const char* id, const std::string& cls) {
    if (!doc_) return;
    auto& cached = classCache_[id];
    if (cached == cls) return;
    if (auto* el = doc_->GetElementById(id)) {
        el->SetAttribute("class", cls);
        cached = cls;
    }
}

void GameUi::setActiveClass(const char* id, bool active) {
    if (!doc_) return;
    auto it = activeCache_.find(id);
    if (it != activeCache_.end() && it->second == active) return;
    if (auto* el = doc_->GetElementById(id)) {
        el->SetClass("active", active);
        activeCache_[id] = active;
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

void GameUi::update(const derivean::Frame* frame, const derivean::sim::SpherePlanet* spherePlanet,
                    const std::vector<derivean::sim::StormCell>* activeStorms,
                    const derivean::Inspection* inspection,
                    const InputState& input,
                    const derivean::render::RenderDiagnostics& diag,
                    const derivean::audio::AudioStats& audio,
                    uint64_t worldSeed, double worldAge, float fps, float frameMs,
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
    if (input.menuOpen && !wasMenuOpen_) {
        stagedSeed_ = worldSeed;
        stagedAge_ = worldAge;
    }
    wasMenuOpen_ = input.menuOpen;

    if (ready && frame->globalWeather) {
        cachedWeather_ = *frame->globalWeather;
        weatherDigestDirty_ = true;
    } else if (!ready) {
        cachedWeather_.reset();
        weatherDigest_ = {};
        geologyDigest_ = {};
        geologyDigestValid_ = false;
        hasHoverTerrain_ = false;
        globeHoverHint_ = -1;
        weatherDigestDirty_ = true;
        trackerHasTarget_.fill(false);
    }
    if (ready && spherePlanet && input.globeOpen) {
        const double curAgeMa = spherePlanet->time * 1e-6;
        if (!geologyDigestValid_ || geologyDigest_.seed != spherePlanet->seed
            || std::abs(geologyDigest_.ageMa - curAgeMa) > 1.0) {
            geologyDigest_ = analyzeGlobalGeology(*spherePlanet);
            geologyDigestValid_ = true;
        }
    }
    setVisible("loading-overlay", !ready);
    setVisible("topbar", ready);
    setVisible("crosshair", ready && !input.menuOpen && !input.globeOpen);
    setVisible("hint-bar", ready && !input.menuOpen);
    setVisible("menu-overlay", ready && input.menuOpen);
    setVisible("perf-panel", ready && input.showPerf);
    setVisible("inspect-panel", ready && input.showInspect && !input.globeOpen && !input.menuOpen);
    setVisible("globe-panel", ready && input.globeOpen && !input.menuOpen);
    setVisible("globe-pins", ready && input.globeOpen && !input.menuOpen && input.globeView.showWeatherPins);
    setVisible("globe-scale", ready && input.globeOpen && !input.menuOpen && input.globeView.showScale);
    if (!ready) {
        char lbuf[128];
        std::snprintf(lbuf, sizeof(lbuf), "Evolving Seed %llu (%s) &amp; atmosphere...",
                      static_cast<unsigned long long>(worldSeed), formatEpochLabel(worldAge).c_str());
        setText("loading-status", lbuf);
    }
    if (ready) {
        setText("hint-bar", input.globeOpen
            ? "CLICK Teleport · DRAG Rotate · WHEEL Zoom · 1-7 Lenses · T Plates · W Pins · R Scale · G Grid · F Unlit · C Centre"
            : "WASD Move · 2xSpace Fly · Ctrl Turbo · Shift Down/Sprint · M Globe · I Inspect · L Light · Z Zoom · F3 Perf · Esc Menu");
    }

    const bool inspectRising = input.showInspect && !wasInspectOpen_;
    wasInspectOpen_ = input.showInspect;

    const double now = sys_.GetElapsedTime();
    if (ready && (now - lastHudRefresh_ >= 0.08 || input.menuOpen || input.globeOpen || inspectRising)) {
        lastHudRefresh_ = now;
        constexpr double kRadToDeg = 180.0 / 3.14159265358979323846;
        const double lat = frame->sphere.latitude * kRadToDeg;
        const double lon = frame->sphere.longitude * kRadToDeg;
        const bool frameHasOcean = frame->sphere.seaLevel > -50000.0;
        const double alt = frameHasOcean ? (frame->sphere.altitude - frame->sphere.seaLevel) : frame->sphere.altitude;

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

        std::snprintf(buf, sizeof(buf), "Seed %llu · %s · Native (%s)",
                      static_cast<unsigned long long>(worldSeed), formatEpochLabel(worldAge).c_str(), diag.gpuDriver);
        setText("menu-world-info", buf);

        if (input.menuOpen) {
            const int activeEpoch = nearestEpochPreset(stagedAge_);
            const double presetAge = kEpochPresets[size_t(activeEpoch)].ageYears;
            const bool exactPreset = std::abs(stagedAge_ - presetAge) <= presetAge * 0.01;
            const std::string ageDesc = exactPreset
                ? std::string(kEpochPresets[size_t(activeEpoch)].fullLabel)
                : ("Custom (" + formatEpochLabel(stagedAge_) + ")");
            std::snprintf(buf, sizeof(buf), "Selected: Seed %llu · %s",
                          static_cast<unsigned long long>(stagedSeed_),
                          ageDesc.c_str());
            setText("menu-staged-world", buf);
            for (int e = 0; e < int(kEpochPresets.size()); ++e) {
                char eid[24];
                std::snprintf(eid, sizeof(eid), "btn-epoch-%d", e);
                setActiveClass(eid, exactPreset && e == activeEpoch);
            }
        }

        setText("btn-toggle-audio", audio.muted ? "Audio: Muted" : "Audio: On");
        setText("btn-toggle-inspect", input.showInspect ? "Inspector: On (I)" : "Field Inspector (I)");

        if (input.showInspect && !input.globeOpen && !input.menuOpen && spherePlanet) {
            const derivean::sim::TangentAnchor anchor{
                {frame->sphere.up[0], frame->sphere.up[1], frame->sphere.up[2]},
                {frame->sphere.east[0], frame->sphere.east[1], frame->sphere.east[2]},
                {frame->sphere.south[0], frame->sphere.south[1], frame->sphere.south[2]},
                frame->sphere.radius,
            };
            const GeologyReport rep = explainPointGeology(*spherePlanet, anchor, frame->eye, frame->target, frame->groundMaterial);
            setText("insp-class", rep.lithologyClass);
            setText("insp-material", rep.materialName);
            setText("insp-source", rep.aimedAtVoxel ? "AIMED VOXEL" : "UNDERFOOT");
            setText("insp-why", rep.whyHere);
        }

        if (input.globeOpen) {
            const int lens = std::clamp(input.globeView.lens, 0, 6);
            setText("globe-lens-name", kLensNames[lens]);
            setText("globe-lens-hint", kLensHints[lens]);
            for (int l = 0; l < 7; ++l) {
                char lid[24];
                std::snprintf(lid, sizeof(lid), "btn-lens-%d", l);
                setActiveClass(lid, l == lens);
            }
            setActiveClass("btn-globe-plates", input.globeView.showPlates);
            setActiveClass("btn-globe-pins", input.globeView.showWeatherPins);
            setActiveClass("btn-globe-scale", input.globeView.showScale);
            setActiveClass("btn-globe-grid", input.globeView.showGrid);
            setActiveClass("btn-globe-unlit", input.globeView.unlit);

            if (lens != lastLegendLens_) {
                lastLegendLens_ = lens;
                const auto& leg = kLensLegends[lens];
                for (int s = 0; s < 6; ++s) {
                    char sid[24];
                    std::snprintf(sid, sizeof(sid), "globe-leg-%d", s);
                    if (auto* el = doc_->GetElementById(sid)) el->SetProperty("background-color", leg.colors[s]);
                }
                setText("globe-leg-t0", leg.ticks[0]);
                setText("globe-leg-t1", leg.ticks[1]);
                setText("globe-leg-t2", leg.ticks[2]);
            }

            const double radiusKm = std::max(frame->sphere.radius * 0.001, 100.0);
            const double dpW = double(std::max(pxW, 1u)) / std::max(double(pixelScale), 0.5);
            const double dpH = double(std::max(pxH, 1u)) / std::max(double(pixelScale), 0.5);

            // Central 3-segment geodesic scale bar (1:1 with Electron WorldMap.ts ScaleStepsKm projection).
            if (input.globeView.showScale) {
                static constexpr double kScaleStepsKm[] = {
                    0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 25.0, 50.0, 100.0, 200.0, 250.0, 500.0, 1000.0, 1500.0, 2000.0
                };
                const double dist = std::clamp(double(input.globeView.distance), 1.18, 5.5);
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
                    if (std::abs(barDp - lastScaleBarDp_) > 0.25) {
                        lastScaleBarDp_ = barDp;
                        char wbuf[32], twbuf[32];
                        std::snprintf(wbuf, sizeof(wbuf), "%.1fdp", barDp);
                        std::snprintf(twbuf, sizeof(twbuf), "%.1fdp", barDp + 24.0);
                        if (auto* barEl = doc_->GetElementById("globe-scale-bar")) barEl->SetProperty("width", wbuf);
                        if (auto* ticksEl = doc_->GetElementById("globe-scale-ticks")) ticksEl->SetProperty("width", twbuf);
                    }
                    setText("globe-tick-0", "0");
                    setText("globe-tick-1", fmtTick(chosenKm, false));
                    setText("globe-tick-2", fmtTick(chosenKm * 2.0, false));
                    setText("globe-tick-3", fmtTick(chosenKm * 3.0, true));
                }
            }

            const derivean::GlobalWeatherMap* wxPtr = frame->globalWeather
                ? &(*frame->globalWeather)
                : (cachedWeather_ ? &(*cachedWeather_) : nullptr);
            if (wxPtr && (weatherDigestDirty_ || (now - lastDigestSec_) >= 0.5)) {
                weatherDigest_ = analyzeGlobalWeather(*wxPtr, activeStorms, frame->calendar.seconds);
                weatherDigestDirty_ = false;
                lastDigestSec_ = now;
            }

            const derivean::sim::Vec3 playerDir{frame->sphere.up[0], frame->sphere.up[1], frame->sphere.up[2]};
            const float aspect = float(std::max(pxW, 1u)) / float(std::max(pxH, 1u));
            std::optional<derivean::sim::Vec3> hit;
            if (input.globeMouseX >= 0.0f && input.globeMouseX <= 1.0f && input.globeMouseY >= 0.0f && input.globeMouseY <= 1.0f) {
                hit = derivean::render::GlobeRenderer::raycast(input.globeMouseX, input.globeMouseY, aspect, input.globeView);
            }
            const bool hovered = hit.has_value();
            const derivean::sim::Vec3 dir = hovered ? *hit : playerDir;
            setText("globe-subject", hovered ? "CURSOR" : "PLAYER");

            const double gLat = std::asin(std::clamp(dir.z, -1.0, 1.0)) * kRadToDeg;
            const double gLon = std::atan2(dir.y, dir.x) * kRadToDeg;
            double gElevAsl = alt;
            const char* surfName = "Terrain";
            bool globeHasOcean = frameHasOcean;
            if (spherePlanet) {
                globeHasOcean = spherePlanet->surfaceWater > 0.0 && spherePlanet->seaLevel > -50000.0;
                const double dirDiff = std::abs(dir.x - lastHoverDir_.x)
                                     + std::abs(dir.y - lastHoverDir_.y)
                                     + std::abs(dir.z - lastHoverDir_.z);
                if (!hasHoverTerrain_ || lastHoverSeed_ != spherePlanet->seed
                    || std::abs(lastHoverTime_ - spherePlanet->time) > 1.0 || dirDiff > 1e-5) {
                    if (lastHoverSeed_ != spherePlanet->seed) globeHoverHint_ = -1;
                    const auto col = derivean::sim::sampleSphereTerrain(*spherePlanet, dir, &globeHoverHint_, 25000.0);
                    lastHoverElevAsl_ = globeHasOcean ? (col.ground - spherePlanet->seaLevel) : col.ground;
                    lastHoverSurfName_ = (globeHasOcean && col.oceanConnected && col.ground < spherePlanet->seaLevel)
                        ? "Ocean"
                        : derivean::materialInfo(col.surface).name.data();
                    lastHoverSeed_ = spherePlanet->seed;
                    lastHoverTime_ = spherePlanet->time;
                    lastHoverDir_ = dir;
                    hasHoverTerrain_ = true;
                }
                gElevAsl = lastHoverElevAsl_;
                surfName = lastHoverSurfName_;
            }
            DecodedWeatherPoint dw{};
            if (wxPtr) dw = sampleGlobalWeatherPoint(*wxPtr, dir);
            const WeatherMarker* nearestMk = nullptr;
            double nearestKm = 0.0;
            const char* phenom = classifyWeatherPhenomenon(dw, weatherDigest_, dir, radiusKm, &nearestMk, &nearestKm);
            char nearBuf[64] = "None";
            if (nearestMk) {
                std::snprintf(nearBuf, sizeof(nearBuf), "%s (%.0f km)", nearestMk->badge.c_str(), nearestKm);
            }
            char gbuf[640];
            std::snprintf(gbuf, sizeof(gbuf),
                          "Pos: %.2f°%c %.2f°%c<br/>"
                          "Elev: %+.0f %s (%s)<br/>"
                          "Wx: %s<br/>"
                          "Temp: %.1f°C · RH: %.0f%%<br/>"
                          "Wind: %.1f m/s · %.0f hPa<br/>"
                          "Cloud: %.0f%% · Precip: %.1f mm/h<br/>"
                          "Nearest: %s",
                          std::abs(gLat), gLat >= 0.0 ? 'N' : 'S',
                          std::abs(gLon), gLon >= 0.0 ? 'E' : 'W',
                          gElevAsl, globeHasOcean ? "m ASL" : "m", surfName,
                          phenom,
                          dw.tempC, dw.rh * 100.0f,
                          dw.windMs, dw.presHpa,
                          dw.cloud * 100.0f, dw.precipMmH,
                          nearBuf);
            setText("globe-readout", gbuf);

            // Global Weather / Geology Landmarks overview & interactive tracker.
            setActiveClass("btn-wx-all", wxFilter_ == 0);
            setActiveClass("btn-wx-severe", wxFilter_ == 1);
            setActiveClass("btn-wx-precip", wxFilter_ == 2);
            setActiveClass("btn-wx-geo", wxFilter_ == 3);
            const bool geoTab = (wxFilter_ == 3);
            setText("globe-tracker-title", geoTab ? "LANDMARKS" : "WEATHER");

            char sbuf[256];
            if (geoTab) {
                std::snprintf(sbuf, sizeof(sbuf),
                              "Age %.0f Ma · Ocean %.0f%% · Peak %+.0f m<br/>"
                              "Volc %d · Lakes %d · Click Go to teleport",
                              geologyDigest_.ageMa, geologyDigest_.oceanPct, geologyDigest_.peakElevM,
                              geologyDigest_.volcanicCells, geologyDigest_.lakeCells);
            } else {
                std::snprintf(sbuf, sizeof(sbuf),
                              "Hurr %d · Torn %d · Supr %d · Cycl %d<br/>"
                              "Rain %.0f%% · Snow %.0f%% · %.0f m/s · %.0f hPa",
                              weatherDigest_.hurricanes, weatherDigest_.tornadoes,
                              weatherDigest_.supercells, weatherDigest_.cyclones,
                              weatherDigest_.rainPct, weatherDigest_.snowPct,
                              weatherDigest_.maxWindMs, weatherDigest_.minPresHpa);
            }
            setText("globe-wx-summary", sbuf);

            auto matchesFilter = [this](WeatherMarkerKind k) {
                if (wxFilter_ == 1) return isSevereWeatherMarker(k);
                if (wxFilter_ == 2) return !isSevereWeatherMarker(k);
                return true;
            };
            int rowIdx = 0;
            if (geoTab) {
                for (const auto& lm : geologyDigest_.landmarks) {
                    if (rowIdx >= 6) break;
                    const double dotP = std::clamp(playerDir.x * lm.center.x + playerDir.y * lm.center.y + playerDir.z * lm.center.z, -1.0, 1.0);
                    const double distKm = std::acos(dotP) * radiusKm;
                    trackerTargets_[rowIdx] = lm.center;
                    trackerHasTarget_[rowIdx] = true;

                    char rid[28], bid[28], tid[28], tbuf[96];
                    std::snprintf(rid, sizeof(rid), "globe-wx-row-%d", rowIdx);
                    std::snprintf(bid, sizeof(bid), "globe-wx-badge-%d", rowIdx);
                    std::snprintf(tid, sizeof(tid), "globe-wx-text-%d", rowIdx);
                    setVisible(rid, true);
                    setText(bid, lm.badge);
                    setClassAttr(bid, std::string("wx-badge ") + geologyLandmarkBadgeClass(lm.kind));
                    std::snprintf(tbuf, sizeof(tbuf), "%s · %.0f km", lm.detail.c_str(), distKm);
                    setText(tid, tbuf);
                    ++rowIdx;
                }
            } else {
                for (const auto& m : weatherDigest_.markers) {
                    if (rowIdx >= 6) break;
                    if (!matchesFilter(m.kind)) continue;
                    const double dotP = std::clamp(playerDir.x * m.center.x + playerDir.y * m.center.y + playerDir.z * m.center.z, -1.0, 1.0);
                    const double distKm = std::acos(dotP) * radiusKm;
                    trackerTargets_[rowIdx] = m.center;
                    trackerHasTarget_[rowIdx] = true;

                    char rid[28], bid[28], tid[28], tbuf[96];
                    std::snprintf(rid, sizeof(rid), "globe-wx-row-%d", rowIdx);
                    std::snprintf(bid, sizeof(bid), "globe-wx-badge-%d", rowIdx);
                    std::snprintf(tid, sizeof(tid), "globe-wx-text-%d", rowIdx);
                    setVisible(rid, true);
                    setText(bid, m.badge);
                    setClassAttr(bid, std::string("wx-badge ") + weatherMarkerBadgeClass(m.kind));
                    std::snprintf(tbuf, sizeof(tbuf), "%s · %.0f km", m.detail.c_str(), distKm);
                    setText(tid, tbuf);
                    ++rowIdx;
                }
            }
            for (; rowIdx < 6; ++rowIdx) {
                trackerHasTarget_[rowIdx] = false;
                char rid[28];
                std::snprintf(rid, sizeof(rid), "globe-wx-row-%d", rowIdx);
                setVisible(rid, false);
            }

            // Live 3D-projected weather or geological landmark pins over the visible planet hemisphere.
            if (input.globeView.showWeatherPins) {
                struct PlacedPin { float x; float y; };
                PlacedPin placed[16]{};
                int pinIdx = 0;
                auto tryPlacePin = [&](derivean::sim::Vec3 center, const std::string& label, const char* pinCls) {
                    if (pinIdx >= 16) return;
                    const auto proj = derivean::render::GlobeRenderer::project(center, aspect, input.globeView);
                    if (!proj.visible) return;
                    const float px = float(proj.normX * dpW);
                    const float py = float(proj.normY * dpH);
                    if (px < 56.0f || px > float(dpW) - 328.0f || py < 68.0f || py > float(dpH) - 54.0f) return;
                    for (int j = 0; j < pinIdx; ++j) {
                        if (std::abs(px - placed[j].x) < 92.0f && std::abs(py - placed[j].y) < 22.0f) return;
                    }
                    placed[pinIdx] = {px, py};
                    char pid[24], lbuf[24], tbuf[24], mlbuf[24];
                    std::snprintf(pid, sizeof(pid), "globe-pin-%d", pinIdx);
                    setVisible(pid, true);
                    setText(pid, label);
                    setClassAttr(pid, std::string("globe-pin ") + pinCls);
                    const float halfW = float(label.size()) * 3.15f + 8.0f;
                    auto& prev = pinPosCache_[pinIdx];
                    if (std::abs(px - prev.x) > 0.25f || std::abs(py - prev.y) > 0.25f || std::abs(halfW - prev.halfW) > 0.25f) {
                        if (auto* pel = doc_->GetElementById(pid)) {
                            std::snprintf(lbuf, sizeof(lbuf), "%.1fdp", px);
                            std::snprintf(tbuf, sizeof(tbuf), "%.1fdp", py - 9.0f);
                            std::snprintf(mlbuf, sizeof(mlbuf), "-%.1fdp", halfW);
                            pel->SetProperty("left", lbuf);
                            pel->SetProperty("top", tbuf);
                            pel->SetProperty("margin-left", mlbuf);
                            prev = {px, py, halfW};
                        }
                    }
                    ++pinIdx;
                };
                if (geoTab) {
                    for (const auto& lm : geologyDigest_.landmarks) {
                        tryPlacePin(lm.center, lm.pinLabel, geologyLandmarkPinClass(lm.kind));
                    }
                } else {
                    for (const auto& m : weatherDigest_.markers) {
                        if (!matchesFilter(m.kind)) continue;
                        if (lens != 6 && wxFilter_ == 0 && !isSevereWeatherMarker(m.kind)) continue;
                        tryPlacePin(m.center, m.pinLabel, weatherMarkerPinClass(m.kind));
                    }
                }
                for (; pinIdx < 16; ++pinIdx) {
                    char pid[24];
                    std::snprintf(pid, sizeof(pid), "globe-pin-%d", pinIdx);
                    setVisible(pid, false);
                }
            }
        }

        if (input.showInspect && !input.globeOpen && !input.menuOpen && inspection) {
            setText("inspect-body", formatInspectionRml(*inspection));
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
