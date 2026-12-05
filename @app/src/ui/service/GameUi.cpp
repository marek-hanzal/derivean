// RmlUi HUD, pre-generation startup menu, and globe binding (1265 lines). Shared UI state keeps event routing and frame updates consistent.
#include "ui/service/GameUi.hpp"
#include "calendar/type/Clock.hpp"
#include "map/service/GlobeRenderer.hpp"
#include "planet/fn/EventLedger.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "terrain/fn/Terrain.hpp"
#include "ui/fn/WorldInputParse.hpp"
#include "voxel/constant/Materials.hpp"

#include <RmlUi/Core/Elements/ElementFormControlInput.h>

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::app {
namespace {

constexpr const char* kLensHints[8] = {
    "Rock, snowline &amp; ocean depth",
    "Hypsometry: orange = dry sub-0 · magenta = shelf · green/gold = land",
    "Steep mountain walls vs flat plains (18° hill / 35°+ cliff)",
    "Regional TPI: cyan/violet = canyon · orange = dry sub-0 · gold = ridge",
    "Climate belts + 0°C isotherm + sea ice + ±23.5°/±66.5° circles",
    "Felsic crust thickness (0–64 km)",
    "Live Doppler rain/snow radar, lightning, storms, isobars &amp; LIC wind",
    "Coupled SST (-2..29°C), LIC gyre currents, upwelling &amp; polar sea ice"
};

struct LensLegend {
    const char* colors[6];
    const char* ticks[3];
};
constexpr LensLegend kLensLegends[8] = {
    {{"#0b2244", "#1b5978", "#2d6e43", "#8c7a4b", "#998f84", "#eef5ff"}, {"Abyss", "Coast", "Peaks"}},
    {{"#0d1e42", "#226596", "#c24ba8", "#348a46", "#d9a938", "#f0ece6"}, {"-6 km", "0 m", "+6 km"}},
    {{"#18324c", "#2d7558", "#7da842", "#d9a234", "#d94f2b", "#f7f3eb"}, {"Flat", "18° Hill", "35°+ Cliff"}},
    {{"#321c5e", "#2b87a8", "#3f4d57", "#d46a2c", "#d9a838", "#fff0b3"}, {"Canyon", "Basin", "Ridge"}},
    {{"#dbeeff", "#1b8896", "#5ab854", "#e8b84b", "#e05a2b", "#0a6e38"}, {"Polar", "Temperate", "Tropical"}},
    {{"#0d1c38", "#2298a8", "#3f7c58", "#e0962a", "#f23828", "#ff9e80"}, {"0 km", "25 km", "64 km"}},
    {{"#24d6ff", "#3deb6b", "#ffc724", "#ff2eae", "#bfe4ff", "#db802e"}, {"Rain", "T-Storm", "Snow / Dust"}},
    {{"#dbeeff", "#1c216b", "#145cc7", "#0fadad", "#ebc733", "#f5572e"}, {"Ice / -2°C", "Upwell", "29°C SST"}},
};

constexpr LensLegend kMagmaLegend{
    {"#465156", "#685451", "#a05c42", "#dd7136", "#f28e32", "#ffae2f"}, {"Cooling rock", "", "Exposed melt"}
};

void formatPressure(char* text, size_t size, double hPa) {
    if (hPa >= 10'000.0) std::snprintf(text, size, "%.1f bar", hPa * 0.001);
    else std::snprintf(text, size, "%.0f hPa", hPa);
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

int rmlKeyModifiers(SDL_Keymod mod) {
    int out = 0;
    if (mod & (SDL_KMOD_CTRL | SDL_KMOD_GUI)) out |= Rml::Input::KM_CTRL;
    if (mod & SDL_KMOD_SHIFT) out |= Rml::Input::KM_SHIFT;
    if (mod & SDL_KMOD_ALT) out |= Rml::Input::KM_ALT;
    if (mod & SDL_KMOD_CAPS) out |= Rml::Input::KM_CAPSLOCK;
    if (mod & SDL_KMOD_NUM) out |= Rml::Input::KM_NUMLOCK;
    return out;
}

Rml::Input::KeyIdentifier sdlKeyToRml(SDL_Keycode key) {
    if (key >= SDLK_A && key <= SDLK_Z) {
        return static_cast<Rml::Input::KeyIdentifier>(Rml::Input::KI_A + (key - SDLK_A));
    }
    if (key >= SDLK_0 && key <= SDLK_9) {
        return static_cast<Rml::Input::KeyIdentifier>(Rml::Input::KI_0 + (key - SDLK_0));
    }
    switch (key) {
        case SDLK_BACKSPACE:    return Rml::Input::KI_BACK;
        case SDLK_TAB:          return Rml::Input::KI_TAB;
        case SDLK_RETURN:       return Rml::Input::KI_RETURN;
        case SDLK_KP_ENTER:     return Rml::Input::KI_NUMPADENTER;
        case SDLK_ESCAPE:       return Rml::Input::KI_ESCAPE;
        case SDLK_SPACE:        return Rml::Input::KI_SPACE;
        case SDLK_DELETE:       return Rml::Input::KI_DELETE;
        case SDLK_LEFT:         return Rml::Input::KI_LEFT;
        case SDLK_RIGHT:        return Rml::Input::KI_RIGHT;
        case SDLK_UP:           return Rml::Input::KI_UP;
        case SDLK_DOWN:         return Rml::Input::KI_DOWN;
        case SDLK_HOME:         return Rml::Input::KI_HOME;
        case SDLK_END:          return Rml::Input::KI_END;
        case SDLK_PERIOD:       return Rml::Input::KI_OEM_PERIOD;
        case SDLK_COMMA:        return Rml::Input::KI_OEM_COMMA;
        case SDLK_MINUS:        return Rml::Input::KI_OEM_MINUS;
        default:                return Rml::Input::KI_UNKNOWN;
    }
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
    bindClick("btn-seed-rand", [this] {
        uint64_t x = worldForm_.stagedSeed ^ uint64_t(sys_.GetElapsedTime() * 1e6) ^ 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        uint64_t nextSeed = ((x ^ (x >> 31)) & 0xFFFFFFULL);
        if (nextSeed == 0) nextSeed = 1;
        applyWorldFormSeed(worldForm_, nextSeed);
        setInputValue("input-seed", std::to_string(worldForm_.stagedSeed));
        syncWorldFormErrors();
    });
    bindClick("btn-age-100m", [this] { applyAgePreset(100.0e6); });
    bindClick("btn-age-500m", [this] { applyAgePreset(500.0e6); });
    bindClick("btn-age-1g", [this] { applyAgePreset(1.0e9); });
    bindClick("btn-age-46g", [this] { applyAgePreset(4.6e9); });
    bindClick("btn-generate-world", [this] { submitWorldInputs(); });
    for (size_t i = 0; i < savedWorlds_.size(); ++i) {
        char id[28];
        std::snprintf(id, sizeof(id), "btn-saved-world-%zu", i);
        bindClick(id, [this, i] {
            if (i < savedWorldCount_ && callbacks_.onResumeSavedWorld) {
                worldForm_.seedError.clear();
                worldForm_.ageError.clear();
                syncWorldFormErrors();
                callbacks_.onResumeSavedWorld(savedWorlds_[i].seed, savedWorlds_[i].latestAgeYears);
            }
        });
    }
    bindEnter("input-seed", [this] { submitWorldInputs(); });
    bindEnter("input-age", [this] { submitWorldInputs(); });
    bindChange("input-seed", [this] {
        onWorldFormSeedChanged(worldForm_, getInputValue("input-seed"));
        syncWorldFormErrors();
    });
    bindChange("input-age", [this] {
        if (const auto parsed = onWorldFormAgeChanged(worldForm_, getInputValue("input-age"))) {
            updateAgePresetButtons(*parsed);
        } else {
            updateAgePresetButtons(-1.0);
        }
        syncWorldFormErrors();
    });
    bindClick("btn-season-spring", [this] { if (callbacks_.onJumpToSeasonDay) callbacks_.onJumpToSeasonDay(80.0); });
    bindClick("btn-season-summer", [this] { if (callbacks_.onJumpToSeasonDay) callbacks_.onJumpToSeasonDay(172.0); });
    bindClick("btn-season-autumn", [this] { if (callbacks_.onJumpToSeasonDay) callbacks_.onJumpToSeasonDay(266.0); });
    bindClick("btn-season-winter", [this] { if (callbacks_.onJumpToSeasonDay) callbacks_.onJumpToSeasonDay(355.0); });
    bindClick("btn-jump-1h", [this] { if (callbacks_.onTimeJump) callbacks_.onTimeJump(3600.0); });
    bindClick("btn-jump-6h", [this] { if (callbacks_.onTimeJump) callbacks_.onTimeJump(21600.0); });
    bindClick("btn-jump-day", [this] { if (callbacks_.onTimeJump) callbacks_.onTimeJump(86400.0); });
    bindClick("btn-jump-month", [this] { if (callbacks_.onTimeJump) callbacks_.onTimeJump(30.0 * 86400.0); });
    bindClick("btn-jump-year", [this] { if (callbacks_.onTimeJump) callbacks_.onTimeJump(365.2422 * 86400.0); });
    bindClick("btn-geology-back-year", [this] { if (callbacks_.onGeologicalStep) callbacks_.onGeologicalStep(-1.0); });
    bindClick("btn-geology-ahead-year", [this] { if (callbacks_.onGeologicalStep) callbacks_.onGeologicalStep(1.0); });
    bindClick("btn-geology-back-decade", [this] { if (callbacks_.onGeologicalStep) callbacks_.onGeologicalStep(-10.0); });
    bindClick("btn-geology-ahead-decade", [this] { if (callbacks_.onGeologicalStep) callbacks_.onGeologicalStep(10.0); });
    bindClick("btn-geology-back-century", [this] { if (callbacks_.onGeologicalStep) callbacks_.onGeologicalStep(-100.0); });
    bindClick("btn-geology-ahead-century", [this] { if (callbacks_.onGeologicalStep) callbacks_.onGeologicalStep(100.0); });
    bindClick("btn-geology-back-kyr", [this] { if (callbacks_.onGeologicalStep) callbacks_.onGeologicalStep(-1000.0); });
    bindClick("btn-geology-ahead-kyr", [this] { if (callbacks_.onGeologicalStep) callbacks_.onGeologicalStep(1000.0); });
    bindClick("btn-geology-back-fine", [this] { if (callbacks_.onGeologicalStep) callbacks_.onGeologicalStep(-1.0e5); });
    bindClick("btn-geology-ahead-fine", [this] { if (callbacks_.onGeologicalStep) callbacks_.onGeologicalStep(1.0e5); });
    for (int step : {-50, -25, -10, 10, 25, 50}) {
        char id[32];
        std::snprintf(id, sizeof(id), "btn-geology-%s%d", step < 0 ? "back-" : "ahead-", std::abs(step));
        bindClick(id, [this, step] { if (callbacks_.onGeologicalStep) callbacks_.onGeologicalStep(step * 1.0e6); });
    }
    bindClick("btn-rate-0", [this] { if (callbacks_.onSetTimeRate) callbacks_.onSetTimeRate(0.0); });
    bindClick("btn-rate-1", [this] { if (callbacks_.onSetTimeRate) callbacks_.onSetTimeRate(1.0); });
    bindClick("btn-toggle-audio", [this] { if (callbacks_.onToggleMute) callbacks_.onToggleMute(); });
    bindClick("btn-quit", [this] { if (callbacks_.onQuit) callbacks_.onQuit(); });

    for (int l = 0; l < 8; ++l) {
        char id[24];
        std::snprintf(id, sizeof(id), "btn-lens-%d", l);
        bindClick(id, [this, l] { if (callbacks_.onSetGlobeLens) callbacks_.onSetGlobeLens(l); });
    }
    bindClick("btn-globe-proj", [this] { if (callbacks_.onToggleGlobeProjection) callbacks_.onToggleGlobeProjection(); });
    bindClick("btn-globe-plates", [this] { if (callbacks_.onToggleGlobePlates) callbacks_.onToggleGlobePlates(); });
    bindClick("btn-globe-pins", [this] { if (callbacks_.onToggleGlobePins) callbacks_.onToggleGlobePins(); });
    bindClick("btn-globe-scale", [this] { if (callbacks_.onToggleGlobeScale) callbacks_.onToggleGlobeScale(); });
    bindClick("btn-globe-grid", [this] { if (callbacks_.onToggleGlobeGrid) callbacks_.onToggleGlobeGrid(); });
    bindClick("btn-globe-unlit", [this] { if (callbacks_.onToggleGlobeUnlit) callbacks_.onToggleGlobeUnlit(); });
    bindClick("btn-globe-centre", [this] { if (callbacks_.onGlobeCentre) callbacks_.onGlobeCentre(); });
    bindClick("btn-player-proj", [this] { if (callbacks_.onToggleGlobeProjection) callbacks_.onToggleGlobeProjection(); });
    bindClick("btn-player-grid", [this] { if (callbacks_.onToggleGlobeGrid) callbacks_.onToggleGlobeGrid(); });
    bindClick("btn-player-scale", [this] { if (callbacks_.onToggleGlobeScale) callbacks_.onToggleGlobeScale(); });
    bindClick("btn-player-centre", [this] { if (callbacks_.onGlobeCentre) callbacks_.onGlobeCentre(); });
    bindClick("btn-player-inspect", [this] { if (callbacks_.onToggleGlobeMode) callbacks_.onToggleGlobeMode(); });
    bindClick("btn-evo-proj", [this] { if (callbacks_.onToggleGlobeProjection) callbacks_.onToggleGlobeProjection(); });
    bindClick("btn-copy-locator", [this] { copyDiagnosticLocator(); });
    bindVolcanoInspector();

    bindClick("btn-wx-all", [this] { wxFilter_ = 0; });
    bindClick("btn-wx-severe", [this] { wxFilter_ = 1; });
    bindClick("btn-wx-precip", [this] { wxFilter_ = 2; });
    bindClick("btn-evo-stop", [this] { if (callbacks_.onStopEvolution) callbacks_.onStopEvolution(); });
    bindClick("btn-evo-resume", [this] { if (callbacks_.onResumeEvolution) callbacks_.onResumeEvolution(); });
    bindClick("btn-evo-land-auto", [this] { if (callbacks_.onLandAuto) callbacks_.onLandAuto(); });
    for (int i = 0; i < 10; ++i) {
        char id[28];
        std::snprintf(id, sizeof(id), "btn-evo-step-%d", i);
        bindClick(id, [this, i] {
            if (evoStepYears_[i] != 0.0 && callbacks_.onStepEvolutionAge)
                callbacks_.onStepEvolutionAge(evoStepYears_[i]);
        });
    }
    for (int i = 0; i < 6; ++i) {
        char fid[28], gid[28], eid[28];
        std::snprintf(fid, sizeof(fid), "globe-wx-focus-%d", i);
        std::snprintf(gid, sizeof(gid), "globe-wx-go-%d", i);
        std::snprintf(eid, sizeof(eid), "globe-evt-focus-%d", i);
        bindClick(fid, [this, i] {
            if (trackerHasTarget_[i] && callbacks_.onFocusGlobeTarget) callbacks_.onFocusGlobeTarget(trackerTargets_[i]);
        });
        bindClick(gid, [this, i] {
            if (trackerHasTarget_[i] && callbacks_.onTeleportGlobeTarget) callbacks_.onTeleportGlobeTarget(trackerTargets_[i]);
        });
        bindClick(eid, [this, i] {
            if (eventHasTarget_[i] && callbacks_.onFocusGlobeTarget) callbacks_.onFocusGlobeTarget(eventTargets_[i]);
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
    activeCache_.clear();
    invalidCache_.clear();
    worldForm_ = {};
    lastScaleBarDp_ = -1.0;
    lastLegendLens_ = -1;
    lastEvoRefresh_ = -1.0;
    lastEvoPhase_ = LoaderPhase::Idle;
    lastEvoStopReq_ = false;
    lastEvoHasMesh_ = false;
    lastEvoNotice_.clear();
    lastEvoBarWidth_.clear();
    lastLoadingBarWidth_.clear();
    lastEventCount_ = 0;
    lastEventSeed_ = 0;
    lastEventTailAge_ = -1.0;
    wasMenuOpen_ = false;
    lastStartupMode_ = false;
    savedWorldCount_ = 0;
    hasHoverTerrain_ = false;
    hasDiagTarget_ = false;
    copyToastUntilSec_ = -1.0;
    lastHudRefresh_ = -1.0;
    globeHoverHint_ = {};
    pinPosCache_.fill({});
    renderer_.destroy();
}

void GameUi::bindClick(const char* id, std::function<void()> fn) {
    if (!doc_) return;
    if (auto* el = doc_->GetElementById(id)) {
        auto listener = std::make_unique<EventFnListener>([f = std::move(fn)](Rml::Event&) { if (f) f(); });
        el->AddEventListener(Rml::EventId::Click, listener.get());
        listeners_.push_back(std::move(listener));
    }
}

void GameUi::bindEnter(const char* id, std::function<void()> fn) {
    if (!doc_) return;
    if (auto* el = doc_->GetElementById(id)) {
        auto listener = std::make_unique<EventFnListener>([f = std::move(fn)](Rml::Event& ev) {
            const int ki = ev.GetParameter<int>("key_identifier", 0);
            if ((ki == Rml::Input::KI_RETURN || ki == Rml::Input::KI_NUMPADENTER) && f) f();
        });
        el->AddEventListener(Rml::EventId::Keydown, listener.get());
        listeners_.push_back(std::move(listener));
    }
}

void GameUi::bindChange(const char* id, std::function<void()> fn) {
    if (!doc_) return;
    if (auto* el = doc_->GetElementById(id)) {
        auto listener = std::make_unique<EventFnListener>([f = std::move(fn)](Rml::Event&) { if (f) f(); });
        el->AddEventListener(Rml::EventId::Change, listener.get());
        listeners_.push_back(std::move(listener));
    }
}

void GameUi::setInputValue(const char* id, const std::string& val) {
    if (!doc_) return;
    if (auto* inp = dynamic_cast<Rml::ElementFormControlInput*>(doc_->GetElementById(id))) {
        inp->SetValue(val);
    }
}

std::string GameUi::getInputValue(const char* id) const {
    if (!doc_) return {};
    if (auto* inp = dynamic_cast<Rml::ElementFormControlInput*>(doc_->GetElementById(id))) {
        return inp->GetValue();
    }
    return {};
}

void GameUi::applyAgePreset(double ageYears) {
    applyWorldFormAgePreset(worldForm_, ageYears);
    setInputValue("input-age", formatEpochLabel(worldForm_.stagedAgeYears));
    updateAgePresetButtons(worldForm_.stagedAgeYears);
    syncWorldFormErrors();
}

void GameUi::updateAgePresetButtons(double ageYears) {
    setActiveClass("btn-age-100m", std::abs(ageYears - 100.0e6) < 1.0e5);
    setActiveClass("btn-age-500m", std::abs(ageYears - 500.0e6) < 1.0e5);
    setActiveClass("btn-age-1g", std::abs(ageYears - 1.0e9) < 1.0e6);
    setActiveClass("btn-age-46g", std::abs(ageYears - 4.6e9) < 1.0e6);
}

void GameUi::syncWorldFormErrors() {
    const bool hasSeedErr = !worldForm_.seedError.empty();
    setVisible("input-seed-error", hasSeedErr);
    setText("input-seed-error", hasSeedErr ? escapeRml(worldForm_.seedError) : std::string{});
    setInvalidClass("input-seed", hasSeedErr);

    const bool hasAgeErr = !worldForm_.ageError.empty();
    setVisible("input-age-error", hasAgeErr);
    setText("input-age-error", hasAgeErr ? escapeRml(worldForm_.ageError) : std::string{});
    setInvalidClass("input-age", hasAgeErr);
}

void GameUi::refreshSavedWorlds() {
    savedWorldCount_ = 0;
    std::vector<SavedWorldInfo> worlds;
    if (callbacks_.onQuerySavedWorlds) {
        worlds = callbacks_.onQuerySavedWorlds();
    }
    const size_t count = std::min(worlds.size(), savedWorlds_.size());
    savedWorldCount_ = count;
    setVisible("menu-saved-empty", count == 0);
    for (size_t i = 0; i < savedWorlds_.size(); ++i) {
        char rid[28], tid[28], mid[28];
        std::snprintf(rid, sizeof(rid), "menu-saved-row-%zu", i);
        std::snprintf(tid, sizeof(tid), "saved-world-title-%zu", i);
        std::snprintf(mid, sizeof(mid), "saved-world-meta-%zu", i);
        if (i < count) {
            savedWorlds_[i] = worlds[i];
            char titleBuf[64], metaBuf[64];
            std::snprintf(titleBuf, sizeof(titleBuf), "Seed %llu",
                          static_cast<unsigned long long>(savedWorlds_[i].seed));
            const size_t ckptCount = savedWorlds_[i].checkpointAges.size();
            std::snprintf(metaBuf, sizeof(metaBuf), "%s · %zu %s",
                          formatEpochLabel(savedWorlds_[i].latestAgeYears).c_str(),
                          ckptCount, ckptCount == 1 ? "ckpt" : "ckpts");
            setVisible(rid, true);
            setText(tid, titleBuf);
            setText(mid, metaBuf);
        } else {
            savedWorlds_[i] = {};
            setVisible(rid, false);
        }
    }
}

void GameUi::submitWorldInputs() {
    if (!wasMenuOpen_) return;
    worldForm_.open = wasMenuOpen_;
    submitWorldForm(worldForm_, getInputValue("input-seed"), getInputValue("input-age"), callbacks_.onBuildWorld);
    syncWorldFormErrors();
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

void GameUi::setInvalidClass(const char* id, bool invalid) {
    if (!doc_) return;
    auto it = invalidCache_.find(id);
    if (it != invalidCache_.end() && it->second == invalid) return;
    if (auto* el = doc_->GetElementById(id)) {
        el->SetClass("invalid", invalid);
        invalidCache_[id] = invalid;
    }
}

bool GameUi::handleEvent(const SDL_Event& ev, float pixelScale) {
    if (!ctx_) return false;
    const int mods = rmlKeyModifiers(SDL_GetModState());
    const auto movePointer = [&](float x, float y) {
        return !ctx_->ProcessMouseMove(int(x * pixelScale), int(y * pixelScale), mods);
    };

    switch (ev.type) {
        case SDL_EVENT_MOUSE_MOTION:
            return movePointer(ev.motion.x, ev.motion.y);
        case SDL_EVENT_MOUSE_BUTTON_DOWN:
        case SDL_EVENT_MOUSE_BUTTON_UP: {
            // SDL can deliver a button or wheel without a preceding motion,
            // including after a scroll moved the controls under the cursor.
            const bool hit = movePointer(ev.button.x, ev.button.y);
            const int button = ev.button.button == SDL_BUTTON_LEFT ? 0 : (ev.button.button == SDL_BUTTON_RIGHT ? 1 : 2);
            if (ev.type == SDL_EVENT_MOUSE_BUTTON_DOWN) return !ctx_->ProcessMouseButtonDown(button, mods) || hit;
            return !ctx_->ProcessMouseButtonUp(button, mods) || hit;
        }
        case SDL_EVENT_MOUSE_WHEEL: {
            const bool hit = movePointer(ev.wheel.mouse_x, ev.wheel.mouse_y);
            if (hit) ctx_->ProcessMouseWheel(Rml::Vector2f(-ev.wheel.x, -ev.wheel.y), mods);
            return hit;
        }
        case SDL_EVENT_WINDOW_MOUSE_LEAVE:
            ctx_->ProcessMouseLeave();
            break;
        case SDL_EVENT_TEXT_INPUT:
            if (ev.text.text && ev.text.text[0] != '\0') ctx_->ProcessTextInput(Rml::String(ev.text.text));
            break;
        case SDL_EVENT_KEY_DOWN:
        case SDL_EVENT_KEY_UP: {
            const Rml::Input::KeyIdentifier key = sdlKeyToRml(ev.key.key);
            if (key == Rml::Input::KI_UNKNOWN) break;
            if (ev.type == SDL_EVENT_KEY_DOWN) ctx_->ProcessKeyDown(key, rmlKeyModifiers(ev.key.mod));
            else ctx_->ProcessKeyUp(key, rmlKeyModifiers(ev.key.mod));
            break;
        }
        default:
            break;
    }
    return false;
}

void GameUi::updateEvolutionBar(const LoadProgress* loadProgress, uint64_t worldSeed) {
    if (!loadProgress) return;
    const LoaderPhase ph = loadProgress->phase;
    const float pct = std::clamp(loadProgress->fraction * 100.0f, 0.0f, 100.0f);
    setText("evo-stage", escapeRml(loadProgress->stage.empty() ? "Evolving" : loadProgress->stage));

    char ageBuf[96];
    if (ph == LoaderPhase::Landing) {
        std::snprintf(ageBuf, sizeof(ageBuf), "Seed %llu · %s",
                      static_cast<unsigned long long>(worldSeed),
                      formatEpochLabel(loadProgress->currentYears).c_str());
    } else {
        std::snprintf(ageBuf, sizeof(ageBuf), "%s / %s (%.0f%%)",
                      formatEpochLabel(loadProgress->currentYears).c_str(),
                      formatEpochLabel(loadProgress->targetYears).c_str(), pct);
    }
    setText("evo-age", ageBuf);

    char etaBuf[48]{};
    if (ph == LoaderPhase::Evolving && loadProgress->etaSeconds >= 0.0) {
        const int totalSec = std::max(1, int(std::lround(loadProgress->etaSeconds)));
        if (totalSec >= 3600) std::snprintf(etaBuf, sizeof(etaBuf), "~%dh %dm left", totalSec / 3600, (totalSec % 3600) / 60);
        else if (totalSec >= 60) std::snprintf(etaBuf, sizeof(etaBuf), "~%dm %02ds left", totalSec / 60, totalSec % 60);
        else std::snprintf(etaBuf, sizeof(etaBuf), "~%ds left", totalSec);
    } else if (ph == LoaderPhase::Evolving && loadProgress->active) {
        std::snprintf(etaBuf, sizeof(etaBuf), loadProgress->stopRequested ? "pausing..." : "estimating...");
    } else if (ph == LoaderPhase::PausedOnGlobe) {
        std::snprintf(etaBuf, sizeof(etaBuf), "checkpoint saved");
    }
    setText("evo-eta", etaBuf);

    char wbuf[24];
    std::snprintf(wbuf, sizeof(wbuf), "%.1f%%", pct);
    if (lastEvoBarWidth_ != wbuf) {
        if (auto* fill = doc_->GetElementById("evo-bar-fill")) {
            fill->SetProperty("width", wbuf);
            lastEvoBarWidth_ = wbuf;
        }
    }

    char telBuf[200];
    const double tempC = loadProgress->surfaceKelvin - 273.15;
    std::snprintf(telBuf, sizeof(telBuf),
                  "Ts %.0f K (%+.0f°C) · CO2 %.3g bar · Land %.0f%% · Lid %.0f km · %zu shocks",
                  loadProgress->surfaceKelvin, tempC, loadProgress->co2Bar,
                  loadProgress->landPct, loadProgress->lithosphereKm, loadProgress->eventCount);
    setText("evo-telemetry", telBuf);

    const bool isEvolving = (ph == LoaderPhase::Evolving);
    const bool isPaused = (ph == LoaderPhase::PausedOnGlobe);
    const bool canContinue = isPaused && (loadProgress->currentYears + 1.0 < loadProgress->targetYears);
    setVisible("btn-evo-stop", isEvolving);
    setText("btn-evo-stop", loadProgress->stopRequested ? "Stopping..." : "Stop (Space)");
    setVisible("btn-evo-resume", canContinue);
    setVisible("btn-evo-land-auto", isPaused);
    setVisible("evo-step-row", isPaused);
    if (isPaused) {
        struct EvoStepDef { const char* label; double years; };
        static constexpr std::array<EvoStepDef, 10> earlySteps{{
            {"-100k", -1.0e5}, {"-10k", -1.0e4}, {"-1k", -1.0e3}, {"-100y", -100.0}, {"+100y", 100.0},
            {"+1k", 1.0e3}, {"+10k", 1.0e4}, {"+100k", 1.0e5}, {"+1M", 1.0e6}, {"+5M", 5.0e6},
        }};
        static constexpr std::array<EvoStepDef, 10> normalSteps{{
            {"-50M", -50.0e6}, {"-10M", -10.0e6}, {"-5M", -5.0e6}, {"-3M", -3.0e6}, {"-1M", -1.0e6},
            {"+1M", 1.0e6}, {"+3M", 3.0e6}, {"+5M", 5.0e6}, {"+10M", 10.0e6}, {"+50M", 50.0e6},
        }};
        const auto& defs = (loadProgress->currentYears < 5.0e6) ? earlySteps : normalSteps;
        for (int i = 0; i < 10; ++i) {
            char id[28];
            std::snprintf(id, sizeof(id), "btn-evo-step-%d", i);
            setText(id, defs[i].label);
            evoStepYears_[i] = defs[i].years;
        }
    }

    if (!loadProgress->statusNotice.empty()) {
        const std::string notice = escapeRml(loadProgress->statusNotice);
        setText("evo-hint", isPaused ? (notice + " · Click map to land") : notice);
    } else if (isPaused) {
        setText("evo-hint", "Click anywhere on the map to land there · P Flat/Globe · I Panels");
    } else if (ph == LoaderPhase::Landing) {
        setText("evo-hint", "Spinning up global atmosphere &amp; ocean at landing site...");
    } else {
        setText("evo-hint", "Drag to orbit/pan · Scroll to zoom · P Flat/Globe · 1-8 layers · Space to pause");
    }
}

void GameUi::updatePlanetaryEvents(const derivean::planet::Planet* planet) {
    if (!planet || derivean::planet::planetEvents(*planet).empty()) {
        derivean::render::GlobeRenderer::setDeepTimeShocks({});
        setVisible("globe-events-card", false);
        eventHasTarget_.fill(false);
        lastEventCount_ = 0;
        lastEventSeed_ = 0;
        lastEventTailId_ = 0;
        lastEventTailAge_ = -1.0;
        return;
    }
    const auto& evs = derivean::planet::planetEvents(*planet);
    const auto meta = derivean::planet::planetMeta(*planet);
    const uint64_t tailId = evs.back().id;
    const double tailAge = std::visit([](const auto& p) { return p.ageYears; }, evs.back().payload);
    if (evs.size() == lastEventCount_ && meta.seed == lastEventSeed_
        && tailId == lastEventTailId_ && tailAge == lastEventTailAge_) {
        return;
    }
    lastEventCount_ = evs.size();
    lastEventSeed_ = meta.seed;
    lastEventTailId_ = tailId;
    lastEventTailAge_ = tailAge;
    setText("globe-events-count", std::to_string(evs.size()));

    // Publish category-balanced recent shocks as expanding pulse rings on the 3D evolving genesis globe.
    const auto pulseShocks = derivean::planet::balancedDeepTimeShocks(*planet, derivean::render::GlobeRenderer::kMaxShockMarkers);
    std::vector<derivean::render::GlobeShockMarker> markers;
    markers.reserve(pulseShocks.size());
    for (const auto& s : pulseShocks) {
        const double angRad = std::clamp(s.radiusM / derivean::geometry::PlanetRadius, 0.012, 0.12);
        const double ageDelta = std::max(0.0, meta.ageYears - s.timeYears);
        const float recency = float(std::clamp(1.0 / (1.0 + ageDelta / 50.0e6), 0.25, 1.0));
        const float strength = float(std::clamp(0.55 + 0.45 * recency, 0.45, 1.0));
        const float phase = float(((s.id * 2654435761ULL) >> 16) & 0xFFFFu) / 65536.0f;
        markers.push_back({
            .unitDir = s.unitDir,
            .kind = uint8_t(s.kind),
            .angularRadiusRad = float(angRad),
            .phaseOffset = phase,
            .strength = strength,
            .recency = recency,
        });
    }
    derivean::render::GlobeRenderer::setDeepTimeShocks(markers);

    // Populate the 6-row PLANETARY EVENTS card with category-balanced shocks so abundant early
    // super-eruptions never drown out meteor impacts, LIPs, megathrust quakes, or megafloods.
    const auto cardShocks = derivean::planet::balancedDeepTimeShocks(*planet, 6);
    int row = 0;
    for (const auto& shock : cardShocks) {
        if (row >= 6) break;
        const char* badge = "EVT";
        const char* cls = "wx-badge wx-b-eq";
        char detail[96]{};
        eventTargets_[row] = shock.unitDir;
        eventHasTarget_[row] = true;
        const std::string ageStr = formatEpochLabel(shock.timeYears);

        const derivean::planet::PlanetaryEvent* rawEv = nullptr;
        for (auto it = evs.rbegin(); it != evs.rend(); ++it) {
            if (it->id == shock.id) { rawEv = &(*it); break; }
        }
        if (rawEv) {
            std::visit([&](const auto& payload) {
                using T = std::decay_t<decltype(payload)>;
                if constexpr (std::is_same_v<T, derivean::impacts::ImpactShock>) {
                    badge = "IMP";
                    cls = "wx-badge wx-b-imp";
                    std::snprintf(detail, sizeof(detail), "%s · %.0f km crater", ageStr.c_str(), payload.craterDiameterKm);
                } else if constexpr (std::is_same_v<T, derivean::magmatism::ProvinceEruption>) {
                    if (payload.isLip()) {
                        badge = "LIP";
                        cls = "wx-badge wx-b-hurr";
                    } else {
                        badge = "SUP";
                        cls = "wx-badge wx-b-volc";
                    }
                    std::snprintf(detail, sizeof(detail), "%s · %.0f km3", ageStr.c_str(), payload.eruptedKm3);
                } else if constexpr (std::is_same_v<T, derivean::tectonics::MegathrustRupture>) {
                    badge = "EQ";
                    cls = "wx-badge wx-b-eq";
                    std::snprintf(detail, sizeof(detail), "%s · Mw %.1f", ageStr.c_str(), payload.momentMagnitudeMw);
                } else if constexpr (std::is_same_v<T, derivean::weather::ExtremeStormEvent>) {
                    badge = "STRM";
                    cls = "wx-badge wx-b-tstorm";
                    std::snprintf(detail, sizeof(detail), "%s · %.0f m/s", ageStr.c_str(), payload.peakWindMs);
                } else if constexpr (std::is_same_v<T, derivean::planet::MegafloodOutburst>) {
                    badge = "FLOD";
                    cls = "wx-badge wx-b-flood";
                    std::snprintf(detail, sizeof(detail), "%s · %.0f km3 flood", ageStr.c_str(), payload.volumeM3 * 1.0e-9);
                }
            }, rawEv->payload);
        } else {
            std::snprintf(detail, sizeof(detail), "%s · %.0f km", ageStr.c_str(), shock.radiusM * 0.001);
        }
        char rid[28], bid[28], tid[28];
        std::snprintf(rid, sizeof(rid), "globe-evt-row-%d", row);
        std::snprintf(bid, sizeof(bid), "globe-evt-badge-%d", row);
        std::snprintf(tid, sizeof(tid), "globe-evt-text-%d", row);
        setVisible(rid, true);
        setText(bid, badge);
        setClassAttr(bid, cls);
        setText(tid, detail);
        ++row;
    }
    for (; row < 6; ++row) {
        eventHasTarget_[row] = false;
        char rid[28];
        std::snprintf(rid, sizeof(rid), "globe-evt-row-%d", row);
        setVisible(rid, false);
    }
}

void GameUi::updateGlobalEventAlerts(const derivean::Frame& frame) {
    auto formatEta = [](double sec, char* out, size_t n) {
        const int total = std::max(1, int(std::lround(sec)));
        if (total >= 3600) std::snprintf(out, n, "%dh %02dm", total / 3600, (total % 3600) / 60);
        else if (total >= 60) std::snprintf(out, n, "%dm %02ds", total / 60, total % 60);
        else std::snprintf(out, n, "%ds", total);
    };
    int row = 0;
    for (const auto& ev : frame.activeGlobalEvents) {
        if (row >= 3) break;
        char badge[28]{};
        char detail[96]{};
        const char* cls = "wx-badge wx-b-eq";
        char etaBuf[24]{};
        if (ev.hasEta && !ev.arrived) formatEta(ev.etaSeconds, etaBuf, sizeof(etaBuf));

        switch (ev.kind) {
            case derivean::planet::ActiveGlobalEventKind::Tsunami:
                std::snprintf(badge, sizeof(badge), "TSUNAMI");
                cls = "wx-badge wx-b-tsunami";
                if (ev.arrived) {
                    std::snprintf(detail, sizeof(detail), "M%.1f · %.0f km · ARRIVED", ev.magnitudeOrEnergy, ev.distanceKm);
                } else {
                    std::snprintf(detail, sizeof(detail), "%.0f km · ETA %s", ev.distanceKm, etaBuf);
                }
                break;
            case derivean::planet::ActiveGlobalEventKind::MajorEarthquake:
                std::snprintf(badge, sizeof(badge), "M%.1f QUAKE", ev.magnitudeOrEnergy);
                cls = "wx-badge wx-b-eq";
                if (ev.arrived) {
                    std::snprintf(detail, sizeof(detail), "%.0f km · WAVES ARRIVED", ev.distanceKm);
                } else if (ev.hasEta) {
                    std::snprintf(detail, sizeof(detail), "%.0f km · ETA %s", ev.distanceKm, etaBuf);
                } else {
                    std::snprintf(detail, sizeof(detail), "%.0f km", ev.distanceKm);
                }
                break;
            case derivean::planet::ActiveGlobalEventKind::Eruption:
                std::snprintf(badge, sizeof(badge), "ERUPTION");
                cls = "wx-badge wx-b-volc";
                std::snprintf(detail, sizeof(detail), ev.arrived ? "VEI %.1f · %.0f km · NEAR" : "VEI %.1f · %.0f km",
                              ev.magnitudeOrEnergy, ev.distanceKm);
                break;
            case derivean::planet::ActiveGlobalEventKind::MajorStorm:
                if (ev.subtype == 0u) {
                    std::snprintf(badge, sizeof(badge), "HURRICANE");
                    cls = "wx-badge wx-b-hurr";
                } else if (ev.subtype == 1u) {
                    std::snprintf(badge, sizeof(badge), "CYCLONE");
                    cls = "wx-badge wx-b-cyclone";
                } else {
                    std::snprintf(badge, sizeof(badge), "SUPERCELL");
                    cls = "wx-badge wx-b-supercell";
                }
                std::snprintf(detail, sizeof(detail), ev.arrived ? "%.0f m/s · %.0f km · NEAR" : "%.0f m/s · %.0f km",
                              ev.magnitudeOrEnergy, ev.distanceKm);
                break;
        }
        char rid[28], bid[28], tid[28];
        std::snprintf(rid, sizeof(rid), "hud-alert-row-%d", row);
        std::snprintf(bid, sizeof(bid), "hud-alert-badge-%d", row);
        std::snprintf(tid, sizeof(tid), "hud-alert-text-%d", row);
        setVisible(rid, true);
        setText(bid, badge);
        setClassAttr(bid, cls);
        setText(tid, detail);
        ++row;
    }
    for (; row < 3; ++row) {
        char rid[28];
        std::snprintf(rid, sizeof(rid), "hud-alert-row-%d", row);
        setVisible(rid, false);
    }
}

void GameUi::update(const derivean::Frame* frame, const derivean::planet::Planet* spherePlanet,
                    const std::vector<derivean::weather::StormCell>* activeStorms,
                    const std::vector<derivean::seismology::GeoEvent>* activeEvents,
                    const std::vector<derivean::impacts::ImpactEvent>* activeImpacts,
                    const derivean::Inspection* inspection,
                    const InputState& input,
                    const derivean::render::RenderDiagnostics& diag,
                    const derivean::audio::AudioStats& audio,
                    uint64_t worldSeed, double worldAge, float fps, float frameMs,
                    uint32_t pxW, uint32_t pxH, float pixelScale,
                    const LoadProgress* loadProgress,
                    bool hasPlanetMesh) {
    if (!ctx_ || !doc_) return;
    if (pxW != lastW_ || pxH != lastH_ || std::abs(pixelScale - lastScale_) > 0.01f) {
        lastW_ = pxW;
        lastH_ = pxH;
        lastScale_ = pixelScale;
        ctx_->SetDimensions(Rml::Vector2i(int(pxW), int(pxH)));
        ctx_->SetDensityIndependentPixelRatio(pixelScale);
    }

    const bool ready = frame != nullptr;
    const bool liveGlobeActive = !ready && input.globeOpen && hasPlanetMesh;
    const bool loaderRunning = loadProgress && (loadProgress->active || loadProgress->phase != LoaderPhase::Idle);
    const bool startupMenu = !ready && !liveGlobeActive && !loaderRunning && input.menuOpen;
    if (input.menuOpen && !wasMenuOpen_) {
        resetWorldForm(worldForm_, worldSeed, worldAge, true);
        setInputValue("input-seed", std::to_string(worldForm_.stagedSeed));
        setInputValue("input-age", formatEpochLabel(worldForm_.stagedAgeYears));
        updateAgePresetButtons(worldForm_.stagedAgeYears);
        syncWorldFormErrors();
        refreshSavedWorlds();
    } else if (wasMenuOpen_ && !input.menuOpen) {
        worldForm_.open = false;
        worldForm_.seedError.clear();
        worldForm_.ageError.clear();
        syncWorldFormErrors();
        if (auto* focused = ctx_->GetFocusElement()) focused->Blur();
    }
    wasMenuOpen_ = input.menuOpen;
    if (startupMenu != lastStartupMode_) {
        if (auto* el = doc_->GetElementById("menu-overlay")) {
            el->SetClass("startup-mode", startupMenu);
        }
        lastStartupMode_ = startupMenu;
    }

    if (ready && frame->globalWeather) {
        cachedWeather_ = *frame->globalWeather;
        weatherDigestDirty_ = true;
    } else if (!ready) {
        cachedWeather_.reset();
        weatherDigest_ = {};
        weatherDigestDirty_ = true;
        trackerHasTarget_.fill(false);
    }
    const bool globeVisible = (ready || liveGlobeActive) && input.globeOpen && !input.menuOpen;
    const bool inspectorMode = (input.globeMode == GlobeMode::Inspector);
    const bool showEvoBar = globeVisible && !ready && loadProgress != nullptr;

    setVisible("loading-overlay", !ready && !liveGlobeActive && loaderRunning);
    setVisible("topbar", ready && !input.globeOpen);
    setVisible("global-event-alerts", ready && !input.globeOpen && !input.menuOpen && !frame->activeGlobalEvents.empty());
    setVisible("crosshair", ready && !input.menuOpen && !input.globeOpen);
    setVisible("hint-bar", ready && !input.menuOpen && !input.globeOpen);
    setVisible("menu-overlay", input.menuOpen);
    setVisible("btn-resume", !startupMenu);
    setVisible("menu-divider-resume", !startupMenu);
    setText("btn-resume", ready ? "Resume (Esc)" : "Back to Globe (Esc)");
    setVisible("perf-panel", ready && input.showPerf);
    setVisible("inspect-panel", ready && input.showInspect && !input.globeOpen && !input.menuOpen);
    setVisible("globe-panel", globeVisible && (ready || inspectorMode));
    setVisible("globe-controls", globeVisible && inspectorMode);
    setVisible("globe-player-bar", ready && globeVisible && !inspectorMode);
    setVisible("globe-evo-bar", showEvoBar);
    setVisible("globe-geology-card", ready && inspectorMode);
    setVisible("globe-time-card", ready && inspectorMode);
    setVisible("globe-weather-card", ready && inspectorMode && !input.globeVolcanoes);
    const bool hasPlanetaryEvents = spherePlanet && !derivean::planet::planetEvents(*spherePlanet).empty();
    setVisible("globe-events-card", globeVisible && inspectorMode && hasPlanetaryEvents);
    setVisible("btn-globe-pins", ready);
    setVisible("btn-globe-scale", ready);
    setVisible("btn-globe-centre", ready);
    setVisible("btn-globe-volcanoes", ready);
    setVisible("globe-pins", ready && globeVisible && inspectorMode && !input.globeVolcanoes && input.globeView.showWeatherPins);
    setVisible("globe-scale", ready && globeVisible && !showEvoBar && input.globeView.showScale);
    if (!ready || !input.globeOpen || input.menuOpen || !inspectorMode) {
        wasVolcanoInspectorOpen_ = false;
        setVisible("globe-volcano-pin", false);
        setVisible("globe-volcano-card", false);
    }
    const double now = sys_.GetElapsedTime();
    const LoaderPhase curEvoPhase = loadProgress ? loadProgress->phase : LoaderPhase::Idle;
    const bool curEvoStopReq = loadProgress ? loadProgress->stopRequested : false;
    const std::string_view curEvoNotice = loadProgress ? std::string_view(loadProgress->statusNotice) : std::string_view{};
    const bool evoStateChanged = (curEvoPhase != lastEvoPhase_) || (curEvoStopReq != lastEvoStopReq_)
        || (hasPlanetMesh != lastEvoHasMesh_) || (curEvoNotice != lastEvoNotice_);
    const bool evoRefreshDue = !ready && ((now - lastEvoRefresh_ >= 0.08) || evoStateChanged || input.menuOpen);
    if (evoRefreshDue) {
        lastEvoRefresh_ = now;
        lastEvoPhase_ = curEvoPhase;
        lastEvoStopReq_ = curEvoStopReq;
        lastEvoHasMesh_ = hasPlanetMesh;
        lastEvoNotice_.assign(curEvoNotice);
    }
    if (!ready && !liveGlobeActive && loaderRunning && evoRefreshDue) {
        if (loadProgress && !loadProgress->statusNotice.empty()) {
            setText("loading-status", escapeRml(loadProgress->statusNotice));
        } else {
            char lbuf[160];
            std::snprintf(lbuf, sizeof(lbuf), "Evolving Seed %llu (%s) &amp; atmosphere...",
                          static_cast<unsigned long long>(worldSeed), formatEpochLabel(worldAge).c_str());
            setText("loading-status", lbuf);
        }
        const float pct = loadProgress ? std::clamp(loadProgress->fraction * 100.0f, 0.0f, 100.0f) : 0.0f;
        char wbuf[24];
        std::snprintf(wbuf, sizeof(wbuf), "%.1f%%", pct);
        if (lastLoadingBarWidth_ != wbuf) {
            if (auto* fill = doc_->GetElementById("loading-bar-fill")) {
                fill->SetProperty("width", wbuf);
                lastLoadingBarWidth_ = wbuf;
            }
        }
        char etaBuf[40]{};
        if (loadProgress && loadProgress->etaSeconds >= 0.0) {
            const int totalSec = std::max(1, int(std::lround(loadProgress->etaSeconds)));
            if (totalSec >= 3600) {
                std::snprintf(etaBuf, sizeof(etaBuf), " · ~%dh %dm left", totalSec / 3600, (totalSec % 3600) / 60);
            } else if (totalSec >= 60) {
                std::snprintf(etaBuf, sizeof(etaBuf), " · ~%dm %02ds left", totalSec / 60, totalSec % 60);
            } else {
                std::snprintf(etaBuf, sizeof(etaBuf), " · ~%ds left", totalSec);
            }
        } else if (loadProgress && loadProgress->active && loadProgress->fraction < 0.90f) {
            std::snprintf(etaBuf, sizeof(etaBuf), " · estimating...");
        }
        char dbuf[200];
        if (loadProgress && !loadProgress->stage.empty()) {
            if (loadProgress->targetYears > 0.0 && loadProgress->fraction < 0.89f) {
                std::snprintf(dbuf, sizeof(dbuf), "%s · %s / %s (%.0f%%)%s",
                              escapeRml(loadProgress->stage).c_str(),
                              formatEpochLabel(loadProgress->currentYears).c_str(),
                              formatEpochLabel(loadProgress->targetYears).c_str(),
                              pct, etaBuf);
            } else {
                std::snprintf(dbuf, sizeof(dbuf), "%s (%.0f%%)%s",
                              escapeRml(loadProgress->stage).c_str(), pct, etaBuf);
            }
        } else {
            std::snprintf(dbuf, sizeof(dbuf), "Initializing (%.0f%%)", pct);
        }
        setText("loading-detail", dbuf);
    }
    if (!ready) {
        if (!liveGlobeActive) {
            hasDiagTarget_ = false;
        }
        if (evoRefreshDue) {
            if (startupMenu) {
                setText("menu-world-info", "Planetary Physics Sandbox · Select seed &amp; target age");
            } else {
                char mbuf[96];
                std::snprintf(mbuf, sizeof(mbuf), "Seed %llu · %s",
                              static_cast<unsigned long long>(worldSeed),
                              formatEpochLabel(loadProgress ? loadProgress->currentYears : worldAge).c_str());
                setText("menu-world-info", mbuf);
            }
            setText("btn-toggle-audio", audio.muted ? "Audio: Muted" : "Audio: On");
        }

        if (liveGlobeActive && !input.menuOpen) {
            constexpr double kRadToDeg = 180.0 / 3.14159265358979323846;
            const int lens = std::clamp(input.globeView.lens, 0, 7);
            const std::optional<derivean::planet::PlanetSummary> pSum = spherePlanet
                ? std::optional{derivean::planet::planetMeta(*spherePlanet)}
                : std::nullopt;
            const bool planetHasOcean = pSum && pSum->hasOcean;
            const bool magmaLegend = lens == 0 && !planetHasOcean
                && ((pSum && pSum->surfaceKelvin > 1200.0) || (loadProgress && !loadProgress->magmaOceanClosed));
            setText("globe-lens-hint", magmaLegend ? "Rock and exposed magma" : kLensHints[lens]);
            for (int l = 0; l < 8; ++l) {
                char lid[24];
                std::snprintf(lid, sizeof(lid), "btn-lens-%d", l);
                setActiveClass(lid, l == lens);
            }
            setActiveClass("btn-globe-proj", input.globeView.flatMap);
            setText("btn-globe-proj", input.globeView.flatMap ? "P 3D Globe" : "P Flat Map");
            setActiveClass("btn-evo-proj", input.globeView.flatMap);
            setText("btn-evo-proj", input.globeView.flatMap ? "3D Globe (P)" : "Flat Map (P)");
            setActiveClass("btn-globe-plates", input.globeView.showPlates);
            setVisible("globe-deformation-legend", input.globeView.showPlates);
            setActiveClass("btn-globe-grid", input.globeView.showGrid);
            setActiveClass("btn-globe-unlit", input.globeView.unlit);

            const int legend = magmaLegend ? int(std::size(kLensLegends)) : lens;
            if (legend != lastLegendLens_) {
                lastLegendLens_ = legend;
                const auto& leg = magmaLegend ? kMagmaLegend : kLensLegends[lens];
                for (int s = 0; s < 6; ++s) {
                    char sid[24];
                    std::snprintf(sid, sizeof(sid), "globe-leg-%d", s);
                    if (auto* el = doc_->GetElementById(sid)) el->SetProperty("background-color", leg.colors[s]);
                }
                setText("globe-leg-t0", leg.ticks[0]);
                setText("globe-leg-t1", leg.ticks[1]);
                setText("globe-leg-t2", leg.ticks[2]);
            }

            const float aspect = float(std::max(pxW, 1u)) / float(std::max(pxH, 1u));
            std::optional<derivean::geometry::Vec3> hit;
            if (input.globeMouseX >= 0.0f && input.globeMouseX <= 1.0f
                && input.globeMouseY >= 0.0f && input.globeMouseY <= 1.0f) {
                hit = derivean::render::GlobeRenderer::raycast(input.globeMouseX, input.globeMouseY, aspect, input.globeView);
            }
            if (hit && spherePlanet && pSum) {
                setText("globe-subject", "CURSOR");
                const derivean::geometry::Vec3 dir = *hit;
                const double gLat = std::asin(std::clamp(dir.z, -1.0, 1.0)) * kRadToDeg;
                const double gLon = std::atan2(dir.y, dir.x) * kRadToDeg;
                const double dirDiff = std::abs(dir.x - lastHoverDir_.x)
                                     + std::abs(dir.y - lastHoverDir_.y)
                                     + std::abs(dir.z - lastHoverDir_.z);
                if (!hasHoverTerrain_ || lastHoverSeed_ != pSum->seed
                    || lastHoverTime_ != pSum->ageYears || dirDiff > 1e-5) {
                    if (lastHoverSeed_ != pSum->seed) globeHoverHint_ = {};
                    const auto col = derivean::planet::samplePlanetTerrain(*spherePlanet, dir, &globeHoverHint_, 25000.0);
                    lastHoverElevAsl_ = planetHasOcean ? (col.ground - pSum->seaLevel) : col.ground;
                    lastHoverSurfName_ = derivean::terrain::marineSurface(col) > col.ground
                        ? (col.marinePool ? "Inland sea" : "Ocean")
                        : derivean::materialInfo(col.surface).name.data();
                    lastHoverSeed_ = pSum->seed;
                    lastHoverTime_ = pSum->ageYears;
                    lastHoverDir_ = dir;
                    hasHoverTerrain_ = true;
                }
                char gbuf[256];
                std::snprintf(gbuf, sizeof(gbuf),
                              "Pos: %.2f°%c %.2f°%c<br/>"
                              "Elev: %+.0f %s (%s)<br/>"
                              "Epoch: %s",
                              std::abs(gLat), gLat >= 0.0 ? 'N' : 'S',
                              std::abs(gLon), gLon >= 0.0 ? 'E' : 'W',
                              lastHoverElevAsl_, planetHasOcean ? "m ASL" : "m", lastHoverSurfName_,
                              formatEpochLabel(pSum->ageYears).c_str());
                setText("globe-readout", gbuf);
                hasDiagTarget_ = true;
                lastDiagSeed_ = pSum->seed;
                lastDiagAge_ = pSum->ageYears;
                lastDiagLat_ = gLat;
                lastDiagLon_ = gLon;
            } else {
                setText("globe-subject", "ORBIT");
                setText("globe-readout",
                        loadProgress && loadProgress->phase == LoaderPhase::PausedOnGlobe
                            ? "Hover globe to inspect.<br/>Click any point to land there."
                            : "Hover globe to inspect.<br/>Press Space to pause &amp; choose landing site.");
                if (spherePlanet && pSum) {
                    if (!hasDiagTarget_ || lastDiagSeed_ != pSum->seed) {
                        lastDiagLat_ = 0.0;
                        lastDiagLon_ = 0.0;
                    }
                    hasDiagTarget_ = true;
                    lastDiagSeed_ = pSum->seed;
                    lastDiagAge_ = pSum->ageYears;
                }
            }
            if (evoRefreshDue) {
                updatePlanetaryEvents(spherePlanet);
                if (showEvoBar) updateEvolutionBar(loadProgress, worldSeed);
            }
        }
    }

    const bool inspectRising = input.showInspect && !wasInspectOpen_;
    wasInspectOpen_ = input.showInspect;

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
        hasDiagTarget_ = true;
        lastDiagSeed_ = worldSeed;
        lastDiagAge_ = worldAge;
        lastDiagLat_ = lat;
        lastDiagLon_ = lon;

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

        std::snprintf(buf, sizeof(buf), "Seed %llu · %s",
                      static_cast<unsigned long long>(worldSeed), formatEpochLabel(worldAge).c_str());
        setText("menu-world-info", buf);
        setText("btn-toggle-audio", audio.muted ? "Audio: Muted" : "Audio: On");
        updateGlobalEventAlerts(*frame);

        if (input.globeOpen) {
            updatePlanetaryEvents(spherePlanet);
            if (showEvoBar) updateEvolutionBar(loadProgress, worldSeed);
            setText("globe-time-rate", formatTimeRate(input.timeRate));
            char geologicalAge[64];
            if (input.geologicalTarget) {
                std::snprintf(geologicalAge, sizeof(geologicalAge), "%.7g → %.7g Myr",
                              worldAge * 1.0e-6, *input.geologicalTarget * 1.0e-6);
            } else {
                std::snprintf(geologicalAge, sizeof(geologicalAge), "%.7g Myr", worldAge * 1.0e-6);
            }
            setText("globe-geological-age", geologicalAge);
            setVisible("globe-geological-fine", worldAge < 5.0e6);
            setVisible("globe-geological-error", input.geologicalLoadFailed);
            setActiveClass("btn-rate-0", input.timeRate <= 0.001);
            setActiveClass("btn-rate-1", input.timeRate > 0.001);
            const int lens = std::clamp(input.globeView.lens, 0, 7);
            const std::optional<derivean::planet::PlanetSummary> pSum = spherePlanet
                ? std::optional{derivean::planet::planetMeta(*spherePlanet)}
                : std::nullopt;
            const bool magmaLegend = lens == 0 && !frameHasOcean && (worldAge < 5.0e6 || (pSum && pSum->surfaceKelvin > 1200.0));
            setText("globe-lens-hint", magmaLegend ? "Rock and exposed magma" : kLensHints[lens]);
            for (int l = 0; l < 8; ++l) {
                char lid[24];
                std::snprintf(lid, sizeof(lid), "btn-lens-%d", l);
                setActiveClass(lid, l == lens);
            }
            setActiveClass("btn-globe-proj", input.globeView.flatMap);
            setText("btn-globe-proj", input.globeView.flatMap ? "P 3D Globe" : "P Flat Map");
            setActiveClass("btn-player-proj", input.globeView.flatMap);
            setText("btn-player-proj", input.globeView.flatMap ? "P 3D Globe" : "P Flat Map");
            setActiveClass("btn-player-grid", input.globeView.showGrid);
            setActiveClass("btn-player-scale", input.globeView.showScale);
            setActiveClass("btn-evo-proj", input.globeView.flatMap);
            setText("btn-evo-proj", input.globeView.flatMap ? "3D Globe (P)" : "Flat Map (P)");
            setActiveClass("btn-globe-plates", input.globeView.showPlates);
            setVisible("globe-deformation-legend", input.globeView.showPlates);
            setActiveClass("btn-globe-pins", input.globeView.showWeatherPins);
            setActiveClass("btn-globe-scale", input.globeView.showScale);
            setActiveClass("btn-globe-grid", input.globeView.showGrid);
            setActiveClass("btn-globe-unlit", input.globeView.unlit);

            const int legend = magmaLegend ? int(std::size(kLensLegends)) : lens;
            if (legend != lastLegendLens_) {
                lastLegendLens_ = legend;
                const auto& leg = magmaLegend ? kMagmaLegend : kLensLegends[lens];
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

            // Central 3-segment geodesic scale bar (supports both 3D orbital globe and 2:1 flat map).
            const float aspect = float(std::max(pxW, 1u)) / float(std::max(pxH, 1u));
            if (input.globeView.showScale) {
                static constexpr double kScaleStepsKm[] = {
                    0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 25.0, 50.0, 100.0, 200.0, 250.0, 500.0, 1000.0, 1500.0, 2000.0
                };
                const double dist = std::clamp(double(input.globeView.distance), 1.18, 5.5);
                const glm::vec2 fScale = derivean::render::GlobeRenderer::flatMapScale(aspect, input.globeView);
                const double flatLatCos = std::max(0.15, std::cos(double(input.globeView.flatCenterLat)));
                constexpr double kTwoPiD = 6.28318530717958647692;
                const double maxBarDp = std::min(340.0, dpW * 0.34);
                const double minBarDp = std::min(140.0, maxBarDp * 0.5);
                double chosenKm = kScaleStepsKm[0];
                double barDp = 0.0;
                for (double stepKm : kScaleStepsKm) {
                    double widthDp = 0.0;
                    if (input.globeView.flatMap) {
                        widthDp = (3.0 * stepKm / (kTwoPiD * radiusKm * flatLatCos)) * (double(fScale.x) * dpW);
                    } else {
                        const double halfAng = (1.5 * stepKm) / radiusKm;
                        if (halfAng > 0.52) break;
                        const double zView = dist - std::cos(halfAng);
                        if (zView <= 0.05) break;
                        widthDp = (std::sin(halfAng) / (zView * double(derivean::render::GlobeRenderer::kTanHalfFov))) * dpH;
                    }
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
                weatherDigest_ = analyzeGlobalWeather(*wxPtr, activeStorms, frame->calendar.seconds, activeEvents, activeImpacts);
                weatherDigestDirty_ = false;
                lastDigestSec_ = now;
            }

            const derivean::geometry::Vec3 playerDir{frame->sphere.up[0], frame->sphere.up[1], frame->sphere.up[2]};
            updateVolcanoInspector(*frame, spherePlanet, input, aspect, dpW, dpH);
            std::optional<derivean::geometry::Vec3> hit;
            if (input.globeMouseX >= 0.0f && input.globeMouseX <= 1.0f && input.globeMouseY >= 0.0f && input.globeMouseY <= 1.0f) {
                hit = derivean::render::GlobeRenderer::raycast(input.globeMouseX, input.globeMouseY, aspect, input.globeView);
            }
            const bool hovered = hit.has_value();
            const derivean::geometry::Vec3 dir = hovered ? *hit : playerDir;
            setText("globe-subject", hovered ? "CURSOR" : "PLAYER");

            const double gLat = std::asin(std::clamp(dir.z, -1.0, 1.0)) * kRadToDeg;
            const double gLon = std::atan2(dir.y, dir.x) * kRadToDeg;
            hasDiagTarget_ = true;
            lastDiagSeed_ = (spherePlanet && pSum) ? pSum->seed : worldSeed;
            lastDiagAge_ = (spherePlanet && pSum) ? pSum->ageYears : worldAge;
            lastDiagLat_ = gLat;
            lastDiagLon_ = gLon;
            double gElevAsl = alt;
            const char* surfName = "Terrain";
            bool globeHasOcean = frameHasOcean;
            if (spherePlanet && pSum) {
                globeHasOcean = pSum->hasOcean;
                const double dirDiff = std::abs(dir.x - lastHoverDir_.x)
                                     + std::abs(dir.y - lastHoverDir_.y)
                                     + std::abs(dir.z - lastHoverDir_.z);
                if (!hasHoverTerrain_ || lastHoverSeed_ != pSum->seed
                    || lastHoverTime_ != pSum->ageYears || dirDiff > 1e-5) {
                    if (lastHoverSeed_ != pSum->seed) globeHoverHint_ = {};
                    const auto col = derivean::planet::samplePlanetTerrain(*spherePlanet, dir, &globeHoverHint_, 25000.0);
                    lastHoverElevAsl_ = globeHasOcean ? (col.ground - pSum->seaLevel) : col.ground;
                    lastHoverSurfName_ = derivean::terrain::marineSurface(col) > col.ground
                        ? (col.marinePool ? "Inland sea" : "Ocean")
                        : derivean::materialInfo(col.surface).name.data();
                    lastHoverSeed_ = pSum->seed;
                    lastHoverTime_ = pSum->ageYears;
                    lastHoverDir_ = dir;
                    hasHoverTerrain_ = true;
                }
                gElevAsl = lastHoverElevAsl_;
                surfName = lastHoverSurfName_;
            }
            DecodedWeatherPoint dw{};
            if (wxPtr) dw = sampleGlobalWeatherPoint(*wxPtr, dir);
            char gbuf[640];
            if (!inspectorMode) {
                // Clean, player-appropriate map readout (position, elevation/surface, realistic weather).
                const char* skyLabel = dw.precipMmH > 0.2f
                    ? (dw.tempC <= 0.5f ? "Snowing" : "Raining")
                    : (dw.cloud > 0.78f ? "Overcast" : (dw.cloud > 0.38f ? "Partly Cloudy" : "Clear"));
                if (wxPtr) {
                    std::snprintf(gbuf, sizeof(gbuf),
                                  "Pos: %.2f°%c %.2f°%c<br/>"
                                  "Elev: %+.0f %s (%s)<br/>"
                                  "Sky: %s · %.1f°C<br/>"
                                  "Wind: %.1f m/s",
                                  std::abs(gLat), gLat >= 0.0 ? 'N' : 'S',
                                  std::abs(gLon), gLon >= 0.0 ? 'E' : 'W',
                                  gElevAsl, globeHasOcean ? "m ASL" : "m", surfName,
                                  skyLabel, dw.tempC, dw.windMs);
                } else {
                    std::snprintf(gbuf, sizeof(gbuf),
                                  "Pos: %.2f°%c %.2f°%c<br/>"
                                  "Elev: %+.0f %s (%s)",
                                  std::abs(gLat), gLat >= 0.0 ? 'N' : 'S',
                                  std::abs(gLon), gLon >= 0.0 ? 'E' : 'W',
                                  gElevAsl, globeHasOcean ? "m ASL" : "m", surfName);
                }
                setText("globe-readout", gbuf);
            } else {
                const WeatherMarker* nearestMk = nullptr;
                double nearestKm = 0.0;
                const char* phenom = classifyWeatherPhenomenon(dw, weatherDigest_, dir, radiusKm, &nearestMk, &nearestKm);
                char nearBuf[64] = "None";
                if (nearestMk) {
                    std::snprintf(nearBuf, sizeof(nearBuf), "%s (%.0f km)", nearestMk->badge.c_str(), nearestKm);
                }
                char pressure[24];
                formatPressure(pressure, sizeof(pressure), dw.presHpa);
                std::snprintf(gbuf, sizeof(gbuf),
                              "Pos: %.2f°%c %.2f°%c<br/>"
                              "Elev: %+.0f %s (%s)<br/>"
                              "Wx: %s<br/>"
                              "Temp: %.1f°C · RH: %.0f%%<br/>"
                              "Wind: %.1f m/s · %s<br/>"
                              "Cloud: %.0f%% · Precip: %.1f mm/h<br/>"
                              "Nearest: %s",
                              std::abs(gLat), gLat >= 0.0 ? 'N' : 'S',
                              std::abs(gLon), gLon >= 0.0 ? 'E' : 'W',
                              gElevAsl, globeHasOcean ? "m ASL" : "m", surfName,
                              phenom,
                              dw.tempC, dw.rh * 100.0f,
                              dw.windMs, pressure,
                              dw.cloud * 100.0f, dw.precipMmH,
                              nearBuf);
                setText("globe-readout", gbuf);

                // Global Weather Overview summary & interactive storm/precip tracker.
                setActiveClass("btn-wx-all", wxFilter_ == 0);
                setActiveClass("btn-wx-severe", wxFilter_ == 1);
                setActiveClass("btn-wx-precip", wxFilter_ == 2);
                formatPressure(pressure, sizeof(pressure), weatherDigest_.minPresHpa);
                char sbuf[256];
                std::snprintf(sbuf, sizeof(sbuf),
                              "Hurr %d · Torn %d · EQ %d · Volc %d · Imp %d<br/>"
                              "Rain %.0f%% · Snow %.0f%% · %.0f m/s · %s",
                              weatherDigest_.hurricanes, weatherDigest_.tornadoes,
                              weatherDigest_.earthquakes, weatherDigest_.eruptions,
                              weatherDigest_.impacts,
                              weatherDigest_.rainPct, weatherDigest_.snowPct,
                              weatherDigest_.maxWindMs, pressure);
                setText("globe-wx-summary", sbuf);

                auto matchesFilter = [this](WeatherMarkerKind k) {
                    if (wxFilter_ == 1) return isSevereWeatherMarker(k);
                    if (wxFilter_ == 2) return !isSevereWeatherMarker(k);
                    return true;
                };
                int rowIdx = 0;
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
                for (; rowIdx < 6; ++rowIdx) {
                    trackerHasTarget_[rowIdx] = false;
                    char rid[28];
                    std::snprintf(rid, sizeof(rid), "globe-wx-row-%d", rowIdx);
                    setVisible(rid, false);
                }

                // Live projected weather pins over the visible globe or flat map (click-through to teleport).
                if (!input.globeVolcanoes && input.globeView.showWeatherPins) {
                    struct PlacedPin { float x; float y; };
                    PlacedPin placed[16]{};
                    int pinIdx = 0;
                    for (const auto& m : weatherDigest_.markers) {
                        if (pinIdx >= 16) break;
                        if (!matchesFilter(m.kind)) continue;
                        if (lens != 6 && wxFilter_ == 0 && !isSevereWeatherMarker(m.kind)) continue;
                        const auto proj = derivean::render::GlobeRenderer::project(m.center, aspect, input.globeView);
                        if (!proj.visible) continue;
                        const float px = float(proj.normX * dpW);
                        const float py = float(proj.normY * dpH);
                        const float halfW = float(m.pinLabel.size()) * 3.15f + 8.0f;
                        const float minLeft = input.globeView.flatMap ? (320.0f + halfW) : (56.0f + halfW);
                        if (px < minLeft || px + halfW > float(dpW) - 320.0f || py < 68.0f || py > float(dpH) - 54.0f) continue;

                        bool overlaps = false;
                        for (int j = 0; j < pinIdx; ++j) {
                            if (std::abs(px - placed[j].x) < 92.0f && std::abs(py - placed[j].y) < 22.0f) {
                                overlaps = true;
                                break;
                            }
                        }
                        if (overlaps) continue;
                        placed[pinIdx] = {px, py};

                        char pid[24], lbuf[24], tbuf[24], mlbuf[24];
                        std::snprintf(pid, sizeof(pid), "globe-pin-%d", pinIdx);
                        setVisible(pid, true);
                        setText(pid, m.pinLabel);
                        setClassAttr(pid, std::string("globe-pin ") + weatherMarkerPinClass(m.kind));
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
                    }
                    for (; pinIdx < 16; ++pinIdx) {
                        char pid[24];
                        std::snprintf(pid, sizeof(pid), "globe-pin-%d", pinIdx);
                        setVisible(pid, false);
                    }
                }
            }
        }

        if (input.showInspect && !input.globeOpen && !input.menuOpen && inspection) {
            setText("inspect-body", formatInspectionRml(*inspection) + "<br/><br/>Volcano forecasts in Inspector (I → V)");
        }

        if (input.showPerf) {
            const double sunDeg = std::asin(std::clamp(frame->sun[1], -1.0, 1.0)) * kRadToDeg;
            const double moonDeg = std::asin(std::clamp(frame->moon[1], -1.0, 1.0)) * kRadToDeg;
            char pbuf[720];
            std::snprintf(pbuf, sizeof(pbuf),
                          "FPS: %.0f (%.2f ms)<br/>"
                          "Engine tick: %.2f ms (Wave: %.2f / %.2f ms)<br/>"
                          "GPU driver: %s<br/>"
                          "Terrain faces: %llu | Water: %llu (fill %.2fx)<br/>"
                          "Draws: %u | Exp: %.2f | SkyL: %.3f<br/>"
                          "Sun: %+.1f° | Moon: %+.1f° (%.0f%%)<br/>"
                          "Audio: %s (%zu clips, %u voices, %u thunder)<br/>"
                          "Pending chunks: %zu | cubes: %zu<br/>"
                          "Volcanic flow samples: %zu%s",
                          fps, frameMs, frame->nativeMs, frame->waveStepMs, frame->waveMeshMs, diag.gpuDriver,
                          static_cast<unsigned long long>(diag.terrainFaces),
                          static_cast<unsigned long long>(diag.waterFaces),
                          diag.batchFillRatio,
                          diag.drawCalls, diag.exposure, diag.skyLuminance,
                          sunDeg, moonDeg, frame->celestial.moonIllumination * 100.0,
                          audio.muted ? "MUTED" : (audio.deviceOpen ? "LIVE" : "SILENT"),
                          audio.loadedClips, audio.activeOneShots, audio.pendingThunders,
                          frame->pendingChunks, frame->pendingCubes, frame->volcanicFlows.size(),
                          frame->volcanicFlowsReady ? "" : " · Catching up");
            setText("perf-body", pbuf);
        }
    }

    if (copyToastUntilSec_ > 0.0) {
        if (now >= copyToastUntilSec_) {
            copyToastUntilSec_ = -1.0;
            setText("btn-copy-locator", "Copy Terra (F8)");
        }
    }
    ctx_->Update();
}

std::string GameUi::copyDiagnosticLocator() {
    if (!hasDiagTarget_) return {};
    const std::string ckpt = callbacks_.onFindNearestCheckpoint
        ? callbacks_.onFindNearestCheckpoint(lastDiagSeed_, lastDiagAge_) : std::string{};
    const std::string out = formatDiagnosticLocator(lastDiagSeed_, lastDiagAge_, lastDiagLat_, lastDiagLon_, ckpt);
    SDL_SetClipboardText(out.c_str());
    copyToastUntilSec_ = double(SDL_GetTicksNS()) * 1e-9 + 1.5;
    if (doc_) setText("btn-copy-locator", "Copied!");
    return out;
}

void GameUi::render(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* swapchain, uint32_t pxW, uint32_t pxH) {
    if (!ctx_) return;
    renderer_.beginRecord(pxW, pxH);
    ctx_->Render();
    renderer_.flushAndDraw(cmd, swapchain);
}

} // namespace derivean::app
