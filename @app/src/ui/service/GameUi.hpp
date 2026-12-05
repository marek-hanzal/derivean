#pragma once

#include "game/type/Frame.hpp"
#include "game/type/Game.hpp"
#include "input/type/InputState.hpp"
#include "runtime/service/WorldLoader.hpp"
#include "scene/type/AcousticState.hpp"
#include "service/WorldRenderer.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "ui/fn/GlobeWeatherSummary.hpp"
#include "ui/fn/InspectFormat.hpp"
#include "ui/fn/WorldInputParse.hpp"
#include "ui/service/RmlGpuBackend.hpp"

#include <RmlUi/Core.h>
#include <SDL3/SDL.h>

#include <array>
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
    std::function<void(uint64_t, double)> onBuildWorld;
    std::function<void(uint64_t, double)> onResumeSavedWorld;
    std::function<std::vector<SavedWorldInfo>()> onQuerySavedWorlds;
    std::function<void(double)> onJumpToSeasonDay;
    std::function<void(double)> onTimeJump;
    std::function<void(double)> onGeologicalStep;
    std::function<void(double)> onSetTimeRate;
    std::function<void()> onToggleMute;
    std::function<void()> onQuit;
    std::function<void(int)> onSetGlobeLens;
    std::function<void()> onToggleGlobePlates;
    std::function<void()> onToggleGlobePins;
    std::function<void()> onToggleGlobeScale;
    std::function<void()> onToggleGlobeGrid;
    std::function<void()> onToggleGlobeUnlit;
    std::function<void()> onToggleGlobeProjection;
    std::function<void()> onToggleGlobeMode;
    std::function<void()> onToggleGlobeVolcanoes;
    std::function<void(double)> onJumpToEruption;
    std::function<void()> onGlobeCentre;
    std::function<void(derivean::geometry::Vec3)> onFocusGlobeTarget;
    std::function<void(derivean::geometry::Vec3)> onTeleportGlobeTarget;
    std::function<void()> onStopEvolution;
    std::function<void()> onResumeEvolution;
    std::function<void(double)> onStepEvolutionAge;
    std::function<void()> onLandAuto;
    std::function<std::string(uint64_t, double)> onFindNearestCheckpoint;
};

// Manages the embedded RmlUi HUD, loading overlay, F3 diagnostics, and Pause/World/Clock menu.
class GameUi {
public:
    bool init(SDL_GPUDevice* device, SDL_GPUTextureFormat swapchainFormat, uint32_t pxW, uint32_t pxH,
              float pixelScale, UiCallbacks callbacks);
    void destroy();

    // Returns true when the UI owns the pointer event.
    bool handleEvent(const SDL_Event& ev, float pixelScale);
    void update(const derivean::Frame* frame, const derivean::planet::Planet* spherePlanet,
                const std::vector<derivean::weather::StormCell>* activeStorms,
                const std::vector<derivean::seismology::GeoEvent>* activeEvents,
                const std::vector<derivean::impacts::ImpactEvent>* activeImpacts,
                const derivean::Inspection* inspection,
                const InputState& input,
                const derivean::render::RenderDiagnostics& diag,
                const derivean::audio::AudioStats& audio,
                uint64_t worldSeed, double worldAge, float fps, float frameMs,
                uint32_t pxW, uint32_t pxH, float pixelScale,
                const LoadProgress* loadProgress = nullptr,
                bool hasPlanetMesh = false);
    void render(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* swapchain, uint32_t pxW, uint32_t pxH);

    // Formats and copies a single-line `terra probe` diagnostic locator to the system clipboard.
    std::string copyDiagnosticLocator();

private:
    class EventFnListener final : public Rml::EventListener {
    public:
        explicit EventFnListener(std::function<void(Rml::Event&)> fn) : fn_(std::move(fn)) {}
        void ProcessEvent(Rml::Event& ev) override { if (fn_) fn_(ev); }
    private:
        std::function<void(Rml::Event&)> fn_;
    };

    void bindClick(const char* id, std::function<void()> fn);
    void bindEnter(const char* id, std::function<void()> fn);
    void bindChange(const char* id, std::function<void()> fn);
    void setInputValue(const char* id, const std::string& val);
    std::string getInputValue(const char* id) const;
    void applyAgePreset(double ageYears);
    void updateAgePresetButtons(double ageYears);
    void syncWorldFormErrors();
    void refreshSavedWorlds();
    void submitWorldInputs();
    void setText(const char* id, const std::string& text);
    void setVisible(const char* id, bool visible);
    void setClassAttr(const char* id, const std::string& cls);
    void setActiveClass(const char* id, bool active);
    void setInvalidClass(const char* id, bool invalid);
    void bindVolcanoInspector();
    void updateVolcanoInspector(const derivean::Frame& frame, const derivean::planet::Planet* planet,
                                const InputState& input, float aspect, double widthDp, double heightDp);
    void selectVolcano(int step);
    void updateEvolutionBar(const LoadProgress* loadProgress, uint64_t worldSeed);
    void updatePlanetaryEvents(const derivean::planet::Planet* planet);
    void updateGlobalEventAlerts(const derivean::Frame& frame);

    struct PinPos { float x{-1e6f}; float y{-1e6f}; float halfW{-1.0f}; };

    RmlSdlSystem sys_;
    RmlEmbeddedFiles files_;
    RmlGpuRenderer renderer_;
    Rml::Context* ctx_{};
    Rml::ElementDocument* doc_{};
    bool rmlInitialised_{false};
    std::vector<std::unique_ptr<EventFnListener>> listeners_;
    std::unordered_map<std::string, std::string> textCache_;
    std::unordered_map<std::string, std::string> classCache_;
    std::unordered_map<std::string, bool> activeCache_;
    std::unordered_map<std::string, bool> invalidCache_;
    std::unordered_map<std::string, bool> visCache_;
    std::array<PinPos, 16> pinPosCache_{};
    double lastScaleBarDp_{-1.0};
    bool hasHoverTerrain_{false};
    uint64_t lastHoverSeed_{0};
    double lastHoverTime_{-1.0};
    derivean::geometry::Vec3 lastHoverDir_{0.0, 0.0, 1.0};
    derivean::planet::QueryHint globeHoverHint_{};
    double lastHoverElevAsl_{0.0};
    const char* lastHoverSurfName_{"Terrain"};
    std::optional<derivean::GlobalWeatherMap> cachedWeather_;
    GlobalWeatherDigest weatherDigest_{};
    bool weatherDigestDirty_{true};
    double lastDigestSec_{-1e9};
    int wxFilter_{0}; // 0=All, 1=Severe, 2=Precip
    int lastLegendLens_{-1};
    std::array<derivean::geometry::Vec3, 6> trackerTargets_{};
    std::array<bool, 6> trackerHasTarget_{};
    std::array<derivean::geometry::Vec3, 6> eventTargets_{};
    std::array<bool, 6> eventHasTarget_{};
    std::array<double, 10> evoStepYears_{};
    std::vector<derivean::volcanism::VolcanicForecast> volcanoes_;
    std::optional<derivean::geometry::Vec3> selectedVent_;
    std::optional<double> selectedEruptionStart_;
    int32_t selectedVentCell_{-1};
    uint64_t volcanoSeed_{};
    double volcanoEpoch_{-1.0};
    bool wasVolcanoInspectorOpen_{};
    WorldFormState worldForm_{};
    bool wasMenuOpen_{false};
    bool lastStartupMode_{false};
    bool wasInspectOpen_{false};
    std::array<SavedWorldInfo, 6> savedWorlds_{};
    size_t savedWorldCount_{0};
    UiCallbacks callbacks_{};

    uint32_t lastW_{};
    uint32_t lastH_{};
    float lastScale_{1.0f};
    double lastHudRefresh_{-1.0};
    double lastEvoRefresh_{-1.0};
    LoaderPhase lastEvoPhase_{LoaderPhase::Idle};
    bool lastEvoStopReq_{false};
    bool lastEvoHasMesh_{false};
    std::string lastEvoNotice_;
    std::string lastEvoBarWidth_;
    std::string lastLoadingBarWidth_;
    size_t lastEventCount_{0};
    uint64_t lastEventSeed_{0};
    uint64_t lastEventTailId_{0};
    double lastEventTailAge_{-1.0};
    bool hasDiagTarget_{false};
    uint64_t lastDiagSeed_{42};
    double lastDiagAge_{4.6e9};
    double lastDiagLat_{0.0};
    double lastDiagLon_{0.0};
    double copyToastUntilSec_{-1.0};
};

} // namespace derivean::app
