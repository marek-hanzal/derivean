#pragma once

#include "calendar/fn/DayTimeClock.hpp"
#include "game/type/Command.hpp"
#include "game/type/Frame.hpp"
#include "map/service/GlobeRenderer.hpp"
#include "sky/fn/SkyLight.hpp"

#include <SDL3/SDL.h>

#include <optional>

namespace derivean::app {

enum class GlobeMode : uint8_t {
    Player = 0,    // M: clean player map/globe with realistic location info and click-to-teleport
    Inspector = 1, // I: full planetary inspector with lenses 1-8, geology/time/weather/volcano tools
};

struct InputState {
    float yaw{0.0f};
    float pitch{-0.035f};
    bool menuOpen{false};
    bool globeOpen{false};
    GlobeMode globeMode{GlobeMode::Inspector};
    bool globeVolcanoes{false};
    bool globeDragging{false};
    float globeDragStartX{};
    float globeDragStartY{};
    float globeMouseX{-1.0f};
    float globeMouseY{-1.0f};
    bool globeDragged{};
    bool globeCentreRequested{false};
    bool globeStopResumeRequested{false};
    std::optional<double> geologicalTarget;
    bool geologicalLoadFailed{};
    derivean::render::GlobeView globeView{};

    bool showPerf{false};
    bool showInspect{false};
    bool copyLocatorRequested{false};
    bool zoomHold{false};
    derivean::render::FlashlightMode flashlight{derivean::render::FlashlightMode::Off};

    int brushRadius{derivean::DefaultBrushRadius};
    derivean::BrushShape brushShape{derivean::BrushShape::Sphere};
    bool digHolding{false};
    double lastCutTimeSec{-1e9};
    double lastSpaceDownSec{-1e9};

    double timeRate{1.0}; // strictly 0.0 (paused) or 1.0 (real-time; no live speed-up)
    double queuedTimeJump{0.0};
    std::optional<double> queuedCalendarTarget;
    std::optional<derivean::geometry::Vec3> queuedTeleportSphere;
    std::optional<derivean::geometry::Vec3> queuedLandingSphere;
    bool queuedFlyToggle{false};
    bool queuedJump{false};
    bool queuedDig{false};
    bool queuedPlace{false};
    bool queuedTeleportAim{false};

    bool hasBasis{false};
    derivean::Position lastEast{1.0, 0.0, 0.0};
    derivean::Position lastSouth{0.0, -1.0, 0.0};
    bool quitRequested{false};
};

// Processes one SDL3 event (mouse look, double-tap Space flight, wheel brush size, globe orbit/teleport/land, hotkeys).
void handleInputEvent(InputState& in, const SDL_Event& ev, SDL_Window* window,
                      bool overUi = false, bool worldActive = true, bool canLandOnGlobe = false,
                      bool canCloseMenu = true);

// Polls continuous keyboard state and emits one authoritative `@engine::Command` matching original WorldControls 1:1.
// `dt` is the bounded physics step; optional `calendarDt` supplies the exact 1x wall-clock Day-Time delta.
// When `closeActiveCalendar` is true (active -> pause/menu/globe transition), `calendarDt` is routed into
// `Command::calendarCloseout` so the final active interval is preserved while controls/physics pause.
derivean::Command buildEngineCommand(InputState& in, double dt, bool flying,
                                     std::optional<double> calendarDt = std::nullopt,
                                     bool closeActiveCalendar = false);
derivean::Command buildEngineCommand(InputState& in, const FrameTimeSlice& slice, bool flying);

// Projects observer yaw smoothly across ENU tangent basis changes (polar parallel transport & globe teleport; DREV-034).
float reprojectYaw(float yaw, const derivean::Position& prevEast, const derivean::Position& prevSouth,
                   const derivean::Position& nextEast, const derivean::Position& nextSouth);

// Updates yaw & cached ENU basis from the latest `@engine::Frame`.
void syncInputBasis(InputState& in, const derivean::SphereFrame& sphere);

// Computes effective vertical FOV (smoothly supports telephoto binoculars zoom).
float targetFovDeg(const InputState& in);

} // namespace derivean::app
