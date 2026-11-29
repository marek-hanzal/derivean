#pragma once

#include "game/type/Command.hpp"
#include "map/service/GlobeRenderer.hpp"
#include "sky/fn/SkyLight.hpp"

#include <SDL3/SDL.h>

#include <optional>

namespace derivean::app {

struct InputState {
    float yaw{0.0f};
    float pitch{-0.08f};
    bool menuOpen{false};
    bool globeOpen{false};
    bool globeDragging{false};
    float globeDragStartX{};
    float globeDragStartY{};
    bool globeDragged{};
    derivean::render::GlobeView globeView{};

    bool showPerf{false};
    bool plainShading{false};
    bool zoomToggle{false};
    bool zoomHold{false};
    derivean::render::FlashlightMode flashlight{derivean::render::FlashlightMode::Off};

    double timeRate{1.0};
    double queuedTimeJump{0.0};
    std::optional<derivean::sim::Vec3> queuedTeleportSphere;
    bool queuedFlyToggle{false};
    bool queuedDig{false};
    bool queuedPlace{false};
    bool queuedTeleportAim{false};
    bool hasBasis{false};
    derivean::Position lastEast{1.0, 0.0, 0.0};
    derivean::Position lastSouth{0.0, -1.0, 0.0};
    bool quitRequested{false};
};

// Projects observer yaw smoothly across ENU tangent basis changes (polar parallel transport & globe teleport; DREV-034).
float reprojectYaw(float yaw, const derivean::Position& prevEast, const derivean::Position& prevSouth,
                   const derivean::Position& nextEast, const derivean::Position& nextSouth);

// Updates yaw & cached ENU basis from the latest `@engine::Frame`.
void syncInputBasis(InputState& in, const derivean::SphereFrame& sphere);

// Processes one SDL3 event (mouse look, hotkeys, menu/cursor toggles).
void handleInputEvent(InputState& in, const SDL_Event& ev, SDL_Window* window);

// Polls continuous keyboard state and emits one authoritative `@engine::Command` for this tick.
derivean::Command buildEngineCommand(InputState& in, double dt);

// Computes effective vertical FOV (smoothly supports telephoto binoculars zoom).
float targetFovDeg(const InputState& in);

} // namespace derivean::app
