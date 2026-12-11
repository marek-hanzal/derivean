#pragma once

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"

#include <SDL3/SDL_keycode.h>

#include <bitset>
#include <cstdint>
#include <limits>

namespace derivean::application {

struct PlanetSurfaceInput {
    std::bitset<SDL_SCANCODE_COUNT> heldKeys{};
    bool running = true;
    bool lookCaptured = false;
    bool recaptureAfterInspection = false;
    bool showVoxelGrid = true;
    bool jump = false;
    bool movementBlocksAdvance = false;
    bool teleportRequested = false;
    SDL_Keymod heldModifiers = SDL_KMOD_NONE;
    double cruiseMetersPerSecond = engine::surfaceExplorer::flightMetersPerSecond;
    std::uint64_t lastSpaceAtNanoseconds = std::numeric_limits<std::uint64_t>::max();
};

} // namespace derivean::application
