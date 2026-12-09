#pragma once

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"

#include <SDL3/SDL_keycode.h>

#include <cstdint>
#include <limits>

namespace derivean::application {

struct PlanetSurfaceInput {
    bool running = true;
    bool lookCaptured = false;
    bool recaptureAfterInspection = false;
    bool showVoxelGrid = true;
    bool jump = false;
    bool teleportRequested = false;
    SDL_Keymod heldModifiers = SDL_KMOD_NONE;
    double cruiseMetersPerSecond = engine::surfaceExplorer::flightMetersPerSecond;
    std::uint64_t lastSpaceAtNanoseconds = std::numeric_limits<std::uint64_t>::max();
};

} // namespace derivean::application
