#pragma once

#include <SDL3/SDL_video.h>

namespace derivean::render::device {

// Live display refresh-rate metrics queried from the operating system display hosting the window.
struct DisplayRefreshMetrics {
    SDL_DisplayID displayIdentifier = 0U;
    double refreshRateHertz = 60.0;
    int refreshRateNumerator = 0;
    int refreshRateDenominator = 0;
    bool detectedFromOperatingSystem = false;
    bool highRefreshRateCapable = false;

    bool operator==(const DisplayRefreshMetrics&) const = default;
};

} // namespace derivean::render::device
