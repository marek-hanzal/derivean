#pragma once

#include <SDL3/SDL_video.h>

namespace derivean::render::device {

// Live display and window HDR headroom and SDR white-level metrics queried via public SDL3 properties.
struct DisplayHdrProperties {
    SDL_DisplayID displayIdentifier = 0U;
    bool displayHdrEnabled = false;
    bool windowHdrEnabled = false;
    float sdrWhiteLevelLinear = 1.0f;
    float hdrHeadroomLinear = 1.0f;
    bool detectedFromOperatingSystem = false;

    bool operator==(const DisplayHdrProperties&) const = default;
};

} // namespace derivean::render::device
