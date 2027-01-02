#pragma once

#include <cstdint>
#include <limits>
#include <string>

namespace derivean::render::interfaceBackend {

// Per-document dirty cache for the shared 4-column Surface Inspector overlay and projected 3D hit pin.
struct SurfaceInspectorOverlayCacheState {
    bool initialized = false;
    bool lastOverlayVisible = false;
    bool lastPinVisible = false;
    bool hasCachedReport = false;
    std::uint64_t lastReportRevision = 0U;
    std::string lastPinLabel{};
    double lastPinLeftLogical = std::numeric_limits<double>::quiet_NaN();
    double lastPinTopLogical = std::numeric_limits<double>::quiet_NaN();
    bool lastFlipTagLeft = false;
};

} // namespace derivean::render::interfaceBackend
