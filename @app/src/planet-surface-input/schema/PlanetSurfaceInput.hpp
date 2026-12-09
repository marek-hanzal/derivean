#pragma once

#include <cstdint>
#include <limits>

namespace derivean::application {

struct PlanetSurfaceInput {
    bool running = true;
    bool lookCaptured = false;
    bool jump = false;
    std::uint64_t lastSpaceAtNanoseconds = std::numeric_limits<std::uint64_t>::max();
};

} // namespace derivean::application
