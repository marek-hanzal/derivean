#pragma once

#include "planet/schema/PlanetFrame.hpp"

#include <cstdint>
#include <memory>

namespace derivean::application {

struct PlanetPresentationState {
    std::shared_ptr<const PlanetFrame> prepared;
    std::shared_ptr<const PlanetFrame> submitted;
    bool planetVisible = false;
    std::uint64_t submittedFrameNumber = 0U;
};

} // namespace derivean::application
