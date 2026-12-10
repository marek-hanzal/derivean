#pragma once

#include <cstdint>

namespace derivean::application {

enum class PlanetSessionStage : std::uint8_t {
    Generating = 0U,
    ChooseLanding = 1U,
    LivePlay = 2U,
    WorldMap = 3U,
    GenerationInspector = 4U,
};

} // namespace derivean::application
