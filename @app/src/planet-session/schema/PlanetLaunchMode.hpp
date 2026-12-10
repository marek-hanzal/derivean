#pragma once

#include <cstdint>

namespace derivean::application {

enum class PlanetLaunchMode : std::uint8_t {
    Player = 0U,
    GenerationInspector = 1U,
};

} // namespace derivean::application
