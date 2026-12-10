#pragma once

#include <cstdint>

namespace derivean::simulation::chronology {

enum class GeologicalEon : std::uint8_t {
    Hadean = 0U,
    Archean = 1U,
    Proterozoic = 2U,
    Phanerozoic = 3U,
};

} // namespace derivean::simulation::chronology
