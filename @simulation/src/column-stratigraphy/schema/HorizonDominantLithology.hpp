#pragma once

#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

// Strictly physical, data-driven lithological classification derived solely from conserved constituent mass densities
// (zero named geological landforms or environments).
enum class HorizonDominantLithology : std::uint8_t {
    Empty = 0U,
    CrystallineMafic = 1U,
    CrystallineFelsic = 2U,
    CoarseClastic = 3U,
    FineClastic = 4U,
    Carbonate = 5U,
    Evaporite = 6U,
    MetallicIron = 7U,
};

} // namespace derivean::simulation::columnStratigraphy
