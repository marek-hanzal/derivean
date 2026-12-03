#pragma once

#include <cstdint>

namespace derivean::petrology {

// Crustal basement classification derived from tectonic and magmatic origin.
enum class Basement : uint8_t {
    Primordial,   // mafic quench crust of the cooling body
    Oceanic,      // basalt made at a spreading contact
    Arc,          // andesite and granite added above a sinking plate
    Craton,       // old felsic gneiss and granite
    Orogen,       // rocks squeezed and heated in a collision
};

} // namespace derivean::petrology
