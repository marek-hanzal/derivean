#pragma once

#include "material/definition/Clay.hpp"

namespace derivean::material::definition {

inline constexpr MaterialDefinition BakedEarth = [] {
    auto material = Clay;
    material.name = "BakedEarth";
    material.origin = Origin::Metamorphic;
    material.color = 0x98513a;
    material.compressiveStrength = 9.0f;
    material.cohesion = 1200.0f;
    material.porosity = 0.25f;
    return material;
}();

} // namespace derivean::material::definition
