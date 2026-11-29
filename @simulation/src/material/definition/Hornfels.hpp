#pragma once

#include "material/definition/Shale.hpp"

namespace derivean::sim::definition {

inline constexpr MaterialDefinition Hornfels = [] {
    auto material = Shale;
    material.name = "Hornfels";
    material.origin = Origin::Metamorphic;
    material.color = 0x454044;
    material.compressiveStrength = 95.0f;
    material.cohesion = 12000.0f;
    material.bedding = 0.0f;
    material.porosity = 0.025f;
    return material;
}();

} // namespace derivean::sim::definition
