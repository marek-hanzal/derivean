#pragma once

#include "material/definition/Peridotite.hpp"

namespace derivean::material::definition {

inline constexpr MaterialDefinition Eclogite = [] {
    // Dense-rock mechanical proxy. Bulk density follows Jain et al. (2019),
    // section 2.3 (credits/planet.md).
    auto material = Peridotite;
    material.name = "Eclogite";
    material.origin = Origin::Metamorphic;
    material.color = 0x647843;
    material.density = 3490.0f;
    return material;
}();

} // namespace derivean::material::definition
