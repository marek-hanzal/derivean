#pragma once

#include "material/definition/Peridotite.hpp"
#include "sphere/constant/Crust.hpp"

namespace derivean::sim::definition {

inline constexpr MaterialDefinition Eclogite = [] {
    // Dense-rock mechanical proxy. Bulk density follows Jain et al. (2019),
    // section 2.3 (credits/planet.md).
    auto material = Peridotite;
    material.name = "Eclogite";
    material.origin = Origin::Metamorphic;
    material.color = 0x647843;
    material.density = float(ResidualDensity);
    return material;
}();

} // namespace derivean::sim::definition
