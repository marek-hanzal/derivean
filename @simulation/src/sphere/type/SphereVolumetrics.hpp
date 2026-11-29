#pragma once

#include "geometry/type/Vec3.hpp"
#include "material/type/MaterialDefinition.hpp"

#include <cstdint>

namespace derivean::sim {

// Deterministic natural sandstone arch (Pravcicka brana style) placed in emergent sandstone provinces on S2.
struct SphereVolumetricArch {
    Vec3 centerDir{};       // unit direction on S2
    Vec3 axisU{};           // tangent span direction (unit)
    Vec3 axisV{};           // tangent bridge-width direction (unit)
    double baseY{};         // m elevation of arch footing
    double spanM{};         // m total outer span
    double openingWidthM{}; // m clear opening width under bridge
    double openingHeightM{};// m clear opening height under bridge
    double bridgeWidthM{};  // m horizontal bridge thickness
    double ceilingBottomY{};// m underside of arch bridge
    double ceilingTopY{};   // m top of arch bridge
    Material material{Material::Sandstone};
};

} // namespace derivean::sim
