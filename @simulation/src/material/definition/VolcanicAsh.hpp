#pragma once

#include "material/definition/Silt.hpp"

namespace derivean::material::definition {

// Fine, unconsolidated tephra uses the granular silt mechanics until it is compacted into rock.
// Bulk density and fine particle size follow Mastin, Van Eaton & Schwaiger (2020), docs/credits/volcanism.md.
inline constexpr MaterialDefinition VolcanicAsh = [] {
    MaterialDefinition material = Silt;
    material.name = "VolcanicAsh";
    material.color = 0x77716d;
    material.density = 1250.0f;
    material.grainSize = 6e-5f;
    return material;
}();

} // namespace derivean::material::definition
