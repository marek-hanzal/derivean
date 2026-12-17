#pragma once

#include <cstdint>

namespace derivean::simulation::crustalSurface {

// Recycled crustal species mass [kg] removed from 2D stratigraphy (delamination or thermal ablation)
// for conservative return to the parent 3D mantle column.
struct ColumnRecycledCrustMass {
    std::uint32_t mantleColumnIndex = 0U;
    std::uint8_t speciesKey = 0U;
    double massKilograms = 0.0;
};

} // namespace derivean::simulation::crustalSurface
