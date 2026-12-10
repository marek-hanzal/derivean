#pragma once

#include <cstdint>

namespace derivean::simulation::tectonicPlates {

// Optional per-edge crustal boundary forcing passed into rigid-plate Euler torque balance
// (Forsyth & Uyeda 1975; Conrad & Lithgow-Bertelloni 2002; Schellart 2004): slab-pull trench force and
// enhanced collisional margin resistance. Expected plate identifiers guard against stale forcing reuse.
struct PlateEdgeCrustForcing {
    // When non-zero, SolvePlateEulerMotion verifies that the edge still separates these exact plates before applying.
    std::uint32_t expectedFirstPlateIdentifier = 0U;
    std::uint32_t expectedSecondPlateIdentifier = 0U;
    // 0 = no subduction; -1 = firstCellIndex subducts (pulled toward secondCellIndex);
    // +1 = secondCellIndex subducts (pulled toward firstCellIndex).
    std::int8_t subductingSide = 0;
    double slabPullForcePerMeterNewtons = 0.0;
    double marginResistanceMultiplier = 1.0;
};

} // namespace derivean::simulation::tectonicPlates
