#pragma once

#include "shear-bond-fracture/schema/ShearBondLoading.hpp"

#include <optional>

namespace derivean::simulation::shearBondFracture {

// Quasistatic displacement control. The actuator stops transferring work when the bond breaks.
[[nodiscard]] std::optional<ShearBondLoading> evaluateShearBondLoading(double displacementMeters,
    double planeSeparationMeters, double areaSquareMeters, double shearModulusPascals,
    double fractureEnergyJoulesPerSquareMeter) noexcept;

} // namespace derivean::simulation::shearBondFracture
