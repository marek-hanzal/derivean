#pragma once

#include "crustal-tectonics/schema/FaultRegime.hpp"
#include "vector/schema/Vector3Double.hpp"

namespace derivean::simulation::crustalTectonics {

struct AndersonFaultClassification {
    FaultRegime faultRegime = FaultRegime::none;
    double faultDipRadians = 0.0;
    core::Vector3Double faultStrikeDirectionUnit{};
};

// Pure Anderson (1905) + Byerlee (1978) Mohr-Coulomb fault regime, exact dip angle, and strike direction.
[[nodiscard]] AndersonFaultClassification classifyAndersonFault(
    double horizontalDivergencePerSecond, double shearStrainRatePerSecond, double principalExtensionAngleRadians,
    const core::Vector3Double& eastTangent, const core::Vector3Double& northTangent, double frictionCoefficient,
    double unconstrainedStressPascals, double yieldStressPascals, bool isMolten, double minimumStrainRatePerSecond,
    double divergenceToShearRatio) noexcept;

} // namespace derivean::simulation::crustalTectonics
