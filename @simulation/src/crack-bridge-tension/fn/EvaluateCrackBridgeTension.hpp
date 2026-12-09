#pragma once

#include "crack-bridge-tension/schema/CrackBridgeTension.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::crackBridgeTension {

// Two parallel strips with shared elastic ends. The previously cut strip carries
// tension through solid bridges in series. Ramp from stress-free closure.
[[nodiscard]] std::optional<CrackBridgeTension> evaluateCrackBridgeTension(
    double connectorStiffnessNewtonsPerMeter, double stripStiffnessNewtonsPerMeter,
    std::span<const double> bondedAreasSquareMeters, double stiffnessPerAreaNewtonsPerCubicMeter,
    double tensileStrengthPascals, double requestedEndDisplacementMeters) noexcept;

} // namespace derivean::simulation::crackBridgeTension
