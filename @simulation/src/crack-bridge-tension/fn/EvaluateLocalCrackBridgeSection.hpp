#pragma once

#include "crack-bridge-tension/schema/CrackBridgeSection.hpp"

#include <optional>

namespace derivean::simulation::crackBridgeTension {

[[nodiscard]] std::optional<CrackBridgeSection> evaluateLocalCrackBridgeSection(double bondedAreaSquareMeters,
    double stiffnessPerAreaNewtonsPerCubicMeter, double tensileStrengthPascals) noexcept;

} // namespace derivean::simulation::crackBridgeTension
