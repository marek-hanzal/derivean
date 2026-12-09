#pragma once

#include "unilateral-strip-contact/schema/UnilateralStripContact.hpp"

#include <optional>

namespace derivean::simulation::unilateralStripContact {

// Ends impose a displacement relative to the stress-free span of the two identical strips.
// Positive displacement pulls the fractured path apart. Only its intact neighbor can carry tension.
[[nodiscard]] std::optional<UnilateralStripContact> evaluateUnilateralStripContact(
    double connectorStiffnessNewtonsPerMeter, double stripStiffnessNewtonsPerMeter,
    double endDisplacementMeters) noexcept;

} // namespace derivean::simulation::unilateralStripContact
