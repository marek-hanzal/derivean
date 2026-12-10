#pragma once

#include "phase-change/schema/PhaseChangeProperties.hpp"

#include <optional>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<phaseChange::PhaseChangeProperties> computePostImpactPressurePhase(
    double pressurePascals) noexcept;

} // namespace derivean::simulation::postImpact
