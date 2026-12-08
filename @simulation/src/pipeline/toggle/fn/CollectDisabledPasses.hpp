#pragma once

#include "pipeline/type/SimulationPlanToggleState.hpp"
#include "pipeline/type/SimulationPassSpecification.hpp"


#include <span>
#include <string_view>
#include <vector>

namespace derivean::simulation::pipeline {

std::vector<std::string_view> collectDisabledProcessesForPlanetStep(
    const SimulationPlanToggleState& toggleState,
    std::span<const SimulationPassSpecification> passSpecifications
);

std::vector<std::string_view> collectDisabledProcessesForPlanetRadiativeJump(
    const SimulationPlanToggleState& toggleState,
    std::span<const SimulationPassSpecification> passSpecifications
);

std::vector<std::string_view> collectDisabledProcessesForSurface(
    const SimulationPlanToggleState& toggleState,
    std::span<const SimulationPassSpecification> passSpecifications
);

} // namespace derivean::simulation::pipeline
