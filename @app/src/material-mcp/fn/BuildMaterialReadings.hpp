#pragma once

#include "chemistry/schema/ElementMasses.hpp"
#include "planet-probe/fn/DescribeNamedAmounts.hpp"

namespace derivean::application {

[[nodiscard]] inline nlohmann::json buildElementMassReadings(const simulation::chemistry::ElementMasses& elements) {
    return simulation::planet::describeNamedAmounts(simulation::chemistry::elementNames, elements);
}

} // namespace derivean::application
