#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermal-evolution/schema/CellThermalProperties.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::thermalEvolution {

// Evaluates effective volume-weighted thermal conductivity, surface thermal emissivity,
// and surface Bond albedo for every cell strictly from conserved component masses and the
// data-driven component material table (zero material-specific branches).
[[nodiscard]] std::expected<std::vector<CellThermalProperties>, std::string> computeCellThermalProperties(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::thermalEvolution
