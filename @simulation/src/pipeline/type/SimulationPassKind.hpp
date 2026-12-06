#pragma once

#include <cstdint>

namespace derivean::simulation::pipeline {

enum class SimulationPassKind : std::uint8_t {
    Process       = 0U, // Toggleable physical process (safe to disable for ablation tests)
    Equilibration = 1U, // Mandatory thermodynamic/conservation invariant solver (cannot be disabled)
    Boundary      = 2U, // Coupling, shift, or readback boundary (cannot be disabled)
};

} // namespace derivean::simulation::pipeline
