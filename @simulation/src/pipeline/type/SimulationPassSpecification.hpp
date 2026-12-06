#pragma once

#include "pipeline/type/SimulationFieldMask.hpp"
#include "pipeline/type/SimulationPassKind.hpp"

#include <array>
#include <string_view>

namespace derivean::simulation::pipeline {

// Declarative specification of one simulation pass in a verified execution DAG.
struct SimulationPassSpecification {
    std::string_view identifier{};
    SimulationPassKind kind = SimulationPassKind::Process;
    SimulationFieldMask reads = SimulationFieldMask::None;
    SimulationFieldMask writes = SimulationFieldMask::None;
    std::array<std::string_view, 4> afterPassIdentifiers{};
    SimulationFieldMask dirtiesEquilibrationFields = SimulationFieldMask::None;
    SimulationFieldMask clearsEquilibrationFields = SimulationFieldMask::None;
};

} // namespace derivean::simulation::pipeline
