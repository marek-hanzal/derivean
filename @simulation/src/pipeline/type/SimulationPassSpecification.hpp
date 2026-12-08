#pragma once

#include "pipeline/type/SimulationFieldMask.hpp"
#include "pipeline/type/SimulationPassIdentifier.hpp"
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
    SimulationPassIdentifier passIdentifier = SimulationPassIdentifier::Custom;
    // Non-zero identifies a fused GPU compute pass group; dirty equilibration fields may never
    // cross out of a fused GPU execution group, and an equilibration pass inside a group whose
    // non-equilibration passes are all disabled is skipped alongside its GPU kernel.
    std::uint8_t fusedExecutionGroupIdentifier = 0U;

    bool operator==(const SimulationPassSpecification&) const noexcept = default;
};

} // namespace derivean::simulation::pipeline
