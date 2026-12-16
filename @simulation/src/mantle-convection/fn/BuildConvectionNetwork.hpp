#pragma once

#include "mantle-convection/schema/ConvectionNetwork.hpp"
#include "mantle-convection/schema/MantleConvectionConfiguration.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <expected>
#include <span>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::mantleConvection {

// Constructs the 3D quasi-static Stokes/Darcy face network across central-core radial faces,
// intra-column radial faces, and lateral Voronoi column faces, along with the strictly diagonally
// dominant SPD pressure-projection sparse operator.
[[nodiscard]] std::expected<ConvectionNetwork, std::string> buildConvectionNetwork(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, const MantleConvectionConfiguration& configuration,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::mantleConvection
