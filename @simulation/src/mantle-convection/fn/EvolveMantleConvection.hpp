#pragma once

#include "mantle-convection/schema/MantleConvectionConfiguration.hpp"
#include "mantle-convection/schema/MantleConvectionResult.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::mantleConvection {

// Evolves 3D quasi-static thermal-compositional mantle convection across all Voronoi column layers:
// computes shell-relative EOS buoyancy, solves divergence-free dynamic pressure projection (div v = 0),
// conservatively advects species mass and internal energy with CFL-limited paired fluxes, and deposits
// symmetric viscous shear dissipation heating (S11). Bitwise identical across WorkQueue thread counts.
[[nodiscard]] std::expected<MantleConvectionResult, std::string> evolveMantleConvection(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::span<const thermodynamics::ComponentLaw> laws,
    const MantleConvectionConfiguration& configuration = {}, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

// Convenience overload using the default data-driven planetary material equations of state.
[[nodiscard]] std::expected<MantleConvectionResult, std::string> evolveMantleConvection(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::stop_token cancellation = {}, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::mantleConvection
