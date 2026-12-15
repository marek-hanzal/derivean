#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "radial-mechanics/schema/CellMechanicalMobility.hpp"
#include "radial-mechanics/schema/RadialMechanicsConfiguration.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::radialMechanics {

struct BuoyancySettlingSummary {
    double gravitationalHeatingJoules = 0.0;
    double advectionEnergyResidualJoules = 0.0;
    double totalSettledMassKilograms = 0.0;
    std::uint32_t substepCount = 0U;
    bool massTransferred = false;
};

// Executes buoyancy-driven multi-component radial settling across all radial interfaces
// (central ball <-> layer 0 and layer l <-> layer l+1) with equal-volume counter-exchange,
// exact specific internal energy advection, and conservative gravitational potential release heating.
// Parallelized across Voronoi columns via WorkQueue with deterministic compensated reduction into cell 0.
[[nodiscard]] std::expected<BuoyancySettlingSummary, std::string> applyBuoyancySettling(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const CellMechanicalMobility> initialMobilities, std::span<const thermodynamics::ComponentLaw> laws,
    double durationSeconds, const RadialMechanicsConfiguration& configuration, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::radialMechanics
