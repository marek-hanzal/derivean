#pragma once

#include "live-cooling-lid/schema/LiveCoolingLidParameters.hpp"
#include "live-cooling-lid/schema/LiveCoolingLidState.hpp"
#include "thermoelastic-restraint/schema/ThermoelasticSection.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::liveCoolingLid {

// Empty sections denote a disconnected solid skin. Fracture history survives unloading.
[[nodiscard]] std::optional<LiveCoolingLidState> advanceLiveCoolingLid(
    LiveCoolingLidState previous, std::span<const thermoelasticRestraint::ThermoelasticSection> sections,
    const LiveCoolingLidParameters& parameters, double ageSeconds) noexcept;

[[nodiscard]] constexpr double measureLiveCoolingLidEnergyResidualJoules(const LiveCoolingLidState& state) noexcept {
    return state.thermalDriveWorkJoules - state.bonds.elasticEnergyJoules -
        state.bonds.fractureWorkJoules - state.bonds.releasedMechanicalEnergyJoules;
}

} // namespace derivean::simulation::liveCoolingLid
