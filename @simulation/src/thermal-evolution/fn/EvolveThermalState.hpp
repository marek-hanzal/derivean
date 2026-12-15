#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "thermal-evolution/schema/ThermalStepConfiguration.hpp"
#include "thermal-evolution/schema/ThermalStepResult.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::thermalEvolution {

// Default planetary thermal evolution configuration using the canonical La2004/Gough orbit
// and Fixsen (2009) cosmic microwave background temperature.
[[nodiscard]] ThermalStepConfiguration makeDefaultThermalStepConfiguration() noexcept;

// Evolves internal energies and thermodynamic states across [interval.beginSeconds, begin + duration]
// under the four fundamental thermal laws (conduction, surface thermal radiation to space, solar
// insolation, and component-bound radiogenic decay) using unconditionally stable implicit Backward
// Euler with deterministic adaptive substepping and strict energy conservation verification.
[[nodiscard]] std::expected<ThermalStepResult, std::string> evolveThermalState(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::span<const thermodynamics::ComponentLaw> laws,
    const ThermalStepConfiguration& configuration, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

// Convenience overload using the default data-driven material table and planetary orbit configuration.
[[nodiscard]] std::expected<ThermalStepResult, std::string> evolveThermalState(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::stop_token cancellation = {}, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::thermalEvolution
