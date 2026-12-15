#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "radial-mechanics/schema/RadialMechanicsConfiguration.hpp"
#include "radial-mechanics/schema/RadialMechanicsResult.hpp"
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

namespace derivean::simulation::radialMechanics {

[[nodiscard]] RadialMechanicsConfiguration makeDefaultRadialMechanicsConfiguration() noexcept;

// Evolves buoyancy-driven multi-component radial settling, degree-2 lunar/solar tidal potential,
// and compressible multi-material ALE hydrostatic/isostatic equilibrium across one physical interval.
// Strictly preserves per-species mass conservation, linear momentum, and reversible energy accounting,
// and produces bitwise-identical outputs across any WorkQueue thread count.
[[nodiscard]] std::expected<RadialMechanicsResult, std::string> evolveRadialMechanics(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::span<const thermodynamics::ComponentLaw> laws,
    const RadialMechanicsConfiguration& configuration, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

// Convenience overload using the default data-driven material table and planetary orbit configuration.
[[nodiscard]] std::expected<RadialMechanicsResult, std::string> evolveRadialMechanics(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::stop_token cancellation = {}, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::radialMechanics
