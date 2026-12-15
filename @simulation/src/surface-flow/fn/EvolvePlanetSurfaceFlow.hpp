#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "surface-flow/schema/PlanetSurfaceFlowConfiguration.hpp"
#include "surface-flow/schema/PlanetSurfaceFlowResult.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::surfaceFlow {

[[nodiscard]] PlanetSurfaceFlowConfiguration makeDefaultPlanetSurfaceFlowConfiguration() noexcept;

// Runs the unified Casulli (1990) + Huppert (1982) viscous surface-flow solver on the global
// Voronoi sphere outer shell, conserving every component mass (<1e-13) and internal energy.
[[nodiscard]] std::expected<PlanetSurfaceFlowResult, std::string> evolvePlanetSurfaceFlow(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::span<const thermodynamics::ComponentLaw> laws,
    const PlanetSurfaceFlowConfiguration& configuration, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

[[nodiscard]] std::expected<PlanetSurfaceFlowResult, std::string> evolvePlanetSurfaceFlow(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::stop_token cancellation = {}, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::surfaceFlow
