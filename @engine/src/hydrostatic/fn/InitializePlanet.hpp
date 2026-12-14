#pragma once
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "hydrostatic/schema/Initialization.hpp"
#include "hydrostatic/schema/RadialInput.hpp"
#include "work-queue/service/WorkQueue.hpp"

namespace derivean::engine::hydrostatic {
// Pass store.read() as base. An empty store has no previous planet or clock.
[[nodiscard]] std::expected<Initialization, execution::ExecutionFailure> initializePlanet(
    Store& store, const Store::View& base, WorkQueue& queue, std::uint64_t deepTimeStepCount,
    simulation::hydrostatic::RadialInput input, unsigned surfaceRefinements, double emptyMarginMeters,
    double maximumRelativeForceResidual);
} // namespace derivean::engine::hydrostatic
