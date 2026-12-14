#pragma once
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "seeded-planet/schema/Initialization.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <expected>

namespace derivean::engine::seededPlanet {
// Same synchronous runBatch contract as execution::executeSample. Scheduling never enters the scenario.
[[nodiscard]] inline std::expected<Initialization, execution::ExecutionFailure> initializePlanet(
    Store& store, const Store::View& base, auto& queue, std::uint64_t deepTimeStepCount,
    simulation::initialPlanet::Parameters parameters, std::size_t shellCount, unsigned surfaceRefinements,
    double emptyMarginMeters, double maximumRelativeForceResidual, simulation::initialMixing::Settings settings);
} // namespace derivean::engine::seededPlanet
