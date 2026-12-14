#pragma once
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "initial-planet/schema/Initialization.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <cstddef>
#include <cstdint>
#include <expected>

namespace derivean::engine::initialPlanet {
[[nodiscard]] inline std::expected<Initialization, execution::ExecutionFailure> initializePlanet(
    Store& store, const Store::View& base, WorkQueue& queue, std::uint64_t deepTimeStepCount,
    simulation::initialPlanet::Parameters parameters, std::size_t shellCount, unsigned surfaceRefinements,
    double emptyMarginMeters, double maximumRelativeForceResidual);
} // namespace derivean::engine::initialPlanet
