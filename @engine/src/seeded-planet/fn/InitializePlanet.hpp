#pragma once
#include "seeded-planet/schema/InitializationBindings.hpp"

namespace derivean::engine::seededPlanet {
// Same synchronous runBatch contract as execution::executeSample. Scheduling never enters the scenario.
template <class Queue>
[[nodiscard]] inline std::expected<Initialization, execution::ExecutionFailure> initializePlanet(
    Store& store, const Store::View& base, Queue& queue, std::uint64_t deepTimeStepCount,
    simulation::initialPlanet::Parameters parameters, std::size_t shellCount, unsigned surfaceRefinements,
    double emptyMarginMeters, double maximumRelativeForceResidual, simulation::initialMixing::Settings settings) {
    auto input = initialPlanet::prepareScenario(parameters, shellCount);
    if (!input) {
        return std::unexpected(std::move(input.error()));
    }
    const auto limit = input->maximumIterations;
    Initialization destination{.sample = {},
                               .material = {},
                               .layerByPoint = {},
                               .mechanics = {},
                               .settings = settings,
                               .version = simulation::initialMixing::algorithmVersion,
                               .parameters = parameters,
                               .shellCount = shellCount,
                               .surfaceRefinements = surfaceRefinements,
                               .emptyMarginMeters = emptyMarginMeters,
                               .maximumRelativeForceResidual = maximumRelativeForceResidual};
    InitializationBindings<Queue> bindings{
        {std::move(*input), surfaceRefinements, emptyMarginMeters, maximumRelativeForceResidual}, queue, destination};
    auto attempt = execution::beginInitialization<hydrostatic::binding::InitializationGraph>(
        store, base, deepTimeStepCount, std::move(bindings), limit);
    if (auto status = execution::executeSample(attempt, queue); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (!attempt.published) {
        return std::unexpected(execution::ExecutionFailure{attempt.current, "initialization work budget exhausted"});
    }
    destination.sample = std::move(attempt.published);
    return destination;
}
} // namespace derivean::engine::seededPlanet
