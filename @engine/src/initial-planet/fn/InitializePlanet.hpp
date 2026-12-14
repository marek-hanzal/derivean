#pragma once
#include "hydrostatic/fn/InitializePlanet.hpp"
#include "initial-planet/fn/InitialPlanet.hpp"
#include "initial-planet/schema/InitializationBindings.hpp"

namespace derivean::engine::initialPlanet {
[[nodiscard]] inline std::expected<simulation::hydrostatic::RadialInput, execution::ExecutionFailure> prepareScenario(
    simulation::initialPlanet::Parameters parameters, std::size_t shellCount) {
    auto input = simulation::initialPlanet::prepare(parameters, shellCount);
    if (!input) {
        auto& error = input.error();
        for (const auto component : error.components) {
            error.reason += std::format(" component {}", component);
        }
        return std::unexpected(
            execution::ExecutionFailure{{simulation::graph::noIndex, 0, {}, 0, 0, 0}, std::move(error.reason)});
    }

    return std::move(*input);
}

[[nodiscard]] inline std::expected<Initialization, execution::ExecutionFailure> initializePlanet(
    Store& store, const Store::View& base, WorkQueue& queue, std::uint64_t deepTimeStepCount,
    simulation::initialPlanet::Parameters parameters, std::size_t shellCount, unsigned surfaceRefinements,
    double emptyMarginMeters, double maximumRelativeForceResidual) {
    auto input = prepareScenario(parameters, shellCount);
    if (!input) {
        return std::unexpected(std::move(input.error()));
    }
    const auto limit = input->maximumIterations;
    InitializationBindings<WorkQueue> bindings{
        std::move(*input), queue, parameters, surfaceRefinements, emptyMarginMeters, maximumRelativeForceResidual};
    auto attempt = execution::beginInitialization<hydrostatic::binding::InitializationGraph>(
        store, base, deepTimeStepCount, std::move(bindings), limit);
    if (auto status = execution::executeSample(attempt, queue); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (!attempt.published) {
        return std::unexpected(execution::ExecutionFailure{attempt.current, "initialization work budget exhausted"});
    }
    auto& planet = attempt.bindings.result;
    planet.sample = std::move(attempt.published);
    planet.counts = attempt.counts;
    auto& equilibrium = attempt.bindings.equilibrium;
    return Initialization{std::move(planet), parameters, attempt.bindings.balance, std::move(equilibrium.occupied),
                          equilibrium.relaxationIterations};
}
} // namespace derivean::engine::initialPlanet
