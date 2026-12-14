#pragma once
#include "calculation-execution/fn/InitializeSample.hpp"
#include "hydrostatic/schema/InitializationBindings.hpp"

namespace derivean::engine::hydrostatic {
// Pass store.read() as base. An empty store has no previous planet or clock.
[[nodiscard]] inline auto beginPlanetInitialization(Store& store, const Store::View& base,
                                                    std::uint64_t deepTimeStepCount,
                                                    simulation::hydrostatic::RadialInput input,
                                                    unsigned surfaceRefinements, double emptyMarginMeters,
                                                    double maximumRelativeForceResidual) {
    const auto limit = input.maximumIterations;
    return execution::beginInitialization<binding::InitializationGraph>(
        store, base, deepTimeStepCount,
        InitializationBindings{std::move(input), surfaceRefinements, emptyMarginMeters, maximumRelativeForceResidual},
        limit);
}

[[nodiscard]] inline std::expected<Initialization, execution::ExecutionFailure> initializePlanet(
    Store& store, const Store::View& base, WorkQueue& queue, std::uint64_t deepTimeStepCount,
    simulation::hydrostatic::RadialInput input, unsigned surfaceRefinements, double emptyMarginMeters,
    double maximumRelativeForceResidual, InventoryCheck checkInventory = {}) {
    auto attempt = beginPlanetInitialization(store, base, deepTimeStepCount, std::move(input), surfaceRefinements,
                                             emptyMarginMeters, maximumRelativeForceResidual);
    attempt.bindings.checkInventory = std::move(checkInventory);
    auto status = execution::executeSample(attempt, queue);
    if (!status) {
        return std::unexpected(std::move(status.error()));
    }
    if (!attempt.published) {
        return std::unexpected(execution::ExecutionFailure{attempt.current, "initialization work budget exhausted"});
    }
    auto& result = attempt.bindings.result;
    result.sample = std::move(attempt.published);
    result.counts = attempt.counts;
    return std::move(result);
}
} // namespace derivean::engine::hydrostatic
