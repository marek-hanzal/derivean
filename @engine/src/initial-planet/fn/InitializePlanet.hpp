#pragma once
#include "hydrostatic/fn/InitializePlanet.hpp"
#include "initial-planet/fn/InitialPlanet.hpp"
#include "initial-planet/fn/VerifyBalance.hpp"
#include "initial-planet/fn/VerifyCoverage.hpp"
#include "initial-planet/schema/Initialization.hpp"

namespace derivean::engine::initialPlanet {
[[nodiscard]] inline std::expected<Initialization, execution::ExecutionFailure> initializePlanet(
    Store& store, const Store::View& base, WorkQueue& queue, std::uint64_t deepTimeStepCount,
    simulation::initialPlanet::Parameters parameters, std::size_t shellCount, unsigned surfaceRefinements,
    double emptyMarginMeters, double maximumRelativeForceResidual) {
    auto input = simulation::initialPlanet::prepare(parameters, shellCount);
    if (!input) {
        auto& error = input.error();
        for (const auto component : error.components) {
            error.reason += std::format(" component {}", component);
        }
        return std::unexpected(
            execution::ExecutionFailure{{simulation::graph::noIndex, 0, {}, 0, 0, 0}, std::move(error.reason)});
    }

    Balance balance{};
    const auto confirm = [&balance, parameters](const auto& fields, auto inventory, const auto& radial,
                                                double gravitationalEnergyJoules) -> std::expected<void, std::string> {
        auto checked = verifyBalance(fields, inventory, radial, gravitationalEnergyJoules);
        if (!checked) {
            return std::unexpected(std::move(checked.error()));
        }
        balance = *checked;
        return simulation::initialPlanet::verifyCoverage(parameters, radial);
    };
    auto planet =
        hydrostatic::initializePlanet(store, base, queue, deepTimeStepCount, std::move(*input), surfaceRefinements,
                                      emptyMarginMeters, maximumRelativeForceResidual, confirm);
    if (!planet) {
        return std::unexpected(std::move(planet.error()));
    }
    return Initialization{std::move(*planet), parameters, balance};
}
} // namespace derivean::engine::initialPlanet
