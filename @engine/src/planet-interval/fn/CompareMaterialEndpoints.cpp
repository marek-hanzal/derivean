#include "planet-interval/fn/CompareMaterialEndpoints.hpp"

#include "planet-diagnostics/fn/ReadPlanetMaterialChange.hpp"

#include <utility>

namespace derivean::engine::planetInterval {

EndpointBalance compareMaterialEndpointsFromBalances(
    const simulation::planetColumns::PlanetColumnBalance& beforeBalance,
    const simulation::planetColumns::PlanetColumnBalance& afterBalance) {
    auto change = planetDiagnostics::readPlanetMaterialChangeFromBalances(beforeBalance, afterBalance);
    return EndpointBalance{
        .components = std::move(change.componentMasses),
        .internalEnergyJoules = change.internalEnergyJoules,
        .externalLinearMomentumKilogramMetersPerSecond = change.externalLinearMomentumKilogramMetersPerSecond,
        .externalAngularMomentumKilogramMetersSquaredPerSecond =
            change.externalAngularMomentumKilogramMetersSquaredPerSecond,
    };
}

std::optional<EndpointBalance> compareMaterialEndpoints(const simulation::planetColumns::PlanetColumns& before,
                                                        const simulation::planetColumns::PlanetColumns& after) {
    auto change = planetDiagnostics::readPlanetMaterialChange(before, after);
    if (!change) {
        return std::nullopt;
    }
    return EndpointBalance{
        .components = std::move(change->componentMasses),
        .internalEnergyJoules = change->internalEnergyJoules,
        .externalLinearMomentumKilogramMetersPerSecond = change->externalLinearMomentumKilogramMetersPerSecond,
        .externalAngularMomentumKilogramMetersSquaredPerSecond =
            change->externalAngularMomentumKilogramMetersSquaredPerSecond,
    };
}

} // namespace derivean::engine::planetInterval
