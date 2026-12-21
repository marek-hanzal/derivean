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
        .resolvedKineticEnergyJoules = change.resolvedMotion.kineticEnergyJoules,
        .linearMomentumKilogramMetersPerSecond = change.momentumKilogramMetersPerSecond,
        .angularMomentumKilogramMetersSquaredPerSecond =
            change.resolvedMotion.angularMomentumKilogramMetersSquaredPerSecond,
        .externalLinearMomentumKilogramMetersPerSecond = change.externalLinearMomentumKilogramMetersPerSecond,
        .externalAngularMomentumKilogramMetersSquaredPerSecond =
            change.externalAngularMomentumKilogramMetersSquaredPerSecond,
        .spatiallyVarying = false,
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
        .resolvedKineticEnergyJoules = change->resolvedMotion.kineticEnergyJoules,
        .linearMomentumKilogramMetersPerSecond = change->momentumKilogramMetersPerSecond,
        .angularMomentumKilogramMetersSquaredPerSecond =
            change->resolvedMotion.angularMomentumKilogramMetersSquaredPerSecond,
        .externalLinearMomentumKilogramMetersPerSecond = change->externalLinearMomentumKilogramMetersPerSecond,
        .externalAngularMomentumKilogramMetersSquaredPerSecond =
            change->externalAngularMomentumKilogramMetersSquaredPerSecond,
        .spatiallyVarying = false,
    };
}

} // namespace derivean::engine::planetInterval
