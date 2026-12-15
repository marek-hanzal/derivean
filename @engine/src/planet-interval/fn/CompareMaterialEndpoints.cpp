#include "planet-interval/fn/CompareMaterialEndpoints.hpp"
#include "planet-diagnostics/fn/ReadPlanetMaterialChange.hpp"

#include <utility>

namespace derivean::engine::planetInterval {

std::optional<EndpointBalance> compareMaterialEndpoints(const world::MaterialFields& before,
                                                        const world::MaterialFields& after) noexcept {
    auto change = planetDiagnostics::readPlanetMaterialChange(before, after);
    if (!change) {
        return std::nullopt;
    }
    return EndpointBalance{
        std::move(change->componentMasses),
        change->internalEnergyJoules,
        change->resolvedMotion.kineticEnergyJoules,
        change->momentumKilogramMetersPerSecond,
        change->resolvedMotion.angularMomentumKilogramMetersSquaredPerSecond,
        false,
    };
}

} // namespace derivean::engine::planetInterval
