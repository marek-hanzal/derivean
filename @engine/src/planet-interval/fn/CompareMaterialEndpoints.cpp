#include "planet-interval/fn/CompareMaterialEndpoints.hpp"
#include "matter-field/fn/MaterialField.hpp"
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
        world::hasMaterialFieldGradients(before) || world::hasMaterialFieldGradients(after),
    };
}
} // namespace derivean::engine::planetInterval
