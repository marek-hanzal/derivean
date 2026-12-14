#include "planet-diagnostics/fn/ReadHomogeneousMotion.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-diagnostics/fn/EndpointSum.hpp"
#include "planet-diagnostics/fn/SumVector.hpp"
#include <cmath>

namespace derivean::engine::planetDiagnostics::detail {
namespace {
std::expected<HomogeneousMotion, std::string_view> ownerMotion(const world::MaterialFields& fields, std::size_t owner) {
    const auto momentum = fields.momentumKilogramMetersPerSecond[owner];
    const double mass = world::componentMassKilograms(world::pointComponents(fields, owner));
    const world::Vector3Double velocity{momentum.coordinateX / mass, momentum.coordinateY / mass,
                                        momentum.coordinateZ / mass};
    // The same uniform-parcel kinetic integral as Ketcheson, LeVeque and del Razo, chapter 9
    // (docs/credits.md#sample-execution-and-transfers).
    const double ownerEnergy = world::computeDotProduct(world::scaleVector(momentum, 0.5), velocity);
    // Constant momentum density integrates its moment at the volume centroid (docs/interaction-transfer.md).
    const auto centroid = world::volumeCentroid(fields.extents[owner]);
    const auto ownerAngularMomentum = world::computeCrossProduct(centroid, momentum);
    if (!(ownerEnergy > 0) || !std::isfinite(ownerEnergy) || !world::finitePosition(ownerAngularMomentum)) {
        return std::unexpected("An owner motion integral is outside the representable range");
    }
    return HomogeneousMotion{ownerEnergy, ownerAngularMomentum};
}

template <typename Sum>
std::expected<void, std::string_view> accumulateMotion(const world::MaterialFields& fields, double sign,
                                                       Sum& kineticEnergy, VectorSum<Sum>& angularMomentum) {
    using world::accumulate;
    for (std::size_t owner = 0; owner < fields.extents.size(); ++owner) {
        if (fields.momentumKilogramMetersPerSecond[owner] == world::Vector3Double{}) {
            continue;
        }
        const auto motion = ownerMotion(fields, owner);
        if (!motion) {
            return std::unexpected(motion.error());
        }
        accumulate(kineticEnergy, sign * motion->kineticEnergyJoules);
        accumulateVector(angularMomentum, motion->angularMomentumKilogramMetersSquaredPerSecond, sign);
    }
    return {};
}

template <typename Sum>
std::expected<HomogeneousMotion, std::string_view> reduceMotion(const world::MaterialFields& end,
                                                                const world::MaterialFields* start) {
    using world::combined;
    Sum kineticEnergy;
    VectorSum<Sum> angularMomentum;
    if (start) {
        if (const auto original = accumulateMotion(*start, -1, kineticEnergy, angularMomentum); !original) {
            return std::unexpected(original.error());
        }
    }
    if (const auto closing = accumulateMotion(end, 1, kineticEnergy, angularMomentum); !closing) {
        return std::unexpected(closing.error());
    }
    const HomogeneousMotion result{combined(kineticEnergy), combinedVector(angularMomentum)};
    if (!std::isfinite(result.kineticEnergyJoules) ||
        !world::finitePosition(result.angularMomentumKilogramMetersSquaredPerSecond)) {
        return std::unexpected("The motion integral is outside the representable range");
    }
    return result;
}
} // namespace

std::expected<HomogeneousMotion, std::string_view> readHomogeneousMotion(const world::MaterialFields& end,
                                                                         const world::MaterialFields* start) {
    if (world::hasMaterialFieldGradients(end) || (start && world::hasMaterialFieldGradients(*start))) {
        return std::unexpected("Homogeneous motion reading requires material without spatial gradients");
    }
    return start ? reduceMotion<EndpointSum>(end, start) : reduceMotion<world::CompensatedSum>(end, nullptr);
}
} // namespace derivean::engine::planetDiagnostics::detail
