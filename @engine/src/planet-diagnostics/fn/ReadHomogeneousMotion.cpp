#include "planet-diagnostics/fn/ReadHomogeneousMotion.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-diagnostics/fn/SumVector.hpp"
#include <cmath>

namespace derivean::engine::planetDiagnostics::detail {
namespace {
bool accumulateMotion(const world::MaterialFields& fields, double sign, world::CompensatedSum& kineticEnergy,
                      VectorSum& angularMomentum) {
    for (std::size_t owner = 0; owner < fields.extents.size(); ++owner) {
        const auto momentum = fields.momentumKilogramMetersPerSecond[owner];
        if (momentum == world::Vector3Double{}) {
            continue;
        }
        const double mass = world::componentMassKilograms(world::pointComponents(fields, owner));
        const world::Vector3Double velocity{momentum.coordinateX / mass, momentum.coordinateY / mass,
                                            momentum.coordinateZ / mass};
        // The same uniform-parcel kinetic integral as Ketcheson, LeVeque and del Razo, chapter 9
        // (docs/credits.md#sample-execution-and-transfers).
        const double ownerEnergy = world::computeDotProduct(world::scaleVector(momentum, 0.5), velocity);
        if (!(ownerEnergy > 0) || !std::isfinite(ownerEnergy)) {
            return false;
        }
        // Constant momentum density integrates its moment at the volume centroid (docs/interaction-transfer.md).
        const auto centroid = world::volumeCentroid(fields.extents[owner]);
        const auto ownerAngularMomentum = world::computeCrossProduct(centroid, momentum);
        if (!world::finitePosition(ownerAngularMomentum)) {
            return false;
        }
        world::accumulate(kineticEnergy, sign * ownerEnergy);
        accumulateVector(angularMomentum, ownerAngularMomentum, sign);
    }
    return true;
}
} // namespace

std::expected<HomogeneousMotion, std::string_view> readHomogeneousMotion(const world::MaterialFields& end,
                                                                         const world::MaterialFields* start) {
    if (world::hasMaterialFieldGradients(end) || (start && world::hasMaterialFieldGradients(*start))) {
        return std::unexpected("Homogeneous motion reading requires material without spatial gradients");
    }
    world::CompensatedSum kineticEnergy;
    VectorSum angularMomentum;
    if ((start && !accumulateMotion(*start, -1, kineticEnergy, angularMomentum)) ||
        !accumulateMotion(end, 1, kineticEnergy, angularMomentum)) {
        return std::unexpected("An owner motion integral is outside the representable range");
    }
    const HomogeneousMotion result{world::combined(kineticEnergy), combinedVector(angularMomentum)};
    if (!std::isfinite(result.kineticEnergyJoules) ||
        !world::finitePosition(result.angularMomentumKilogramMetersSquaredPerSecond)) {
        return std::unexpected("The motion integral is outside the representable range");
    }
    return result;
}
} // namespace derivean::engine::planetDiagnostics::detail
