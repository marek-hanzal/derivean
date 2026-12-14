#include "planet-diagnostics/fn/ReadHomogeneousMotion.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-diagnostics/fn/AccumulateDifference.hpp"
#include "planet-diagnostics/fn/SumVector.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::engine::planetDiagnostics::detail {
namespace {
std::expected<HomogeneousMotion, std::string_view> ownerMotion(const world::MaterialFields& fields, std::size_t owner) {
    const auto momentum = fields.momentumKilogramMetersPerSecond[owner];
    if (momentum == world::Vector3Double{}) {
        return HomogeneousMotion{};
    }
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
} // namespace

std::expected<HomogeneousMotion, std::string_view> readHomogeneousMotion(const world::MaterialFields& end,
                                                                         const world::MaterialFields* start) {
    if (world::hasMaterialFieldGradients(end) || (start && world::hasMaterialFieldGradients(*start))) {
        return std::unexpected("Homogeneous motion reading requires material without spatial gradients");
    }
    world::CompensatedSum kineticEnergy;
    VectorSum angularMomentum;
    const auto startCount = start ? start->extents.size() : 0;
    const auto endCount = end.extents.size();
    for (std::size_t owner = 0; owner < std::max(startCount, endCount); ++owner) {
        const auto opening = owner < startCount ? ownerMotion(*start, owner) : HomogeneousMotion{};
        const auto closing = owner < endCount ? ownerMotion(end, owner) : HomogeneousMotion{};
        if (!opening || !closing) {
            return std::unexpected(!opening ? opening.error() : closing.error());
        }
        accumulateDifference(kineticEnergy, opening->kineticEnergyJoules, closing->kineticEnergyJoules);
        accumulateVectorDifference(angularMomentum, opening->angularMomentumKilogramMetersSquaredPerSecond,
                                   closing->angularMomentumKilogramMetersSquaredPerSecond);
    }
    const HomogeneousMotion result{world::combined(kineticEnergy), combinedVector(angularMomentum)};
    if (!std::isfinite(result.kineticEnergyJoules) ||
        !world::finitePosition(result.angularMomentumKilogramMetersSquaredPerSecond)) {
        return std::unexpected("The motion integral is outside the representable range");
    }
    return result;
}
} // namespace derivean::engine::planetDiagnostics::detail
