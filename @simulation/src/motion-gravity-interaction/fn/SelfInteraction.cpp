#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "motion-gravity-interaction/fn/Interaction.hpp"
#include "motion-gravity-kernel/fn/SourceMoment.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::simulation::gravity::affine {
// Differentiate the ten apex potentials from S05 (Beck equation 1.186).
// Each difference corner carries the force and its reaction onto the original two endpoints.
Interaction selfInteraction(const SourceGeometry& source, double massKilograms) {
    const auto& corners = source.cornersMeters;
    const double strength =
        newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * massKilograms * massKilograms / 10;
    Interaction result{};
    const auto apply = [&](std::size_t positive, std::size_t negative, world::Vector3Double derivative) {
        const auto force = scaleVector(derivative, strength);
        result.firstNewtons[positive] = addVectors(result.firstNewtons[positive], force);
        result.firstNewtons[negative] = subtractVectors(result.firstNewtons[negative], force);
    };
    for (std::size_t apex = 0; apex < 4; ++apex) {
        const auto sample = sourceMoment(source, corners[apex]);
        result.energyJoules -= strength * sample.inverseDistancePerMeter;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner != apex) {
                apply(corner, apex, sample.derivativesPerSquareMeter[corner]);
            }
        }
    }
    for (std::size_t endpoint = 1; endpoint < 4; ++endpoint) {
        const auto first = 1 + endpoint % 3;
        const auto second = 1 + (endpoint + 1) % 3;
        for (const auto other : {first, second}) {
            const auto opposite = other == first ? endpoint : 0;
            const auto cone = sourceGeometry({world::Vector3Double{}, subtractVectors(corners[first], corners[0]),
                                              subtractVectors(corners[second], corners[endpoint]),
                                              subtractVectors(corners[other], corners[opposite])});
            const auto sample = sourceMoment(cone, {});
            result.energyJoules -= strength * sample.inverseDistancePerMeter;
            apply(first, 0, sample.derivativesPerSquareMeter[1]);
            apply(second, endpoint, sample.derivativesPerSquareMeter[2]);
            apply(other, opposite, sample.derivativesPerSquareMeter[3]);
        }
    }
    return result;
}
} // namespace derivean::simulation::gravity::affine
