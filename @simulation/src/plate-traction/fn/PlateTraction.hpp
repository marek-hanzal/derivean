#pragma once

#include "plate-rheology/fn/PlateRheology.hpp"
#include "world-grid/fn/Panel.hpp"

#include <cmath>
#include <optional>

namespace derivean::simulation::planet {

// Use the resistance validated by solvePlateBalance and the reconstructed rates in s⁻¹.
// England & McKenzie (1983), equations 3, 5, 8 and 16. The isotropic pressure cancels
// in the normal stress relative to vertical. Reverse the sign for positive compression.
[[nodiscard]] inline std::optional<double> plateCompressionPascals(const PlateResistance& resistance,
                                                                   const SurfaceStrain& rate, double volumeCubicMeters,
                                                                   world::Vector3Double faceUp,
                                                                   world::Vector3Double faceNormal) noexcept {
    const auto unit = [](world::Vector3Double direction) {
        return std::abs(world::computeVectorLengthSquared(direction) - 1.) <= world::projectionRoundoff;
    };
    const auto perpendicular = [](world::Vector3Double first, world::Vector3Double second) {
        return std::abs(world::computeDotProduct(first, second)) <= world::projectionRoundoff;
    };
    if (!(volumeCubicMeters > 0.) || !std::isfinite(volumeCubicMeters) || !unit(faceUp) || !unit(faceNormal) ||
        !perpendicular(faceUp, faceNormal) || !unit(rate.up) || !unit(rate.east) || !unit(rate.north) ||
        !perpendicular(rate.up, rate.east) || !perpendicular(rate.up, rate.north) ||
        !perpendicular(rate.east, rate.north) ||
        !(world::computeDotProduct(world::computeCrossProduct(rate.up, rate.east), rate.north) > 0.)) {
        return {};
    }

    // Huang (2013), equation 10.4.4. Reflect the tangent across the plane
    // normal to the arc bisector. Antipodes have no unique shortest arc.
    const auto bisector = world::addVectors(faceUp, rate.up);
    const double squared = world::computeVectorLengthSquared(bisector);
    if (!(squared > world::projectionRoundoff * world::projectionRoundoff)) {
        return {};
    }
    const double factor = 2. * world::computeDotProduct(faceNormal, bisector) / squared;
    const auto normal = world::subtractVectors(faceNormal, world::scaleVector(bisector, factor));
    const double east = world::computeDotProduct(normal, rate.east);
    const double north = world::computeDotProduct(normal, rate.north);
    const auto [eastStress, northStress, shear] = plateStressComponentsPascals(resistance, rate, volumeCubicMeters);
    const double compression = -(eastStress * east * east + northStress * north * north + shear * (2. * east * north));
    if (!std::isfinite(compression)) {
        return {};
    }
    return compression;
}

} // namespace derivean::simulation::planet
