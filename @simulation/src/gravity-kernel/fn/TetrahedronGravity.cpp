#include "gravity/fn/TetrahedronGravity.hpp"
#include "gravity-kernel/constant/DistantQuadrature.hpp"
#include "gravity-kernel/fn/SurfaceIntegral.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <cmath>
#include <limits>

namespace derivean::simulation::gravity {
namespace {
using world::Vector3Double;

GravitySample distantIntegral(const world::MaterialVolume& volume, Vector3Double positionMeters, double inverseLength,
                              double potentialScale, double accelerationScale) {
    const auto& corners = volume.cornersMeters;
    const auto origin = scaleVector(subtractVectors(corners.front(), positionMeters), inverseLength);
    const auto first = scaleVector(subtractVectors(corners[1], corners.front()), inverseLength);
    const auto second = scaleVector(subtractVectors(corners[2], corners.front()), inverseLength);
    const auto third = scaleVector(subtractVectors(corners[3], corners.front()), inverseLength);
    double potential = 0;
    Vector3Double acceleration{};
    for (const auto& point : kernel::distantQuadrature) {
        const auto& coordinates = point.barycentric;
        const auto ray =
            addVectors(addVectors(origin, scaleVector(first, coordinates[1])),
                       addVectors(scaleVector(second, coordinates[2]), scaleVector(third, coordinates[3])));
        const double squaredDistance = computeVectorLengthSquared(ray);
        const double weightedInverseDistance = point.massFraction / std::sqrt(squaredDistance);
        potential -= weightedInverseDistance;
        acceleration = addVectors(acceleration, scaleVector(ray, weightedInverseDistance / squaredDistance));
    }
    return {potentialScale * potential, scaleVector(acceleration, accelerationScale)};
}
} // namespace

std::expected<GravitySample, std::string> tetrahedronGravity(const world::MaterialVolume& volume, double massKilograms,
                                                             Vector3Double positionMeters) {
    if (!finitePosition(positionMeters) || !(massKilograms > 0) || !std::isfinite(massKilograms)) {
        return std::unexpected("gravity requires a finite probe and positive finite mass in kilograms");
    }
    // Subtract a corner before averaging. A rounded absolute centroid can move
    // by a substantial fraction of a small source at a large world translation.
    const auto& corners = volume.cornersMeters;
    const auto first = subtractVectors(corners[1], corners.front());
    const auto second = subtractVectors(corners[2], corners.front());
    const auto third = subtractVectors(corners[3], corners.front());
    const auto center = scaleVector(addVectors(addVectors(first, second), third), .25);
    const double squaredRadius =
        std::max({computeVectorLengthSquared(center), computeVectorLengthSquared(subtractVectors(first, center)),
                  computeVectorLengthSquared(subtractVectors(second, center)),
                  computeVectorLengthSquared(subtractVectors(third, center))});
    const double radiusMeters = std::sqrt(squaredRadius);
    const double determinant = std::abs(computeDotProduct(first, computeCrossProduct(second, third)));
    const double cubedRadius = squaredRadius * radiusMeters;
    if (!std::isnormal(determinant) || !(determinant > 192 * std::numeric_limits<double>::epsilon() * cubedRadius)) {
        return std::unexpected("unresolved or degenerate tetrahedron in gravity source");
    }
    const auto displacement = addVectors(subtractVectors(corners.front(), positionMeters), center);
    const double squaredDistance = computeVectorLengthSquared(displacement);
    // The omitted degree-nine tail and the face cancellation guard are derived in docs/gravity-kernel.md.
    const bool distant = squaredDistance >= 400 * squaredRadius;
    // A representable force scale does not require either squared distance or G times mass to fit.
    const double lengthMeters =
        std::isinf(squaredDistance)
            ? std::hypot(displacement.coordinateX, displacement.coordinateY, displacement.coordinateZ)
            : (distant ? std::sqrt(squaredDistance) : radiusMeters);
    const double inverseLength = 1 / lengthMeters;
    constexpr double gravitation = newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const double gravitationalParameter = gravitation * massKilograms;
    const double potentialScale = std::isnormal(gravitationalParameter) ? gravitationalParameter * inverseLength
                                                                        : gravitation * inverseLength * massKilograms;
    const double accelerationScale = potentialScale * inverseLength;
    if (!std::isnormal(potentialScale) || !std::isnormal(accelerationScale)) {
        return std::unexpected("gravity scale outside normal floating-point range");
    }
    GravitySample sample{};
    if (distant) {
        sample = distantIntegral(volume, positionMeters, inverseLength, potentialScale, accelerationScale);
    } else if (determinant < 0x1p-18 * radiusMeters * std::max(squaredRadius, squaredDistance)) {
        sample = kernel::surfaceIntegral<boost::multiprecision::cpp_bin_float_quad, true>(
            volume, positionMeters, inverseLength, potentialScale, accelerationScale);
    } else if (determinant < 0x1p-9 * cubedRadius) {
        // A thin face can lose precision twice, in the normal or solid angle and then in division by volume.
        sample = kernel::surfaceIntegral<double, true>(volume, positionMeters, inverseLength, potentialScale,
                                                       accelerationScale);
    } else {
        sample = kernel::surfaceIntegral<double, false>(volume, positionMeters, inverseLength, potentialScale,
                                                        accelerationScale);
    }
    if (!(sample.potentialJoulesPerKilogram < 0) || !std::isfinite(sample.potentialJoulesPerKilogram) ||
        !finitePosition(sample.accelerationMetersPerSecondSquared)) {
        return std::unexpected("unresolved tetrahedron potential or acceleration");
    }
    return sample;
}

} // namespace derivean::simulation::gravity
