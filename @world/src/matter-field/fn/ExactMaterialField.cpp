#include "matter-field/fn/ExactMaterialField.hpp"
#include "material-geometry/fn/ExactVector.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <boost/multiprecision/cpp_int.hpp>
#include <cstddef>
#include <limits>

namespace derivean::world {
ExactMaterialFieldVector exactMaterialFieldPosition(Vector3Double positionMeters) {
    return {rationalCoordinate(positionMeters.coordinateX), rationalCoordinate(positionMeters.coordinateY),
            rationalCoordinate(positionMeters.coordinateZ)};
}

ExactMaterialFieldGeometry exactMaterialFieldGeometry(const MaterialVolume& extent) {
    const auto& corners = extent.cornersMeters;
    const int exponent = commonExponent({corners[0], corners[1], corners[2], corners[3]});
    const auto first = relativePosition(corners[1], corners[0], exponent);
    const auto second = relativePosition(corners[2], corners[0], exponent);
    const auto third = relativePosition(corners[3], corners[0], exponent);
    const Integer determinant = abs(projection(exactNormal(first, second), third));
    constexpr int significandBits = std::numeric_limits<double>::digits;
    const int coordinateScale = exponent - significandBits;

    // Volume is one sixth of the determinant. All three edges share a binary scale.
    const int volumeScale = 3 * coordinateScale;
    ExactMaterialFieldNumber volume{determinant, 6};
    if (volumeScale >= 0) {
        volume *= powerOfTwo(volumeScale);
    } else {
        volume /= powerOfTwo(-volumeScale);
    }

    auto centroid = exactMaterialFieldPosition(corners[0]);
    const int centroidScale = coordinateScale - 2;
    for (std::size_t axis = 0; axis < centroid.size(); ++axis) {
        const Integer edgeSum = first[axis] + second[axis] + third[axis];
        if (centroidScale >= 0) {
            centroid[axis] += edgeSum * powerOfTwo(centroidScale);
        } else {
            centroid[axis] += ExactMaterialFieldNumber{edgeSum, powerOfTwo(-centroidScale)};
        }
    }
    return {volume, centroid};
}

ExactMaterialFieldNumber exactMaterialFieldDensity(double integral, Vector3Double derivativePerMeter,
                                                   const ExactMaterialFieldGeometry& geometry,
                                                   const ExactMaterialFieldVector& positionMeters) {
    return exactMaterialFieldDensityTimesVolume(integral, derivativePerMeter, geometry, positionMeters) /
           geometry.volumeCubicMeters;
}

ExactMaterialFieldNumber exactMaterialFieldDensityTimesVolume(double integral, Vector3Double derivativePerMeter,
                                                              const ExactMaterialFieldGeometry& geometry,
                                                              const ExactMaterialFieldVector& positionMeters) {
    auto extensive = rationalCoordinate(integral);
    if (derivativePerMeter == Vector3Double{}) {
        return extensive;
    }
    const std::array derivatives{derivativePerMeter.coordinateX, derivativePerMeter.coordinateY,
                                 derivativePerMeter.coordinateZ};
    ExactMaterialFieldNumber correction = 0;
    for (std::size_t axis = 0; axis < derivatives.size(); ++axis) {
        if (derivatives[axis] != 0) {
            correction +=
                rationalCoordinate(derivatives[axis]) * (positionMeters[axis] - geometry.centroidMeters[axis]);
        }
    }
    return extensive + geometry.volumeCubicMeters * correction;
}

ExactMaterialFieldNumber integrateExactMaterialField(double integral, Vector3Double derivativePerMeter,
                                                     const ExactMaterialFieldGeometry& geometry,
                                                     const ExactMaterialFieldNumber& volumeCubicMeters,
                                                     const ExactMaterialFieldVector& firstMomentMetersToFourth,
                                                     const ExactMaterialFieldVector& originMeters) {
    ExactMaterialFieldNumber result = rationalCoordinate(integral) * volumeCubicMeters / geometry.volumeCubicMeters;
    const std::array derivatives{derivativePerMeter.coordinateX, derivativePerMeter.coordinateY,
                                 derivativePerMeter.coordinateZ};
    for (std::size_t axis = 0; axis < derivatives.size(); ++axis) {
        if (derivatives[axis] != 0) {
            result += rationalCoordinate(derivatives[axis]) *
                      (firstMomentMetersToFourth[axis] -
                       (geometry.centroidMeters[axis] - originMeters[axis]) * volumeCubicMeters);
        }
    }
    return result;
}
} // namespace derivean::world
