#pragma once

#include "world-lava/schema/LavaLobe.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <numbers>

namespace derivean::world {

[[nodiscard]] inline double lavaCoefficientMeters(const LavaLobe& lobe) noexcept {
    const double inner = lobe.innerRadiusMeters;
    const double factor = inner > 0. ? 24. : 3.;
    return (factor / std::numbers::pi) * lobe.volumeCubicMeters /
           (lobe.radiusMeters * lobe.radiusMeters - inner * inner);
}

// The difference between nested caps is nonnegative, vanishes at the
// vent and telescopes across rings. Over eight bearings the positive
// fourth powers of the cosines sum to 3/2, by the double-angle identity.
// Normalized weights reproduce a uniform sheet without ridges or spokes.
inline double lavaBearingWeight(double along, double norm) noexcept {
    const double cosineSquared = along * along / norm;
    return (2. / 3.) * cosineSquared * cosineSquared;
}

inline double lavaRadialWeight(double squared, double inner, double outer) noexcept {
    const double cap = (outer - squared) / outer;
    if (squared < inner) {
        return squared * (1. / inner - 1. / outer) * (cap + (inner - squared) / inner);
    }
    return cap * cap;
}

template <bool differentiate>
inline void sampleLavaLobe(const LavaLobe& lobe, Vector3Double direction, double referenceSquared, double& height,
                           Vector3Double& gradient) noexcept {
    const auto displacement = subtractVectors(direction, lobe.direction);
    const double squared = referenceSquared * computeVectorLengthSquared(displacement);
    const double outer = lobe.radiusMeters * lobe.radiusMeters;
    if (squared >= outer) {
        return;
    }
    const double cap = (outer - squared) / outer;
    const double coefficient = lavaCoefficientMeters(lobe);
    const double inner = lobe.innerRadiusMeters * lobe.innerRadiusMeters;
    const double radial = lavaRadialWeight(squared, inner, outer);
    double derivative = -cap / outer;
    double weight = coefficient;
    if (lobe.innerRadiusMeters > 0.) {
        const auto tangent = projectOntoTangentPlane(displacement, lobe.direction);
        const double along = computeDotProduct(tangent, lobe.axis);
        if (along <= 0.) {
            return;
        }
        if (squared < inner) {
            const double lower = (inner - squared) / inner;
            derivative += lower / inner;
        }
        const double norm = computeVectorLengthSquared(tangent);
        weight *= lavaBearingWeight(along, norm);
        if constexpr (differentiate) {
            // Differentiate (axis·tangent)^4 / |tangent|^4 before
            // projecting the gradient into the query's tangent plane.
            const auto across = subtractVectors(lobe.axis, scaleVector(tangent, along / norm));
            const double cosineSquared = (along * along) / norm;
            const double factor = (8. / 3.) * coefficient * radial * cosineSquared * along / norm;
            gradient = addVectors(gradient, scaleVector(across, factor));
        }
    }
    if constexpr (differentiate) {
        gradient = addVectors(gradient, scaleVector(displacement, 4. * weight * referenceSquared * derivative));
    } else {
        height += weight * radial;
    }
}

} // namespace derivean::world
