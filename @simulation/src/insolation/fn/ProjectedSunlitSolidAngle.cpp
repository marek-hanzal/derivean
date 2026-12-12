#include "insolation/fn/ProjectedSunlitSolidAngle.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::insolation {
namespace {
using namespace math;

// Wang & Ramamoorthi (2018), equation 25. Cross with the chord to retain
// precision for very short edges left by a grazing terminator.
double projectedArc(const Vector3Double& first, const Vector3Double& second, const Vector3Double& sun) noexcept {
    const auto normal = computeCrossProduct(first, subtractVectors(second, first));
    const double sine = computeVectorLength(normal);
    if (sine == 0.0) {
        return 0.0;
    }
    const double angle = std::atan2(sine, computeDotProduct(first, second));
    return computeDotProduct(normal, sun) * (angle / sine);
}
} // namespace

double projectedSunlitSolidAngle(std::span<const Vector3Double> corners,
                                 const Vector3Double& sunDirectionUnit) noexcept {
    if (corners.size() < 3) {
        return 0.0;
    }
    // Clip to the dayside before projecting. The edge between the two new
    // vertices is itself a great-circle arc on the terminator.
    Vector3Double first{};
    Vector3Double last{};
    unsigned count = 0;
    double sum = 0.0;
    const auto append = [&](const Vector3Double& corner) {
        if (count == 0) {
            first = corner;
        } else {
            sum += projectedArc(last, corner, sunDirectionUnit);
        }
        last = corner;
        ++count;
    };
    auto previous = corners.back();
    double previousHeight = computeDotProduct(previous, sunDirectionUnit);
    for (const auto& current : corners) {
        const double height = computeDotProduct(current, sunDirectionUnit);
        if ((previousHeight < 0.0 && height > 0.0) || (previousHeight > 0.0 && height < 0.0)) {
            // The normalized chord intersection lies on both great circles.
            append(normalizeVector(
                addVectors(scaleVector(previous, std::abs(height)), scaleVector(current, std::abs(previousHeight)))));
        }
        if (height >= 0.0) {
            append(current);
        }
        previous = current;
        previousHeight = height;
    }
    if (count < 3) {
        return 0.0;
    }
    // Roundoff can change the sign of a vanishingly thin crescent.
    return std::max(0.5 * (sum + projectedArc(last, first, sunDirectionUnit)), 0.0);
}

} // namespace derivean::simulation::insolation
