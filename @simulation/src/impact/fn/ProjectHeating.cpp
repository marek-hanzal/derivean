#include "impact/fn/ProjectHeating.hpp"

#include "impact/constant/MergerFits.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::impact {

std::optional<HeatingMoments> polygonMoments(std::span<const math::Vector3Double> corners,
                                             const math::Vector3Double& normalIntegral, double solidAngle,
                                             const math::Vector3Double& heatingAxis) noexcept {
    if (corners.size() < 3 || !(solidAngle > 0.0 && std::isfinite(solidAngle))) {
        return {};
    }
    // Surface divergence theorem on oriented great-circle arcs. See docs/architecture.md,
    // Impact heating. The two moments integrate to zero on a closed sphere.
    double secondIntegral = 0.0;
    auto first = corners.back();
    for (const auto& last : corners) {
        const auto cross = math::computeCrossProduct(first, math::subtractVectors(last, first));
        const double denominator = 1.0 + math::computeDotProduct(first, last);
        if (!(denominator > 0.0)) {
            return {};
        }
        secondIntegral += math::computeDotProduct(heatingAxis, cross) *
                          math::computeDotProduct(heatingAxis, math::addVectors(first, last)) / denominator;
        first = last;
    }
    const double linear = math::computeDotProduct(heatingAxis, normalIntegral) / solidAngle;
    const double quadratic = 0.5 * secondIntegral / solidAngle;
    if (!(std::abs(linear) <= 1.0 && quadratic >= -0.5 && quadratic <= 1.0)) {
        return {};
    }
    return HeatingMoments{1.0, linear, quadratic};
}

std::optional<HeatingMoments> shellHeating(double angleRadians, double innerRadiusFraction,
                                           double outerRadiusFraction) noexcept {
    constexpr double roundoff = 32.0 * std::numeric_limits<double>::epsilon();
    constexpr double angleStep = std::numbers::pi / 12;
    if (!(innerRadiusFraction > 0.0 && innerRadiusFraction < outerRadiusFraction && outerRadiusFraction <= 1.0 &&
          angleRadians >= 2 * angleStep - roundoff && angleRadians <= 4 * angleStep + roundoff)) {
        return {};
    }
    // Linear interpolation between the nearest two tabulated angles. Only
    // absorb inverse-trig roundoff at the two ends of the scenario interval.
    const std::size_t lower = angleRadians < 3 * angleStep ? 0 : 1;
    const double fraction = std::clamp(angleRadians / angleStep - (2.0 + lower), 0.0, 1.0);
    // Equation 10 has powers -2 through +2. Multiplying by the volume weight r²
    // gives ordinary polynomial moments. Cancel the shell thickness before division.
    double innerPower = 1.0;
    double dividedDifference = 1.0;
    std::array<double, 3> sums{};
    for (std::size_t index = 0; index < heatingProfiles[lower].size(); ++index) {
        const double integral = dividedDifference / static_cast<double>(index + 1);
        for (std::size_t degree = 0; degree < sums.size(); ++degree) {
            sums[degree] += integral * std::lerp(heatingProfiles[lower][index][degree],
                                                 heatingProfiles[lower + 1][index][degree], fraction);
        }
        innerPower *= innerRadiusFraction;
        dividedDifference = outerRadiusFraction * dividedDifference + innerPower;
    }
    const double meanRadiusSquared = (outerRadiusFraction * outerRadiusFraction +
                                      innerRadiusFraction * (outerRadiusFraction + innerRadiusFraction)) /
                                     3.0;
    return HeatingMoments{sums[0] / meanRadiusSquared, sums[1] / meanRadiusSquared, sums[2] / meanRadiusSquared};
}

} // namespace derivean::simulation::impact
