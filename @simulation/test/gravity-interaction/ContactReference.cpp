#include "gravity-interaction/ContactReference.hpp"
#include "gravity-reference/Quadrature.hpp"

namespace derivean::simulation::test::gravityInteraction {
namespace {
using Point = std::array<double, 2>;
using Rule = std::span<const gravityReference::WeightedCoordinate>;

// Integrate over pairs of planar positions at fixed difference, then over lower depth.
// The upper depth integral is elementary. See docs/gravity-contact.md.
void integrateColumns(const ContactGeometry& geometry, Rule rule, gravity::GravityInteraction& result,
                      double horizontal, double vertical, double weight) {
    const auto [lowerHeight, upperHeight, shift, skew, side, gap, bevelSlope] = geometry;
    const double minimumFirst = std::max(-horizontal, 0.0);
    const double minimumSecond = std::max(-vertical, 0.0);
    const double available = 1 - minimumFirst - minimumSecond - std::max(horizontal + vertical, 0.0);
    const double separationX = horizontal + shift + skew * vertical;
    const double separationY = side * vertical;
    const double columnScale = std::sqrt(1 + bevelSlope * bevelSlope);
    const double centroidShift = shift + bevelSlope * (upperHeight - lowerHeight) / 4;
    for (auto [remaining, intervalWeight] : rule) {
        const double sum = (1 - remaining) * available;
        const double lowerLimit = remaining * available + std::max(0.0, horizontal + vertical);
        const double upperLimit = remaining * available + std::max(0.0, -horizontal - vertical);
        const double thickness = upperHeight * upperLimit;
        const double meanSecond = minimumSecond + 0.5 * sum - 0.25;
        const double armX = minimumFirst + 0.5 * sum - 0.25 + skew * meanSecond;
        const double armY = side * meanSecond;
        const double fraction = 36 * weight * available * intervalWeight * sum * lowerLimit * upperLimit;
        for (auto [depth, depthWeight] : rule) {
            const double lower = lowerHeight * lowerLimit * depth;
            const double armZ = lowerHeight / 4 - lower;
            // Exact line averages from the two endpoint displacement vectors.
            const world::Vector3Double start{separationX - bevelSlope * lower, separationY, gap + lower};
            const auto end = addVectors(start, {bevelSlope * thickness, 0, thickness});
            const double firstDistance = computeVectorLength(start);
            const double secondDistance = computeVectorLength(end);
            const double length = thickness * columnScale;
            const double factor = fraction * depthWeight;
            const auto directions =
                addVectors(scaleVector(start, 1 / firstDistance), scaleVector(end, 1 / secondDistance));
            const auto force =
                scaleVector(directions, factor / (firstDistance * secondDistance + computeDotProduct(start, end)));
            result.energyJoules -= 2 * factor * std::atanh(length / (firstDistance + secondDistance)) / length;
            result.forceOnFirstNewtons = addVectors(result.forceOnFirstNewtons, force);
            const world::Vector3Double firstArm{armX - bevelSlope * armZ, armY, armZ};
            const auto secondArm = subtractVectors(firstArm, {centroidShift, 0, gap + (lowerHeight + upperHeight) / 4});
            result.firstTorqueNewtonMeters =
                addVectors(result.firstTorqueNewtonMeters, computeCrossProduct(firstArm, force));
            result.secondTorqueNewtonMeters =
                addVectors(result.secondTorqueNewtonMeters, computeCrossProduct(force, secondArm));
        }
    }
}

void integrateSector(const ContactGeometry& geometry, Rule rule, gravity::GravityInteraction& result, Point start,
                     Point first, Point second) {
    const double area =
        std::abs((first[0] - start[0]) * (second[1] - start[1]) - (first[1] - start[1]) * (second[0] - start[0]));
    const auto distance = [&](Point point) {
        return std::hypot(point[0] + geometry.shift, point[1]);
    };
    const double length = std::max({distance(start), distance(first), distance(second)});
    const bool aligned = distance(start) == 0;
    const int panels = geometry.shift == 0 ? 1 : (aligned ? 8 : 4);
    double lower = 0;
    double upper = std::min((aligned ? geometry.gap : geometry.shift) / length, 1.0);
    while (lower < 1) {
        for (int panel = 0; panel < panels; ++panel) {
            for (auto [radius, radialWeight] : rule) {
                const double outward = lower + (upper - lower) * radius;
                for (auto [along, angularWeight] : rule) {
                    const double fraction = (panel + along) / panels;
                    const auto component = [&](std::size_t index) {
                        return start[index] + outward * ((1 - fraction) * (first[index] - start[index]) +
                                                         fraction * (second[index] - start[index]));
                    };
                    const double weight = area * (upper - lower) * radialWeight * angularWeight * outward / panels;
                    integrateColumns(geometry, rule, result, component(0), component(1), weight);
                }
            }
        }
        lower = upper;
        upper = std::min(1.0, 2 * upper);
    }
}
} // namespace

// Both masses and the Newtonian constant are factored out.
gravity::GravityInteraction contactReference(const ContactGeometry& geometry, int order) {
    if (!(geometry.gap > 0 && geometry.shift >= 0 && geometry.shift < 1 && order > 1)) {
        throw std::invalid_argument("contact reference needs a positive gap, shift in [0,1) and order above one");
    }
    const auto rule = gravityReference::coordinates(order);
    gravity::GravityInteraction result{};
    constexpr std::array<Point, 6> boundary{{{1, 0}, {0, 1}, {-1, 1}, {-1, 0}, {0, -1}, {1, -1}}};
    for (std::size_t index = 0; index < boundary.size(); ++index) {
        const auto first = boundary[index];
        const auto second = boundary[(index + 1) % boundary.size()];
        if (geometry.shift > 0 && (index == 2 || index == 3)) {
            const Point centered{-geometry.shift, 0};
            integrateSector(geometry, rule, result, centered, first, second);
            integrateSector(geometry, rule, result, centered, {}, index == 2 ? first : second);
        } else {
            integrateSector(geometry, rule, result, {}, first, second);
        }
    }
    return result;
}
} // namespace derivean::simulation::test::gravityInteraction
