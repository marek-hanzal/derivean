#include "gravity-interaction/TranslatedPair.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <vector>

namespace derivean::simulation::test::gravityInteraction {
namespace {
using world::Vector3Double;

// A two-point rule on each interval. Equal weights, matched variance (width squared / 12).
std::vector<double> positions(unsigned divisions) {
    std::vector<double> result;
    for (unsigned index = 0; index < divisions; ++index) {
        for (double sign : {-1.0, 1.0}) {
            result.push_back((index + 0.5 + sign / std::sqrt(12.0)) / divisions);
        }
    }
    return result;
}

Vector3Double interpolate(const std::vector<Vector3Double>& points, double first, double second, double& jacobian) {
    if (points.size() == 1) {
        return points.front();
    }
    auto line = addVectors(scaleVector(points[0], 1 - first), scaleVector(points[1], first));
    if (points.size() == 2) {
        return line;
    }
    jacobian *= 1 - second;
    return addVectors(scaleVector(line, 1 - second), scaleVector(points[2], second));
}
} // namespace

// Direct difference density of two independent uniform barycentric coordinates (docs/gravity-interaction.md).
// Conditional means give both moments exactly before numerical integration. No point-field calls.
TranslatedPair translatedPair(Vector3Double translationMeters, unsigned divisions) {
    constexpr double gravitation = 6.67430e-11;
    const auto nodes = positions(divisions);
    const double weight = 1.0 / static_cast<double>(nodes.size());
    const auto& corners = skew.cornersMeters;
    const auto center =
        scaleVector(addVectors(addVectors(corners[0], corners[1]), addVectors(corners[2], corners[3])), 0.25);
    TranslatedPair result;
    for (unsigned mask = 1; mask < 15; ++mask) {
        std::vector<Vector3Double> positive;
        std::vector<Vector3Double> negative;
        for (unsigned index = 0; index < 4; ++index) {
            ((mask & (1U << index)) ? positive : negative).push_back(subtractVectors(corners[index], center));
        }
        for (double first : nodes) {
            for (double second : nodes) {
                double jacobian = 1;
                const auto positivePoint = interpolate(positive, first, second, jacobian);
                const auto negativePoint = interpolate(negative, second, first, jacobian);
                const auto difference = subtractVectors(positivePoint, negativePoint);
                const double factor = gravitation * firstKilograms * jacobian * weight * weight;
                result.selfEnergyJoules -= 0.15 * factor * firstKilograms / computeVectorLength(difference);
                for (double radius : nodes) {
                    const auto separation = addVectors(translationMeters, scaleVector(difference, radius));
                    const double distance = computeVectorLength(separation);
                    const double remainder = 1 - radius;
                    const double attraction = 6 * factor * secondKilograms * weight * radius * radius * remainder *
                                              remainder * remainder / distance;
                    const auto force = scaleVector(separation, attraction / (distance * distance));
                    result.mutualEnergyJoules -= attraction;
                    result.forceNewtons = addVectors(result.forceNewtons, force);
                    result.firstTorqueNewtonMeters = addVectors(
                        result.firstTorqueNewtonMeters, computeCrossProduct(scaleVector(negativePoint, radius), force));
                    result.secondTorqueNewtonMeters =
                        addVectors(result.secondTorqueNewtonMeters,
                                   computeCrossProduct(force, scaleVector(positivePoint, radius)));
                }
            }
        }
    }
    return result;
}
} // namespace derivean::simulation::test::gravityInteraction
