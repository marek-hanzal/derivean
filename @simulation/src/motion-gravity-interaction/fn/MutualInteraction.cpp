#include "gravity-interaction/fn/InteractionArithmetic.hpp"
#include "gravity-kernel/constant/DistantQuadrature.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "motion-gravity-interaction/constant/CloseQuadrature.hpp"
#include "motion-gravity-interaction/fn/Interaction.hpp"
#include "motion-gravity-kernel/fn/SourceMoment.hpp"

namespace derivean::simulation::gravity::affine {
namespace {
using world::Vector3Double;

void distribute(Corners& forces, Vector3Double force, const QuadratureNode<4>& node) {
    for (std::size_t corner = 0; corner < 4; ++corner) {
        forces[corner] = addVectors(forces[corner], scaleVector(force, node.coordinates[corner]));
    }
}

Interaction distantPair(const SourceGeometry& first, const SourceGeometry& second, Vector3Double separationMeters,
                        double strength) {
    std::array<Vector3Double, volumeDegreeFive.size()> positions;
    std::array<Vector3Double, volumeDegreeFive.size()> reactions{};
    for (std::size_t index = 0; index < positions.size(); ++index) {
        positions[index] =
            addVectors(separationMeters, quadraturePosition(second.cornersMeters, volumeDegreeFive[index]));
    }
    Interaction result{};
    for (const auto& node : volumeDegreeFive) {
        const auto point = quadraturePosition(first.cornersMeters, node);
        const double weight = node.weight * strength;
        Vector3Double force{};
        for (std::size_t index = 0; index < positions.size(); ++index) {
            const auto displacement = subtractVectors(positions[index], point);
            const double squared = computeVectorLengthSquared(displacement);
            const double attraction = weight * volumeDegreeFive[index].weight / std::sqrt(squared);
            result.energyJoules -= attraction;
            const auto term = scaleVector(displacement, attraction / squared);
            force = addVectors(force, term);
            reactions[index] = subtractVectors(reactions[index], term);
        }
        distribute(result.firstNewtons, force, node);
    }
    for (std::size_t index = 0; index < positions.size(); ++index) {
        distribute(result.secondNewtons, reactions[index], volumeDegreeFive[index]);
    }
    return result;
}

Interaction sampledPair(const SourceGeometry& target, const SourceGeometry& source, Vector3Double targetOffsetMeters,
                        bool close, double strength) {
    Interaction result{};
    const auto evaluate = [&](const QuadratureNode<4>& node) {
        const auto position = addVectors(targetOffsetMeters, quadraturePosition(target.cornersMeters, node));
        const auto sample = sourceMoment(source, position);
        const double weight = strength * node.weight;
        result.energyJoules -= weight * sample.inverseDistancePerMeter;
        Vector3Double force{};
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto reaction = scaleVector(sample.derivativesPerSquareMeter[corner], weight);
            result.secondNewtons[corner] = addVectors(result.secondNewtons[corner], reaction);
            force = subtractVectors(force, reaction);
        }
        distribute(result.firstNewtons, force, node);
    };
    if (close) {
        for (const auto& node : closeQuadrature) {
            evaluate(node);
        }
    } else {
        for (const auto& point : kernel::distantQuadrature) {
            evaluate({point.barycentric, point.massFraction});
        }
    }
    return result;
}

// Differentiate the interpolated energy, including the derivative of the geometry-dependent rule weight.
template <class Evaluate, class Differentiate>
Interaction transition(double coordinate, double lower, double upper, const Evaluate& evaluate,
                       const Differentiate& differentiate) {
    if (coordinate <= lower) {
        return evaluate(false);
    }
    if (coordinate >= upper) {
        return evaluate(true);
    }
    const double position = (coordinate - lower) / (upper - lower);
    const double weight = position * position * (3 - 2 * position);
    const auto left = evaluate(false);
    const auto right = evaluate(true);
    const double difference = right.energyJoules - left.energyJoules;
    const double rate = -difference * 6 * position * (1 - position) / (upper - lower);
    Interaction result{};
    result.energyJoules = left.energyJoules + weight * difference;
    const auto blend = [&](Vector3Double first, Vector3Double second, Vector3Double gradient) {
        return addVectors(addVectors(scaleVector(first, 1 - weight), scaleVector(second, weight)),
                          scaleVector(gradient, rate));
    };
    for (std::size_t corner = 0; corner < 4; ++corner) {
        const auto [firstGradient, secondGradient] = differentiate(corner);
        result.firstNewtons[corner] = blend(left.firstNewtons[corner], right.firstNewtons[corner], firstGradient);
        result.secondNewtons[corner] = blend(left.secondNewtons[corner], right.secondNewtons[corner], secondGradient);
    }
    return result;
}
} // namespace

Interaction mutualInteraction(const SourceGeometry& first, const SourceGeometry& second, Vector3Double separationMeters,
                              double firstMassKilograms, double secondMassKilograms) {
    const double strength =
        newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * firstMassKilograms * secondMassKilograms;
    const double size = first.meanSquaredRadiusSquareMeters + second.meanSquaredRadiusSquareMeters;
    const double relativeSize = first.meanSquaredRadiusSquareMeters / size;
    const double distanceRatio = computeVectorLengthSquared(separationMeters) / size;
    const auto sizeDerivative = [&](std::size_t corner) {
        return std::pair{scaleVector(first.cornersMeters[corner], 0.5 * (1 - relativeSize) / size),
                         scaleVector(second.cornersMeters[corner], -0.5 * relativeSize / size)};
    };
    const auto distanceDerivative = [&](std::size_t corner) {
        return std::pair{
            scaleVector(addVectors(separationMeters, scaleVector(first.cornersMeters[corner], distanceRatio)),
                        -0.5 / size),
            scaleVector(subtractVectors(separationMeters, scaleVector(second.cornersMeters[corner], distanceRatio)),
                        0.5 / size)};
    };
    const auto continuousSource = [&](bool medium) {
        return transition(
            relativeSize, 0.42, 0.58,
            [&](bool reverse) {
                if (!reverse) {
                    return sampledPair(first, second, scaleVector(separationMeters, -1), !medium, strength);
                }
                auto result = sampledPair(second, first, separationMeters, !medium, strength);
                std::swap(result.firstNewtons, result.secondNewtons);
                return result;
            },
            sizeDerivative);
    };
    return transition(
        distanceRatio, 4.0, 6.0,
        [&](bool distant) {
            if (distant) {
                return distantPair(first, second, separationMeters, strength);
            }
            return transition(distanceRatio, 0.65, 1.05, continuousSource, distanceDerivative);
        },
        distanceDerivative);
}
} // namespace derivean::simulation::gravity::affine
