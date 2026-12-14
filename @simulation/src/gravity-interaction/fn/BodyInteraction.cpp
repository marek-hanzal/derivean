#include "gravity-interaction/fn/BodyInteraction.hpp"
#include "gravity-interaction/constant/GravityQuadrature.hpp"
#include "gravity-interaction/fn/IntegrateRegion.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/TetrahedronGravity.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <optional>

namespace derivean::simulation::gravity {
namespace {
using world::Vector3Double;
using InteractionResult = std::expected<GravityInteraction, std::string>;

// Beck (1.186) at degree -1 gives four vertex-face and three opposite-edge terms.
// Split each edge difference parallelogram into two equal triangles. Radial integration
// converts all ten triangle means into equal apex potentials (docs/gravity-interaction.md).
InteractionResult selfInteraction(const world::MaterialVolume& volume, double massKilograms) {
    world::CompensatedSum potential;
    const auto& corners = volume.cornersMeters;
    for (const auto vertex : corners) {
        const auto sample = tetrahedronGravity(volume, massKilograms, vertex);
        if (!sample) {
            return std::unexpected(sample.error());
        }
        accumulate(potential, sample->potentialJoulesPerKilogram);
    }
    for (std::size_t endpoint = 1; endpoint < 4; ++endpoint) {
        const auto first = corners[1 + endpoint % 3];
        const auto second = corners[1 + (endpoint + 1) % 3];
        const auto diagonalStart = subtractVectors(first, corners[0]);
        const auto diagonalEnd = subtractVectors(second, corners[endpoint]);
        for (const auto other : {subtractVectors(first, corners[endpoint]), subtractVectors(second, corners[0])}) {
            const world::MaterialVolume cone{{Vector3Double{}, diagonalStart, diagonalEnd, other}};
            const auto sample = tetrahedronGravity(cone, massKilograms, {});
            if (!sample) {
                return std::unexpected(sample.error());
            }
            accumulate(potential, sample->potentialJoulesPerKilogram);
        }
    }
    GravityInteraction result{};
    result.energyJoules = (massKilograms / 10) * combined(potential);
    return result;
}

template <std::size_t nodeCount>
GravityInteraction productRule(const GravityBody& first, const GravityBody& second,
                               const std::array<QuadratureNode<4>, nodeCount>& nodes, double strength) {
    const auto offset = subtractVectors(second.centroidMeters, first.centroidMeters);
    std::array<Vector3Double, nodeCount> secondPositions{};
    for (std::size_t index = 0; index < nodes.size(); ++index) {
        secondPositions[index] = quadraturePosition(second.centeredVolume.cornersMeters, nodes[index]);
    }
    GravityInteraction total{};
    for (const auto& node : nodes) {
        const auto firstArm = quadraturePosition(first.centeredVolume.cornersMeters, node);
        const auto displacement = subtractVectors(offset, firstArm);
        for (std::size_t index = 0; index < nodes.size(); ++index) {
            const auto separation = addVectors(displacement, secondPositions[index]);
            const double squaredDistance = computeVectorLengthSquared(separation);
            const double attraction = strength * node.weight * nodes[index].weight / std::sqrt(squaredDistance);
            const auto force = scaleVector(separation, attraction / squaredDistance);
            total.energyJoules -= attraction;
            total.forceOnFirstNewtons = addVectors(total.forceOnFirstNewtons, force);
            total.firstTorqueNewtonMeters =
                addVectors(total.firstTorqueNewtonMeters, computeCrossProduct(firstArm, force));
            total.secondTorqueNewtonMeters =
                addVectors(total.secondTorqueNewtonMeters, computeCrossProduct(force, secondPositions[index]));
        }
    }
    return total;
}

// Match both mass exponents to the distance so the weighted G m1 m2 / r³ coefficients
// retain precision. Restore physical units only after summing each entire rule.
GravityInteraction restoreScale(GravityInteraction result, int exponent) {
    const auto restore = [exponent](Vector3Double vector) {
        return Vector3Double{std::ldexp(vector.coordinateX, exponent), std::ldexp(vector.coordinateY, exponent),
                             std::ldexp(vector.coordinateZ, exponent)};
    };
    result.energyJoules = std::ldexp(result.energyJoules, exponent);
    result.forceOnFirstNewtons = restore(result.forceOnFirstNewtons);
    result.firstTorqueNewtonMeters = restore(result.firstTorqueNewtonMeters);
    result.secondTorqueNewtonMeters = restore(result.secondTorqueNewtonMeters);
    return result;
}

template <std::size_t cornerCount>
InteractionResult sampleSource(const GravityBody& target, const GravityBody& source,
                               const std::array<Vector3Double, cornerCount>& corners, const auto& nodes,
                               Vector3Double apex) {
    const auto offset = subtractVectors(target.centroidMeters, source.centroidMeters);
    GravityInteraction total{};
    for (const auto& node : nodes) {
        const auto position = quadraturePosition(corners, node);
        const auto sample =
            tetrahedronGravity(source.centeredVolume, source.massKilograms, addVectors(position, offset));
        if (!sample) {
            return std::unexpected(sample.error());
        }
        const double mass = target.massKilograms * node.weight;
        // A common apex permits exact radial integration. See docs/gravity-interaction.md.
        constexpr bool face = cornerCount == 3;
        total.energyJoules += (face ? 0.6 : 1.0) * mass * sample->potentialJoulesPerKilogram;
        const auto force = scaleVector(sample->accelerationMetersPerSecondSquared, (face ? 0.75 : 1.0) * mass);
        const auto arm = face ? addVectors(apex, scaleVector(subtractVectors(position, apex), 0.8)) : position;
        total.forceOnFirstNewtons = addVectors(total.forceOnFirstNewtons, force);
        total.firstTorqueNewtonMeters = addVectors(total.firstTorqueNewtonMeters, computeCrossProduct(arm, force));
        // Every central reaction from the continuous source passes through this same quadrature site.
        total.secondTorqueNewtonMeters =
            addVectors(total.secondTorqueNewtonMeters, computeCrossProduct(force, addVectors(arm, offset)));
    }
    return total;
}

InteractionResult oppositeFace(const GravityBody& target, const GravityBody& source, std::size_t opposite) {
    const auto& corners = target.centeredVolume.cornersMeters;
    const std::array face{corners[(opposite + 1) % 4], corners[(opposite + 2) % 4], corners[(opposite + 3) % 4]};
    return integrateRegion(
        target, source, face,
        [&](const auto& vertices, const auto& nodes) {
            return sampleSource(target, source, vertices, nodes, corners[opposite]);
        },
        faceDegreeFour, faceDegreeSix);
}

auto sharedVertex(const world::MaterialVolume& first, const world::MaterialVolume& second) {
    // Use the same S01 corner slots after a rigid turn or an exchange of the two sources.
    const auto rank = [](std::size_t left, std::size_t right) {
        return std::pair{std::max(left, right), std::min(left, right)};
    };
    std::optional<std::pair<std::size_t, std::size_t>> selected;
    for (std::size_t firstIndex = 0; firstIndex < 4; ++firstIndex) {
        const auto point = first.cornersMeters[firstIndex];
        for (std::size_t secondIndex = 0; secondIndex < 4; ++secondIndex) {
            if (point == second.cornersMeters[secondIndex] &&
                (!selected || rank(firstIndex, secondIndex) < rank(selected->first, selected->second))) {
                selected.emplace(firstIndex, secondIndex);
            }
        }
    }
    return selected;
}

InteractionResult radialIntegral(const GravityBody& first, const GravityBody& second, std::size_t left,
                                 std::size_t right) {
    auto result = oppositeFace(first, second, left);
    if (!result) {
        return result;
    }
    auto reverse = oppositeFace(second, first, right);
    if (!reverse) {
        return std::unexpected(reverse.error());
    }
    accumulateInteraction(*result, exchanged(*reverse));
    return result;
}

// Two transposed apex slots or equally large targets leave no preferred direction.
InteractionResult average(const GravityBody& first, const GravityBody& second, const GravityInteraction& forward,
                          const InteractionResult& reverse) {
    if (!reverse) {
        return std::unexpected(reverse.error());
    }
    GravityInteraction mean{};
    accumulateInteraction(mean, forward, 0.5);
    accumulateInteraction(mean, *reverse, 0.5);
    if (interactionDifference(forward, *reverse, first, second, mean) > 2 * integrationTolerance) {
        return std::unexpected("Gravity integration disagrees across equivalent orientations");
    }
    return mean;
}

InteractionResult volumeIntegral(const GravityBody& target, const GravityBody& source) {
    return integrateRegion(
        target, source, target.centeredVolume.cornersMeters,
        [&](const auto& vertices, const auto& nodes) {
            return sampleSource(target, source, vertices, nodes, {});
        },
        volumeDegreeFive, volumeDegreeSix);
}
} // namespace

InteractionResult bodyInteraction(const GravityBody& first, const GravityBody& second,
                                  const world::MaterialVolume& firstExtent, const world::MaterialVolume& secondExtent) {
    if (&first == &second) {
        return selfInteraction(firstExtent, first.massKilograms);
    }
    if (const auto apex = sharedVertex(firstExtent, secondExtent)) {
        const auto [left, right] = *apex;
        auto pair = radialIntegral(first, second, left, right);
        if (!pair || left == right || firstExtent.cornersMeters[right] != secondExtent.cornersMeters[left]) {
            return pair;
        }
        return average(first, second, *pair, radialIntegral(first, second, right, left));
    }
    const auto separation = subtractVectors(second.centroidMeters, first.centroidMeters);
    const double distance = computeVectorLength(separation);
    if (std::isfinite(distance) && distance > first.radiusMeters + second.radiusMeters) {
        int firstExponent = 0;
        int secondExponent = 0;
        const double firstFraction = std::frexp(first.massKilograms, &firstExponent);
        const double secondFraction = std::frexp(second.massKilograms, &secondExponent);
        const int distancePower = 2 * std::ilogb(distance);
        const int exponent = firstExponent + secondExponent - distancePower;
        const double strength = std::ldexp(newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                                               firstFraction * secondFraction,
                                           distancePower);
        const auto coarse = restoreScale(productRule(first, second, volumeDegreeFive, strength), exponent);
        const auto fine = restoreScale(productRule(first, second, volumeDegreeSix, strength), exponent);
        if (resolvedNumbers(coarse) && resolvedNumbers(fine) &&
            interactionDifference(coarse, fine, first, second, fine) <= integrationTolerance) {
            return fine;
        }
    }
    // Integrate over the smaller body, resolving the larger source continuously.
    if (second.radiusMeters * (1 + geometryTieMargin) < first.radiusMeters) {
        return volumeIntegral(second, first).transform(exchanged);
    }
    auto forward = volumeIntegral(first, second);
    if (!forward || first.radiusMeters * (1 + geometryTieMargin) < second.radiusMeters) {
        return forward;
    }
    return average(first, second, *forward, volumeIntegral(second, first).transform(exchanged));
}
} // namespace derivean::simulation::gravity
