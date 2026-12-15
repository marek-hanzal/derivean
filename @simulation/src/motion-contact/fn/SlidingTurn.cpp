#include "motion-contact/fn/SlidingTurn.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-contact/fn/RuledContact.hpp"
#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include <limits>

namespace derivean::simulation::motion {
namespace {
using world::Vector3Double;
}

std::optional<SlidingTurn> slidingTurn(const MotionStage& stage, const SlidingSurface& surface, Vector3Double slip,
                                       double uncertainty) {
    if (auto common = ruledContact(stage, surface, slip, uncertainty)) {
        return common;
    }
    const auto normal = surface.normal;
    const auto axis = normalizeVector(projectOntoTangentPlane(slip, normal));
    const auto transverse = normalizeVector(computeCrossProduct(normal, axis));
    SlidingTurn turn{axis, transverse};
    const auto& extents = stage.matter->fields->extents;
    const auto origin = extents[surface.owners.front()].cornersMeters.front();
    double lower = std::numeric_limits<double>::infinity(), upper = -lower;
    Vector3Double first{}, last{};
    double tangentResolution = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        const auto owner = surface.owners[side];
        const auto& velocities = stage.mesh.velocities[owner];
        const auto& volume = extents[owner];
        const auto bound = velocityResolution(volume, velocities);
        tangentResolution +=
            computeDotProduct(bound, Vector3Double{std::abs(transverse.coordinateX), std::abs(transverse.coordinateY),
                                                   std::abs(transverse.coordinateZ)});
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == surface.oppositeCorners[side]) {
                continue;
            }
            const auto coordinate =
                computeDotProduct(subtractVectors(volume.cornersMeters[corner], origin), transverse);
            turn.transverseFractions[side][corner] = coordinate;
            if (coordinate < lower) {
                lower = coordinate;
                first = velocities[corner];
            }
            if (coordinate > upper) {
                upper = coordinate;
                last = velocities[corner];
            }
        }
    }
    const auto difference = subtractVectors(last, first);
    turn.normalSpeedDifference = computeDotProduct(difference, normal);
    if (!(upper > lower) || std::abs(turn.normalSpeedDifference) <= uncertainty) {
        return std::nullopt;
    }
    // In a section perpendicular to slip the six corners must move on one line.
    // Test the actual velocities before imposing this kinematic condition on the drift.
    for (std::size_t side = 0; side < 2; ++side) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == surface.oppositeCorners[side]) {
                continue;
            }
            auto& coordinate = turn.transverseFractions[side][corner];
            coordinate = (coordinate - lower) / (upper - lower);
            const auto relative = subtractVectors(stage.mesh.velocities[surface.owners[side]][corner], first);
            const auto error = subtractVectors(relative, scaleVector(difference, coordinate));
            if (std::abs(computeDotProduct(error, normal)) > uncertainty ||
                std::abs(computeDotProduct(error, transverse)) > tangentResolution) {
                return std::nullopt;
            }
        }
    }
    return turn;
}

void projectTurningDrift(const SlidingSurface& surface, const std::array<double, 2>& masses, ContactConstraint& drift,
                         bool variation) {
    const auto& turn = *surface.turn;
    const auto slope = variation ? 0. : turn.normalSpeedDifference;
    // The transverse speed is affine across the section. Eliminating the opposite
    // corner at fixed element mean gives the two-column Gram matrix Bᵀ(I+11ᵀ)B.
    double constant = 0, mixed = 0, square = 0, translation = 0, stretch = 0, normal = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        double sum = 0, squared = 0, total = 0, moment = 0;
        const double mass = masses[side];
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == surface.oppositeCorners[side]) {
                continue;
            }
            const auto coordinate = turn.transverseFractions[side][corner];
            const auto speed = computeDotProduct(drift[side][corner], turn.transverse);
            sum += coordinate;
            squared += coordinate * coordinate;
            total += speed;
            moment += coordinate * speed;
            normal += mass * (computeDotProduct(drift[side][corner], surface.normal) - coordinate * slope);
        }
        constant += 12 * mass;
        mixed += 4 * sum * mass;
        square += (squared + sum * sum) * mass;
        translation += 4 * total * mass;
        stretch += (moment + sum * total) * mass;
    }
    const auto gradient = (stretch - mixed * translation / constant) / (square - mixed * mixed / constant);
    const auto intercept = (translation - gradient * mixed) / constant;
    const auto normalSpeed = variation ? 0. : normal / (3 * (masses[0] + masses[1]));
    for (std::size_t side = 0; side < 2; ++side) {
        auto& opposite = drift[side][surface.oppositeCorners[side]];
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == surface.oppositeCorners[side]) {
                continue;
            }
            auto& rate = drift[side][corner];
            const auto coordinate = turn.transverseFractions[side][corner];
            const auto longitudinal = scaleVector(turn.axis, computeDotProduct(rate, turn.axis));
            const auto lateral = scaleVector(turn.transverse, intercept + coordinate * gradient);
            const auto elevation = scaleVector(surface.normal, normalSpeed + coordinate * slope);
            const auto next = addVectors(longitudinal, addVectors(lateral, elevation));
            opposite = addVectors(opposite, subtractVectors(rate, next));
            rate = next;
        }
    }
}
} // namespace derivean::simulation::motion
