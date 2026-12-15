#include "motion-contact/fn/RuledContact.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::motion {
// A continued section has the same three transverse coordinates on both faces.
// The slip and normal gradient must also be consistent with its direction.
std::optional<SlidingTurn> ruledContact(const MotionStage& stage, const SlidingSurface& surface,
                                        world::Vector3Double slip, double uncertainty, double variation) {
    const auto& extents = stage.matter->fields->extents;
    const auto corner = [&](std::size_t side, std::size_t index) {
        return (surface.oppositeCorners[side] + index + 1) % 4;
    };
    const auto point = [&](std::size_t side, std::size_t index) {
        return world::exactPlanePosition(extents[surface.owners[side]].cornersMeters[corner(side, index)]);
    };
    const auto origin = point(0, 0);
    const auto first = world::faceDifference(point(0, 1), origin), second = world::faceDifference(point(0, 2), origin);
    const auto area = world::faceCrossProduct(first, second);
    using Scalar = boost::multiprecision::cpp_rational;
    for (std::size_t other = 0; other < 3; ++other) {
        const auto edge = world::faceDifference(point(1, other), origin);
        if (edge == world::ExactPosition{}) {
            continue;
        }
        const auto axis = normalizeVector(world::roundExactPosition(edge));
        const auto transverse = normalizeVector(computeCrossProduct(surface.normal, axis));
        if (std::abs(computeDotProduct(slip, axis)) <= uncertainty ||
            std::abs(computeDotProduct(slip, transverse)) > uncertainty + variation) {
            continue;
        }
        const auto across = world::faceCrossProduct(area, edge);
        std::array<std::array<Scalar, 3>, 2> values;
        for (std::size_t side = 0; side < 2; ++side) {
            for (std::size_t index = 0; index < 3; ++index) {
                values[side][index] = world::faceDotProduct(across, world::faceDifference(point(side, index), origin));
            }
        }
        if (!std::ranges::is_permutation(values[0], values[1])) {
            continue;
        }
        const auto extremes = std::minmax_element(values[0].begin(), values[0].end());
        const auto lower = *extremes.first, upper = *extremes.second;
        if (upper == lower) {
            continue;
        }
        SlidingTurn turn{axis, transverse};
        for (std::size_t side = 0; side < 2; ++side) {
            for (std::size_t index = 0; index < 3; ++index) {
                turn.transverseFractions[side][corner(side, index)] =
                    world::roundRationalToBinary64((values[side][index] - lower) / (upper - lower));
            }
        }
        // Express the perpendicular width in the two edges of the first triangle.
        const auto& rates = stage.mesh.velocities[surface.owners[0]];
        const auto& reference = rates[corner(0, 0)];
        const auto normalDifference = [&](std::size_t index) {
            return computeDotProduct(subtractVectors(rates[corner(0, index)], reference), surface.normal);
        };
        const Scalar width = (upper - lower) / world::faceDotProduct(across, across);
        const auto coefficient = [&](const world::ExactPosition& product) {
            return world::roundRationalToBinary64(width * world::faceDotProduct(product, area) /
                                                  world::faceDotProduct(area, area));
        };
        turn.normalSpeedDifference = normalDifference(1) * coefficient(world::faceCrossProduct(across, second)) +
                                     normalDifference(2) * coefficient(world::faceCrossProduct(first, across));
        if (std::abs(turn.normalSpeedDifference) <= uncertainty) {
            continue;
        }
        bool valid = true;
        for (std::size_t side = 0; side < 2; ++side) {
            for (std::size_t index = 0; index < 3; ++index) {
                const auto location = corner(side, index);
                const auto relative = subtractVectors(stage.mesh.velocities[surface.owners[side]][location], reference);
                const double offset =
                    turn.transverseFractions[side][location] - turn.transverseFractions[0][corner(0, 0)];
                if (std::abs(computeDotProduct(relative, surface.normal) - offset * turn.normalSpeedDifference) >
                    uncertainty + variation) {
                    valid = false;
                }
            }
        }
        if (valid) {
            return turn;
        }
    }
    return {};
}
} // namespace derivean::simulation::motion
