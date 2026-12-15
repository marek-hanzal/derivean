#include "motion-contact/fn/RuledContact.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include <cmath>

namespace derivean::simulation::motion {
// A unique pair of parallel lines through the six face vertices determines
// the common axis even after pressure induces shear along the contact.
std::optional<SlidingTurn> ruledContact(const MotionStage& stage, const SlidingSurface& surface,
                                        world::Vector3Double slip, double uncertainty) {
    const auto& extents = stage.matter->fields->extents;
    const auto owner = surface.owners.front();
    const auto& face = extents[owner].cornersMeters;
    const auto& velocities = stage.mesh.velocities[owner];
    const auto opposite = surface.oppositeCorners.front();
    std::optional<SlidingTurn> result;
    for (std::size_t offset = 0; offset < 3; ++offset) {
        const auto corner = [&](std::size_t index) {
            return (opposite + 1 + (offset + index) % 3) % 4;
        };
        const auto base = corner(0), tip = corner(2);
        const auto first = world::exactPlanePosition(face[base]), last = world::exactPlanePosition(face[tip]);
        const auto edge = world::faceDifference(world::exactPlanePosition(face[corner(1)]), first);
        const auto parallel = [&](const auto& position, const auto& origin) {
            return world::faceCrossProduct(world::faceDifference(position, origin), edge) == world::ExactPosition{};
        };
        const auto axis = normalizeVector(world::roundExactPosition(edge));
        SlidingTurn candidate{axis, normalizeVector(computeCrossProduct(surface.normal, axis))};
        candidate.transverseFractions.front()[tip] = 1;
        unsigned onEdge = 0, onParallel = 0;
        for (std::size_t index = 0; index < 4; ++index) {
            if (index == surface.oppositeCorners.back()) {
                continue;
            }
            const auto position = world::exactPlanePosition(extents[surface.owners.back()].cornersMeters[index]);
            if (parallel(position, first)) {
                ++onEdge;
            } else if (parallel(position, last)) {
                ++onParallel;
                candidate.transverseFractions.back()[index] = 1;
            }
        }
        if (onEdge != 2 || onParallel != 1) {
            continue;
        }
        // Congruent faces have several possible axes. Use their velocity field instead.
        if (result) {
            return std::nullopt;
        }
        // Affine normal derivative between the tip and its perpendicular foot on
        // the edge. The two traces agree on the positive-area overlap.
        const auto fraction = world::roundRationalToBinary64(
            world::faceDotProduct(world::faceDifference(last, first), edge) / world::faceDotProduct(edge, edge));
        const auto along = scaleVector(subtractVectors(velocities[corner(1)], velocities[base]), fraction);
        const auto across = subtractVectors(subtractVectors(velocities[tip], velocities[base]), along);
        candidate.normalSpeedDifference = computeDotProduct(across, surface.normal);
        result = candidate;
    }
    if (!result || std::abs(result->normalSpeedDifference) <= uncertainty ||
        std::abs(computeDotProduct(slip, result->axis)) <= uncertainty) {
        return std::nullopt;
    }
    return result;
}
} // namespace derivean::simulation::motion
