#include "motion-contact/fn/SpinningSection.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <cmath>

namespace derivean::simulation::motion {
namespace {
void place(const MotionStage& start, const SlidingSurface& surface, double seconds, ContactConstraint& rates,
           bool half) {
    const auto& section = *surface.turn->spin;
    const auto along = section.longitudinal, across = section.transverse, vertical = section.vertical;
    const auto& volumes = start.matter->fields->extents;
    const auto& masses = start.gravity.mechanics.field->massesKilograms;
    const auto anchor = (surface.oppositeCorners.front() + 1) % 4;
    const auto origin = volumes[surface.owners.front()].cornersMeters[anchor];
    const auto referenceSpeed = rates.front()[anchor].*along;
    const auto slope = section.transverseSlope + seconds * section.tiltPerSecond;
    double pivot = 0, weight = 0, longitudinalSum = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        const auto owner = surface.owners[side];
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == surface.oppositeCorners[side]) {
                continue;
            }
            const auto position = subtractVectors(volumes[owner].cornersMeters[corner], origin);
            const auto rate = rates[side][corner];
            const auto point = addVectors(position, scaleVector(rate, seconds));
            longitudinalSum += masses[owner] * (rate.*along - referenceSpeed);
            pivot += masses[owner] *
                     (point.*vertical - slope * (point.*across) - section.longitudinalSlope * (point.*along));
            weight += masses[owner];
        }
    }
    // Measure both faces from one moving reference. Common translation
    // cancels before the sum and cannot induce a transverse displacement.
    const auto longitudinalMean = longitudinalSum / weight;
    const auto spacing = section.spacingMeters;
    // A turn through horizontal still has an elevation increment from the
    // initial tilt. Use that increment at the crossing. Remainder avoids
    // forming a potentially unrepresentable quotient for a shallow tilt.
    const auto step = spacing * std::abs(slope == 0 ? section.transverseSlope : slope);
    pivot /= weight;
    if (step > 0) {
        pivot -= std::remainder(pivot, step);
    }
    const auto orientation = std::copysign(1., section.tiltPerSecond * (surface.normal.*vertical));
    for (std::size_t side = 0; side < 2; ++side) {
        const auto owner = surface.owners[side];
        const auto opposite = surface.oppositeCorners[side];
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == opposite) {
                continue;
            }
            const auto current = rates[side][corner];
            const auto absolute = volumes[owner].cornersMeters[corner];
            const auto position = subtractVectors(absolute, origin);
            const auto direction = (side == 0 ? -1 : 1) * orientation;
            const auto relativeSpeed = (current.*along - referenceSpeed) - longitudinalMean;
            const auto coordinate = position.*across + seconds * (current.*across) +
                                    2 * seconds * seconds * section.shearPerSecond * relativeSpeed;
            const auto transverse = spacing * (std::nearbyint(coordinate / spacing) + direction * (half ? 2 : 6));
            auto& target = rates[side][corner];
            target.*across = (transverse - position.*across) / seconds;
            // Form the plane on the coordinates actually seen by slidingImpulse.
            const auto stored = subtractVectors(addVectors(absolute, scaleVector(target, seconds)), origin);
            const auto elevation = pivot + slope * (stored.*across) + section.longitudinalSlope * (stored.*along);
            target.*vertical = (elevation - position.*vertical) / seconds;
            rates[side][opposite] = addVectors(rates[side][opposite], subtractVectors(current, target));
        }
    }
}
} // namespace

void placeSpinningSection(const MotionStage& start, const SlidingSurface& surface, double seconds,
                          ContactConstraint& drift, ContactConstraint& midpoint) {
    midpoint = drift;
    place(start, surface, 0.5 * seconds, midpoint, true);
    place(start, surface, seconds, drift, false);
}

bool clearSpinningPath(const MotionStage& start, const SlidingSurface& surface, double seconds,
                       const ContactConstraint& drift, const ContactConstraint& midpoint) {
    const auto& extents = start.matter->fields->extents;
    for (bool first : {true, false}) {
        world::moving::CornerPaths paths;
        for (std::size_t side = 0; side < 2; ++side) {
            for (std::size_t corner = 0; corner < 4; ++corner) {
                auto initial = extents[surface.owners[side]].cornersMeters[corner];
                const auto middle = addVectors(initial, scaleVector(midpoint[side][corner], 0.5 * seconds));
                const auto end = addVectors(initial, scaleVector(drift[side][corner], seconds));
                paths[4 * side + corner] = {first ? initial : middle, first ? middle : end};
            }
        }
        const auto contact = world::moving::sweptContact(paths, false);
        if (!contact || (*contact && (**contact).timeFraction < 1)) {
            return false;
        }
    }
    return true;
}
} // namespace derivean::simulation::motion
