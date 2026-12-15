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
    const auto slope = section.transverseSlope + seconds * section.tiltPerSecond;
    double pivot = 0, weight = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        const auto owner = surface.owners[side];
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == surface.oppositeCorners[side]) {
                continue;
            }
            const auto point =
                addVectors(volumes[owner].cornersMeters[corner], scaleVector(rates[side][corner], seconds));
            pivot += masses[owner] *
                     (point.*vertical - slope * (point.*across) - section.longitudinalSlope * (point.*along));
            weight += masses[owner];
        }
    }
    const auto spacing = section.spacingMeters;
    const auto step = spacing * std::abs(slope);
    pivot = std::nearbyint((pivot / weight) / step) * step;
    const auto orientation = std::copysign(1., section.tiltPerSecond * (surface.normal.*vertical));
    for (std::size_t side = 0; side < 2; ++side) {
        const auto owner = surface.owners[side];
        const auto opposite = surface.oppositeCorners[side];
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == opposite) {
                continue;
            }
            const auto current = rates[side][corner];
            const auto position = volumes[owner].cornersMeters[corner];
            const auto direction = (side == 0 ? -1 : 1) * orientation;
            const auto coordinate = position.*across + seconds * (current.*across) +
                                    2 * seconds * seconds * section.shearPerSecond * (current.*along);
            const auto transverse = spacing * (std::nearbyint(coordinate / spacing) + direction * (half ? 2 : 6));
            const auto longitudinal = position.*along + seconds * (current.*along);
            const auto elevation = pivot + slope * transverse + section.longitudinalSlope * longitudinal;
            auto& target = rates[side][corner];
            target.*across = (transverse - position.*across) / seconds;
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
