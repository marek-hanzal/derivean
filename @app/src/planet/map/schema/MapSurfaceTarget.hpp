#pragma once
#include "planet-run/schema/Revision.hpp"
#include "planet-view/schema/Ray.hpp"

namespace derivean::application {
// The direction points back into the vacuum interval of the original pick.
// Only the flight controller can determine a safe destination on this side.
struct MapSurfaceTarget {
    engine::planetRun::Revision boundary;
    world::Vector3Double positionMeters;
    world::Vector3Double freeSideDirection;
    engine::planetView::Ray pickRay;
};
} // namespace derivean::application
