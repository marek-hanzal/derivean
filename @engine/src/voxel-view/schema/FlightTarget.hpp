#pragma once
#include "camera/schema/FlightState.hpp"
#include "planet-run/schema/Revision.hpp"
#include "surface-height/schema/SurfaceCrossing.hpp"

namespace derivean::engine::voxelView {
struct FlightTarget {
    camera::FlightState flight;
    world::SurfaceCrossing crossing;
    planetRun::Revision revision;
};
} // namespace derivean::engine::voxelView
