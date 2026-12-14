#pragma once
#include "planet-motion-force/schema/MotionForces.hpp"
#include "planet-motion-mesh/schema/MotionMesh.hpp"
#include "planet-motion/schema/MotionGravity.hpp"
#include "planet-motion/schema/MotionMaterial.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::simulation::motion {
struct MotionStage {
    world::MatterView matter;
    MotionMesh mesh;
    MotionMaterial material;
    MotionGravity gravity;
    MotionForces forces;
};
} // namespace derivean::simulation::motion
