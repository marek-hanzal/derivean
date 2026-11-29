#pragma once

#include "voxel/type/Volume.hpp"

#include <Jolt/Jolt.h>
#include <Jolt/Physics/Body/MassProperties.h>

namespace derivean {

struct DebrisMass {
    JPH::Vec3 center;
    JPH::MassProperties properties;
};

DebrisMass debrisMassProperties(const Voxels& voxels, float bodyMass);

} // namespace derivean
