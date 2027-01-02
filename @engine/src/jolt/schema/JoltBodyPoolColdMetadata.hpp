#pragma once

#include "string-identifier/schema/StringIdentifier.hpp"

#include <Jolt/Jolt.h>

#include <Jolt/Math/Quat.h>
#include <Jolt/Math/Real.h>
#include <Jolt/Physics/Body/MotionQuality.h>
#include <Jolt/Physics/Collision/Shape/Shape.h>

#include <cstdint>

namespace derivean::engine::jolt {

// Cold per-body creation, shape ownership, and diagnostic metadata stored in a parallel SplitHotColdSlotMap array
// indexed by the exact same JoltBodyHandle so inspector and lifecycle queries never pollute hot physics scans.
struct JoltBodyPoolColdMetadata {
    JPH::RVec3 initialPositionMeters{0.0, 0.0, 0.0};
    JPH::Quat initialRotation{JPH::Quat::sIdentity()};
    JPH::ShapeRefC shape{};
    std::uint64_t creationSequence = 0U;
    stringIdentifier::StringIdentifier diagnosticTag{};
    JPH::EMotionQuality motionQuality = JPH::EMotionQuality::Discrete;
    bool isSensor = false;
};

} // namespace derivean::engine::jolt
