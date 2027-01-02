#pragma once

#include <Jolt/Jolt.h>

#include <Jolt/Physics/Body/BodyID.h>

namespace derivean::engine::jolt {

// Contiguous pool payload pairing a live Jolt body identifier with generational SlotMap lifetime tracking.
struct JoltBodyPoolEntry {
    JPH::BodyID bodyIdentifier{};
};

} // namespace derivean::engine::jolt
