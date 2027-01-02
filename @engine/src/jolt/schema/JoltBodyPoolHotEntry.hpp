#pragma once

#include <Jolt/Jolt.h>

#include <Jolt/Physics/Body/BodyID.h>
#include <Jolt/Physics/Collision/ObjectLayer.h>

#include <cstdint>
#include <type_traits>

namespace derivean::engine::jolt {

// Compact hot per-body state (8 bytes on 16-bit Jolt object layers, <= 16 bytes on all platforms) iterated linearly
// during per-frame physics synchronization and bulk pool teardown without touching cold shape or creation metadata.
struct JoltBodyPoolHotEntry {
    JPH::BodyID bodyIdentifier{};
    JPH::ObjectLayer objectLayer = 0U;
    std::uint8_t motionType = 0U;
    bool active = false;
};

static_assert(sizeof(JoltBodyPoolHotEntry) <= 16U);
static_assert(std::is_trivially_copyable_v<JoltBodyPoolHotEntry>);

} // namespace derivean::engine::jolt
