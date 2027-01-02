#pragma once

#include "slot-map/schema/SlotHandle.hpp"

namespace derivean::engine::jolt {

struct JoltBodyHandleTag {};

// Strongly typed 64-bit generational handle addressing a live JPH::BodyID inside JoltBodyPool.
using JoltBodyHandle = slotMap::SlotHandle<JoltBodyHandleTag>;

} // namespace derivean::engine::jolt
