#pragma once

#include "procedural-audio/schema/SolidImpactEvent.hpp"

namespace derivean::engine::proceduralAudio {

// Explicit timed secondary contact event produced by an approximate ballistic sub-debris model when the caller does
// not simulate sub-voxel fragments directly in rigid-body physics. Kept decoupled from the single-event audio voice.
struct ScheduledSolidImpactEvent {
    double arrivalTimeOffsetSeconds = 0.0;
    SolidImpactEvent impactEvent{};
};

} // namespace derivean::engine::proceduralAudio
