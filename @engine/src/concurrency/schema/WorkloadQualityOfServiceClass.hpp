#pragma once

#include <cstdint>

namespace derivean::engine::concurrency {

// Semantic engine workload classes mapped onto Performance-core vs. Efficiency-core OS thread scheduling classes
// (Apple Silicon CPU Optimization Guide, docs/credits.md).
enum class WorkloadQualityOfServiceClass : std::uint8_t {
    ForegroundCollisionPhysics = 0,
    ForegroundSurfaceStepping = 1,
    ForegroundAudioSynthesis = 2,
    BackgroundStreamingPreparation = 3,
    BackgroundCheckpointCompression = 4,
    BackgroundDeltaAutosave = 5,
};

} // namespace derivean::engine::concurrency
