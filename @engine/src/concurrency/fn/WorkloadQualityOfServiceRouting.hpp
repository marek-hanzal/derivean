#pragma once

#include "branchless-math/fn/CompilerAssumptions.hpp"
#include "concurrency/schema/WorkloadQualityOfServiceClass.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "threading/schema/ThreadQualityOfService.hpp"

#include <optional>

namespace derivean::engine::concurrency {

// Routes latency-critical foreground work (Jolt collision baking, active surface stepping, audio synthesis) onto
// Performance cores, progressive streaming preparation onto Utility, and background compression/autosave onto
// Efficiency cores (Apple Silicon CPU Optimization Guide, docs/credits.md).
[[nodiscard]] constexpr core::threading::ThreadQualityOfService resolveThreadQualityOfService(
    WorkloadQualityOfServiceClass workloadClass) noexcept {
    switch (workloadClass) {
    case WorkloadQualityOfServiceClass::ForegroundCollisionPhysics:
    case WorkloadQualityOfServiceClass::ForegroundSurfaceStepping:
    case WorkloadQualityOfServiceClass::ForegroundAudioSynthesis:
        return core::threading::ThreadQualityOfService::PerformanceCore;
    case WorkloadQualityOfServiceClass::BackgroundStreamingPreparation:
        return core::threading::ThreadQualityOfService::Utility;
    case WorkloadQualityOfServiceClass::BackgroundCheckpointCompression:
    case WorkloadQualityOfServiceClass::BackgroundDeltaAutosave:
        return core::threading::ThreadQualityOfService::EfficiencyCore;
    }
    branchlessMath::markUnreachable();
}

inline void applyWorkloadQualityOfService(WorkloadQualityOfServiceClass workloadClass) noexcept {
    core::threading::applyCurrentThreadQualityOfService(resolveThreadQualityOfService(workloadClass));
}

// Queries the active kernel thread QoS class when the host OS exposes it (macOS pthread_get_qos_class_np, Windows
// thread priority), returning std::nullopt on platforms without an inspectable QoS mapping.
[[nodiscard]] std::optional<core::threading::ThreadQualityOfService> queryCurrentThreadQualityOfService() noexcept;

} // namespace derivean::engine::concurrency
