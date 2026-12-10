#pragma once

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "threading/fn/PreferredNativeWorkerCount.hpp"
#include "threading/service/NativeThreadPool.hpp"

#include <optional>

namespace derivean::application::test {

inline simulation::ParallelExecutor sharedTestParallelExecutor() {
    static engine::threading::NativeThreadPool workers{
        engine::threading::ThreadQualityOfService::PerformanceCore,
        engine::threading::preferredNativeWorkerCount(engine::threading::ThreadQualityOfService::PerformanceCore),
    };
    return simulation::ParallelExecutor{
        &workers,
        workers.workerCount() + 1U,
        [](void* context, std::size_t count, simulation::ParallelExecutor::Task task, void* taskContext) noexcept {
            static_cast<engine::threading::NativeThreadPool*>(context)->executeParallelFor(
                static_cast<std::uint32_t>(count), [=](std::uint32_t item, std::uint32_t slot) noexcept {
                    task(taskContext, item, slot);
                });
        },
    };
}

inline std::optional<simulation::postImpact::PostImpactPlanetCooling> evaluateSurfaceCoolingParallel(
    SurfaceCoolingRequest request) {
    SurfaceCoolingSession session;
    return sampleSurfaceCooling(session, request, {}, sharedTestParallelExecutor());
}

inline const std::optional<simulation::postImpact::PostImpactPlanetCooling>& sharedHundredThousandYearCooling() {
    constexpr double hundredThousandYearsSeconds = 100000.0 * 365.25 * 86400.0;
    static const auto cached = evaluateSurfaceCoolingParallel({{hundredThousandYearsSeconds}});
    return cached;
}

} // namespace derivean::application::test
