#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <chrono>
#include <cstddef>
#include <limits>
#include <optional>
#include <thread>

namespace derivean::application::test {

// Verifies that split SimulationClock ordering remains authoritative around 4.5 Gyr (where binary64
// scalar projection has a 16 s ULP): forward sub-ULP steps reuse the cached geological sample while
// advancing latestRequestedClock, and backward sub-ULP seeks (< 16 s) rebuild session history cleanly.
[[nodiscard]] inline bool verifyDeepEpochClockBoundaryAuthority(const simulation::ParallelExecutor& executor) {
    using namespace simulation::time;
    using namespace std::chrono_literals;

    const SimulationClock generationEnd = simulation::chronology::planetGenerationEnd;
    const SimulationClock oneSecondBeforeEnd = advanceSimulationClock(generationEnd, -1.0);
    const SimulationClock quarterSecondAfterEnd = advanceSimulationClock(generationEnd, 0.25);
    const SimulationClock halfSecondBeforeEnd = advanceSimulationClock(generationEnd, -0.5);

    struct CountingExecutorContext {
        const simulation::ParallelExecutor* innerExecutor = nullptr;
        std::size_t dispatchedCount = 0U;
    };

    CountingExecutorContext countingContext{&executor, 0U};
    const simulation::ParallelExecutor countingExecutor{
        &countingContext, executor.slotCount,
        [](void* context, std::size_t count, simulation::ParallelExecutor::Task task, void* taskContext) {
            auto* state = static_cast<CountingExecutorContext*>(context);
            ++state->dispatchedCount;
            if (state->innerExecutor->dispatch != nullptr) {
                state->innerExecutor->dispatch(state->innerExecutor->context, count, task, taskContext);
            } else {
                for (std::size_t item = 0U; item < count; ++item) {
                    task(taskContext, item, 0U);
                }
            }
        }};

    SurfaceCoolingSession session;
    const bool invalidClocksRejected =
        !sampleSurfaceCooling(session, {{-1.0e-9, 0.0}}, {}, countingExecutor) &&
        !sampleSurfaceCooling(session, {{0.0, std::numeric_limits<double>::quiet_NaN()}}, {}, countingExecutor) &&
        !sampleSurfaceCooling(session, {{1.0e308, 1.0e308}}, {}, countingExecutor);

    const auto atBeforeEnd = sampleSurfaceCooling(session, {oneSecondBeforeEnd}, {}, executor);
    const bool recordedBeforeEnd = atBeforeEnd && session.latestRequestedClock &&
                                   areSimulationClocksEqual(*session.latestRequestedClock, oneSecondBeforeEnd);

    // Rejecting invalid clocks or invalid melt plans on a populated session must preserve latestRequestedClock & cache.
    const simulation::postImpact::PostImpactMeltCoolingPlan invalidMeltPlan{
        {generationEnd.epochSeconds, std::numeric_limits<double>::quiet_NaN()}, 0.0};
    countingContext.dispatchedCount = 0U;
    const bool populatedInvalidRejected =
        !sampleSurfaceCooling(session, {{generationEnd.epochSeconds, std::numeric_limits<double>::quiet_NaN()}}, {},
                              countingExecutor) &&
        !sampleSurfaceCooling(session,
                              {oneSecondBeforeEnd, simulation::postImpact::referenceImpactThermalSeed, invalidMeltPlan},
                              {}, countingExecutor) &&
        countingContext.dispatchedCount == 0U && session.latestRequestedClock &&
        areSimulationClocksEqual(*session.latestRequestedClock, oneSecondBeforeEnd);

    countingContext.dispatchedCount = 0U;
    const auto atGenerationEnd = sampleSurfaceCooling(session, {generationEnd}, {}, countingExecutor);
    const bool forwardBoundaryCachedAndTracked = atGenerationEnd && countingContext.dispatchedCount == 0U &&
                                                 session.latestRequestedClock &&
                                                 areSimulationClocksEqual(*session.latestRequestedClock, generationEnd);

    countingContext.dispatchedCount = 0U;
    const auto atQuarterAfterEnd = sampleSurfaceCooling(session, {quarterSecondAfterEnd}, {}, countingExecutor);
    const bool forwardLiveTickCachedAndTracked =
        atQuarterAfterEnd && countingContext.dispatchedCount == 0U && session.latestRequestedClock &&
        areSimulationClocksEqual(*session.latestRequestedClock, quarterSecondAfterEnd);

    // Seek backward by 0.75 s across 4.5 Gyr (inside the 16 s binary64 step): must reset and re-dispatch.
    countingContext.dispatchedCount = 0U;
    const auto soughtBackward = sampleSurfaceCooling(session, {halfSecondBeforeEnd}, {}, countingExecutor);
    const bool backwardSubResolutionReplayed =
        soughtBackward && countingContext.dispatchedCount > 1U && session.latestRequestedClock &&
        areSimulationClocksEqual(*session.latestRequestedClock, halfSecondBeforeEnd);

    // Verify SurfaceCoolingWorker preserves exact split clocks across 4.5 Gyr - 1 s -> 4.5 Gyr -> +0.25 s -> -0.5 s.
    SurfaceCoolingWorker worker;
    const auto waitForSnapshot = [&](const SimulationClock& clock) -> std::optional<SurfaceCoolingSnapshot> {
        worker.request({
            clock,
            simulation::postImpact::referenceImpactThermalSeed,
            std::nullopt,
            true,
            simulation::sphere::coarsePostImpactSubdivisionLevel,
        });
        const auto deadline = std::chrono::steady_clock::now() + 15s;
        while (std::chrono::steady_clock::now() < deadline) {
            if (auto snapshot = worker.takeReady()) {
                return snapshot;
            }
            std::this_thread::sleep_for(1ms);
        }
        return std::nullopt;
    };

    const auto workerBefore = waitForSnapshot(oneSecondBeforeEnd);
    const auto workerBoundary = waitForSnapshot(generationEnd);
    const auto workerAfter = waitForSnapshot(quarterSecondAfterEnd);
    const auto workerBackward = waitForSnapshot(halfSecondBeforeEnd);
    const bool workerSplitClocksValid = workerBefore && workerBefore->cooling && workerBefore->secularThermal &&
                                        areSimulationClocksEqual(workerBefore->clock, oneSecondBeforeEnd) &&
                                        workerBoundary && workerBoundary->cooling && workerBoundary->secularThermal &&
                                        areSimulationClocksEqual(workerBoundary->clock, generationEnd) && workerAfter &&
                                        workerAfter->cooling && workerAfter->secularThermal &&
                                        areSimulationClocksEqual(workerAfter->clock, quarterSecondAfterEnd) &&
                                        workerBackward && workerBackward->cooling && workerBackward->secularThermal &&
                                        areSimulationClocksEqual(workerBackward->clock, halfSecondBeforeEnd) &&
                                        workerBackward->secularThermal->core.coreMantleBoundaryTemperatureKelvin ==
                                            workerBefore->secularThermal->core.coreMantleBoundaryTemperatureKelvin &&
                                        workerBackward->secularThermal->meanMantlePotentialTemperatureKelvin ==
                                            workerBefore->secularThermal->meanMantlePotentialTemperatureKelvin;

    return invalidClocksRejected && recordedBeforeEnd && populatedInvalidRejected && forwardBoundaryCachedAndTracked &&
           forwardLiveTickCachedAndTracked && backwardSubResolutionReplayed && workerSplitClocksValid;
}

} // namespace derivean::application::test
