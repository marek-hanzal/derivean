#pragma once

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <thread>

namespace derivean::application::test {

// Verifies that worldRunIdentifier invalidates cached session state even for the same seed and clock,
// and that SurfaceCoolingWorker stamps exact worldRunIdentifier values while isolating runs across cancellation.
[[nodiscard]] inline bool verifySurfaceCoolingSnapshotIdentity(const simulation::ParallelExecutor& executor) {
    using namespace std::chrono_literals;
    constexpr double yearSeconds = 365.25 * 86400.0;
    constexpr auto baseSeed = simulation::postImpact::referenceImpactThermalSeed;
    constexpr auto alternateSeed = baseSeed + 1U;

    struct DispatchCounter {
        const simulation::ParallelExecutor* innerExecutor = nullptr;
        std::size_t dispatchCount = 0U;
    };

    DispatchCounter counter{&executor, 0U};
    const simulation::ParallelExecutor countingExecutor{
        &counter, executor.slotCount,
        [](void* context, std::size_t count, simulation::ParallelExecutor::Task task, void* taskContext) {
            auto* state = static_cast<DispatchCounter*>(context);
            ++state->dispatchCount;
            if (state->innerExecutor->dispatch != nullptr) {
                state->innerExecutor->dispatch(state->innerExecutor->context, count, task, taskContext);
            } else {
                for (std::size_t item = 0U; item < count; ++item) {
                    task(taskContext, item, 0U);
                }
            }
        }};

    // Same-seed, same-clock run-ID-only cache invalidation check on SurfaceCoolingSession.
    SurfaceCoolingSession directSession;
    const SurfaceCoolingRequest sameSeedRunOne{
        {86400.0}, baseSeed, std::nullopt, false, simulation::sphere::coarsePostImpactSubdivisionLevel, 1U,
    };
    const auto firstSample = sampleSurfaceCooling(directSession, sameSeedRunOne, {}, countingExecutor);
    if (!firstSample || counter.dispatchCount == 0U) {
        return false;
    }
    counter.dispatchCount = 0U;
    const auto cachedSameRun = sampleSurfaceCooling(directSession, sameSeedRunOne, {}, countingExecutor);
    if (!cachedSameRun || counter.dispatchCount != 0U) {
        return false;
    }
    SurfaceCoolingRequest sameSeedRunTwo = sameSeedRunOne;
    sameSeedRunTwo.worldRunIdentifier = 2U;
    counter.dispatchCount = 0U;
    const auto invalidatedByRunIdentifier = sampleSurfaceCooling(directSession, sameSeedRunTwo, {}, countingExecutor);
    if (!invalidatedByRunIdentifier || counter.dispatchCount == 0U ||
        invalidatedByRunIdentifier->radiatedEnergyJoules != firstSample->radiatedEnergyJoules) {
        return false;
    }

    SurfaceCoolingWorker worker;
    const auto waitForSnapshot = [&](const SurfaceCoolingRequest& request) -> std::optional<SurfaceCoolingSnapshot> {
        worker.request(request);
        const auto deadline = std::chrono::steady_clock::now() + 10s;
        while (std::chrono::steady_clock::now() < deadline) {
            if (auto snapshot = worker.takeReady()) {
                return snapshot;
            }
            std::this_thread::sleep_for(1ms);
        }
        return std::nullopt;
    };

    const auto runOneFirst = waitForSnapshot({
        {500.0 * yearSeconds},
        baseSeed,
        std::nullopt,
        true,
        simulation::sphere::coarsePostImpactSubdivisionLevel,
        1U,
    });
    if (!runOneFirst || runOneFirst->worldRunIdentifier != 1U || !runOneFirst->cooling ||
        !runOneFirst->secularThermal) {
        return false;
    }

    // Queue a long run-1 step, discard it as on reset/seed switch, and immediately submit run 2 with another seed.
    worker.request({
        {4.5e9 * yearSeconds},
        baseSeed,
        std::nullopt,
        true,
        simulation::sphere::coarsePostImpactSubdivisionLevel,
        1U,
    });
    std::this_thread::sleep_for(2ms);
    worker.discardPending();

    const auto runTwo = waitForSnapshot({
        {500.0 * yearSeconds},
        alternateSeed,
        std::nullopt,
        true,
        simulation::sphere::coarsePostImpactSubdivisionLevel,
        2U,
    });
    if (!runTwo || runTwo->worldRunIdentifier != 2U || !runTwo->cooling || !runTwo->secularThermal ||
        runTwo->cooling->origin.impactSeed != alternateSeed) {
        return false;
    }

    // Same seed on run 3 without discardPending() must reinitialize cleanly and match run 2 identically.
    const auto runThreeSameSeed = waitForSnapshot({
        {500.0 * yearSeconds},
        alternateSeed,
        std::nullopt,
        true,
        simulation::sphere::coarsePostImpactSubdivisionLevel,
        3U,
    });
    if (!runThreeSameSeed || runThreeSameSeed->worldRunIdentifier != 3U || !runThreeSameSeed->cooling ||
        !runThreeSameSeed->secularThermal ||
        runThreeSameSeed->cooling->radiatedEnergyJoules != runTwo->cooling->radiatedEnergyJoules ||
        runThreeSameSeed->secularThermal->meanMantlePotentialTemperatureKelvin !=
            runTwo->secularThermal->meanMantlePotentialTemperatureKelvin) {
        return false;
    }

    // Switching back to baseSeed on run 4 without discardPending() must match run 1 identically.
    const auto runFourReplay = waitForSnapshot({
        {500.0 * yearSeconds},
        baseSeed,
        std::nullopt,
        true,
        simulation::sphere::coarsePostImpactSubdivisionLevel,
        4U,
    });
    if (!runFourReplay || runFourReplay->worldRunIdentifier != 4U || !runFourReplay->cooling ||
        !runFourReplay->secularThermal) {
        return false;
    }

    return simulation::time::areSimulationClocksEqual(runFourReplay->clock, runOneFirst->clock) &&
           runFourReplay->cooling->origin.impactSeed == baseSeed &&
           runFourReplay->cooling->radiatedEnergyJoules == runOneFirst->cooling->radiatedEnergyJoules &&
           runFourReplay->secularThermal->meanMantlePotentialTemperatureKelvin ==
               runOneFirst->secularThermal->meanMantlePotentialTemperatureKelvin &&
           runFourReplay->secularThermal->core.coreMantleBoundaryTemperatureKelvin ==
               runOneFirst->secularThermal->core.coreMantleBoundaryTemperatureKelvin;
}

} // namespace derivean::application::test
