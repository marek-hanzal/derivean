#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <chrono>
#include <limits>
#include <optional>
#include <thread>

namespace derivean::application::test {

// Verifies that split SimulationClock ordering remains authoritative around 4.568 Gyr (where binary64
// scalar projection has a 32 s ULP): forward sub-ULP steps reuse the cached geological sample while
// advancing latestRequestedClock, and backward sub-ULP seeks (< 32 s) rebuild session history cleanly.
[[nodiscard]] inline bool verifyDeepEpochClockBoundaryAuthority() {
    using namespace simulation::time;
    using namespace std::chrono_literals;
    constexpr auto seed = simulation::secularThermal::defaultPlanetImpactSeed;
    constexpr auto coarseLevel = simulation::sphere::coarsePostImpactSubdivisionLevel;

    const SimulationClock generationEnd = simulation::chronology::planetGenerationEnd;
    const SimulationClock oneSecondBeforeEnd = advanceSimulationClock(generationEnd, -1.0);
    const SimulationClock quarterSecondAfterEnd = advanceSimulationClock(generationEnd, 0.25);
    const SimulationClock halfSecondBeforeEnd = advanceSimulationClock(generationEnd, -0.5);

    SurfaceCoolingSession session;
    const bool invalidClocksRejected =
        !sampleSurfaceCooling(session, {{-1.0e-9, 0.0}, seed, coarseLevel}) &&
        !sampleSurfaceCooling(session, {{0.0, std::numeric_limits<double>::quiet_NaN()}, seed, coarseLevel}) &&
        !sampleSurfaceCooling(session, {{1.0e308, 1.0e308}, seed, coarseLevel});

    const auto atBeforeEnd = sampleSurfaceCooling(session, {oneSecondBeforeEnd, seed, coarseLevel});
    const bool recordedBeforeEnd = atBeforeEnd && session.latestRequestedClock &&
                                   areSimulationClocksEqual(*session.latestRequestedClock, oneSecondBeforeEnd);

    // Rejecting invalid clocks on a populated session must preserve latestRequestedClock & cache.
    const bool populatedInvalidRejected =
        !sampleSurfaceCooling(
            session, {{generationEnd.epochSeconds, std::numeric_limits<double>::quiet_NaN()}, seed, coarseLevel}) &&
        session.latestRequestedClock && areSimulationClocksEqual(*session.latestRequestedClock, oneSecondBeforeEnd);

    const std::uint64_t cachedSubstepCount = session.canonicalState->completedSubstepCount;
    const auto atGenerationEnd = sampleSurfaceCooling(session, {generationEnd, seed, coarseLevel});
    const bool forwardBoundaryCachedAndTracked =
        atGenerationEnd && session.canonicalState->completedSubstepCount == cachedSubstepCount &&
        session.latestRequestedClock && areSimulationClocksEqual(*session.latestRequestedClock, generationEnd);

    const auto atQuarterAfterEnd = sampleSurfaceCooling(session, {quarterSecondAfterEnd, seed, coarseLevel});
    const bool forwardLiveTickCachedAndTracked =
        atQuarterAfterEnd && session.canonicalState->completedSubstepCount == cachedSubstepCount &&
        session.latestRequestedClock && areSimulationClocksEqual(*session.latestRequestedClock, quarterSecondAfterEnd);

    // Seek backward by 0.75 s across 4.568 Gyr (inside the 32 s binary64 step): must reset and replay
    // deterministically.
    const auto soughtBackward = sampleSurfaceCooling(session, {halfSecondBeforeEnd, seed, coarseLevel});
    const bool backwardSubResolutionReplayed =
        soughtBackward && session.latestRequestedClock &&
        areSimulationClocksEqual(*session.latestRequestedClock, halfSecondBeforeEnd) &&
        soughtBackward->meanMantlePotentialTemperatureKelvin == atBeforeEnd->meanMantlePotentialTemperatureKelvin;

    // Verify SurfaceCoolingWorker preserves exact split clocks across 4.568 Gyr - 1 s -> 4.568 Gyr -> +0.25 s -> -0.5
    // s.
    SurfaceCoolingWorker worker;
    const auto waitForSnapshot = [&](const SimulationClock& clock) -> std::optional<SurfaceCoolingSnapshot> {
        worker.request({clock, seed, coarseLevel, 1U});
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
    const bool workerSplitClocksValid =
        workerBefore && workerBefore->secularThermal &&
        areSimulationClocksEqual(workerBefore->clock, oneSecondBeforeEnd) && workerBoundary &&
        workerBoundary->secularThermal && areSimulationClocksEqual(workerBoundary->clock, generationEnd) &&
        workerAfter && workerAfter->secularThermal &&
        areSimulationClocksEqual(workerAfter->clock, quarterSecondAfterEnd) && workerBackward &&
        workerBackward->secularThermal && areSimulationClocksEqual(workerBackward->clock, halfSecondBeforeEnd) &&
        workerBackward->secularThermal->core.coreMantleBoundaryTemperatureKelvin ==
            workerBefore->secularThermal->core.coreMantleBoundaryTemperatureKelvin &&
        workerBackward->secularThermal->meanMantlePotentialTemperatureKelvin ==
            workerBefore->secularThermal->meanMantlePotentialTemperatureKelvin;

    return invalidClocksRejected && recordedBeforeEnd && populatedInvalidRejected && forwardBoundaryCachedAndTracked &&
           forwardLiveTickCachedAndTracked && backwardSubResolutionReplayed && workerSplitClocksValid;
}

} // namespace derivean::application::test
