#pragma once

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <chrono>
#include <cstdint>
#include <optional>
#include <stop_token>
#include <thread>

namespace derivean::application::test {

// Verifies that worldRunIdentifier invalidates cached session state even for the same seed and clock,
// and that SurfaceCoolingWorker stamps exact worldRunIdentifier values while isolating runs across cancellation.
[[nodiscard]] inline bool verifySurfaceCoolingSnapshotIdentity() {
    using namespace std::chrono_literals;
    constexpr double yearSeconds = 365.25 * 86400.0;
    constexpr auto baseSeed = simulation::secularThermal::defaultPlanetImpactSeed;
    constexpr auto alternateSeed = baseSeed + 1U;
    constexpr auto coarseLevel = simulation::sphere::coarsePostImpactSubdivisionLevel;

    // Same-seed, same-clock run-ID-only cache invalidation check on SurfaceCoolingSession.
    SurfaceCoolingSession directSession;
    const SurfaceCoolingRequest sameSeedRunOne{{500.0 * yearSeconds}, baseSeed, coarseLevel, 1U};
    const auto firstSample = sampleSurfaceCooling(directSession, sameSeedRunOne);
    if (!firstSample || !directSession.worldRunIdentifier || *directSession.worldRunIdentifier != 1U) {
        return false;
    }
    const auto cachedSameRun = sampleSurfaceCooling(directSession, sameSeedRunOne);
    if (!cachedSameRun ||
        cachedSameRun->meanMantlePotentialTemperatureKelvin != firstSample->meanMantlePotentialTemperatureKelvin) {
        return false;
    }
    // Mutating the cached sampledState lets us prove worldRunIdentifier invalidates and rebuilds rather than returning
    // stale cached data.
    directSession.sampledState->meanMantlePotentialTemperatureKelvin = -1.0;
    SurfaceCoolingRequest sameSeedRunTwo = sameSeedRunOne;
    sameSeedRunTwo.worldRunIdentifier = 2U;
    const auto invalidatedByRunIdentifier = sampleSurfaceCooling(directSession, sameSeedRunTwo);
    if (!invalidatedByRunIdentifier || !directSession.worldRunIdentifier || *directSession.worldRunIdentifier != 2U ||
        invalidatedByRunIdentifier->meanMantlePotentialTemperatureKelvin !=
            firstSample->meanMantlePotentialTemperatureKelvin) {
        return false;
    }

    // Cancelling the very first request after canonical state advances must still bind worldRunIdentifier
    // so a subsequent same-seed request for a new run reinitializes rather than reusing old canonical state.
    constexpr auto standardLevel = simulation::sphere::standardPlanetarySubdivisionLevel;
    (void)simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        standardLevel, simulation::secularThermal::planetReferenceRadiusMeters);
    SurfaceCoolingSession cancelledFirstSession;
    std::stop_source stopSource;
    std::jthread canceller([&] {
        std::this_thread::sleep_for(15ms);
        stopSource.request_stop();
    });
    const auto cancelledFirstSample = sampleSurfaceCooling(
        cancelledFirstSession, {{4.5e9 * yearSeconds}, baseSeed, standardLevel, 1U}, stopSource.get_token());
    canceller.join();
    if (cancelledFirstSample.has_value() || !cancelledFirstSession.canonicalState ||
        !cancelledFirstSession.worldRunIdentifier || *cancelledFirstSession.worldRunIdentifier != 1U) {
        return false;
    }
    cancelledFirstSession.canonicalState->ledger.cumulativeRadiatedEnergyJoules = -1.0e42;
    const double nextAgeSeconds = cancelledFirstSession.canonicalState->elapsedSeconds + 100.0 * yearSeconds;
    const auto runTwoAfterCancel =
        sampleSurfaceCooling(cancelledFirstSession, {{nextAgeSeconds}, baseSeed, standardLevel, 2U});
    if (!runTwoAfterCancel || !cancelledFirstSession.worldRunIdentifier ||
        *cancelledFirstSession.worldRunIdentifier != 2U ||
        runTwoAfterCancel->ledger.cumulativeRadiatedEnergyJoules < 0.0) {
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

    const auto runOneFirst = waitForSnapshot({{500.0 * yearSeconds}, baseSeed, coarseLevel, 1U});
    if (!runOneFirst || runOneFirst->worldRunIdentifier != 1U || !runOneFirst->secularThermal) {
        return false;
    }

    // Queue a long run-1 step, discard it as on reset/seed switch, and immediately submit run 2 with another seed.
    worker.request({{4.5e9 * yearSeconds}, baseSeed, coarseLevel, 1U});
    std::this_thread::sleep_for(2ms);
    worker.discardPending();

    const auto runTwo = waitForSnapshot({{500.0 * yearSeconds}, alternateSeed, coarseLevel, 2U});
    if (!runTwo || runTwo->worldRunIdentifier != 2U || !runTwo->secularThermal ||
        runTwo->secularThermal->configuration.impactSeed != alternateSeed) {
        return false;
    }

    // Same seed on run 3 without discardPending() must reinitialize cleanly and match run 2 identically.
    const auto runThreeSameSeed = waitForSnapshot({{500.0 * yearSeconds}, alternateSeed, coarseLevel, 3U});
    if (!runThreeSameSeed || runThreeSameSeed->worldRunIdentifier != 3U || !runThreeSameSeed->secularThermal ||
        runThreeSameSeed->secularThermal->meanMantlePotentialTemperatureKelvin !=
            runTwo->secularThermal->meanMantlePotentialTemperatureKelvin) {
        return false;
    }

    // Switching back to baseSeed on run 4 without discardPending() must match run 1 identically.
    const auto runFourReplay = waitForSnapshot({{500.0 * yearSeconds}, baseSeed, coarseLevel, 4U});
    if (!runFourReplay || runFourReplay->worldRunIdentifier != 4U || !runFourReplay->secularThermal) {
        return false;
    }

    return simulation::time::areSimulationClocksEqual(runFourReplay->clock, runOneFirst->clock) &&
           runFourReplay->secularThermal->configuration.impactSeed == baseSeed &&
           runFourReplay->secularThermal->meanMantlePotentialTemperatureKelvin ==
               runOneFirst->secularThermal->meanMantlePotentialTemperatureKelvin &&
           runFourReplay->secularThermal->core.coreMantleBoundaryTemperatureKelvin ==
               runOneFirst->secularThermal->core.coreMantleBoundaryTemperatureKelvin;
}

} // namespace derivean::application::test
