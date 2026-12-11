#pragma once

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet-surface/fn/PublishPlanetCoolingSnapshot.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <chrono>
#include <cstdint>
#include <optional>
#include <stop_token>
#include <thread>

namespace derivean::application::test {

[[nodiscard]] inline std::optional<SurfaceCoolingSnapshot> waitForCoolingWorkerSnapshot(
    SurfaceCoolingWorker& worker, const SurfaceCoolingRequest& request) {
    using namespace std::chrono_literals;
    worker.request(request);
    const auto deadline = std::chrono::steady_clock::now() + 10s;
    while (std::chrono::steady_clock::now() < deadline) {
        if (auto snapshot = worker.takeReady()) {
            return snapshot;
        }
        std::this_thread::sleep_for(1ms);
    }
    return std::nullopt;
}

[[nodiscard]] inline std::optional<simulation::secularThermal::SecularThermalPlanetState>
evaluateSurfaceCoolingFromFreshSession(SurfaceCoolingRequest request) {
    SurfaceCoolingSession session;
    return sampleSurfaceCooling(session, request);
}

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

    // A cancelled first tick must leave no canonical state, sample or run identity.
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
        cancelledFirstSession, {{4.568e9 * yearSeconds}, baseSeed, standardLevel, 1U}, stopSource.get_token());
    canceller.join();
    if (cancelledFirstSample || cancelledFirstSession.canonicalState || cancelledFirstSession.sampledState ||
        cancelledFirstSession.worldRunIdentifier || cancelledFirstSession.latestRequestedClock) {
        return false;
    }
    const double nextAgeSeconds = 100.0 * yearSeconds;
    const auto runTwoAfterCancel =
        sampleSurfaceCooling(cancelledFirstSession, {{nextAgeSeconds}, baseSeed, standardLevel, 2U});
    if (!runTwoAfterCancel || !cancelledFirstSession.worldRunIdentifier ||
        *cancelledFirstSession.worldRunIdentifier != 2U ||
        runTwoAfterCancel->ledger.cumulativeRadiatedEnergyJoules < 0.0) {
        return false;
    }

    SurfaceCoolingWorker worker;
    const auto runOneFirst = waitForCoolingWorkerSnapshot(worker, {{500.0 * yearSeconds}, baseSeed, coarseLevel, 1U});
    if (!runOneFirst || runOneFirst->worldRunIdentifier != 1U || !runOneFirst->secularThermal) {
        return false;
    }

    worker.confirmPending();
    const auto tentative = waitForCoolingWorkerSnapshot(worker, {{1200.0 * yearSeconds}, baseSeed, coarseLevel, 1U});
    worker.discardPending();
    const auto retry = waitForCoolingWorkerSnapshot(worker, {{1200.0 * yearSeconds}, baseSeed, coarseLevel, 1U});
    if (!tentative || !tentative->secularThermal || !retry || !retry->secularThermal ||
        tentative->secularThermal->ledger.cumulativeRadiatedEnergyJoules !=
            retry->secularThermal->ledger.cumulativeRadiatedEnergyJoules ||
        tentative->secularThermal->completedSubstepCount != retry->secularThermal->completedSubstepCount) {
        return false;
    }

    // Queue a long run-1 step, discard it as on reset/seed switch, and immediately submit run 2 with another seed.
    worker.request({{4.568e9 * yearSeconds}, baseSeed, coarseLevel, 1U});
    std::this_thread::sleep_for(2ms);
    worker.discardPending();

    const auto runTwo = waitForCoolingWorkerSnapshot(worker, {{500.0 * yearSeconds}, alternateSeed, coarseLevel, 2U});
    if (!runTwo || runTwo->worldRunIdentifier != 2U || !runTwo->secularThermal ||
        runTwo->secularThermal->configuration.impactSeed != alternateSeed) {
        return false;
    }

    // Same seed on run 3 without discardPending() must reinitialize cleanly and match run 2 identically.
    const auto runThreeSameSeed =
        waitForCoolingWorkerSnapshot(worker, {{500.0 * yearSeconds}, alternateSeed, coarseLevel, 3U});
    if (!runThreeSameSeed || runThreeSameSeed->worldRunIdentifier != 3U || !runThreeSameSeed->secularThermal ||
        runThreeSameSeed->secularThermal->meanMantlePotentialTemperatureKelvin !=
            runTwo->secularThermal->meanMantlePotentialTemperatureKelvin) {
        return false;
    }

    // Switching back to baseSeed on run 4 without discardPending() must match run 1 identically.
    const auto runFourReplay = waitForCoolingWorkerSnapshot(worker, {{500.0 * yearSeconds}, baseSeed, coarseLevel, 4U});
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

// Verifies switching to Live while a >5 s jump is in flight does not clamp targetClock backward behind requestedClock
// (which would freeze live play after the jump finishes), and that unchanged-relief snapshot publication keeps
// terrain.revision stable while relief changes bump it.
[[nodiscard]] inline bool verifyLiveClockJumpToLiveAndReliefRevision() {
    using namespace std::chrono_literals;
    using namespace simulation::time;
    ui::DiagnosticHud inspector;
    SurfaceTeleport teleport;
    engine::surfaceExplorer::SurfacePlayerCollision collision;
    SurfaceCoolingWorker coolingWorker;
    PlanetSurfaceSessionState session{};
    session.inspector = &inspector;
    session.teleport = &teleport;
    session.collision = &collision;
    session.coolingWorker = &coolingWorker;
    session.orbitConfiguration = simulation::astronomy::makePostImpactOrbitConfiguration();
    session.navigation.globeSubdivisionLevel = simulation::sphere::coarsePostImpactSubdivisionLevel;

    const auto coarseState = simulation::secularThermal::initializeSecularThermalPlanet(
        {.subdivisionLevel = simulation::sphere::coarsePostImpactSubdivisionLevel});
    publishPlanetCoolingSnapshot(session, coarseState, true);
    const std::uint64_t initialRevision = session.terrain.revision;
    publishPlanetCoolingSnapshot(session, coarseState, true);
    const bool unchangedReliefKeepsRevision = (session.terrain.revision == initialRevision);
    if (session.terrain.planetaryCells && !session.terrain.planetaryCells->cellColumns.empty()) {
        session.terrain.planetaryCells->cellColumns.front().topLayer += 1;
    }
    publishPlanetCoolingSnapshot(session, coarseState, true);
    const bool changedReliefBumpsRevision = (session.terrain.revision == initialRevision + 1U);

    // Start at t = 0 and request a +1 day jump (86,400 s > a single live interval), then switch to Live while the
    // worker is still computing (before pollPlanetCoolingWorker drains the result).
    session.timeline.confirmedClock = {};
    session.timeline.targetClock = {};
    session.astronomyClock = {};
    const auto jumpNotice = requestPlanetAdvance(session, 86'400.0);
    if (jumpNotice != nullptr || !session.computing) {
        return false;
    }
    applyPlanetTimeControl(session, {.action = orbit::DesktopTimeControl::Action::Live});
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + 100'000'000);
    const bool preservedInFlightJump = areSimulationClocksEqual(session.timeline.targetClock, session.requestedClock) &&
                                       session.timeline.acceptedTicks == 1 && session.timeline.completedTicks == 0;

    // Wait for the in-flight jump publication to complete and confirm live play advances immediately instead of
    // freezing.
    const auto deadline = std::chrono::steady_clock::now() + 10s;
    while (session.computing && std::chrono::steady_clock::now() < deadline) {
        pollPlanetCoolingWorker(session);
        std::this_thread::sleep_for(1ms);
    }
    if (session.computing || session.failed || compareSimulationClocks(session.timeline.confirmedClock, {}) <= 0) {
        return false;
    }
    const SimulationClock postJumpConfirmed = session.timeline.confirmedClock;
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + 250'000'000);
    const bool liveResumedAfterJump =
        session.computing && computeSimulationClockDifferenceSeconds(session.requestedClock, postJumpConfirmed) >= 0.25;
    coolingWorker.discardPending();
    return unchangedReliefKeepsRevision && changedReliefBumpsRevision && preservedInFlightJump && liveResumedAfterJump;
}

} // namespace derivean::application::test
