#include "surface-session/SurfaceSessionLifecycleTests.hpp"

#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-session/fn/ResolveSurfaceLocalClock.hpp"

#include <cmath>
#include <cstdio>
#include <memory>

namespace derivean::engine::test::detail {
namespace {

using namespace derivean::engine::seismicMechanics;
using namespace derivean::engine::surfaceBolides;
using namespace derivean::engine::surfaceFlowPatch;
using namespace derivean::engine::surfaceSession;

struct WatchBolideTestHarness {
    PersistentSurfaceFlowStore flowStore{};
    LiveSurfaceBolideSystem bolideSystem{};
    LiveSeismicSystem seismicSystem{};
    double localElapsedSeconds = 0.0;
};

[[nodiscard]] bool initializeExploredSurfaceHarness(WatchBolideTestHarness& harness,
                                                    const planetRun::Snapshot& baseSnapshot,
                                                    const glm::dvec3& siteDirection, double exploredSeconds) {
    const double radiusMeters = baseSnapshot.reference.meanSurfaceRadiusMeters;
    if (!selectOrAcquirePersistentSurfaceFlowTile(harness.flowStore, baseSnapshot, siteDirection, exploredSeconds)) {
        return false;
    }
    harness.localElapsedSeconds = exploredSeconds;
    const ExactBolideTimestamp exploredTimestamp =
        makeBolideTimestampFromExactSeconds(baseSnapshot.sample->time.elapsedSeconds, exploredSeconds);

    synchronizeLiveSurfaceBolideSystem(harness.bolideSystem, baseSnapshot.runIdentity, baseSnapshot.revision(), 77U,
                                       radiusMeters, 9.81, 11'186.0, exploredTimestamp, {},
                                       simulation::time::TimeMode::DayTime);
    auto craterLedger = std::make_shared<LiveBolideCraterLedger>();
    PersistentBolideCraterEdit crater{};
    crater.eventIdentifier = 9101U;
    crater.isMacroStreamEvent = false;
    crater.impactTimestamp = exploredTimestamp;
    if (!craterLedger->craters.append(crater)) {
        return false;
    }
    harness.bolideSystem.craterLedger = craterLedger;

    synchronizeLiveSeismicSystem(harness.seismicSystem, baseSnapshot.runIdentity, baseSnapshot.revision(), 77U,
                                 radiusMeters, 9.81, exploredTimestamp, nullptr, simulation::time::TimeMode::DayTime);
    auto seismicLedger = std::make_shared<LiveSeismicLedger>();
    PersistentSeismicFissureEdit fissure{};
    fissure.eventIdentifier = 9102U;
    if (!seismicLedger->fissures.append(fissure)) {
        return false;
    }
    harness.seismicSystem.seismicLedger = seismicLedger;
    harness.seismicSystem.subsurfaceMeltDonors[0U] = SubsurfaceMeltDonorReservoir{};
    return true;
}

[[nodiscard]] bool verifySynchronizedAtExpectedWatchClock(const WatchBolideTestHarness& harness,
                                                          const ExactBolideTimestamp& expectedTimestamp,
                                                          const char* pathLabel) noexcept {
    const double bolideDelta =
        std::abs(bolideTimestampDifferenceSeconds(harness.bolideSystem.currentTimestamp, expectedTimestamp));
    const double seismicDelta = std::abs(liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(
        harness.seismicSystem.currentTimestamp, expectedTimestamp));
    if (bolideDelta > 1.0e-6 || seismicDelta > 1.0e-6 || !harness.bolideSystem.craterLedger ||
        harness.bolideSystem.craterLedger->craters.size() != 1U || !harness.seismicSystem.seismicLedger ||
        harness.seismicSystem.seismicLedger->fissures.size() != 1U ||
        harness.seismicSystem.subsurfaceMeltDonors.empty() || harness.flowStore.tiles.empty()) {
        std::fprintf(stderr,
                     "[FAIL] WatchBolideClock(%s): overshoot/wipe detected (bolideDelta=%.3e seismicDelta=%.3e "
                     "craters=%zu fissures=%zu)\n",
                     pathLabel, bolideDelta, seismicDelta,
                     harness.bolideSystem.craterLedger ? harness.bolideSystem.craterLedger->craters.size() : 0U,
                     harness.seismicSystem.seismicLedger ? harness.seismicSystem.seismicLedger->fissures.size() : 0U);
        return false;
    }
    return true;
}

} // namespace

bool verifyWatchBolideClockTransitionNoOvershoot() {
    const std::int64_t baseElapsedSeconds = 100'000'000LL * 31'557'600LL;
    const simulation::time::SampleTime baseTime{simulation::time::TimeMode::DayTime, 10U, 100U,
                                                simulation::time::ExactSeconds{baseElapsedSeconds}};
    const simulation::time::SampleTime jumpedTime{simulation::time::TimeMode::DayTime, 10U, 100U,
                                                  simulation::time::ExactSeconds{baseElapsedSeconds + 900LL}};
    const auto baseSnapshot = buildColdDryPlanetSnapshot(1U, 10U, baseTime);
    const auto jumpedSnapshot = buildColdDryPlanetSnapshot(1U, 11U, jumpedTime);
    if (!baseSnapshot || !jumpedSnapshot) {
        return false;
    }
    const double radiusMeters = baseSnapshot->reference.meanSurfaceRadiusMeters;
    const glm::dvec3 siteDirection{0.0, 0.0, 1.0};
    constexpr double exploredSeconds = 60.0;
    constexpr double targetSubSecondRemainder = 0.25;
    const ExactBolideTimestamp expectedWatchTimestamp{baseElapsedSeconds + 900LL, targetSubSecondRemainder};

    // Path A (!surface.active): leave surface, WatchUpcomingBolide jumps +900 s to rev 11 with remainder 0.25 s,
    // enterLocalSurface resolves localElapsedSeconds once before syncing flow/bolide/seismic. Also verify defense
    // against an already-rekeyed flow store (even if synchronized prior to enterLocalSurface).
    for (const bool preRekeyFlowStore : {false, true}) {
        WatchBolideTestHarness pathA{};
        if (!initializeExploredSurfaceHarness(pathA, *baseSnapshot, siteDirection, exploredSeconds)) {
            return false;
        }
        if (preRekeyFlowStore) {
            if (synchronizePersistentSurfaceFlowStoreForSnapshot(pathA.flowStore, *jumpedSnapshot,
                                                                 targetSubSecondRemainder) !=
                PersistentSurfaceFlowSessionSynchronizationResult::PreservedAcrossDayTime) {
                return false;
            }
            // Also verify plain re-entry (without requested remainder) combines bolide/seismic revisions with OR
            // and never fabricates 1900 + 60 = 1960 s from the already-rekeyed flow store.
            const double plainReentryOffset =
                resolveSurfaceLocalElapsedSecondsForSnapshot(*jumpedSnapshot, &pathA.flowStore, &pathA.bolideSystem,
                                                             &pathA.seismicSystem, pathA.localElapsedSeconds);
            if (plainReentryOffset != 0.0) {
                std::fprintf(stderr,
                             "[FAIL] WatchBolideClock(PlainReentryPreRekey): fabricated offset %.3f instead of 0.0\n",
                             plainReentryOffset);
                return false;
            }
        }
        pathA.localElapsedSeconds = resolveSurfaceLocalElapsedSecondsForSnapshot(
            *jumpedSnapshot, &pathA.flowStore, &pathA.bolideSystem, &pathA.seismicSystem, pathA.localElapsedSeconds,
            targetSubSecondRemainder);
        if (std::abs(pathA.localElapsedSeconds - targetSubSecondRemainder) > 1.0e-6) {
            std::fprintf(stderr, "[FAIL] WatchBolideClock(PathA): expected 0.25 s offset, got %.3f\n",
                         pathA.localElapsedSeconds);
            return false;
        }
        const auto effectiveTimestamp =
            makeBolideTimestampFromExactSeconds(jumpedTime.elapsedSeconds, pathA.localElapsedSeconds);
        if (synchronizePersistentSurfaceFlowStoreForSnapshot(pathA.flowStore, *jumpedSnapshot,
                                                             pathA.localElapsedSeconds) ==
            PersistentSurfaceFlowSessionSynchronizationResult::ResetForGeologicalEpoch) {
            return false;
        }
        synchronizeLiveSurfaceBolideSystem(pathA.bolideSystem, 1U, 11U, 77U, radiusMeters, 9.81, 11'186.0,
                                           effectiveTimestamp, {}, simulation::time::TimeMode::DayTime);
        synchronizeLiveSeismicSystem(pathA.seismicSystem, 1U, 11U, 77U, radiusMeters, 9.81, effectiveTimestamp, nullptr,
                                     simulation::time::TimeMode::DayTime);
        // Simulate follow-up finalizePendingWatchBolide synchronizeLiveBolideState call at identical clock.
        synchronizeLiveSurfaceBolideSystem(pathA.bolideSystem, 1U, 11U, 77U, radiusMeters, 9.81, 11'186.0,
                                           effectiveTimestamp, {}, simulation::time::TimeMode::DayTime);
        if (!verifySynchronizedAtExpectedWatchClock(pathA, expectedWatchTimestamp,
                                                    preRekeyFlowStore ? "PathA-PreRekey" : "PathA")) {
            return false;
        }
    }

    // Path B (surface.active): resolve localElapsedSeconds BEFORE teleportSurface / synchronizeSurfaceWithSnapshot.
    WatchBolideTestHarness pathB{};
    if (!initializeExploredSurfaceHarness(pathB, *baseSnapshot, siteDirection, exploredSeconds)) {
        return false;
    }
    pathB.localElapsedSeconds = resolveSurfaceLocalElapsedSecondsForSnapshot(
        *jumpedSnapshot, &pathB.flowStore, &pathB.bolideSystem, &pathB.seismicSystem, pathB.localElapsedSeconds,
        targetSubSecondRemainder);
    if (std::abs(pathB.localElapsedSeconds - targetSubSecondRemainder) > 1.0e-6) {
        std::fprintf(stderr, "[FAIL] WatchBolideClock(PathB): expected 0.25 s offset, got %.3f\n",
                     pathB.localElapsedSeconds);
        return false;
    }
    const auto pathBEffectiveTimestamp =
        makeBolideTimestampFromExactSeconds(jumpedTime.elapsedSeconds, pathB.localElapsedSeconds);
    if (synchronizePersistentSurfaceFlowStoreForSnapshot(pathB.flowStore, *jumpedSnapshot, pathB.localElapsedSeconds) !=
        PersistentSurfaceFlowSessionSynchronizationResult::PreservedAcrossDayTime) {
        return false;
    }
    synchronizeLiveSurfaceBolideSystem(pathB.bolideSystem, 1U, 11U, 77U, radiusMeters, 9.81, 11'186.0,
                                       pathBEffectiveTimestamp, {}, simulation::time::TimeMode::DayTime);
    synchronizeLiveSeismicSystem(pathB.seismicSystem, 1U, 11U, 77U, radiusMeters, 9.81, pathBEffectiveTimestamp,
                                 nullptr, simulation::time::TimeMode::DayTime);
    if (!verifySynchronizedAtExpectedWatchClock(pathB, expectedWatchTimestamp, "PathB")) {
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
