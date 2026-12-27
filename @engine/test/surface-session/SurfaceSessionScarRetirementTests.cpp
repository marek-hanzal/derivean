#include "surface-session/SurfaceSessionLifecycleTests.hpp"

#include "live-surface-time/fn/GeologicalEpochTransition.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"

#include <cmath>
#include <cstdio>
#include <memory>

namespace derivean::engine::test::detail {

bool verifyEjectaPreservationAndDeepTimeScarRetirement() {
    using namespace derivean::engine::seismicMechanics;
    using namespace derivean::engine::surfaceBolides;

    const std::int64_t baseElapsedSeconds = 100'000'000LL * 31'557'600LL;
    const double radiusMeters = 6.371e6;
    const glm::dvec3 siteDirection{0.0, 0.0, 1.0};

    LiveSurfaceBolideSystem bolideSystem{};
    synchronizeLiveSurfaceBolideSystem(bolideSystem, 1U, 10U, 77U, radiusMeters, 9.81, 11'186.0,
                                       ExactBolideTimestamp{baseElapsedSeconds, 0.0}, {},
                                       simulation::time::TimeMode::DayTime);
    auto craterLedger = std::make_shared<LiveBolideCraterLedger>();
    PersistentBolideCraterEdit localCrater{};
    localCrater.eventIdentifier = 9001U;
    localCrater.isMacroStreamEvent = false;
    localCrater.impactTimestamp = ExactBolideTimestamp{baseElapsedSeconds, 0.0};
    if (!craterLedger->craters.append(localCrater)) {
        return false;
    }
    bolideSystem.craterLedger = craterLedger;

    ActiveBallisticEjectaVoxel airborneVoxel{};
    airborneVoxel.launchTimestamp = ExactBolideTimestamp{baseElapsedSeconds, 0.0};
    airborneVoxel.flightDurationSeconds = 12.0;
    airborneVoxel.targetWorldPositionMeters = siteDirection * radiusMeters;
    airborneVoxel.chartUpUnit = siteDirection;
    airborneVoxel.chartEastUnit = {1.0, 0.0, 0.0};
    airborneVoxel.chartSouthUnit = {0.0, 1.0, 0.0};
    airborneVoxel.targetBaseCellX = 0;
    airborneVoxel.targetBaseCellY = 0;
    airborneVoxel.targetSpanCells = 1U;
    airborneVoxel.targetCellAddedHeightMeters[0U] = 0.25f;
    airborneVoxel.physicalVolumeCubicMeters = 0.25 * 0.25 * 0.25;
    airborneVoxel.isMacroStreamEvent = false;
    bolideSystem.ejectaVoxels.push_back(airborneVoxel);

    synchronizeLiveSurfaceBolideSystem(bolideSystem, 1U, 11U, 77U, radiusMeters, 9.81, 11'186.0,
                                       ExactBolideTimestamp{baseElapsedSeconds + 5LL, 0.0}, {},
                                       simulation::time::TimeMode::DayTime);
    if (bolideSystem.ejectaVoxels.size() != 1U || !bolideSystem.craterLedger ||
        bolideSystem.craterLedger->craters.size() != 1U) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: small DayTime revision deleted airborne ejecta\n");
        return false;
    }

    synchronizeLiveSurfaceBolideSystem(bolideSystem, 1U, 12U, 77U, radiusMeters, 9.81, 11'186.0,
                                       ExactBolideTimestamp{baseElapsedSeconds + 900LL, 0.0}, {},
                                       simulation::time::TimeMode::DayTime);
    if (!bolideSystem.ejectaVoxels.empty() || !bolideSystem.craterLedger ||
        bolideSystem.craterLedger->craters.size() != 1U || bolideSystem.craterLedger->depositedVoxelPatches.empty()) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: medium DayTime jump failed to settle airborne ejecta\n");
        return false;
    }

    synchronizeLiveSurfaceBolideSystem(bolideSystem, 1U, 13U, 77U, radiusMeters, 9.81, 11'186.0,
                                       ExactBolideTimestamp{baseElapsedSeconds + 1'000'000LL * 31'557'600LL, 0.0}, {},
                                       simulation::time::TimeMode::DeepTime);
    if (bolideSystem.craterLedger != nullptr) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: DeepTime jump failed to retire local DayTime craters\n");
        return false;
    }

    LiveSeismicSystem seismicSystem{};
    synchronizeLiveSeismicSystem(seismicSystem, 1U, 10U, 77U, radiusMeters, 9.81,
                                 ExactBolideTimestamp{baseElapsedSeconds, 0.0}, nullptr,
                                 simulation::time::TimeMode::DayTime);
    auto seismicLedger = std::make_shared<LiveSeismicLedger>();
    PersistentSeismicFissureEdit scar{};
    scar.eventIdentifier = 7001U;
    if (!seismicLedger->fissures.append(scar)) {
        return false;
    }
    seismicSystem.seismicLedger = seismicLedger;
    seismicSystem.subsurfaceMeltDonors[0U] = SubsurfaceMeltDonorReservoir{};
    seismicSystem.rockfallBoulders.push_back(airborneVoxel);

    synchronizeLiveSeismicSystem(seismicSystem, 1U, 11U, 77U, radiusMeters, 9.81,
                                 ExactBolideTimestamp{baseElapsedSeconds + 5LL, 0.0}, nullptr,
                                 simulation::time::TimeMode::DayTime);
    if (!seismicSystem.seismicLedger || seismicSystem.seismicLedger->fissures.size() != 1U ||
        seismicSystem.rockfallBoulders.size() != 1U || seismicSystem.subsurfaceMeltDonors.empty()) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: small DayTime revision cleared live seismic state\n");
        return false;
    }

    synchronizeLiveSeismicSystem(seismicSystem, 1U, 12U, 77U, radiusMeters, 9.81,
                                 ExactBolideTimestamp{baseElapsedSeconds + 1'000'000LL * 31'557'600LL, 0.0}, nullptr,
                                 simulation::time::TimeMode::DeepTime);
    if (seismicSystem.seismicLedger != nullptr || !seismicSystem.subsurfaceMeltDonors.empty() ||
        !seismicSystem.rockfallBoulders.empty()) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: DeepTime jump failed to retire DayTime seismic scars\n");
        return false;
    }
    return true;
}

bool verifyDayTimeReentryClockAndDeferredAirborneSettlement() {
    using namespace derivean::engine::liveSurfaceTime;
    using namespace derivean::engine::seismicMechanics;
    using namespace derivean::engine::surfaceBolides;
    using namespace derivean::engine::surfaceFlowPatch;

    const std::int64_t baseElapsedSeconds = 100'000'000LL * 31'557'600LL;
    const double radiusMeters = 6.371e6;
    const glm::dvec3 siteDirection{0.0, 0.0, 1.0};

    // 1. Finding 4: Step live surface +60 s at rev 10, leave surface, advance Day-Time +10 s to rev 11, re-enter:
    //    effective timestamp must not regress and craters, fissures, donors, and SWE store must all be preserved.
    const simulation::time::SampleTime baseTime{simulation::time::TimeMode::DayTime, 10U, 100U,
                                                simulation::time::ExactSeconds{baseElapsedSeconds}};
    const simulation::time::SampleTime nextDayTime{simulation::time::TimeMode::DayTime, 10U, 100U,
                                                   simulation::time::ExactSeconds{baseElapsedSeconds + 10LL}};
    const auto baseSnapshot = buildColdDryPlanetSnapshot(1U, 10U, baseTime);
    const auto nextSnapshot = buildColdDryPlanetSnapshot(1U, 11U, nextDayTime);
    if (!baseSnapshot || !nextSnapshot) {
        return false;
    }

    PersistentSurfaceFlowStore flowStore{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(flowStore, *baseSnapshot, siteDirection, 60.0)) {
        return false;
    }
    const ExactBolideTimestamp exploredTimestamp{baseElapsedSeconds + 60LL, 0.0};
    LiveSurfaceBolideSystem bolideSystem{};
    synchronizeLiveSurfaceBolideSystem(bolideSystem, 1U, 10U, 77U, radiusMeters, 9.81, 11'186.0, exploredTimestamp, {},
                                       simulation::time::TimeMode::DayTime);
    auto craterLedger = std::make_shared<LiveBolideCraterLedger>();
    PersistentBolideCraterEdit crater{};
    crater.eventIdentifier = 8001U;
    crater.isMacroStreamEvent = false;
    crater.impactTimestamp = exploredTimestamp;
    if (!craterLedger->craters.append(crater)) {
        return false;
    }
    bolideSystem.craterLedger = craterLedger;

    LiveSeismicSystem seismicSystem{};
    synchronizeLiveSeismicSystem(seismicSystem, 1U, 10U, 77U, radiusMeters, 9.81, exploredTimestamp, nullptr,
                                 simulation::time::TimeMode::DayTime);
    auto seismicLedger = std::make_shared<LiveSeismicLedger>();
    PersistentSeismicFissureEdit fissure{};
    fissure.eventIdentifier = 8002U;
    if (!seismicLedger->fissures.append(fissure)) {
        return false;
    }
    seismicSystem.seismicLedger = seismicLedger;
    seismicSystem.subsurfaceMeltDonors[0U] = SubsurfaceMeltDonorReservoir{};

    const ExactLiveSurfaceTimestamp nextSnapshotTimestamp =
        makeLiveSurfaceTimestampFromExactSeconds(nextDayTime.elapsedSeconds);
    const double reentryOffsetSeconds = resolveReentryLocalElapsedSeconds(
        true, flowStore.hasEpochClock, flowStore.lastEpochTimestamp, true, exploredTimestamp, 60.0,
        nextSnapshotTimestamp, simulation::time::TimeMode::DayTime, true);
    if (std::abs(reentryOffsetSeconds - 50.0) > 1.0e-6) {
        std::fprintf(stderr, "[FAIL] ReentryClock: expected 50.0 s carried offset, got %.3f\n", reentryOffsetSeconds);
        return false;
    }
    const ExactBolideTimestamp reentryEffectiveTimestamp =
        makeBolideTimestampFromExactSeconds(nextDayTime.elapsedSeconds, reentryOffsetSeconds);
    const auto flowSynchronization =
        synchronizePersistentSurfaceFlowStoreForSnapshot(flowStore, *nextSnapshot, reentryOffsetSeconds);
    synchronizeLiveSurfaceBolideSystem(bolideSystem, 1U, 11U, 77U, radiusMeters, 9.81, 11'186.0,
                                       reentryEffectiveTimestamp, {}, simulation::time::TimeMode::DayTime);
    synchronizeLiveSeismicSystem(seismicSystem, 1U, 11U, 77U, radiusMeters, 9.81, reentryEffectiveTimestamp, nullptr,
                                 simulation::time::TimeMode::DayTime);
    if (flowSynchronization != PersistentSurfaceFlowSessionSynchronizationResult::PreservedAcrossDayTime ||
        flowStore.tiles.empty() || !bolideSystem.craterLedger || bolideSystem.craterLedger->craters.size() != 1U ||
        !seismicSystem.seismicLedger || seismicSystem.seismicLedger->fissures.size() != 1U ||
        seismicSystem.subsurfaceMeltDonors.empty()) {
        std::fprintf(stderr, "[FAIL] ReentryClock: Day-Time re-entry wiped craters, fissures, donors, or SWE tiles\n");
        return false;
    }

    // 2. Finding 2: Defer transient airborne settlement when a boundary candidate blocks mandatory history commits.
    ActiveBallisticEjectaVoxel airborneEjecta{};
    airborneEjecta.launchTimestamp = reentryEffectiveTimestamp;
    airborneEjecta.flightDurationSeconds = 12.0;
    airborneEjecta.targetWorldPositionMeters = siteDirection * radiusMeters;
    airborneEjecta.chartUpUnit = siteDirection;
    airborneEjecta.chartEastUnit = {1.0, 0.0, 0.0};
    airborneEjecta.chartSouthUnit = {0.0, 1.0, 0.0};
    airborneEjecta.targetSpanCells = 1U;
    airborneEjecta.targetCellAddedHeightMeters[0U] = 0.25f;
    airborneEjecta.physicalVolumeCubicMeters = 0.25 * 0.25 * 0.25;
    bolideSystem.ejectaVoxels.push_back(airborneEjecta);

    ActiveBallisticEjectaVoxel liquidTargetedBoulder = airborneEjecta;
    liquidTargetedBoulder.pendingLiquidAbsorption = true;
    seismicSystem.rockfallBoulders.push_back(liquidTargetedBoulder);

    const ExactBolideTimestamp jumpedTimestamp{baseElapsedSeconds + 1'000LL, 0.0};
    synchronizeLiveSurfaceBolideSystem(bolideSystem, 1U, 12U, 77U, radiusMeters, 9.81, 11'186.0, jumpedTimestamp, {},
                                       simulation::time::TimeMode::DayTime, nullptr, false);
    synchronizeLiveSeismicSystem(seismicSystem, 1U, 12U, 77U, radiusMeters, 9.81, jumpedTimestamp, nullptr,
                                 simulation::time::TimeMode::DayTime, false);
    if (bolideSystem.ejectaVoxels.size() != 1U || seismicSystem.rockfallBoulders.size() != 1U ||
        !bolideSystem.craterLedger->depositedVoxelPatches.empty() ||
        !seismicSystem.seismicLedger->depositedTalusPatches.empty()) {
        std::fprintf(stderr, "[FAIL] DeferredSettlement: airborne ejecta/rockfall settled while boundary active\n");
        return false;
    }

    LiveSurfaceBolideStepOutcome bolideSettled{};
    LiveSeismicStepOutcome seismicSettled{};
    synchronizeLiveSurfaceBolideSystem(bolideSystem, 1U, 12U, 77U, radiusMeters, 9.81, 11'186.0, jumpedTimestamp, {},
                                       simulation::time::TimeMode::DayTime, &bolideSettled, true);
    synchronizeLiveSeismicSystem(seismicSystem, 1U, 12U, 77U, radiusMeters, 9.81, jumpedTimestamp, &seismicSettled,
                                 simulation::time::TimeMode::DayTime, true);
    if (!bolideSystem.ejectaVoxels.empty() || bolideSettled.pendingHistoryEvents.empty() ||
        !seismicSystem.rockfallBoulders.empty() || seismicSettled.landedIntoLiquidRockfallBoulders.size() != 1U ||
        !seismicSystem.seismicLedger->depositedTalusPatches.empty()) {
        std::fprintf(stderr, "[FAIL] DeferredSettlement: post-boundary settlement lost history or liquid handoff\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
