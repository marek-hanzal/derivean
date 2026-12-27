#include "surface-session/SurfaceSessionLifecycleTests.hpp"

#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"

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

} // namespace derivean::engine::test::detail
