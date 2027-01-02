#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "sample-time/schema/SampleTime.hpp"

#include <cstdint>
#include <memory>

namespace derivean::engine::test {

// Verifies ENG-LIVE-01 (DayTime SWE & fissure-melt preservation, dry-crust melt activation, ejecta preservation &
// DeepTime scar retirement), ENG-LIVE-02 (guarded live bolide/seismic stepping while RunController is computing),
// and ENG-LIVE-03 (non-blocking async DayTime jump / bolide watch state machine & shared Utility WorkQueue leasing).
[[nodiscard]] bool checkSurfaceSessionLifecycleAndConcurrency();

namespace detail {

[[nodiscard]] std::shared_ptr<const planetRun::Snapshot> buildColdDryPlanetSnapshot(
    std::uint64_t runIdentity, std::uint64_t revision, simulation::time::SampleTime sampleTime);

[[nodiscard]] bool verifyEjectaPreservationAndDeepTimeScarRetirement();
[[nodiscard]] bool verifyDayTimeReentryClockAndDeferredAirborneSettlement();
[[nodiscard]] bool verifyWatchBolideClockTransitionNoOvershoot();
[[nodiscard]] bool verifySeamFluxConservationAcrossDayTimeRekey();
[[nodiscard]] bool verifyArchivedTileAndSubThresholdFissureMelt();
[[nodiscard]] bool verifyGuardedLiveHazardsWhileBoundaryComputing();
[[nodiscard]] bool verifyTwoThreadRunControllerHazardStress();
[[nodiscard]] bool verifyNonBlockingAsynchronousTimeTransitionsAndUtilityQueue();
[[nodiscard]] bool verifySurfaceFlowCancellationAndMesoscaleFilterContract();
[[nodiscard]] bool verifyDayNightTimeScaleDecouplingAndReplay();

} // namespace detail

} // namespace derivean::engine::test
