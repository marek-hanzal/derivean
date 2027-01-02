#include "surface-session/SurfaceSessionLifecycleTests.hpp"

#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/TransferSurfaceFlowCellMassAndEnthalpy.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-session/fn/CoupleSurfaceHazards.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <utility>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::planetRun;
using namespace derivean::engine::seismicMechanics;
using namespace derivean::engine::surfaceBolides;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceFlowPatch;
using namespace derivean::engine::surfaceSession;

[[nodiscard]] double computeTotalMobileMassKilograms(const LocalSurfaceFlowPatch& patch) noexcept {
    double totalMassKilograms = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < patch.state.cells.size(); ++cellIndex) {
        totalMassKilograms += computeSurfaceFlowCellMassKilograms(patch, cellIndex);
    }
    return totalMassKilograms;
}

[[nodiscard]] bool verifyDayTimeFlowAndDryFissureMeltLifecycle() {
    const std::int64_t baseElapsedSeconds = 100'000'000LL * 31'557'600LL;
    const simulation::time::SampleTime baseTime{simulation::time::TimeMode::DayTime, 10U, 100U,
                                                simulation::time::ExactSeconds{baseElapsedSeconds}};
    const auto baseSnapshot = detail::buildColdDryPlanetSnapshot(1U, 10U, baseTime);
    if (!baseSnapshot) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: failed building dry base snapshot\n");
        return false;
    }

    const double radiusMeters = baseSnapshot->reference.meanSurfaceRadiusMeters;
    const glm::dvec3 siteDirection{0.0, 0.0, 1.0};
    auto relief = prepareSurfaceRelief(*baseSnapshot, nullptr);
    if (!relief) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: failed preparing surface relief\n");
        return false;
    }

    PersistentSurfaceFlowStore flowStore{};
    auto initialTile = selectOrAcquirePersistentSurfaceFlowTile(flowStore, *baseSnapshot, siteDirection, 0.0);
    if (!initialTile || (*initialTile)->hasActiveMobileFlow) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: expected initially inactive dry tile\n");
        return false;
    }

    LiveSeismicSystem seismicSystem{};
    const auto baseTimestamp = makeBolideTimestampFromExactSeconds(baseTime.elapsedSeconds);
    synchronizeLiveSeismicSystem(seismicSystem, baseSnapshot->runIdentity, baseSnapshot->revision(), 77U, radiusMeters,
                                 9.81, baseTimestamp, nullptr, simulation::time::TimeMode::DayTime);
    PersistentSeismicFissureEdit fissure{};
    fissure.eventIdentifier = 5001U;
    fissure.ruptureTimestamp = baseTimestamp;
    fissure.centerDirectionUnit = siteDirection;
    fissure.strikeAxisUnit = {1.0, 0.0, 0.0};
    fissure.crossAxisUnit = {0.0, 1.0, 0.0};
    fissure.planetRadiusMeters = radiusMeters;
    fissure.halfLengthMeters = 18.0;
    fissure.maximumHalfWidthMeters = 3.0;
    fissure.hasEmergentMelt = true;
    fissure.emergentMeltFillDepthMeters = 0.8;
    fissure.emergentMeltInitialTemperatureKelvin = 1580.0;

    auto initialLedger = std::make_shared<LiveSeismicLedger>();
    if (!initialLedger->fissures.append(fissure)) {
        return false;
    }
    seismicSystem.seismicLedger = initialLedger;

    ConservedFissureMeltTransaction transaction{};
    transaction.authorized = true;
    transaction.withdrawnVolumeCubicMeters = 40.0;
    transaction.withdrawnMassKilograms = 40.0 * 2900.0;
    transaction.densityKilogramsPerCubicMeter = 2900.0;
    transaction.meltTemperatureKelvin = 1580.0;
    transaction.solidusTemperatureKelvin = 1350.0;
    transaction.liquidusTemperatureKelvin = 1650.0;
    transaction.specificHeatJoulesPerKilogramKelvin = 1100.0;
    transaction.latentHeatOfFusionJoulesPerKilogram = 4.0e5;
    transaction.withdrawnEnthalpyJoules =
        transaction.withdrawnMassKilograms *
        (transaction.specificHeatJoulesPerKilogramKelvin * transaction.meltTemperatureKelvin +
         transaction.latentHeatOfFusionJoulesPerKilogram *
             ((transaction.meltTemperatureKelvin - transaction.solidusTemperatureKelvin) /
              (transaction.liquidusTemperatureKelvin - transaction.solidusTemperatureKelvin)));

    LiveSeismicStepOutcome seismicOutcome{};
    seismicOutcome.seismicLedgerChanged = true;
    seismicOutcome.newlyOpenedFissures.push_back(OpenedSeismicFissureRecord{
        .fissure = fissure,
        .meltTransaction = transaction,
    });

    SurfaceExplorer explorer = placeSurfaceExplorer(siteDirection);
    bool hasActiveSurfaceFlow = false;
    bool seismicTerrainChanged = false;
    const SurfaceSessionCouplingTarget target{
        .relief = &relief,
        .explorer = &explorer,
        .hasActiveSurfaceFlow = &hasActiveSurfaceFlow,
        .surfaceFlowStore = &flowStore,
        .workQueue = nullptr,
    };
    applySeismicOutcomeToSurfaceAndFlow(target, baseSnapshot.get(), &seismicSystem, seismicOutcome, radiusMeters,
                                        seismicTerrainChanged);

    LocalSurfaceFlowPatch* activePatch = activePersistentSurfaceFlowTile(flowStore);
    if (activePatch == nullptr || !activePatch->hasActiveMobileFlow || activePatch->wetCellCount == 0U ||
        !hasActiveSurfaceFlow) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: dry-crust fissure melt did not activate mobile flow\n");
        return false;
    }
    const double injectedMassKilograms = computeTotalMobileMassKilograms(*activePatch);
    if (std::abs(injectedMassKilograms - transaction.withdrawnMassKilograms) >
        1.0e-6 * transaction.withdrawnMassKilograms) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: fissure melt mass mismatch (actual=%.2f expected=%.2f)\n",
                     injectedMassKilograms, transaction.withdrawnMassKilograms);
        return false;
    }
    if (!seismicSystem.seismicLedger || seismicSystem.seismicLedger->fissures.empty() ||
        !seismicSystem.seismicLedger->fissures[0U].meltTransferredToSurfaceFlow ||
        seismicSystem.seismicLedger->fissures[0U].emergentMeltFillDepthMeters != 0.0) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: fissure single-owner melt handoff not recorded\n");
        return false;
    }

    auto steppedBeforeJump =
        stepActivePersistentSurfaceFlowTile(flowStore, baseTime.elapsedSeconds.toSimulationClock(), 0.25);
    if (!steppedBeforeJump) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: pre-jump flow step failed: %s\n",
                     steppedBeforeJump.error().c_str());
        return false;
    }
    const double massBeforeDayTimeJump = computeTotalMobileMassKilograms(*activePatch);

    const simulation::time::SampleTime dayTimeNextTime{simulation::time::TimeMode::DayTime, 10U, 100U,
                                                       simulation::time::ExactSeconds{baseElapsedSeconds + 901LL}};
    const auto dayTimeNextSnapshot = detail::buildColdDryPlanetSnapshot(1U, 11U, dayTimeNextTime);
    const auto preserveOutcome =
        synchronizePersistentSurfaceFlowStoreForSnapshot(flowStore, *dayTimeNextSnapshot, 0.25);
    LocalSurfaceFlowPatch* preservedPatch = activePersistentSurfaceFlowTile(flowStore);
    if (preserveOutcome != PersistentSurfaceFlowSessionSynchronizationResult::PreservedAcrossDayTime ||
        preservedPatch == nullptr || !preservedPatch->hasActiveMobileFlow ||
        preservedPatch->sourceMatterRevision != 11U ||
        std::abs(computeTotalMobileMassKilograms(*preservedPatch) - massBeforeDayTimeJump) > 1.0e-6) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: DayTime revision advance wiped SWE flow or melt mass\n");
        return false;
    }
    const std::uint64_t substepsAfterRebase = preservedPatch->completedCanonicalSubsteps;
    auto steppedAfterJump =
        stepActivePersistentSurfaceFlowTile(flowStore, dayTimeNextTime.elapsedSeconds.toSimulationClock(), 0.25);
    if (!steppedAfterJump || preservedPatch->completedCanonicalSubsteps <= substepsAfterRebase) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: preserved flow stalled after DayTime rebase\n");
        return false;
    }

    const simulation::time::SampleTime deepTimeNextTime{
        simulation::time::TimeMode::DeepTime, 11U, 100U,
        simulation::time::ExactSeconds{baseElapsedSeconds + 1'000'000LL * 31'557'600LL}};
    const auto deepTimeNextSnapshot = detail::buildColdDryPlanetSnapshot(1U, 12U, deepTimeNextTime);
    const auto resetOutcome = synchronizePersistentSurfaceFlowStoreForSnapshot(flowStore, *deepTimeNextSnapshot, 0.0);
    if (resetOutcome != PersistentSurfaceFlowSessionSynchronizationResult::ResetForGeologicalEpoch ||
        !flowStore.tiles.empty()) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: DeepTime jump failed to reset flow store\n");
        return false;
    }
    return true;
}

} // namespace

namespace detail {

std::shared_ptr<const planetRun::Snapshot> buildColdDryPlanetSnapshot(std::uint64_t runIdentity, std::uint64_t revision,
                                                                      simulation::time::SampleTime sampleTime) {
    Configuration configuration{};
    configuration.seed = 77U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 100U;
    configuration.targetStep = 0U;
    auto initialized = simulation::planetEvolution::initializePlanetColumns(toPlanetParameters(configuration));
    if (!initialized) {
        return nullptr;
    }
    initialized->revision = revision;
    std::fill(initialized->waterMassKilograms.begin(), initialized->waterMassKilograms.end(), 0.0);
    std::fill(initialized->surfaceIceMassKilograms.begin(), initialized->surfaceIceMassKilograms.end(), 0.0);
    std::fill(initialized->surfaceIceFraction.begin(), initialized->surfaceIceFraction.end(), 0.0);
    std::fill(initialized->surfaceLiquidFraction.begin(), initialized->surfaceLiquidFraction.end(), 0.0);
    std::fill(initialized->surfaceTemperatureKelvin.begin(), initialized->surfaceTemperatureKelvin.end(), 290.0);
    std::fill(initialized->crustTemperatureKelvin.begin(), initialized->crustTemperatureKelvin.end(), 290.0);
    const auto balance = simulation::planetColumns::computePlanetColumnBalance(*initialized, nullptr);
    const auto reference = simulation::planetColumns::computeSurfaceReference(*initialized, nullptr);
    auto columns = std::make_shared<const simulation::planetColumns::PlanetColumns>(std::move(*initialized));
    auto sample = std::make_shared<const PlanetSample>(PlanetSample{std::move(columns), sampleTime});
    return std::make_shared<const Snapshot>(Snapshot{runIdentity, std::move(sample), balance, reference, 1U, {}, 77U});
}

} // namespace detail

bool checkSurfaceSessionLifecycleAndConcurrency() {
    return verifyDayTimeFlowAndDryFissureMeltLifecycle() && detail::verifySeamFluxConservationAcrossDayTimeRekey() &&
           detail::verifyArchivedTileAndSubThresholdFissureMelt() &&
           detail::verifyEjectaPreservationAndDeepTimeScarRetirement() &&
           detail::verifyDayTimeReentryClockAndDeferredAirborneSettlement() &&
           detail::verifyWatchBolideClockTransitionNoOvershoot() &&
           detail::verifyGuardedLiveHazardsWhileBoundaryComputing() &&
           detail::verifyTwoThreadRunControllerHazardStress() &&
           detail::verifyNonBlockingAsynchronousTimeTransitionsAndUtilityQueue() &&
           detail::verifySurfaceFlowCancellationAndMesoscaleFilterContract() &&
           detail::verifyDayNightTimeScaleDecouplingAndReplay();
}

} // namespace derivean::engine::test
