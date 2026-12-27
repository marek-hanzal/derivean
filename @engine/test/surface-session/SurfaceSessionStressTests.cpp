#include "surface-session/SurfaceSessionLifecycleTests.hpp"

#include "history/constant/HistoryConstants.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-run/service/RunController.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-session/fn/StepLiveSurfaceHazards.hpp"

#include <atomic>
#include <chrono>
#include <cstdio>
#include <memory>
#include <thread>
#include <utility>

namespace derivean::engine::test::detail {
namespace {

using namespace derivean::engine::planetRun;
using namespace derivean::engine::seismicMechanics;
using namespace derivean::engine::surfaceBolides;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceSession;

struct RapidTransitionPlanetModel {
    using Snapshot = planetRun::Snapshot;
    using Result = BoundaryResult<Snapshot>;

    [[nodiscard]] Result initialize(Configuration configuration, std::uint64_t runIdentity,
                                    std::stop_token /*cancellation*/, core::WorkQueue& /*queue*/) {
        const auto boundary = simulation::time::deepTimeBoundary(0U, configuration.stepCount);
        return buildColdDryPlanetSnapshot(runIdentity, 1U, *boundary);
    }

    [[nodiscard]] Result advance(const Snapshot& base, const simulation::time::PreparedSample& prepared,
                                 core::WorkQueue& /*queue*/, std::stop_token /*cancellation*/,
                                 PlanetRunHistory* /*runHistory*/ = nullptr,
                                 std::uint64_t /*nextPublishSequence*/ = 0U) {
        std::this_thread::sleep_for(std::chrono::microseconds(150));
        return buildColdDryPlanetSnapshot(base.runIdentity, base.revision() + 1U, prepared.after);
    }
};

[[nodiscard]] UpcomingBolideForecast makeImminentDryForecast(std::uint64_t eventIdentifier,
                                                             const ExactBolideTimestamp& impactTimestamp,
                                                             const glm::dvec3& siteDirection) noexcept {
    UpcomingBolideForecast forecast{};
    forecast.eventIdentifier = eventIdentifier;
    forecast.impactTimestamp = impactTimestamp;
    forecast.impactDirectionUnit = {siteDirection.x, siteDirection.y, siteDirection.z};
    forecast.projectileDiameterMeters = 1.2;
    forecast.projectileMassKilograms = 2'500.0;
    forecast.projectileDensityKilogramsPerCubicMeter = 3'000.0;
    forecast.impactSpeedMetersPerSecond = 15'000.0;
    forecast.surfaceImpactSpeedMetersPerSecond = 15'000.0;
    forecast.impactAngleRadians = 0.78;
    forecast.hitsSolidCrust = true;
    forecast.predictedCrater.rimRadiusMeters = 8.0f;
    forecast.predictedCrater.excavationDepthMeters = 2.5f;
    forecast.predictedSeismicRadiatedEnergyJoules = 1.0e11;
    return forecast;
}

[[nodiscard]] bool hasAnyUnboundHistoryIdentifier(const LiveBolideCraterLedger* craterLedger,
                                                  const LiveSeismicLedger* seismicLedger) noexcept {
    if (craterLedger != nullptr) {
        for (const auto& crater : craterLedger->craters) {
            if (crater.historyEventIdentifier == simulation::history::invalidHistoryEventIdentifier) {
                return true;
            }
        }
        for (const auto& patch : craterLedger->depositedVoxelPatches) {
            if (patch.historyEventIdentifier == simulation::history::invalidHistoryEventIdentifier) {
                return true;
            }
        }
    }
    if (seismicLedger != nullptr) {
        for (const auto& fissure : seismicLedger->fissures) {
            if (fissure.historyEventIdentifier == simulation::history::invalidHistoryEventIdentifier) {
                return true;
            }
        }
        for (const auto& carve : seismicLedger->rockfallCarves) {
            if (carve.historyEventIdentifier == simulation::history::invalidHistoryEventIdentifier) {
                return true;
            }
        }
    }
    return false;
}

} // namespace

bool verifyTwoThreadRunControllerHazardStress() {
    RunController<RapidTransitionPlanetModel> controller{};
    Configuration configuration{};
    configuration.seed = 77U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 100U;
    configuration.targetStep = 0U;
    if (!controller.start(configuration)) {
        return false;
    }
    while (controller.read().phase != Phase::paused) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    if (!controller.enterDayTime()) {
        return false;
    }
    while (controller.read().phase != Phase::paused) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }

    const auto initialStatus = controller.read();
    if (!initialStatus.snapshot) {
        return false;
    }
    const auto baseSnapshot = initialStatus.snapshot;
    const double radiusMeters = baseSnapshot->reference.meanSurfaceRadiusMeters;
    const glm::dvec3 siteDirection{0.0, 0.0, 1.0};
    auto relief = prepareSurfaceRelief(*baseSnapshot, nullptr);
    if (!relief) {
        return false;
    }

    const ExactBolideTimestamp startTimestamp =
        makeBolideTimestampFromExactSeconds(baseSnapshot->sample->time.elapsedSeconds, 0.0);
    LiveSurfaceBolideSystem bolideSystem{};
    synchronizeLiveSurfaceBolideSystem(bolideSystem, baseSnapshot->runIdentity, baseSnapshot->revision(), 77U,
                                       radiusMeters, 9.81, 11'186.0, startTimestamp, {},
                                       simulation::time::TimeMode::DayTime);
    LiveSeismicSystem seismicSystem{};
    synchronizeLiveSeismicSystem(seismicSystem, baseSnapshot->runIdentity, baseSnapshot->revision(), 77U, radiusMeters,
                                 9.81, startTimestamp, nullptr, simulation::time::TimeMode::DayTime);

    std::atomic_bool stopTransitionThread{false};
    std::jthread transitionHammer([&] {
        for (int iteration = 0; iteration < 80 && !stopTransitionThread.load(std::memory_order_acquire); ++iteration) {
            const auto current = controller.read();
            if (current.phase == Phase::paused && current.snapshot) {
                if (current.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime) {
                    if (const auto advanceResult = controller.advanceDayTime(simulation::time::ExactSeconds{1});
                        !advanceResult) {
                        // A concurrent command or phase change rejected the transition; keep hammering.
                    }
                } else {
                    if (const auto enterResult = controller.enterDayTime(); !enterResult) {
                        // Ignore transient command rejection while stress-testing concurrent transitions.
                    }
                }
            }
            std::this_thread::sleep_for(std::chrono::microseconds(80));
        }
    });

    SurfaceExplorer explorer = placeSurfaceExplorer(siteDirection);
    bool hasActiveSurfaceFlow = false;
    const SurfaceSessionCouplingTarget target{
        .relief = &relief,
        .explorer = &explorer,
        .hasActiveSurfaceFlow = &hasActiveSurfaceFlow,
    };
    const auto ensureSeismic = [&]() -> LiveSeismicSystem& {
        return seismicSystem;
    };

    std::size_t committedCraterCount = 0U;
    std::size_t deferredSteps = 0U;
    std::uint64_t nextBolideIdentifier = 700'000U;
    double elapsedOffsetSeconds = 0.0;
    for (int stepIndex = 0; stepIndex < 120; ++stepIndex) {
        if (bolideSystem.incomingBolides.empty()) {
            const ExactBolideTimestamp impactTime = advanceBolideTimestamp(bolideSystem.currentTimestamp, 0.1);
            activateIncomingBolideForForecast(
                bolideSystem, makeImminentDryForecast(nextBolideIdentifier++, impactTime, siteDirection), *relief, 0.0);
        }
        const ExactBolideTimestamp nextTarget = advanceBolideTimestamp(bolideSystem.currentTimestamp, 0.25);
        auto bolideStep = advanceGuardedLiveBolideStep(controller, bolideSystem, ensureSeismic, *baseSnapshot,
                                                       nextTarget, target, 0.25);
        if (!bolideStep) {
            stopTransitionThread.store(true, std::memory_order_release);
            std::fprintf(stderr, "[FAIL] TwoThreadStress: guarded bolide commit errored: %s\n",
                         bolideStep.error().c_str());
            return false;
        }
        if (bolideStep->deferredForBoundaryCandidate) {
            ++deferredSteps;
        } else {
            elapsedOffsetSeconds += 0.25;
            if (bolideStep->bolideCraterExcavated) {
                ++committedCraterCount;
            }
        }
        glm::dvec3 cameraDisplacement{0.0, 0.0, 0.0};
        auto seismicStep =
            advanceGuardedLiveSeismicStep(controller, seismicSystem, *baseSnapshot,
                                          advanceBolideTimestamp(startTimestamp, elapsedOffsetSeconds + 0.25), target,
                                          0.25, 9.81, cameraDisplacement);
        if (!seismicStep) {
            stopTransitionThread.store(true, std::memory_order_release);
            std::fprintf(stderr, "[FAIL] TwoThreadStress: guarded seismic commit errored: %s\n",
                         seismicStep.error().c_str());
            return false;
        }
        if (hasAnyUnboundHistoryIdentifier(bolideSystem.craterLedger.get(), seismicSystem.seismicLedger.get())) {
            stopTransitionThread.store(true, std::memory_order_release);
            std::fprintf(stderr, "[FAIL] TwoThreadStress: observed unbound invalidHistoryEventIdentifier in ledger\n");
            return false;
        }
        std::this_thread::sleep_for(std::chrono::microseconds(60));
    }

    stopTransitionThread.store(true, std::memory_order_release);
    transitionHammer.join();
    while (controller.isBoundaryCandidateActive()) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    const auto finalStatus = controller.read();
    const std::size_t actualCraters = bolideSystem.craterLedger ? bolideSystem.craterLedger->craters.size() : 0U;
    bool allCratersFoundInHistory =
        finalStatus.history.valid() && finalStatus.history.publishedEventCount() >= actualCraters;
    if (allCratersFoundInHistory && bolideSystem.craterLedger) {
        for (const auto& crater : bolideSystem.craterLedger->craters) {
            if (finalStatus.history.findEventByIdentifier(crater.historyEventIdentifier) == nullptr) {
                allCratersFoundInHistory = false;
                break;
            }
        }
    }
    if (committedCraterCount == 0U || actualCraters != committedCraterCount || !allCratersFoundInHistory ||
        hasAnyUnboundHistoryIdentifier(bolideSystem.craterLedger.get(), seismicSystem.seismicLedger.get())) {
        std::fprintf(stderr,
                     "[FAIL] TwoThreadStress: crater/history mismatch (committed=%zu ledger=%zu deferred=%zu)\n",
                     committedCraterCount, actualCraters, deferredSteps);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
