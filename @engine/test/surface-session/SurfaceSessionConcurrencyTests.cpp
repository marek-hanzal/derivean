#include "surface-session/SurfaceSessionLifecycleTests.hpp"
#include "surface-session/SurfaceSessionTestHelpers.hpp"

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

namespace derivean::engine::test::detail {
namespace {

using namespace derivean::engine::planetRun;
using namespace derivean::engine::seismicMechanics;
using namespace derivean::engine::surfaceBolides;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceSession;

struct BarrieredPlanetModel {
    using Snapshot = planetRun::Snapshot;
    using Result = BoundaryResult<Snapshot>;

    std::shared_ptr<std::atomic_bool> enteredAdvance;
    std::shared_ptr<std::atomic_bool> allowAdvanceFinish;

    [[nodiscard]] Result initialize(Configuration configuration, std::uint64_t runIdentity,
                                    std::stop_token /*cancellation*/, core::WorkQueue& /*queue*/) {
        const auto boundary = simulation::time::deepTimeBoundary(0U, configuration.stepCount);
        return buildColdDryPlanetSnapshot(runIdentity, 1U, *boundary);
    }

    [[nodiscard]] Result advance(const Snapshot& base, const simulation::time::PreparedSample& prepared,
                                 core::WorkQueue& /*queue*/, std::stop_token cancellation,
                                 PlanetRunHistory* /*runHistory*/ = nullptr,
                                 std::uint64_t /*nextPublishSequence*/ = 0U) {
        if (enteredAdvance) {
            enteredAdvance->store(true, std::memory_order_release);
        }
        while (allowAdvanceFinish && !allowAdvanceFinish->load(std::memory_order_acquire) &&
               !cancellation.stop_requested()) {
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
        return buildColdDryPlanetSnapshot(base.runIdentity, base.revision() + 1U, prepared.after);
    }
};

} // namespace

bool verifyGuardedLiveHazardsWhileBoundaryComputing() {
    const std::int64_t baseElapsedSeconds = 100'000'000LL * 31'557'600LL;
    const simulation::time::SampleTime baseTime{simulation::time::TimeMode::DayTime, 10U, 100U,
                                                simulation::time::ExactSeconds{baseElapsedSeconds}};
    const auto snapshot = buildColdDryPlanetSnapshot(1U, 10U, baseTime);
    if (!snapshot) {
        return false;
    }
    const double radiusMeters = snapshot->reference.meanSurfaceRadiusMeters;
    const glm::dvec3 siteDirection{0.0, 0.0, 1.0};
    auto relief = prepareSurfaceRelief(*snapshot, nullptr);
    if (!relief) {
        return false;
    }

    LiveSurfaceBolideSystem bolideSystem{};
    const ExactBolideTimestamp startTimestamp{baseElapsedSeconds, 0.0};
    synchronizeLiveSurfaceBolideSystem(bolideSystem, snapshot->runIdentity, snapshot->revision(), 77U, radiusMeters,
                                       9.81, 11'186.0, startTimestamp, {}, simulation::time::TimeMode::DayTime);
    UpcomingBolideForecast incomingForecast{};
    incomingForecast.eventIdentifier = 424242U;
    incomingForecast.impactTimestamp = ExactBolideTimestamp{baseElapsedSeconds, 0.1};
    incomingForecast.impactDirectionUnit = {siteDirection.x, siteDirection.y, siteDirection.z};
    incomingForecast.projectileDiameterMeters = 1.2;
    incomingForecast.projectileMassKilograms = 2'500.0;
    incomingForecast.projectileDensityKilogramsPerCubicMeter = 3'000.0;
    incomingForecast.impactSpeedMetersPerSecond = 15'000.0;
    incomingForecast.surfaceImpactSpeedMetersPerSecond = 15'000.0;
    incomingForecast.impactAngleRadians = 0.78;
    incomingForecast.hitsSolidCrust = true;
    incomingForecast.predictedCrater.rimRadiusMeters = 8.0f;
    incomingForecast.predictedCrater.excavationDepthMeters = 2.5f;
    incomingForecast.predictedSeismicRadiatedEnergyJoules = 1.0e11;
    activateIncomingBolideForForecast(bolideSystem, incomingForecast, *relief, 0.0);

    LiveSeismicSystem seismicSystem{};
    synchronizeLiveSeismicSystem(seismicSystem, snapshot->runIdentity, snapshot->revision(), 77U, radiusMeters, 9.81,
                                 startTimestamp, nullptr, simulation::time::TimeMode::DayTime);
    auto priorSeismicLedger = std::make_shared<LiveSeismicLedger>();
    relief = attachLiveSeismicLedger(relief, priorSeismicLedger);

    // 1. Verify against a real threaded RunController holding an active background boundary candidate.
    auto enteredAdvance = std::make_shared<std::atomic_bool>(false);
    auto allowAdvanceFinish = std::make_shared<std::atomic_bool>(false);
    RunController<BarrieredPlanetModel> liveController{BarrieredPlanetModel{enteredAdvance, allowAdvanceFinish}};
    Configuration configuration{};
    configuration.seed = 77U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 100U;
    configuration.targetStep = 0U;
    if (!liveController.start(configuration)) {
        return false;
    }
    while (liveController.read().phase != Phase::paused) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    if (!liveController.advance(StepInput{1U})) {
        return false;
    }
    while (!enteredAdvance->load(std::memory_order_acquire)) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    if (!liveController.isBoundaryCandidateActive()) {
        allowAdvanceFinish->store(true, std::memory_order_release);
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: real RunController did not report computing active\n");
        return false;
    }

    SurfaceExplorer explorer = placeSurfaceExplorer(siteDirection);
    bool hasActiveSurfaceFlow = false;
    const SurfaceSessionCouplingTarget target{
        .relief = &relief,
        .explorer = &explorer,
        .hasActiveSurfaceFlow = &hasActiveSurfaceFlow,
    };
    const ExactBolideTimestamp targetTimestamp{baseElapsedSeconds, 0.5};
    auto ensureSeismic = [&]() -> LiveSeismicSystem& {
        return seismicSystem;
    };
    auto threadedBolideDeferred = advanceGuardedLiveBolideStep(liveController, bolideSystem, ensureSeismic, *snapshot,
                                                               targetTimestamp, target, 0.5);
    glm::dvec3 cameraDisplacement{0.0, 0.0, 0.0};
    auto threadedSeismicDeferred = advanceGuardedLiveSeismicStep(
        liveController, seismicSystem, *snapshot, targetTimestamp, target, 0.5, 9.81, cameraDisplacement);
    allowAdvanceFinish->store(true, std::memory_order_release);
    while (liveController.isBoundaryCandidateActive()) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    if (!threadedBolideDeferred || !threadedBolideDeferred->deferredForBoundaryCandidate || !threadedSeismicDeferred ||
        !threadedSeismicDeferred->deferredForBoundaryCandidate || bolideSystem.incomingBolides.size() != 1U ||
        bolideSystem.incomingBolides.front().impacted || !bolideSystem.processedImpactEventIdentifiers.empty() ||
        bolideSystem.currentTimestamp != startTimestamp || relief->liveSeismicEdits != priorSeismicLedger) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceSessionLifecycle: live hazard step mutated or partial-committed while computing\n");
        return false;
    }

    // 2. Once computing finishes, the deferred bolide commits cleanly with full crater ledger + seismic wave coupling.
    MockBoundaryController idleController{};
    idleController.status.runIdentity = snapshot->runIdentity;
    idleController.status.phase = Phase::paused;
    idleController.status.snapshot = snapshot;
    idleController.boundaryActive = false;
    auto committedBolide = advanceGuardedLiveBolideStep(idleController, bolideSystem, ensureSeismic, *snapshot,
                                                        targetTimestamp, target, 0.5);
    if (!committedBolide || committedBolide->deferredForBoundaryCandidate || !committedBolide->bolideCraterExcavated ||
        idleController.commitCallCount == 0U || !relief->liveBolideCraters ||
        relief->liveBolideCraters->craters.empty() || seismicSystem.activeWaves.empty()) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: post-boundary live bolide commit or coupling failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
