#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "threading/fn/PreferredNativeWorkerCount.hpp"
#include "threading/service/NativeThreadPool.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <chrono>
#include <cstdio>
#include <exception>

#include <utility>

namespace derivean::application {

SurfaceCoolingWorker::SurfaceCoolingWorker()
    : worker_([this](std::stop_token stop) {
          run(stop);
      }) {
}

SurfaceCoolingWorker::~SurfaceCoolingWorker() {
    worker_.request_stop();
    const std::scoped_lock lock(mutex_);
    activeRequest_.request_stop();
}

void SurfaceCoolingWorker::request(SurfaceCoolingRequest request) {
    {
        const std::scoped_lock lock(mutex_);
        activeRequest_.request_stop();
        ++revision_;
        pendingRequest_ = request;
        ready_.reset();
    }
    wake_.notify_one();
}

void SurfaceCoolingWorker::discardPending() {
    const std::scoped_lock lock(mutex_);
    activeRequest_.request_stop();
    resetSession_ = true;
    ++revision_;
    pendingRequest_.reset();
    ready_.reset();
}

std::optional<SurfaceCoolingSnapshot> SurfaceCoolingWorker::takeReady() {
    const std::scoped_lock lock(mutex_);
    return std::exchange(ready_, std::nullopt);
}

void SurfaceCoolingWorker::run(std::stop_token stop) {
    using namespace engine::threading;
    applyCurrentThreadQualityOfService(ThreadQualityOfService::PerformanceCore);
    const auto performanceBudget = preferredNativeWorkerCount(ThreadQualityOfService::PerformanceCore);
    std::optional<NativeThreadPool> performanceWorkers;
    try {
        performanceWorkers.emplace(ThreadQualityOfService::PerformanceCore, performanceBudget);
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[surface] Could not initialize all cooling workers: %s\n", failure.what());
    }
    simulation::ParallelExecutor executor{};
    if (performanceWorkers) {
        executor = {&*performanceWorkers, performanceWorkers->workerCount() + 1U,
                    [](void* context, std::size_t count, simulation::ParallelExecutor::Task task, void* taskContext) {
                        static_cast<NativeThreadPool*>(context)->executeParallelFor(
                            static_cast<std::uint32_t>(count), [=](std::uint32_t item, std::uint32_t slot) {
                                task(taskContext, item, slot);
                            });
                    }};
    }
    SurfaceCoolingSession session;
    std::optional<simulation::secularThermal::SecularThermalPlanetState> secularCanonicalSession;
    std::optional<simulation::time::SimulationClock> secularLatestRequestedClock;
    std::optional<std::uint64_t> activeWorldRunIdentifier;
    std::unique_lock lock(mutex_);
    while (wake_.wait(lock, stop, [&] {
        return pendingRequest_.has_value();
    }) && !stop.stop_requested()) {
        const auto request = *std::exchange(pendingRequest_, std::nullopt);
        const auto revision = revision_;
        const bool reset = std::exchange(resetSession_, false);
        activeRequest_ = std::stop_source{};
        const auto cancellation = activeRequest_.get_token();
        lock.unlock();
        if (reset || (activeWorldRunIdentifier && *activeWorldRunIdentifier != request.worldRunIdentifier)) {
            session = {};
            secularCanonicalSession.reset();
            secularLatestRequestedClock.reset();
        }
        activeWorldRunIdentifier = request.worldRunIdentifier;
        std::optional<simulation::postImpact::PostImpactPlanetCooling> result;
        std::optional<simulation::secularThermal::SecularThermalPlanetState> secularResult;
        const auto stepStartTime = std::chrono::steady_clock::now();
        try {
            result = sampleSurfaceCooling(session, request, cancellation, executor);
            if (result && request.evaluateSecularThermal && !cancellation.stop_requested()) {
                const double targetSeconds = std::max(0.0, simulation::time::toApproximateTotalSeconds(request.clock));
                const bool movedBackward =
                    secularLatestRequestedClock &&
                    simulation::time::compareSimulationClocks(request.clock, *secularLatestRequestedClock) < 0;
                const bool needsReinitialize =
                    !secularCanonicalSession ||
                    secularCanonicalSession->configuration.impactSeed != request.impactSeed ||
                    secularCanonicalSession->configuration.subdivisionLevel != request.secularSubdivisionLevel ||
                    movedBackward || targetSeconds < secularCanonicalSession->elapsedSeconds;
                if (needsReinitialize) {
                    secularLatestRequestedClock.reset();
                    simulation::secularThermal::SecularThermalConfiguration configuration{};
                    configuration.impactSeed = request.impactSeed;
                    configuration.subdivisionLevel = request.secularSubdivisionLevel;
                    secularCanonicalSession = simulation::secularThermal::initializeSecularThermalPlanet(configuration);
                    if (!secularCanonicalSession->lastAdvanceSucceeded) {
                        secularCanonicalSession.reset();
                    }
                }
                simulation::secularThermal::SecularThermalPlanetState sampledState{};
                const bool canonicalAdvanced =
                    secularCanonicalSession && simulation::secularThermal::advanceSecularThermalCanonicalSteps(
                                                   *secularCanonicalSession, targetSeconds, cancellation);
                const bool sampled =
                    canonicalAdvanced && simulation::secularThermal::sampleSecularThermalPlanetAtTarget(
                                             *secularCanonicalSession, targetSeconds, sampledState, cancellation);
                if (sampled) {
                    secularLatestRequestedClock = request.clock;
                    secularResult = std::move(sampledState);
                } else {
                    if (!cancellation.stop_requested()) {
                        if (!canonicalAdvanced) {
                            secularCanonicalSession.reset();
                            secularLatestRequestedClock.reset();
                        }
                        std::fprintf(stderr, "[surface] Secular thermal step failed for target %.17g + %.17g s\n",
                                     request.clock.epochSeconds, request.clock.localSeconds);
                    }
                    result.reset();
                }
            }
        } catch (const std::exception& failure) {
            session = {};
            result.reset();
            secularResult.reset();
            secularCanonicalSession.reset();
            secularLatestRequestedClock.reset();
            std::fprintf(stderr, "[surface] Cooling request failed: %s\n", failure.what());
        }
        const double computeWallMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - stepStartTime).count();
        lock.lock();
        if (revision == revision_ && !stop.stop_requested()) {
            ready_ = SurfaceCoolingSnapshot{
                request.clock,
                std::move(result),
                computeWallMilliseconds,
                std::move(secularResult),
                request.worldRunIdentifier,
            };
        }
    }
}

} // namespace derivean::application
