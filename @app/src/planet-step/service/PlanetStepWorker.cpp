#include "planet-step/service/PlanetStepWorker.hpp"

#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet/fn/PlanetState.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <chrono>
#include <cstdio>
#include <exception>
#include <utility>

namespace derivean::application {

namespace {
void preparePlanetStep(PlanetStepResult& result, const simulation::planet::PlanetState& confirmed,
                       simulation::planet::StepProgress* progress, const simulation::planet::MaterialAction* action,
                       double volumeDepthMeters) {
    const auto start = std::chrono::steady_clock::now();
    auto candidate = simulation::planet::advancePlanet(confirmed, result.target, progress, action);
    if (candidate && !(progress && progress->cancelled.load(std::memory_order_relaxed))) {
        result.inputMaterials = confirmed.materials;
        if (candidate->materials != confirmed.materials) {
            result.map = render::world::buildPlanetSurfaceMap(candidate->grid, 0, 0, 0,
                                                              candidate->incidentSolarIrradianceWattsPerSquareMeter,
                                                              candidate->materials, volumeDepthMeters);
        } else {
            result.map.solarIrradiance =
                render::world::buildSolarIrradianceLayer(candidate->incidentSolarIrradianceWattsPerSquareMeter);
        }
        if (const auto& energy = candidate->incidentSolarEnergy) {
            result.map.solarEnergy =
                render::world::buildSolarEnergyLayer(energy->joulesPerSquareMeter, energy->durationSeconds);
        }
        result.candidate = std::move(candidate);
    }
    result.computeWallMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
}
} // namespace

PlanetStepWorker::PlanetStepWorker()
    : worker_([this](std::stop_token stop) {
          run(stop);
      }) {
}

PlanetStepWorker::~PlanetStepWorker() {
    discardPending();
}

void PlanetStepWorker::request(PlanetStepRequest request) {
    auto progress = std::make_shared<simulation::planet::StepProgress>();
    {
        const std::scoped_lock lock(mutex_);
        if (progress_) {
            progress_->cancelled.store(true, std::memory_order_relaxed);
        }
        progress_ = std::move(progress);
        pending_ = std::move(request);
        ready_.reset();
        finishAdmittedOnly_ = false;
    }
    wake_.notify_one();
}

void PlanetStepWorker::finishAdmittedOnly() {
    // Sticky until the next request, even if the timer resumes before publication.
    const std::scoped_lock lock(mutex_);
    finishAdmittedOnly_ = true;
}

void PlanetStepWorker::discardPending() {
    const std::scoped_lock lock(mutex_);
    if (progress_) {
        progress_->cancelled.store(true, std::memory_order_relaxed);
        progress_.reset();
    }
    pending_.reset();
    ready_.reset();
}

std::optional<double> PlanetStepWorker::pendingStepProgressFraction() const noexcept {
    // The desktop thread alone replaces this handle. The worker keeps its own
    // copy for the request, even if a reset starts another run immediately.
    if (!progress_) {
        return std::nullopt;
    }
    return progress_->fraction.load(std::memory_order_relaxed);
}

std::optional<std::vector<PlanetStepResult>> PlanetStepWorker::takeReady() {
    std::unique_lock lock(mutex_, std::try_to_lock);
    if (!lock || !ready_) {
        return std::nullopt;
    }
    const bool firstOnly = finishAdmittedOnly_;
    progress_.reset();
    auto results = std::exchange(ready_, std::nullopt);
    lock.unlock();
    if (firstOnly && results->size() > 1) {
        results->resize(1);
    }
    return results;
}

void PlanetStepWorker::run(std::stop_token stop) {
    using namespace engine::threading;
    using namespace simulation::chronology;
    applyCurrentThreadQualityOfService(ThreadQualityOfService::PerformanceCore);
    while (!stop.stop_requested()) {
        std::unique_lock lock(mutex_);
        if (!wake_.wait(lock, stop,
                        [&] {
                            return pending_.has_value();
                        }) ||
            stop.stop_requested()) {
            return;
        }
        auto request = std::move(*pending_);
        pending_.reset();
        const auto progress = progress_;
        lock.unlock();

        // No planetary work, allocation or destruction under the handoff lock.
        // Reserving all slots keeps the previous endpoint stable while appending.
        std::vector<PlanetStepResult> results;
        try {
            results.reserve(request.tickCount);
            auto target = request.target;
            for (std::size_t index = 0; index < request.tickCount; ++index) {
                if (index != 0) {
                    const std::scoped_lock check(mutex_);
                    if (stop.stop_requested() || progress != progress_ || finishAdmittedOnly_) {
                        break;
                    }
                }
                const auto& confirmed = index == 0 ? request.confirmed : *results.back().candidate;
                auto& result = results.emplace_back();
                result.target = target;
                // Only the admitted tick can report progress. Later pulses are speculative.
                preparePlanetStep(result, confirmed, index == 0 ? progress.get() : nullptr,
                                  index == 0 && request.action ? &*request.action : nullptr, request.volumeDepthMeters);
                // Publish any material changes before speculating further.
                // Otherwise a late wake could retain sixteen full 3D inventories.
                if (!result.candidate || result.candidate->materials != confirmed.materials ||
                    index + 1 == request.tickCount ||
                    (!isPlanetGenerationComplete(confirmed.clock) && isPlanetGenerationComplete(target))) {
                    break;
                }
                const auto next = planPlanetAdvance(target, request.intervalSeconds);
                if (!next) {
                    break;
                }
                target = *next;
            }
        } catch (const std::exception& failure) {
            // Allocation failure before the first slot leaves an empty batch.
            // A failed later slot rejects only that tick after its valid prefix.
            std::fprintf(stderr, "[planet] Step failed: %s\n", failure.what());
        }

        // Reset or replacement invalidates the entire unpublished batch.
        const std::scoped_lock publish(mutex_);
        if (progress == progress_ && !stop.stop_requested()) {
            ready_ = std::move(results);
        }
    }
}

} // namespace derivean::application
