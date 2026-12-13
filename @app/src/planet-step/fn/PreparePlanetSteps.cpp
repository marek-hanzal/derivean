#include "planet-step/fn/PreparePlanetSteps.hpp"

#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-step/constant/PlanetStepCapacity.hpp"
#include "planet/fn/PlanetState.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <array>
#include <chrono>
#include <cstdio>
#include <future>
#include <utility>

namespace derivean::application {
namespace {
using namespace simulation::planet;
using namespace simulation::chronology;
using namespace simulation::time;

bool parallelPulses(const PlanetStepRequest& request) {
    constexpr double period = 1. / 128.;
    if (request.tickCount < 2 || request.tickCount > maximumLivePulses || request.intervalSeconds != period ||
        !isPlanetGenerationComplete(request.confirmed.clock)) {
        return false;
    }
    auto target = request.confirmed.clock;
    for (std::size_t index = 0; index < request.tickCount; ++index) {
        const auto next = planPlanetAdvance(target, period);
        if (!next || (index == 0 && !areSimulationClocksEqual(*next, request.target))) {
            return false;
        }
        target = index == 0 ? request.target : *next;
    }
    return sharesPlanetInterval(request.confirmed, target);
}

// Each job owns a fixed slot. Only the predecessor's completed physics and
// terrain are read while its map is still private to its writer.
bool prepare(const PlanetStepRequest& request, PlanetStepResult& result, std::size_t index, StepProgress& progress,
             const PlanetStepResult* previous, std::future<const PlanetStepResult*>* input,
             std::promise<const PlanetStepResult*>* output) {
    const auto start = std::chrono::steady_clock::now();
    if (progress.cancelled.load(std::memory_order_relaxed)) {
        return false;
    }
    if (input) {
        result.candidate = advancePlanetPulse(request.confirmed, result.target, [&]() -> const PlanetState* {
            previous = input->get();
            return previous ? &*previous->candidate : nullptr;
        });
    } else {
        const auto& confirmed = previous ? *previous->candidate : request.confirmed;
        result.candidate = advancePlanet(confirmed, result.target, index == 0 ? &progress : nullptr);
    }
    if (!result.candidate || progress.cancelled.load(std::memory_order_relaxed)) {
        return false;
    }
    const auto& confirmed = previous ? *previous->candidate : request.confirmed;
    result.inputClock = confirmed.clock;
    result.inputMaterials = confirmed.materials;
    result.inputTerrain = previous ? previous->terrain : request.terrain;
    result.terrain =
        engine::surfaceExplorer::prepareSurfaceRelief(*result.candidate->materials->inventory, result.inputTerrain);
    if (!result.terrain) {
        return false;
    }
    if (output) {
        output->set_value(&result);
    }
    auto map = buildPlanetSessionMap(*result.candidate, 0, request.worldRunIdentifier,
                                     request.snapshotRevision + index + 1, request.volumeDepthMeters, request.mapMode);
    if (!map) {
        return false;
    }
    result.surfaceMap = std::move(*map);
    result.computeWallMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    return true;
}

std::size_t prepareParallel(const PlanetStepRequest& request, StepProgress& progress,
                            std::vector<PlanetStepResult>& results) {
    // Release the first promise before joining futures even on launch failure.
    // Passing every other promise by value also wakes a waiting successor on exception.
    std::array<std::future<bool>, maximumLivePulses> jobs;
    std::promise<const PlanetStepResult*> first;
    auto input = first.get_future();
    auto target = request.target;
    results.front().target = target;
    std::size_t count = 1;
    for (; count < results.size(); ++count) {
        target = *planPlanetAdvance(target, request.intervalSeconds);
        results[count].target = target;
        try {
            std::promise<const PlanetStepResult*> output;
            auto next = output.get_future();
            jobs[count] = std::async(
                std::launch::async,
                [&request, &progress, &results, index = count](std::future<const PlanetStepResult*> predecessor,
                                                               std::promise<const PlanetStepResult*> successor) {
                    using namespace engine::threading;
                    applyCurrentThreadQualityOfService(ThreadQualityOfService::PerformanceCore);
                    return prepare(request, results[index], index, progress, nullptr, &predecessor, &successor);
                },
                std::move(input), std::move(output));
            input = std::move(next);
        } catch (const std::exception& failure) {
            std::fprintf(stderr, "[planet] Remaining pulses left due: %s\n", failure.what());
            break;
        }
    }
    std::size_t completed = 0;
    try {
        if (prepare(request, results.front(), 0, progress, nullptr, nullptr, &first)) {
            ++completed;
            while (completed < count && jobs[completed].get()) {
                ++completed;
            }
        }
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[planet] Pulse failed: %s\n", failure.what());
    }
    if (completed == count && count < results.size()) {
        // A thread could not start. All launched jobs completed and joined.
        // Leave the remaining pulses on the source clock for the next request.
        results.resize(count);
    }
    return completed;
}
} // namespace

std::vector<PlanetStepResult> preparePlanetSteps(const PlanetStepRequest& request, StepProgress& progress) {
    std::vector<PlanetStepResult> results;
    try {
        if (parallelPulses(request)) {
            results.resize(request.tickCount);
            const auto completed = prepareParallel(request, progress, results);
            // All writers have joined. Keep the failed slot for ordered rejection.
            if (completed < results.size()) {
                results.resize(completed + 1);
                results.back().candidate.reset();
            }
            return results;
        }
        results.reserve(request.tickCount);
        auto target = request.target;
        for (std::size_t index = 0; index < request.tickCount; ++index) {
            const auto* previous = index == 0 ? nullptr : &results.back();
            auto& step = results.emplace_back();
            step.target = target;
            if (!prepare(request, step, index, progress, previous, nullptr, nullptr)) {
                step.candidate.reset();
                break;
            }
            if (index + 1 == request.tickCount ||
                (!isPlanetGenerationComplete(step.inputClock) && isPlanetGenerationComplete(target))) {
                break;
            }
            const auto next = planPlanetAdvance(target, request.intervalSeconds);
            if (!next) {
                break;
            }
            target = *next;
        }
    } catch (const std::exception& failure) {
        if (!results.empty() && results.front().candidate) {
            results.back().candidate.reset();
        } else {
            results.clear();
        }
        std::fprintf(stderr, "[planet] Step failed: %s\n", failure.what());
    }
    return results;
}

} // namespace derivean::application
