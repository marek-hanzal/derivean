#pragma once
#include "CycleBindings.hpp"
#include "CycleMatter.hpp"
#include "calculation-execution/fn/ExecuteSample.hpp"

namespace derivean::engine::test {
namespace cycle {
using Store = execution::SampleStore<clock::SampleTime, std::monostate>;

inline clock::SampleTime startTime(clock::TimeMode mode) {
    if (mode == clock::TimeMode::DeepTime) {
        return clock::deepTimeBoundary(0, 144'155'116'800'000'000).value();
    }
    return clock::enterDayTime(clock::deepTimeBoundary(1, 1).value()).value();
}

inline auto beginPulse(Store& store, const PointLaws& laws, double joules,
                       std::optional<world::ComponentMass>& observed, double extraJoules = 0,
                       bool invalidateProjection = false) {
    const auto current = store.read();
    const auto& time = current->time;
    const auto prepared = time.mode == clock::TimeMode::DeepTime ? clock::prepareDeepTimeSample(time)
                                                                 : clock::prepareDayTimeSample(time, 1);
    if (!prepared) {
        throw std::runtime_error("cannot advance thermal control clock by one second");
    }
    const auto root = interval::rootInterval(current->matter->fields->revision);
    return execution::beginSample<CycleGraph>(
        store, current, *prepared,
        CycleBindings{laws, prepared->physical, joules, extraJoules, observed, invalidateProjection},
        {{1, "", firstHeatedPoint, root}});
}

inline ThermalFrame advance(Store& store, WorkQueue& queue, const PointLaws& laws, double joules) {
    const auto before = store.read();
    std::optional<world::ComponentMass> observed;
    auto attempt = beginPulse(store, laws, joules, observed);
    const auto paused = execution::executeSample(attempt, queue, CycleGraph::plan.nodes.size() - 1);
    if (!paused) {
        throw std::runtime_error(paused.error().reason);
    }
    if (*paused != execution::ExecutionStatus::paused || observed || store.read() != before) {
        throw std::runtime_error("thermal trial escaped before its downstream read");
    }
    const auto result = execution::executeSample(attempt, queue);
    if (!result) {
        throw std::runtime_error(result.error().reason);
    }
    const auto current = store.read();
    if (*result != execution::ExecutionStatus::committed || !observed || current != attempt.published ||
        current->time.elapsedSeconds != before->time.elapsedSeconds + 1 ||
        current->matter->fields->revision != before->matter->fields->revision + 1) {
        throw std::runtime_error("thermal cycle failed to publish exactly one new sample");
    }
    auto committed = frame(laws, current->matter);
    const auto* state = committed.stateAt(current->matter->fields, firstHeatedPoint);
    if (!state || observed->component != state->components.at(0).component ||
        observed->kilograms != state->components.at(0).liquidMassKilograms) {
        throw std::runtime_error("downstream liquid mass differs from the published point");
    }
    return committed;
}

inline std::array<ThermalFrame, 3> runCycle(clock::TimeMode mode, std::size_t workers) {
    const PointLaws laws{{material::ironLaw()}};
    auto initial = initialFrame(laws);
    Store store{{initial.matter, startTime(mode), {}}};
    WorkQueue queue{workers};
    const double joules = pulseJoules(initial);
    auto heated = advance(store, queue, laws, joules);
    auto cooled = advance(store, queue, laws, -joules);
    return {std::move(initial), std::move(heated), std::move(cooled)};
}
} // namespace cycle

[[nodiscard]] inline std::array<ThermalFrame, 3> runThermalCycle() {
    return cycle::runCycle(cycle::clock::TimeMode::DayTime, 2);
}
} // namespace derivean::engine::test
