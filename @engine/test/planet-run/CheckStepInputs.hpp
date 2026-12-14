#pragma once
#include "RunExpectations.hpp"

namespace derivean::engine::test::planetChecks {
template <class Run, class Number>
concept AcceptsJump = requires(Run& run, Number number) { run.advance(number); };

template <class Run, class Number>
concept AcceptsTarget = requires(Run& run, Number number) { run.runTo(number); };

template <class Number>
concept AcceptsAgeInput = requires(Number number) { planetRun::ageYears(5, number); } ||
                          requires(Number number) { planetRun::ageYears(number, 8); };

static_assert(!AcceptsAgeInput<double> && !AcceptsAgeInput<bool>);

template <class Run> void checkStepInputs(Run& run) {
    static_assert(AcceptsJump<Run, int> && AcceptsTarget<Run, int>);
    static_assert(AcceptsJump<Run, std::uint64_t> && AcceptsTarget<Run, std::uint64_t>);
    static_assert(!AcceptsJump<Run, bool> && !AcceptsTarget<Run, bool>);
    static_assert(!AcceptsJump<Run, double> && !AcceptsTarget<Run, double>);
    static_assert(!AcceptsJump<Run, float> && !AcceptsTarget<Run, float>);
    static_assert(!AcceptsJump<Run, long double> && !AcceptsTarget<Run, long double>);
    const auto before = settled(run);
    const auto clock = before.snapshot->sample->time;
    const auto revision = before.snapshot->sample->matter->fields->revision;
    const auto unchanged = [&](const planetRun::CommandResult& result, std::string_view input) {
        const auto after = run.read();
        require(!result && !result.error().empty() && after.phase == Phase::paused &&
                    after.targetStep == before.targetStep && after.snapshot == before.snapshot &&
                    after.snapshot->sample->time == clock &&
                    after.snapshot->sample->matter->fields->revision == revision &&
                    after.runIdentity == before.runIdentity && after.configuration == before.configuration,
                std::format("{} at step {} changed target {} to {} or accepted an invalid request", input,
                            before.snapshot->sample->time.step, before.targetStep, after.targetStep));
    };
    unchanged(run.advance(-1), "advance(-1)");
    unchanged(run.advance(0), "advance(0)");
    unchanged(run.runTo(-1), "runTo(-1)");
}
} // namespace derivean::engine::test::planetChecks
