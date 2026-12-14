#include "Refinement.hpp"
#include "motion-reference/Conservation.hpp"
#include <chrono>
#include <cstdio>
#include <ctime>
#include <print>

namespace derivean::engine::test::planetReference {
void compareTime(const hydrostatic::Store::View& sample, std::uint64_t step, std::uint64_t rootIntervals) {
    const auto expected = simulation::time::deepTimeBoundary(step, rootIntervals);
    require(expected && sample->time == *expected && sample->matter->fields->revision == step + 1,
            "publication differs from the exact expected physical boundary");
}

void advance(RunStatus& status, WorkQueue& workers, std::size_t initialCount, std::uint64_t step, bool diagnose) {
    planetRun::PlanetModel model;
    const auto before = status.snapshot ? status.snapshot->sample->matter->fields->extents.size() : 0;
    const auto start = std::chrono::steady_clock::now();
    const auto processStart = std::clock();
    auto next = planetRun::computeBoundary(model, workers, status, {}, {}, false);
    if (!next && diagnose && status.snapshot) {
        diagnoseRejectedBoundary(*status.snapshot, deepTimeSeconds / status.configuration.stepCount, step);
    }
    status.snapshot = checked(std::move(next));
    const auto wallSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    const auto cpuSeconds = double(std::clock() - processStart) / CLOCKS_PER_SEC;
    const auto& snapshot = *status.snapshot;
    compareTime(snapshot.sample, step, status.configuration.stepCount);
    const auto& fields = snapshot.sample->matter->fields;
    require(snapshot.initialPointCount == initialCount && snapshot.material.belongsTo(fields) &&
                snapshot.reference.fields == fields && snapshot.mechanics.field->fields == fields,
            "production graph returned a mismatched initial count or derived data from a different revision");
    std::println("boundary initial={} seed={} amplitude={} k={} revision={} before={} current={} elapsed-s={} "
                 "wall-s={:.9g} cpu-s={:.9g}",
                 initialCount, status.configuration.seed, status.configuration.mixingAmplitude, step, fields->revision,
                 before, fields->extents.size(), snapshot.sample->time.elapsedSeconds.str(), wallSeconds, cpuSeconds);
    std::fflush(stdout);
}

std::shared_ptr<const planetRun::Snapshot> refineBoundaries(RunStatus status, const planetRun::Snapshot& initial,
                                                            WorkQueue& workers, std::uint64_t stepSeconds,
                                                            double shortestSeconds) {
    // Match every original root exactly. Use the coarsest integer subdivision strictly
    // shorter than all accepted steps, to keep rest-state work numerically resolvable.
    const auto coarse = status.snapshot;
    const auto duration = static_cast<double>(stepSeconds);
    require(shortestSeconds > 0 && shortestSeconds <= duration, "invalid coarse substep duration");
    const auto limit = std::numeric_limits<std::uint64_t>::max() / status.configuration.stepCount;
    const auto ratio = duration / shortestSeconds;
    require(ratio < static_cast<double>(limit), "refinement exceeds exact clock range");
    const auto parts = static_cast<std::uint64_t>(ratio) + 1;
    const auto seconds = static_cast<double>(status.targetStep) * duration;
    status.snapshot.reset();
    status.configuration.stepCount *= parts;
    status.targetStep *= parts;
    const auto count = initial.sample->matter->fields->extents.size();
    advance(status, workers, count, 0);
    const auto& original = *initial.sample->matter->fields;
    const auto& refined = *status.snapshot->sample->matter->fields;
    require(original.fieldGradients.empty() && refined.fieldGradients.empty(), "nonuniform initial gradient");
    compareMatter(refined, original);
    double budget = 0;
    double longest = 0;
    for (std::uint64_t step = 1; step <= status.targetStep; ++step) {
        const auto before = status.snapshot;
        advance(status, workers, count, step);
        const auto& current = *status.snapshot;
        const auto& motion = current.motion;
        require(motion && motion->substeps && current.lastInterval && motion->longestSubstepSeconds < shortestSeconds,
                "refined graph did not shorten every substep");
        longest = std::max(longest, motion->longestSubstepSeconds);
        compare(motion->elapsedSeconds, duration / static_cast<double>(parts), "refined coverage s",
                4 * std::numeric_limits<double>::epsilon() * duration);
        budget += motionReference::conservation::check(
            *before->sample->matter->fields, before->mechanics.potentialEnergyJoules, *current.sample->matter->fields,
            current.mechanics.potentialEnergyJoules, motion->elapsedSeconds, motion.get());
    }
    const auto& final = *status.snapshot;
    require(final.sample->time.elapsedSeconds == coarse->sample->time.elapsedSeconds, "refined physical time changed");
    motionReference::conservation::check(*initial.sample->matter->fields, initial.mechanics.potentialEnergyJoules,
                                         *final.sample->matter->fields, final.mechanics.potentialEnergyJoules, seconds,
                                         nullptr, budget);
    std::println("refined seconds={} coarse-min-s={} fine-max-s={} roots={}", seconds, shortestSeconds, longest,
                 status.targetStep);
    return status.snapshot;
}
} // namespace derivean::engine::test::planetReference
