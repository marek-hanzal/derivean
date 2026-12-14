#include "PlanetHistory.hpp"
#include "PlanetEvidence.hpp"
#include "RestartFiles.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/constant/InitialPointCount.hpp"

namespace derivean::engine::test::planetRestart {
namespace {
namespace clock = simulation::time;
using enum clock::TimeMode;
using planetChecks::checked;
using planetRun::Configuration;
using planetRun::Phase;
using planetRun::Status;

constexpr std::uint64_t stepCount = 16;
constexpr std::uint64_t originalIdentity = 42;

struct Boundary {
    clock::TimeMode mode;
    std::uint64_t step;
    unsigned dayIntervals = 0;
};

bool testExactDayClock(Configuration configuration) {
    return configuration.seed == 42 && configuration.surfaceRefinements == 0;
}

void advancePlanet(Status& status, WorkQueue& workers,
                   const std::optional<clock::ExactSeconds>& duration = std::nullopt, bool entering = false) {
    planetRun::PlanetModel model;
    status.snapshot = checked(planetRun::computeBoundary(model, workers, status, {}, duration, entering));
    status.targetStep = status.snapshot->sample->time.step;
    status.configuration.targetStep = status.targetStep;
    status.phase = Phase::paused;
}

std::string evidenceName(Boundary boundary) {
    if (boundary.mode == DeepTime) {
        return std::format("deep-{}", boundary.step);
    }
    return std::format("day-{}", boundary.dayIntervals);
}

Boundary checkpointBoundary(std::string_view checkpoint) {
    if (checkpoint == "deep-0") {
        return {DeepTime, 0};
    }
    if (checkpoint == "deep-5" || checkpoint == "changed-seed") {
        return {DeepTime, 5};
    }
    if (checkpoint == "deep-16") {
        return {DeepTime, stepCount};
    }
    if (checkpoint == "day-0") {
        return {DayTime, stepCount};
    }
    require(checkpoint == "day-37", "unknown planetary checkpoint");
    return {DayTime, stepCount, 37};
}

void verifyClock(const clock::SampleTime& time, Boundary expected) {
    planetChecks::checkTime(time, expected.step, stepCount, expected.mode, expected.dayIntervals);
}

void observeBoundary(const std::filesystem::path& directory, const Status& status, Boundary expected, bool record,
                     bool reverseVisits = false) {
    const auto& snapshot = *status.snapshot;
    verifyClock(snapshot.sample->time, expected);
    const auto name = evidenceName(expected);
    const auto initialCount = planetRun::initialPointCounts.at(status.configuration.surfaceRefinements);
    const auto actualCount = snapshot.sample->matter->fields->extents.size();
    require(snapshot.initialPointCount == initialCount && actualCount >= initialCount,
            std::format("{} | initial count {} expected {}, actual count {}", name, snapshot.initialPointCount,
                        initialCount, actualCount));
    if (status.configuration.mixingAmplitude == 0) {
        require(actualCount == initialCount,
                std::format("{} | quiet planet split {} initial regions into {}", name, initialCount, actualCount));
    } else if (status.configuration.seed == 42 && initialCount == 800 && expected.step >= 5) {
        require(actualCount > initialCount,
                std::format("{} | seed 42 still has only {} initial regions", name, actualCount));
    }
    require(snapshot.sample->matter->fields->revision == expected.step + expected.dayIntervals + 1,
            name + " committed the wrong matter revision");
    require(status.runIdentity != 0 && snapshot.runIdentity == status.runIdentity,
            name + " committed a snapshot from a different run");
    FieldEvidence evidence{directory / name, record};
    evidence.field("configuration.mixingAmplitude", "fraction", status.configuration.mixingAmplitude);
    observePlanet(evidence, snapshot);
    observePlanetOwnership(evidence, snapshot, reverseVisits);
    if (expected.mode == DeepTime && expected.step == 5 && initialCount == 800 && actualCount > initialCount) {
        observePlanetSites(evidence, snapshot, reverseVisits);
    }
    evidence.finish();
}

void runSmallIntervals(const std::filesystem::path& directory, Status& status, WorkQueue& workers, unsigned start,
                       unsigned end, bool record) {
    const auto epoch = clock::deepTimeBoundary(stepCount, stepCount).value().elapsedSeconds;
    for (unsigned interval = start + 1; interval <= end; ++interval) {
        const auto before = status.snapshot->sample->time.elapsedSeconds;
        advancePlanet(status, workers, clock::ExactSeconds{1, 128});
        const auto& after = status.snapshot->sample->time.elapsedSeconds;
        require(after - before == clock::ExactSeconds{1, 128},
                std::format("Day Time boundary {}, elapsed {} s, expected exactly {}/128 s", interval,
                            (after - epoch).str(), interval));
        observeBoundary(directory, status, {DayTime, stepCount, interval}, record);
    }
    if (end == 128) {
        require(status.snapshot->sample->time.elapsedSeconds - epoch == 1,
                "Day Time added a duration other than one second");
    }
}

void enterDayTime(Status& status, WorkQueue& workers) {
    const auto deep = status.snapshot;
    advancePlanet(status, workers, {}, true);
    require(deep->sample->time.elapsedSeconds == status.snapshot->sample->time.elapsedSeconds &&
                deep->sample->matter == status.snapshot->sample->matter,
            "Day Time entry moved the clock or changed the final Deep Time inventory");
}

void produce(const std::filesystem::path& directory, Configuration configuration, bool record,
             std::string_view checkpoint) {
    const auto destination = record ? Boundary{DayTime, stepCount} : checkpointBoundary(checkpoint);
    WorkQueue workers{record ? 1u : 2u};
    Status status;
    status.runIdentity = originalIdentity;
    status.configuration = configuration;
    const auto lastDeepStep = destination.mode == DeepTime ? destination.step : stepCount;
    for (unsigned step = 0; step <= lastDeepStep; ++step) {
        advancePlanet(status, workers);
        observeBoundary(directory, status, {DeepTime, step}, record);
    }
    if (destination.mode == DayTime) {
        enterDayTime(status, workers);
        observeBoundary(directory, status, {DayTime, stepCount}, record);
        const auto lastDayInterval = record ? (testExactDayClock(configuration) ? 128u : 1u) : destination.dayIntervals;
        runSmallIntervals(directory, status, workers, 0, lastDayInterval, record);
    }
    if (!record) {
        const auto bytes = checked(planetRestoration::encode(status));
        writeSave(directory / (evidenceName(destination) + ".planet"), bytes);
        if (checkpoint == "deep-5" && testExactDayClock(configuration)) {
            auto archive = checked(planetArchive::decodeArchive(bytes));
            archive.metadata.seed = 43;
            writeSave(directory / "changed-seed.planet", checked(planetArchive::encodeArchive(archive)));
        }
    }
}

void resume(const std::filesystem::path& directory, Configuration configuration, std::string_view checkpoint) {
    const auto boundary = checkpointBoundary(checkpoint);
    const auto bytes = readSave(directory / (std::string(checkpoint) + ".planet"));
    auto status = checked(planetRestoration::decode(bytes, originalIdentity, 4));
    const auto sample = status.snapshot->sample;
    const bool changedSeed = checkpoint == "changed-seed";
    require(status.phase == Phase::paused && status.targetStep == boundary.step &&
                status.configuration.targetStep == boundary.step && status.configuration.stepCount == stepCount &&
                status.configuration.surfaceRefinements == configuration.surfaceRefinements &&
                status.configuration.mixingAmplitude == configuration.mixingAmplitude &&
                status.configuration.seed == (changedSeed ? 43 : configuration.seed) &&
                status.runIdentity == originalIdentity + 1 &&
                status.origin == planetRun::Revision{originalIdentity, sample->matter->fields->revision, sample->time},
            "loaded run lost the paused boundary, saved configuration or origin");
    observeBoundary(directory, status, boundary, false, true);
    WorkQueue workers{4};
    if (boundary.mode == DeepTime && boundary.step < stepCount) {
        for (auto step = boundary.step + 1; step <= 11; ++step) {
            advancePlanet(status, workers);
            observeBoundary(directory, status, {DeepTime, step}, false);
        }
    } else {
        if (boundary.mode == DeepTime) {
            enterDayTime(status, workers);
            observeBoundary(directory, status, {DayTime, stepCount}, false);
        }
        runSmallIntervals(directory, status, workers, boundary.dayIntervals, boundary.dayIntervals == 37 ? 128 : 1,
                          false);
    }
}
} // namespace

void checkSkippedPlanetStep() {
    verifyClock(clock::deepTimeBoundary(9, stepCount).value(), {DeepTime, 9});
    verifyClock(clock::deepTimeBoundary(10, stepCount).value(), {DeepTime, 10});
    try {
        verifyClock(clock::deepTimeBoundary(11, stepCount).value(), {DeepTime, 10});
    } catch (const std::runtime_error& failure) {
        require(std::string_view{failure.what()}.contains("expected 10/16"),
                "skipped-step control failed for an unrelated reason");
        return;
    }
    throw std::runtime_error("Deep Time comparison accepted step 11 when step 10 was required");
}

void runPlanet(std::string_view action, const std::filesystem::path& directory, unsigned refinement, std::uint64_t seed,
               std::string_view checkpoint, bool quiet) {
    Configuration configuration{.seed = seed, .surfaceRefinements = refinement, .stepCount = stepCount};
    if (quiet) {
        configuration.mixingAmplitude = 0;
    }
    if (action == "resume") {
        resume(directory, configuration, checkpoint);
    } else {
        require(action == "reference" || action == "save", "unknown planetary restart action");
        produce(directory, configuration, action == "reference", checkpoint);
    }
}
} // namespace derivean::engine::test::planetRestart
