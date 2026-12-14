#include "PlanetHistory.hpp"
#include "PlanetEvidence.hpp"
#include "RestartFiles.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"

namespace derivean::engine::test::planetRestart {
namespace {
namespace clock = simulation::time;
using planetChecks::checked;
using planetRun::Configuration;
using planetRun::Phase;
using planetRun::Status;

constexpr std::uint64_t stepCount = 16;
constexpr std::uint64_t originalIdentity = 42;

bool testExactDayClock(Configuration configuration) {
    return configuration.seed == 42 && configuration.surfaceRefinements == 0;
}

void advancePlanet(Status& status, WorkQueue& workers, std::optional<clock::ExactSeconds> duration = {},
                   bool entering = false) {
    planetRun::PlanetModel model;
    status.snapshot = checked(planetRun::computeBoundary(model, workers, status, {}, duration, entering));
    status.targetStep = status.snapshot->sample->time.step;
    status.configuration.targetStep = status.targetStep;
    status.phase = Phase::paused;
}

std::string evidenceName(const clock::SampleTime& time) {
    if (time.mode == clock::TimeMode::DeepTime) {
        return std::format("deep-{}", time.step);
    }
    const auto epoch = clock::deepTimeBoundary(stepCount, stepCount).value().elapsedSeconds;
    return std::format("day-{}", ((time.elapsedSeconds - epoch) * 128).str());
}

void observeBoundary(const std::filesystem::path& directory, const Status& status, bool record) {
    const auto& snapshot = *status.snapshot;
    const auto& time = snapshot.sample->time;
    const auto tinyIntervals =
        time.mode == clock::TimeMode::DayTime
            ? ((time.elapsedSeconds - clock::deepTimeBoundary(stepCount, stepCount).value().elapsedSeconds) * 128)
                  .convert_to<unsigned>()
            : 0;
    planetChecks::checkTime(time, time.step, stepCount, time.mode, tinyIntervals);
    const auto count = std::array<std::size_t, 3>{200, 800, 3200}.at(status.configuration.surfaceRefinements);
    require(snapshot.sample->matter->fields->extents.size() == count, "restored a different planetary grid");
    require(snapshot.sample->matter->fields->revision == time.step + tinyIntervals + 1,
            "planetary commit revision does not match the confirmed boundaries");
    FieldEvidence evidence{directory / evidenceName(time), record};
    observePlanet(evidence, snapshot);
    evidence.finish();
}

void runSmallIntervals(const std::filesystem::path& directory, Status& status, WorkQueue& workers, unsigned start,
                       unsigned end, bool record) {
    const auto epoch = clock::deepTimeBoundary(stepCount, stepCount).value().elapsedSeconds;
    for (unsigned interval = start + 1; interval <= end; ++interval) {
        const auto before = status.snapshot->sample->time.elapsedSeconds;
        advancePlanet(status, workers, clock::ExactSeconds{1, 128});
        const auto& after = status.snapshot->sample->time.elapsedSeconds;
        require(after - before == clock::ExactSeconds{1, 128} && (after - epoch) * 128 == interval,
                std::format("Day Time boundary {}, elapsed {} s, expected exactly {}/128 s", interval,
                            (after - epoch).str(), interval));
        observeBoundary(directory, status, record);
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
                deep->sample->time.mode != status.snapshot->sample->time.mode &&
                deep->sample->matter == status.snapshot->sample->matter,
            "Day Time entry moved the clock or changed the final Deep Time inventory");
}

void produce(const std::filesystem::path& directory, Configuration configuration, bool record,
             std::string_view checkpoint) {
    WorkQueue workers{record ? 1u : 2u};
    Status status;
    status.runIdentity = originalIdentity;
    status.configuration = configuration;
    const auto save = [&] {
        const auto name = evidenceName(status.snapshot->sample->time);
        require(name == checkpoint, "writer missed its requested checkpoint");
        const auto bytes = checked(planetRestoration::encode(status));
        writeSave(directory / (name + ".planet"), bytes);
        if (checkpoint == "deep-5" && testExactDayClock(configuration)) {
            auto archive = checked(planetArchive::decodeArchive(bytes));
            archive.metadata.seed = 43;
            writeSave(directory / "changed-seed.planet", checked(planetArchive::encodeArchive(archive)));
        }
    };
    for (unsigned step = 0; step <= stepCount; ++step) {
        advancePlanet(status, workers);
        observeBoundary(directory, status, record);
        if (evidenceName(status.snapshot->sample->time) == checkpoint) {
            save();
            return;
        }
    }
    enterDayTime(status, workers);
    observeBoundary(directory, status, record);
    if (record) {
        runSmallIntervals(directory, status, workers, 0, testExactDayClock(configuration) ? 128 : 1, true);
    } else {
        if (checkpoint == "day-37" && testExactDayClock(configuration)) {
            runSmallIntervals(directory, status, workers, 0, 37, false);
        }
        save();
    }
}

void resume(const std::filesystem::path& directory, Configuration configuration, std::string_view checkpoint) {
    const auto bytes = readSave(directory / (std::string(checkpoint) + ".planet"));
    auto status = checked(planetRestoration::decode(bytes, originalIdentity));
    const auto& time = status.snapshot->sample->time;
    const bool changedSeed = checkpoint == "changed-seed";
    require(status.phase == Phase::paused && status.targetStep == time.step &&
                status.configuration.targetStep == time.step && status.configuration.stepCount == stepCount &&
                status.configuration.surfaceRefinements == configuration.surfaceRefinements &&
                status.configuration.seed == (changedSeed ? 43 : configuration.seed) &&
                status.snapshot->runIdentity == status.runIdentity && status.runIdentity != originalIdentity &&
                status.origin ==
                    planetRun::Revision{originalIdentity, status.snapshot->sample->matter->fields->revision, time},
            "loaded run lost the paused boundary, saved configuration or origin");
    require(evidenceName(time) == (changedSeed ? "deep-5" : checkpoint), "loaded a different mode, time or checkpoint");
    observeBoundary(directory, status, false);
    WorkQueue workers{4};
    if (time.mode == clock::TimeMode::DeepTime && time.step < stepCount) {
        for (auto step = time.step; step < 11; ++step) {
            advancePlanet(status, workers);
            observeBoundary(directory, status, false);
        }
    } else {
        if (time.mode == clock::TimeMode::DeepTime) {
            enterDayTime(status, workers);
            observeBoundary(directory, status, false);
        }
        const bool verifySecond = checkpoint == "day-37";
        runSmallIntervals(directory, status, workers, verifySecond ? 37 : 0, verifySecond ? 128 : 1, false);
    }
}
} // namespace

void runPlanet(std::string_view action, const std::filesystem::path& directory, unsigned refinement, std::uint64_t seed,
               std::string_view checkpoint) {
    const Configuration configuration{.seed = seed, .surfaceRefinements = refinement, .stepCount = stepCount};
    if (action == "resume") {
        resume(directory, configuration, checkpoint);
    } else {
        require(action == "reference" || action == "save", "unknown planetary restart action");
        produce(directory, configuration, action == "reference", checkpoint);
    }
}
} // namespace derivean::engine::test::planetRestart
