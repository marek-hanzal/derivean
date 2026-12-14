#include "PlanetHistory.hpp"
#include "FinalIntervalControl.hpp"
#include "PlanetEvidence.hpp"
#include "RestartFiles.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/constant/InitialPointCount.hpp"
#include <algorithm>

namespace derivean::engine::test::planetRestart {
namespace {
namespace clock = simulation::time;
using enum clock::TimeMode;
using planetChecks::checked;
using planetRun::Configuration;
using planetRun::Phase;
using planetRun::Status;

constexpr std::uint64_t stepCount = 14'415'511'680'000'000;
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
    const auto previous = status.snapshot;
    status.snapshot = checked(planetRun::computeBoundary(model, workers, status, {}, duration, entering));
    if (previous && !entering) {
        const auto& before = *previous->sample->matter->fields;
        const auto& after = *status.snapshot->sample->matter->fields;
        require(status.snapshot->lastInterval && status.snapshot->hasBoundMotion() &&
                    status.snapshot->motion->substeps > 0 && !status.snapshot->motion->work.empty(),
                "accepted motion lost its interval evidence");
        require(!std::ranges::equal(before.extents, after.extents, {}, &world::MaterialVolume::cornersMeters,
                                    &world::MaterialVolume::cornersMeters) &&
                    before.internalEnergyJoules != after.internalEnergyJoules,
                "planet continuation did not change geometry and internal energy");
    }
    status.targetStep = status.snapshot->sample->time.step;
    status.configuration.targetStep = status.targetStep;
    status.phase = Phase::paused;
}

std::string evidenceName(Boundary boundary) {
    if (boundary.mode == DeepTime) {
        return boundary.step == stepCount ? "deep-last" : std::format("deep-{}", boundary.step);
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
    if (checkpoint == "deep-last") {
        return {DeepTime, stepCount};
    }
    if (checkpoint == "day-0") {
        return {DayTime, stepCount};
    }
    require(checkpoint == "day-1", "unknown planetary checkpoint");
    return {DayTime, stepCount, 1};
}

void verifyClock(const clock::SampleTime& time, Boundary expected) {
    planetChecks::checkTime(time, expected.step, stepCount, expected.mode, expected.dayIntervals);
}

void observeBoundary(const std::filesystem::path& directory, const Status& status, Boundary expected, bool record,
                     bool restored = false) {
    const auto& snapshot = *status.snapshot;
    verifyClock(snapshot.sample->time, expected);
    const auto name = evidenceName(expected);
    const auto initialCount = planetRun::initialPointCounts.at(status.configuration.surfaceRefinements);
    const auto& fields = *snapshot.sample->matter->fields;
    require(snapshot.initialPointCount == initialCount && fields.extents.size() >= initialCount,
            std::format("{} | initial count {} expected {}, actual count {}", name, snapshot.initialPointCount,
                        initialCount, fields.extents.size()));
    require(fields.revision == expected.step + expected.dayIntervals + 1,
            name + " committed the wrong matter revision");
    require(status.runIdentity != 0 && snapshot.runIdentity == status.runIdentity,
            name + " committed a snapshot from a different run");
    if (expected.step != 0) {
        require(std::ranges::any_of(fields.momentumKilogramMetersPerSecond,
                                    [](const auto& momentum) {
                                        return momentum != world::Vector3Double{};
                                    }) &&
                    world::hasMaterialFieldGradients(fields),
                name + " requires moving matter with nonzero affine coefficients");
    }
    if (restored) {
        require(!snapshot.lastInterval && snapshot.hasBoundMotion() && snapshot.motion->substeps == 0 &&
                    snapshot.motion->work.empty(),
                name + " exposed historical interval work on load");
    }
    FieldEvidence evidence{directory / name, record};
    evidence.field("configuration.mixingAmplitude", "fraction", status.configuration.mixingAmplitude);
    observePlanet(evidence, snapshot);
    observePlanetOwnership(evidence, snapshot, restored);
    if (expected.step == 5) {
        observePlanetSites(evidence, snapshot, restored);
    }
    evidence.finish();
}

void saveBoundary(const std::filesystem::path& directory, const Status& status, Boundary boundary) {
    const auto bytes = checked(planetRestoration::encode(status));
    writeSave(directory / (evidenceName(boundary) + ".planet"), bytes);
    if (boundary.step == 5 && testExactDayClock(status.configuration)) {
        auto archive = checked(planetArchive::decodeArchive(bytes));
        archive.metadata.seed = 43;
        writeSave(directory / "changed-seed.planet", checked(planetArchive::encodeArchive(archive)));
    }
}

void crossBoundary(const std::filesystem::path& directory, Status status, WorkQueue& workers, Boundary start,
                   bool record, bool save) {
    const auto visit = [&](Boundary boundary) {
        observeBoundary(directory, status, boundary, record);
        if (save && boundary.dayIntervals < 2) {
            saveBoundary(directory, status, boundary);
        }
    };
    if (start.step == stepCount - 1) {
        advancePlanet(status, workers);
        visit({DeepTime, stepCount});
    }
    if (start.mode == DeepTime) {
        const auto deep = status.snapshot;
        advancePlanet(status, workers, {}, true);
        require(deep->sample->time.elapsedSeconds == status.snapshot->sample->time.elapsedSeconds &&
                    deep->sample->matter == status.snapshot->sample->matter,
                "Day Time entry moved the clock or changed the final Deep Time inventory");
        visit({DayTime, stepCount});
    }
    for (unsigned interval = start.dayIntervals + 1; interval <= (save ? 1u : 2u); ++interval) {
        advancePlanet(status, workers, clock::ExactSeconds{1, 128});
        visit({DayTime, stepCount, interval});
    }
}

void produce(const std::filesystem::path& directory, Configuration configuration, bool record) {
    WorkQueue workers{record ? 1u : 2u};
    Status status;
    status.runIdentity = originalIdentity;
    status.configuration = configuration;
    for (unsigned step = 0; step <= (record ? 6u : 5u); ++step) {
        advancePlanet(status, workers);
        observeBoundary(directory, status, {DeepTime, step}, record);
        if (!record && (step == 0 || step == 5)) {
            saveBoundary(directory, status, {DeepTime, step});
        }
        if (step == 4 && testExactDayClock(configuration)) {
            crossBoundary(directory, finalIntervalControl(status), workers, {DeepTime, stepCount - 1}, record, !record);
        }
    }
}

void resume(const std::filesystem::path& directory, Configuration configuration, std::string_view checkpoint) {
    const auto boundary = checkpointBoundary(checkpoint);
    const auto bytes = readSave(directory / (std::string(checkpoint) + ".planet"));
    auto status = checked(planetRestoration::decode(bytes, originalIdentity));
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
    if (boundary.step == stepCount) {
        crossBoundary(directory, status, workers, boundary, false, false);
    } else {
        advancePlanet(status, workers);
        observeBoundary(directory, status, {DeepTime, boundary.step + 1}, false);
    }
}
} // namespace

void checkSkippedPlanetStep() {
    verifyClock(clock::deepTimeBoundary(9, stepCount).value(), {DeepTime, 9});
    verifyClock(clock::deepTimeBoundary(10, stepCount).value(), {DeepTime, 10});
    try {
        verifyClock(clock::deepTimeBoundary(11, stepCount).value(), {DeepTime, 10});
    } catch (const std::runtime_error& failure) {
        require(std::string_view{failure.what()}.contains(std::format("expected 10/{}", stepCount)),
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
        produce(directory, configuration, action == "reference");
    }
}
} // namespace derivean::engine::test::planetRestart
