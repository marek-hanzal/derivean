#include "AdaptiveProjection.hpp"
#include "MaterialSubdivision.hpp"
#include "VisitPlanet.hpp"
#include "planet-restart/FinalIntervalControl.hpp"
#include "planet-restart/PlanetEvidence.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-run/constant/InitialPointCount.hpp"
#include "planet-run/fn/ComputeBoundary.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "voxel-stream/fn/Source.hpp"
#include <charconv>
#include <cstdio>

namespace derivean::engine::test::voxelReplay {
namespace {
using planetChecks::checked;
using planetRestart::FieldEvidence;
using planetRun::Configuration;
using planetRun::Status;
using simulation::time::ExactSeconds;
using simulation::time::TimeMode;

// A single 10 s root for voxel replay. Longer trajectories are exercised separately.
constexpr std::uint64_t deepTimeSteps = 14'415'511'680'000'000;
constexpr std::size_t restoredWorkerCount = 2;

enum class Route { unvisited, meridianFirst, poleFirst };

void advance(Status& status, WorkQueue& workers, const std::optional<ExactSeconds>& duration = std::nullopt,
             bool entering = false) {
    planetRun::PlanetModel model;
    const auto next = checked(planetRun::computeBoundary(model, workers, status, {}, duration, entering));
    if (status.snapshot && !entering) {
        const auto& interval = next->lastInterval;
        require(interval.has_value(), "a physical interval needs committed interval metadata");
        const auto elapsed = interval->after.time.elapsedSeconds - interval->before.time.elapsedSeconds;
        compare(elapsed.convert_to<double>(), duration ? duration->convert_to<double>() : 10.0, "step interval [s]");
    }
    status.snapshot = next;
    status.phase = planetRun::Phase::paused;
    status.targetStep = status.snapshot->sample->time.step;
    status.configuration.targetStep = status.targetStep;
}

void observe(const std::filesystem::path& directory, std::string_view boundary, const Status& status, bool record) {
    const auto initialCount = planetRun::initialPointCounts.at(status.configuration.surfaceRefinements);
    const auto currentCount = status.snapshot->sample->matter->fields->extents.size();
    const auto step = status.snapshot->sample->time.step;
    require(status.snapshot->initialPointCount == initialCount && currentCount >= initialCount &&
                (step != 0 || currentCount == initialCount),
            std::format("step {} has {} active volumes from {} initial volumes", step, currentCount, initialCount));
    FieldEvidence evidence{directory / boundary, record};
    planetRestart::observePlanet(evidence, *status.snapshot);
    planetRestart::observePlanetOwnership(evidence, *status.snapshot, !record);
    evidence.finish();
}

void visit(const std::filesystem::path& directory, const Status& status, Route route, voxelStream::RegionStream& stream,
           bool dayEntry = false) {
    if (route == Route::unvisited) {
        return;
    }
    std::filesystem::create_directories(directory);
    const bool meridianFirst = route == Route::meridianFirst;
    const auto first = meridianFirst ? Site::referenceMeridian : Site::northPole;
    const auto second = meridianFirst ? Site::northPole : Site::referenceMeridian;
    // The Day Time control starts with the k=1 inventory. Compare with the very same voxel evidence.
    const auto visitMode = meridianFirst && !dayEntry ? Visit::record : Visit::compare;
    const auto returnVisit = !meridianFirst && dayEntry ? Visit::compareAfterZoom : Visit::compare;
    visitPlanet(directory, status.snapshot, stream, first, 1, visitMode);
    visitPlanet(directory, status.snapshot, stream, second, 2, visitMode);
    visitPlanet(directory, status.snapshot, stream, first, 3, returnVisit);
}

Status restore(const Status& status) {
    const auto archive = checked(planetRestoration::encode(status));
    auto restored = checked(planetRestoration::decode(archive, status.runIdentity, restoredWorkerCount));
    const auto& original = *status.snapshot->sample;
    const auto& recovered = *restored.snapshot->sample;
    const planetRun::Revision origin{status.runIdentity, original.matter->fields->revision, original.time};
    require(restored.phase == planetRun::Phase::paused && restored.runIdentity != status.runIdentity &&
                restored.snapshot->runIdentity == restored.runIdentity &&
                restored.configuration == status.configuration && restored.targetStep == status.targetStep &&
                restored.origin == origin && recovered.time == original.time && recovered.matter != original.matter,
            "restoration must rebuild a fresh paused snapshot at the same clock, revision and configuration");
    return restored;
}

void enterDayTime(const std::filesystem::path& directory, Status& status, WorkQueue& workers, bool record) {
    // Independent initial condition at k=N, with the moving matter computed at k=1.
    status = planetRestart::finalBoundaryControl(status);
    planetChecks::checkTime(status.snapshot->sample->time, deepTimeSteps, deepTimeSteps);
    const auto inventory = status.snapshot->sample->matter;
    require(inventory->fields->revision == deepTimeSteps + 1, "wrong final Deep Time control revision");
    advance(status, workers, {}, true);
    planetChecks::checkTime(status.snapshot->sample->time, deepTimeSteps, deepTimeSteps, TimeMode::DayTime);
    require(status.snapshot->sample->matter == inventory, "Day Time entry changed the final Deep Time inventory");
    observe(directory, "day-entry", status, record);
}

void finishDayInterval(const std::filesystem::path& directory, Status& status, WorkQueue& workers, Route route,
                       voxelStream::RegionStream& stream) {
    advance(status, workers, ExactSeconds{1, 128});
    planetChecks::checkTime(status.snapshot->sample->time, deepTimeSteps, deepTimeSteps, TimeMode::DayTime, 1);
    observe(directory, "following-day-interval", status, route == Route::unvisited);
    if (route != Route::unvisited) {
        visit(directory / "day-visits", status, route, stream);
        observe(directory, "following-day-interval", status, false);
    }
}

void checkDeepRestore(const std::filesystem::path& directory, const Status& status) {
    const auto sites = directory / "deep-visits";
    {
        voxelStream::RegionStream writer;
        visitPlanet(sites, status.snapshot, writer, Site::northPole, 1, Visit::compare);
    }
    auto restored = restore(status);
    observe(directory, "deep-visit-boundary", restored, false);
    voxelStream::RegionStream reader;
    visitPlanet(sites, restored.snapshot, reader, Site::referenceMeridian, 2, Visit::compare);
    visitPlanet(sites, restored.snapshot, reader, Site::northPole, 3, Visit::compare);
    observe(directory, "after-deep-visits", restored, false);
    WorkQueue resumedWorkers{restoredWorkerCount};
    enterDayTime(directory, restored, resumedWorkers, false);
    finishDayInterval(directory, restored, resumedWorkers, Route::poleFirst, reader);
}

void run(const std::filesystem::path& directory, Configuration configuration, Route route, std::size_t threads) {
    Status status{.runIdentity = 501, .configuration = configuration};
    WorkQueue workers{threads};
    voxelStream::RegionStream stream;
    const bool record = route == Route::unvisited;
    advance(status, workers);
    planetChecks::checkTime(status.snapshot->sample->time, 0, deepTimeSteps);
    visit(directory / "initial-visits", status, route, stream);
    observe(directory, "after-initial-visits", status, record);
    const auto original = status.snapshot;
    advance(status, workers);
    planetChecks::checkTime(status.snapshot->sample->time, 1, deepTimeSteps);
    observe(directory, "deep-visit-boundary", status, record);
    visit(directory / "deep-visits", status, route, stream);
    observe(directory, "after-deep-visits", status, record);
    const auto& momenta = status.snapshot->sample->matter->fields->momentumKilogramMetersPerSecond;
    const auto moving = [](world::Vector3Double momentum) {
        return momentum != world::Vector3Double{};
    };
    require(std::ranges::any_of(momenta, moving), "the first Deep Time interval has no moving matter");
    if (route == Route::meridianFirst) {
        const auto previousSource = voxelStream::sourceFrom(original).value();
        const auto movingSource = voxelStream::sourceFrom(status.snapshot).value();
        const auto referenceSurface = siteSurface(*original, Site::referenceMeridian);
        checkStationarySubdivision(*original, referenceSurface);
        reportSurfaceMotion(*original, *status.snapshot);
        checkLateCollision(previousSource, movingSource, referenceSurface);
    }
    if (route == Route::poleFirst) {
        checkDeepRestore(directory, status);
    }

    enterDayTime(directory, status, workers, record);
    stream.reset();
    visit(directory / "deep-visits", status, route, stream, true);
    observe(directory, "after-day-visits", status, record);
    if (route == Route::poleFirst) {
        auto restored = restore(status);
        checkLateCollision(voxelStream::sourceFrom(status.snapshot).value(),
                           voxelStream::sourceFrom(restored.snapshot).value(),
                           siteSurface(*restored.snapshot, Site::northPole));
        observe(directory, "after-day-visits", restored, false);
        stream.reset();
        visitPlanet(directory / "deep-visits", restored.snapshot, stream, Site::northPole, 4, Visit::compare);
        visitPlanet(directory / "deep-visits", restored.snapshot, stream, Site::referenceMeridian, 5, Visit::compare);
        WorkQueue resumedWorkers{restoredWorkerCount};
        finishDayInterval(directory, restored, resumedWorkers, route, stream);
        stream.reset();
    }
    finishDayInterval(directory, status, workers, route, stream);
}

void verifyCase(const std::filesystem::path& evidenceRoot, Configuration configuration) {
    const auto seed = configuration.seed;
    const auto refinement = configuration.surfaceRefinements;
    const auto amplitude = configuration.mixingAmplitude;
    const auto directory =
        evidenceRoot / std::format("seed-{}-refinement-{}-amplitude-{}", seed, refinement, amplitude);
    std::filesystem::create_directories(directory);
    for (const auto& [route, threads] :
         {std::pair{Route::unvisited, 1U}, std::pair{Route::meridianFirst, 2U}, std::pair{Route::poleFirst, 4U}}) {
        try {
            run(directory, configuration, route, threads);
        } catch (const std::exception& failure) {
            throw std::runtime_error(std::format("seed {}, refinement {}, route {}, {} workers | {}", seed, refinement,
                                                 static_cast<int>(route), threads, failure.what()));
        }
    }
    std::printf("S10 voxel visits | seed %llu | %zu initial volumes | mixing %.3g | unvisited and opposite routes "
                "match at k=0 and k=1 of %llu (10 s) including Deep Time restore | independent moving k=N control, "
                "Day Time restore and 1/128 s continuation\n",
                static_cast<unsigned long long>(seed), planetRun::initialPointCounts.at(refinement), amplitude,
                static_cast<unsigned long long>(deepTimeSteps));
    std::fflush(stdout);
}

template <class Number> Number parseNumber(std::string_view input) {
    Number value{};
    const auto result = std::from_chars(input.data(), input.data() + input.size(), value);
    require(result.ec == std::errc{} && result.ptr == input.data() + input.size(),
            "expected an unsigned decimal integer");
    return value;
}
} // namespace
} // namespace derivean::engine::test::voxelReplay

int main(int argumentCount, char* arguments[]) try {
    using namespace derivean::engine::test;
    using namespace voxelReplay;
    require(argumentCount == 2 || argumentCount == 4,
            "usage: derivean-voxel-visit-tests evidence-directory [seed refinement]");
    checkMaterialSubdivision();
    const std::filesystem::path directory = arguments[1];
    if (argumentCount == 4) {
        const auto refinement = parseNumber<unsigned>(arguments[3]);
        require(refinement <= 2, "use one of the supported refinements: 0, 1, or 2");
        verifyCase(directory, {.seed = parseNumber<std::uint64_t>(arguments[2]),
                               .surfaceRefinements = refinement,
                               .stepCount = deepTimeSteps});
    } else {
        for (const auto seed : {42U, 43U}) {
            for (const auto refinement : {0U, 1U, 2U}) {
                verifyCase(directory, {.seed = seed, .surfaceRefinements = refinement, .stepCount = deepTimeSteps});
            }
        }
        verifyCase(directory, {.seed = 42, .surfaceRefinements = 1, .stepCount = deepTimeSteps, .mixingAmplitude = 0});
    }
    return 0;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S10 voxel visits FAIL | %s\n", failure.what());
    return 1;
}
