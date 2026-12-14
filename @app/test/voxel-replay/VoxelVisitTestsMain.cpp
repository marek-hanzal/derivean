#include "AdaptiveProjection.hpp"
#include "MaterialSubdivision.hpp"
#include "VisitPlanet.hpp"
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

enum class Route { unvisited, meridianFirst, poleFirst };

void advance(Status& status, WorkQueue& workers, const std::optional<ExactSeconds>& duration = std::nullopt,
             bool entering = false) {
    planetRun::PlanetModel model;
    status.snapshot = checked(planetRun::computeBoundary(model, workers, status, {}, duration, entering));
    status.phase = planetRun::Phase::paused;
    status.targetStep = status.snapshot->sample->time.step;
    status.configuration.targetStep = status.targetStep;
}

void observe(const std::filesystem::path& directory, std::string_view boundary, const Status& status, bool record) {
    const auto initialCount = planetRun::initialPointCounts.at(status.configuration.surfaceRefinements);
    const auto currentCount = status.snapshot->sample->matter->fields->extents.size();
    require(status.snapshot->initialPointCount == initialCount, "the initial grid count changed");
    const auto mustRefine = status.snapshot->sample->time.step > 0 && status.configuration.mixingAmplitude > 0;
    require(mustRefine ? currentCount > initialCount : currentCount == initialCount,
            std::format("step {} has {} active volumes from {} initial volumes at mixing amplitude {}",
                        status.snapshot->sample->time.step, currentCount, initialCount,
                        status.configuration.mixingAmplitude));
    FieldEvidence evidence{directory / boundary, record};
    planetRestart::observePlanet(evidence, *status.snapshot);
    evidence.finish();
}

void visit(const std::filesystem::path& directory, const Status& status, Route route, voxelStream::RegionStream& stream,
           Visit returnVisit = Visit::compare) {
    if (route == Route::unvisited) {
        return;
    }
    std::filesystem::create_directories(directory);
    const bool record = route == Route::meridianFirst;
    const auto first = record ? Site::referenceMeridian : Site::northPole;
    const auto second = record ? Site::northPole : Site::referenceMeridian;
    const auto visitMode = record ? Visit::record : Visit::compare;
    visitPlanet(directory, status.snapshot, stream, first, 1, visitMode);
    visitPlanet(directory, status.snapshot, stream, second, 2, visitMode);
    visitPlanet(directory, status.snapshot, stream, first, 3, returnVisit);
}

void run(const std::filesystem::path& directory, Configuration configuration, Route route, std::size_t threads) {
    Status status{.runIdentity = 501, .configuration = configuration};
    WorkQueue workers{threads};
    voxelStream::RegionStream stream;
    const bool record = route == Route::unvisited;
    advance(status, workers);
    visit(directory / "deep-visits", status, route, stream);
    observe(directory, "after-deep-visits", status, record);
    const auto original = status.snapshot;
    advance(status, workers);
    observe(directory, "following-deep-boundary", status, record);
    if (route == Route::meridianFirst && configuration.mixingAmplitude > 0) {
        checkRefinedMaterial(*original, *status.snapshot);
        const auto previousSource = voxelStream::sourceFrom(original).value();
        const auto refinedSource = voxelStream::sourceFrom(status.snapshot).value();
        const auto referenceSurface = siteSurface(*original, Site::referenceMeridian);
        checkStableSurface(previousSource, refinedSource, referenceSurface);
        checkLateCollision(previousSource, refinedSource, referenceSurface);
    }
    advance(status, workers, {}, true);
    visit(directory / "day-visits", status, route, stream,
          route == Route::poleFirst ? Visit::compareAfterZoom : Visit::compare);
    observe(directory, "after-day-visits", status, record);
    if (route == Route::poleFirst) {
        const auto archive = checked(planetRestoration::encode(status));
        auto restored = checked(planetRestoration::decode(archive, status.runIdentity, 2));
        require(restored.phase == planetRun::Phase::paused && restored.runIdentity != status.runIdentity &&
                    restored.configuration == status.configuration &&
                    restored.snapshot->sample->time == status.snapshot->sample->time &&
                    restored.snapshot->sample->matter != status.snapshot->sample->matter,
                "restoration must rebuild a fresh paused snapshot at the same clock and configuration");
        checkLateCollision(voxelStream::sourceFrom(status.snapshot).value(),
                           voxelStream::sourceFrom(restored.snapshot).value(),
                           siteSurface(*restored.snapshot, Site::northPole));
        observe(directory, "after-day-visits", restored, false);
        stream.reset();
        visitPlanet(directory / "day-visits", restored.snapshot, stream, Site::northPole, 4, Visit::compare);
        visitPlanet(directory / "day-visits", restored.snapshot, stream, Site::referenceMeridian, 5, Visit::compare);
        WorkQueue resumedWorkers{2};
        advance(restored, resumedWorkers, ExactSeconds{1, 128});
        observe(directory, "following-day-interval", restored, false);
    }
    advance(status, workers, ExactSeconds{1, 128});
    observe(directory, "following-day-interval", status, record);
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
    std::printf("S09f/g voxel visits | seed %llu | refinement %u | mixing %.3g | unvisited, meridian first and pole "
                "first match through Deep Time and restored Day Time\n",
                static_cast<unsigned long long>(seed), refinement, amplitude);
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
        verifyCase(
            directory,
            {.seed = parseNumber<std::uint64_t>(arguments[2]), .surfaceRefinements = refinement, .stepCount = 1});
    } else {
        for (const auto seed : {42U, 43U}) {
            for (const auto refinement : {0U, 1U, 2U}) {
                verifyCase(directory, {.seed = seed, .surfaceRefinements = refinement, .stepCount = 1});
            }
        }
        verifyCase(directory, {.seed = 42, .surfaceRefinements = 1, .stepCount = 1, .mixingAmplitude = 0});
    }
    return 0;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09f/g voxel visits FAIL | %s\n", failure.what());
    return 1;
}
