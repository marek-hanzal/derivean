#include "terrain-stream/MeasureFlightPublication.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "voxel-stream/fn/Source.hpp"
#include <chrono>
#include <cstdio>
#include <thread>
#include <unordered_set>

namespace derivean::application::test {
namespace {
using namespace std::chrono_literals;
using Clock = std::chrono::steady_clock;
using engine::test::require;
using engine::test::planetChecks::checked;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

void measure(LocalTerrainControl& terrain, const LocalTerrainControl::Snapshot& snapshot, SDL_Rect viewport,
             const engine::camera::FlightState& camera, double offsetMeters) {
    const auto revision = engine::planetRun::describeRevision(*snapshot);
    const auto previous = terrain.frame();
    const auto start = Clock::now();
    std::optional<double> first;
    double longest = 0;
    for (;;) {
        const auto begin = Clock::now();
        terrain.update(snapshot, viewport, camera);
        const auto frame = terrain.frame();
        longest = std::max(longest, elapsed(begin));
        require(frame && frame->error.empty(), frame ? frame->error : "missing flight frame");
        if (frame->flightTerrain) {
            require(frame->flight && frame->flightTerrain->revision == frame->flight->revision &&
                        frame->flight->revision == engine::planetRun::describeRevision(*frame->snapshot),
                    "mixed terrain during motion");
            if (!first && frame->snapshot == snapshot && frame->flight->eyeMeters == camera.eyeMeters) {
                first = elapsed(start);
            }
        }
        if (frame->phase == LocalTerrainPhase::ready) {
            break;
        }
        require(Clock::now() < start + 30s, "timed out waiting for the flight window");
        std::this_thread::sleep_for(1ms);
    }
    const auto settled = elapsed(start);
    const auto frame = terrain.frame();
    require(first && frame->flight->revision == revision && frame->flightSurface, "flight revision lost");
    const auto& surface = *frame->flightSurface;
    const std::array activeSets{previous ? previous->flightSurface.get() : nullptr, frame->flightSurface.get()};
    const auto combinedBytes = engine::terrainStream::uniqueSurfaceBytes(activeSets);
    std::unordered_set<const render::VoxelTerrain*> cached;
    if (previous) {
        for (const auto& page : previous->flightTerrain->pages) {
            cached.insert(page.appearance.get());
        }
    }
    std::size_t reused = 0, changedBytes = 0, pageBytes = 0;
    for (const auto& page : frame->flightTerrain->pages) {
        const auto& appearance = *page.appearance;
        const auto bytes = render::faceStorage(appearance).size() + appearance.materialTexels.size() * sizeof(float);
        pageBytes += bytes;
        if (cached.contains(page.appearance.get())) {
            ++reused;
        } else {
            changedBytes += bytes;
        }
    }
    std::printf("flight %dx%d revision %llu offset %.3f m | first %.3f settled %.3f longest update %.3f ms | "
                "tiles %zu/%zu reused %zu limited %d faces %zu bytes %zu paired %zu | pages %zu reused %zu bytes %zu "
                "changed %zu\n",
                viewport.w, viewport.h, static_cast<unsigned long long>(revision.revision), offsetMeters, *first,
                settled, longest, surface.tiles.size(), surface.requestedCount, surface.reusedCount,
                surface.budgetExceeded, surface.faceCount, surface.storageBytes, combinedBytes,
                frame->flightTerrain->pages.size(), reused, pageBytes, changedBytes);
    std::fflush(stdout);
    terrain.update(snapshot, viewport, camera);
    require(terrain.frame() == frame, "idle flight republished a completed view");
}
} // namespace

void measureFlightPublication(int widthPixels, int heightPixels) {
    engine::WorkQueue workers(2);
    const auto initial =
        checked(engine::planetRun::PlanetModel::initialize({42, 1, 14'415'511'680'000'000, 0}, 517, {}, workers));
    const auto coverage = checked(engine::terrainDetail::buildCoverage(*engine::voxelStream::sourceFrom(initial)));
    const auto& triangle = coverage.regions.front()->triangles.front();
    const auto& vertices = triangle.cornersMeters;
    const auto center =
        world::scaleVector(world::addVectors(world::addVectors(vertices[0], vertices[1]), vertices[2]), 1. / 3.);
    const auto right = world::normalizeVector(world::subtractVectors(vertices[1], vertices[0]));
    const auto eye = world::addVectors(center, world::scaleVector(triangle.outward, 1.5));
    const SDL_Rect viewport{0, 0, widthPixels, heightPixels};
    LocalTerrainControl terrain;
    const auto entered = terrain.enter({center, triangle.outward, {}}, viewport, true);
    require(entered.has_value(), entered ? "" : entered.error());
    engine::camera::FlightState camera{eye, right, triangle.outward};
    for (const auto offset : {0., 0.125, 4., 8., 4., 0., 0.125, 4., 8., 4., 0.}) {
        camera.eyeMeters = world::addVectors(eye, world::scaleVector(right, offset));
        measure(terrain, initial, viewport, camera, offset);
    }
    const auto next = simulation::time::prepareDeepTimeSample(initial->sample->time);
    require(next.has_value(), "cannot prepare the next Deep Time boundary");
    const auto advanced = checked(engine::planetRun::PlanetModel::advance(*initial, *next, workers));
    measure(terrain, advanced, viewport, camera, 0.);
}
} // namespace derivean::application::test
