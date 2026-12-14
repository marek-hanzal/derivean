#include "terrain-stream/CheckFlightContinuation.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "terrain-stream/service/TerrainStream.hpp"
#include "voxel-stream/fn/Source.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <numbers>

namespace derivean::engine::test {
namespace {
using namespace std::chrono_literals;
using planetChecks::checked;
using terrainStream::TerrainStream;
constexpr planetRun::Configuration configuration{42, 1, 8, 0};

std::vector<std::byte> physicalState(const TerrainStream::Snapshot& snapshot) {
    planetRun::Status status;
    status.snapshot = snapshot;
    status.configuration = configuration;
    status.runIdentity = snapshot->runIdentity;
    return checked(planetRestoration::encode(status));
}

void observe(TerrainStream& stream, const TerrainStream::Snapshot& snapshot, const camera::FlightState& camera,
             bool close) {
    // Limit projected detail for the routine CPU suite. Full drawable sizes belong to the separate route measurement.
    const auto view = checked(camera::projectFlight(camera, planetRun::describeRevision(*snapshot), {0, 0, 96, 60}));
    planetChecks::accept(stream.request(snapshot, view));
    const auto deadline = std::chrono::steady_clock::now() + 10s;
    for (;;) {
        const auto status = stream.read();
        require(status.error.empty(), status.error);
        if (!status.pending) {
            const auto& frame = status.frame;
            require(frame && frame->snapshot == snapshot && frame->view == view && !frame->visibleRegions.empty() &&
                        frame->coverage->source == *voxelStream::sourceFrom(snapshot),
                    "planetary flight lost the committed exterior");
            require(close == (frame->nativeFrame && frame->nativeFrame->collision) &&
                        close == (frame->surface->faceCount > 0),
                    "planetary flight did not transition between native and distant coverage");
            return;
        }
        require(std::chrono::steady_clock::now() < deadline, "planetary flight did not settle");
        std::this_thread::sleep_for(1ms);
    }
}
} // namespace

void checkFlightContinuation() {
    WorkQueue workers(2);
    const auto initial = checked(planetRun::PlanetModel::initialize(configuration, 517, {}, workers));
    const auto before = physicalState(initial);
    const auto prepared = simulation::time::prepareDeepTimeSample(initial->sample->time).value();
    const auto control = physicalState(checked(planetRun::PlanetModel::advance(*initial, prepared, workers)));
    const auto coverage = checked(terrainDetail::buildCoverage(*voxelStream::sourceFrom(initial)));
    const auto& triangle = coverage.regions.front()->triangles.front();
    const auto& vertices = triangle.cornersMeters;
    const auto center =
        world::scaleVector(world::addVectors(world::addVectors(vertices[0], vertices[1]), vertices[2]), 1. / 3.);
    const auto right = world::normalizeVector(world::subtractVectors(vertices[1], vertices[0]));
    TerrainStream stream;
    for (const double altitude : {16000000., 8192., 1.5, 8192.}) {
        const auto eye = world::addVectors(center, world::scaleVector(triangle.outward, altitude));
        observe(stream, initial, {eye, right, triangle.outward, -std::numbers::pi / 2}, altitude == 1.5);
    }
    require(physicalState(initial) == before, "viewing the planet changed its archived physical state");
    const auto advanced = checked(planetRun::PlanetModel::advance(*initial, prepared, workers));
    require(physicalState(advanced) == control, "viewing the planet changed its next physical boundary");
    const auto stable = stream.read().frame->view.eyeMeters;
    observe(stream, advanced, {stable, right, triangle.outward, -std::numbers::pi / 2}, false);
    require(physicalState(advanced) == control, "viewing the new committed state modified the continuation");
    std::printf("[flight-stream] seed 42 refinement 1 | steps 0/8 and 1/8 | identical archive bytes %zu and %zu\n",
                before.size(), control.size());
}
} // namespace derivean::engine::test
