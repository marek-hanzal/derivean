#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "terrain-stream/StreamControls.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <numbers>

namespace derivean::engine::test {
namespace {
using planetChecks::checked;
using terrainStream::TerrainStream;
constexpr planetRun::Configuration configuration{42, 1, 14'415'511'680'000'000, 0};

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
    const auto frame = receive(stream, snapshot, view);
    require(!frame->visibleRegions.empty() && close == (frame->nativeFrame && frame->nativeFrame->collision) &&
                frame->surface && close == (frame->surface->faceCount > 0),
            "planetary flight did not transition between native and distant coverage");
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
    planetChecks::checkTime(advanced->sample->time, 1, configuration.stepCount, simulation::time::TimeMode::DeepTime);
    require(physicalState(advanced) == control, "viewing the planet changed its next physical boundary");
    const auto stable = stream.read().frame->view.eyeMeters;
    observe(stream, advanced, {stable, right, triangle.outward, -std::numbers::pi / 2}, false);
    require(physicalState(advanced) == control, "viewing the new committed state modified the continuation");
}
} // namespace derivean::engine::test
