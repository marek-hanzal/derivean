#include "camera/fn/FlightMotion.hpp"
#include "flight-clearance/fn/FlightClearance.hpp"
#include "flight-clearance/fn/MatterClearance.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "terrain-stream/StreamControls.hpp"
#include "voxel-view/fn/FlightSafety.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <chrono>
#include <cstdio>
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

void checkArrival(TerrainStream& stream, const TerrainStream::Snapshot& snapshot, const camera::FlightView& view) {
    using Clock = std::chrono::steady_clock;
    const auto ray = checked(camera::cameraRay(view, 0.5, 0.5));
    const auto start = Clock::now();
    const auto target = checked(voxelView::findFlightTarget(*snapshot, ray, camera::flightState(view)));
    const auto found = Clock::now();
    const auto destination = checked(camera::projectFlight(target.flight, target.revision, view.viewport));
    const auto frame = receive(stream, snapshot, destination);
    const auto ready = Clock::now();
    const auto status = voxelView::checkFlightTarget(*snapshot, *frame, target);
    const auto verified = Clock::now();
    require(status == voxelCollision::CollisionStatus::clear, "seed 42 orbital arrival was not clear");
    const auto& eye = target.flight.eyeMeters;
    const camera::FlightMotion climb{.speedDoublings = 20, .outward = 1, .elapsedSeconds = 8};
    const auto moved = checked(voxelView::moveFlight(target.flight, *snapshot, climb, frame.get()));
    const auto climbed = Clock::now();
    require(moved.status == voxelCollision::CollisionStatus::clear, "the native window trapped a long radial climb");
    const auto center = snapshot->reference.centerOfMassMeters;
    const auto radius = world::computeVectorLength(world::subtractVectors(moved.flight.eyeMeters, center));
    const camera::FlightMotion arc{
        .right = 1, .elapsedSeconds = radius * std::numbers::pi / (4 * moved.flight.speedMetersPerSecond)};
    const auto around = checked(voxelView::moveFlight(moved.flight, *snapshot, arc, nullptr));
    const auto completed = Clock::now();
    require(around.status == voxelCollision::CollisionStatus::clear &&
                around.flight == checked(camera::moveFlight(moved.flight, center, arc)),
            "the orbital arc waited for an unavailable native window or changed the endpoint");
    const auto milliseconds = [](auto duration) {
        return std::chrono::duration<double, std::milli>(duration).count();
    };
    std::printf("S10f | seed 42 | eye (%.9f, %.9f, %.9f) m | find %.3f ms | stream %.3f ms | check %.3f ms | "
                "8388608 m climb %.3f ms | 45 degree arc %.3f ms | native geometry %zu bytes\n",
                eye.coordinateX, eye.coordinateY, eye.coordinateZ, milliseconds(found - start),
                milliseconds(ready - found), milliseconds(verified - ready), milliseconds(climbed - verified),
                milliseconds(completed - climbed), frame->nativeFrame->metrics.geometryBytes);
}

void observe(TerrainStream& stream, const TerrainStream::Snapshot& snapshot, const camera::FlightState& camera,
             bool close, bool arrival = false) {
    // Limit projected detail for the routine CPU suite. Full drawable sizes belong to the separate route measurement.
    const auto view = checked(camera::projectFlight(camera, planetRun::describeRevision(*snapshot), {0, 0, 96, 60}));
    const auto frame = receive(stream, snapshot, view);
    require(!frame->visibleRegions.empty() && close == (frame->nativeFrame && frame->nativeFrame->collision) &&
                frame->surface && close == (frame->surface->faceCount > 0),
            "planetary flight did not transition between native and distant coverage");
    if (!close) {
        const auto eye = view.eyeMeters;
        const auto start = std::chrono::steady_clock::now();
        const auto status =
            flightClearance::matterClearance(*snapshot->sample->matter, eye, eye, flightClearance::eyeRadiusMeters,
                                             flightClearance::windowReserveMeters);
        const auto elapsed = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - start);
        require(frame->nativeRegions.empty() && status == voxelCollision::CollisionStatus::clear,
                "a distant stationary eye requested native coverage or lost clearance");
        std::printf(
            "S10f | seed 42 revision %llu | distant eye (%.3f, %.3f, %.3f) m | S01 probe %.3f us | 0 native regions\n",
            static_cast<unsigned long long>(view.revision.revision), eye.coordinateX, eye.coordinateY, eye.coordinateZ,
            elapsed.count());
    }
    if (arrival) {
        checkArrival(stream, snapshot, view);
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
        observe(stream, initial, {eye, right, triangle.outward, -std::numbers::pi / 2}, altitude == 1.5,
                altitude == 16000000.);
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
