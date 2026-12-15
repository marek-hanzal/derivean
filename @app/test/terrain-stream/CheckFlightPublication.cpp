#include "terrain-stream/CheckFlightPublication.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include "terrain-stream/CheckFlightLight.hpp"
#include "terrain-stream/CheckFlightRecovery.hpp"
#include "terrain-stream/CheckFlightReturn.hpp"
#include "terrain-stream/StreamControls.hpp"
#include "terrain-stream/WorkerGate.hpp"
#include "voxel-control/IronMatter.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <numbers>

namespace derivean::application::test {
namespace {
using namespace std::chrono_literals;
using engine::test::require;
namespace control = engine::test::voxelControl;
constexpr SDL_Rect viewport{4, 5, 1440, 900};

LocalTerrainControl::Snapshot sample(std::uint64_t revision = 1, double temperatureKelvin = 1000,
                                     std::uint64_t runIdentity = 516, bool remote = true) {
    auto points = control::slope();
    if (remote) {
        engine::test::terrainChecks::addBox(points, {512, 0, 0}, {520, 8, 8});
    }
    const auto source = engine::test::terrainChecks::makeSource(std::move(points), revision, temperatureKelvin);
    return engine::test::streamSnapshot(source, runIdentity);
}

LocalTerrainControl::Frame settle(LocalTerrainControl& terrain, const LocalTerrainControl::Snapshot& snapshot,
                                  const engine::camera::FlightState& camera) {
    engine::test::waitUntil(
        "flight publication timed out",
        [&] {
            terrain.update(snapshot, viewport, camera);
            const auto frame = terrain.frame();
            require(frame && frame->error.empty(), frame ? frame->error : "missing flight terrain publication");
            require(frame->flight && frame->flight->eyeMeters == camera.eyeMeters, "late terrain moved the camera");
            if (frame->terrain) {
                require(frame->flightSource &&
                            frame->terrain->source == engine::voxelStream::sourceFrom(frame->snapshot).value() &&
                            std::ranges::is_permutation(frame->terrain->regions, frame->flightSource->nativeRegions, {},
                                                        &engine::voxelStream::RegionEntry::coordinate),
                        "native collision came from another snapshot or region window");
            }
            if (frame->flightTerrain) {
                checkFlightLight(*frame);
            }
            return frame->phase == LocalTerrainPhase::ready;
        },
        10s);
    const auto frame = terrain.frame();
    require(frame->flight && !frame->projection && frame->flightTerrain && frame->flightSource &&
                frame->flightSource->view == *frame->flight && frame->flightSource->snapshot == snapshot &&
                frame->flightTerrain->native == frame->appearance &&
                frame->flight->revision == engine::planetRun::describeRevision(*frame->snapshot) &&
                frame->snapshot == snapshot && frame->flightTerrain->revision == frame->flight->revision &&
                frame->flight->right == camera.right && frame->flight->pitchRadians == camera.pitchRadians,
            "published flight terrain mixes revisions or camera modes");
    return frame;
}

void checkLiveFlight() {
    engine::test::WorkerGate gate;
    std::atomic<bool> delay = false;
    LocalTerrainControl terrain([&](const auto&... inputs) {
        auto prepared = render::prepareFlightTerrain(inputs...);
        if (delay.exchange(false)) {
            gate.hold();
        }
        return prepared;
    });
    auto release = gate.releaseOnExit();
    terrain.enter({{0, 0, 1}, {0, 0, 1}, {}}, viewport, true).value();
    const auto snapshot = sample();
    engine::camera::FlightState camera{{0, -1, 1}, {1, 0, 0}, {0, 0, 1}, 0, 1024};
    const auto initial = settle(terrain, snapshot, camera);
    require(initial->terrain && initial->terrain->collision, "flight must start over a ready native region");
    delay = true;
    for (unsigned step = 1; step <= 6; ++step) {
        camera = engine::camera::moveFlight(camera, {0, -1, 0}, {.outward = 1, .elapsedSeconds = .0625}).value();
        engine::test::waitUntil(
            "missing delayed flight appearance",
            [&] {
                terrain.update(snapshot, viewport, camera);
                return gate.started.wait_for(0s) == std::future_status::ready;
            },
            10s);
        const auto frame = terrain.frame();
        require(frame && frame->flight && frame->flight->eyeMeters.coordinateZ == 1 + 64 * step &&
                    frame->phase == LocalTerrainPhase::stale && frame->flightSource == initial->flightSource &&
                    frame->snapshot == snapshot && frame->error.empty(),
                "a held appearance stopped the live camera");
        const auto reading = readLocalTerrainRay(*frame, engine::camera::cameraRay(*frame->flight, .5, .5).value());
        require(reading.collision.status == engine::voxelCollision::CollisionStatus::unavailable &&
                    reading.selection.status == engine::voxelCollision::CollisionStatus::unavailable,
                "a ray outside the ready window reported an available region");
    }
    release.set_value();
    settle(terrain, snapshot, camera);
}
} // namespace

void checkFlightPublication() {
    checkFlightRecovery(sample(), sample(2), sample(3));
    checkFlightReturn();
    checkLiveFlight();
    const auto snapshot = sample();
    LocalTerrainControl terrain;
    terrain.enter({{0, 0, 1}, {0, 0, 1}, {}}, viewport, true).value();
    engine::camera::FlightState camera{{0, -1, 1}, {1, 0, 0}, {0, 0, 1}};
    const auto first = settle(terrain, snapshot, camera);
    camera.eyeMeters.coordinateX += 0.125;
    terrain.update(snapshot, viewport, camera);
    const auto moved = terrain.frame();
    require(first->appearance && first->terrain && first->terrain->collision && moved && moved->flight &&
                moved->flight->eyeMeters == camera.eyeMeters && moved->terrain == first->terrain &&
                moved->appearance == first->appearance &&
                moved->flight->viewport == engine::camera::FlightViewport{4, 5, 1440, 900},
            "motion within native coverage rebuilt products or retained the previous camera");
    camera.eyeMeters.coordinateX += 10;
    constexpr SDL_Rect smaller{2, 3, 640, 480};
    terrain.update(snapshot, smaller, camera);
    const auto waiting = terrain.frame();
    require(waiting && waiting->flight && waiting->flight->eyeMeters == camera.eyeMeters &&
                waiting->flight->viewport == engine::camera::FlightViewport{2, 3, 640, 480} &&
                waiting->snapshot == snapshot,
            "a 10 m jump and resize retained the wrong eye or viewport");
    const auto arrived = settle(terrain, snapshot, camera);
    require(!arrived->terrain && !arrived->appearance && arrived->flightTerrain,
            "new native viewport retained the old region products");
    camera.right = {0, -1, 0};
    terrain.update(snapshot, viewport, camera);
    const auto turning = terrain.frame();
    require(turning && turning->flight && turning->flight->right == camera.right,
            "a turn waited for previously culled terrain");
    const auto turned = settle(terrain, snapshot, camera);
    require(!turned->terrain && turned->flightTerrain->regions.size() == 1,
            "a turn without a native window lost the newly visible remote box");
    camera.right = {1, 0, 0};
    camera.eyeMeters = {516, 4, 16};
    camera.pitchRadians = -std::numbers::pi / 2;
    const auto above = settle(terrain, snapshot, camera);
    require(!above->flightTerrain->regions.empty() && !above->flightTerrain->pages.empty() && above->flightSurface &&
                above->flightSurface->faceCount > 0,
            "eight metres above the committed box neither exterior nor compact faces may disappear");
    camera.eyeMeters = {256, 0, 1024};
    const auto distant = settle(terrain, snapshot, camera);
    require(!distant->terrain && distant->flightTerrain->regions.size() == 2,
            "distant-only appearance lost exterior coverage");
    const auto repeated = settle(terrain, snapshot, camera);
    require(repeated == distant, "paused image was republished");
    terrain.setDaylight(false);
    const auto unlit = settle(terrain, snapshot, camera);
    require(!unlit->daylight && unlit->flightTerrain == distant->flightTerrain,
            "reflection toggle rebuilt the committed geometry");
    terrain.setDaylight(true);
    require(settle(terrain, snapshot, camera)->daylight, "flight daylight did not return");
    const auto next = sample(2);
    terrain.update(next, {0, 0, 2880, 900}, camera);
    const auto resizing = terrain.frame();
    require(resizing && resizing->phase == LocalTerrainPhase::stale && resizing->requestedRevision == 2 &&
                resizing->snapshot == snapshot && resizing->flight &&
                resizing->flight->viewport == engine::camera::FlightViewport{0, 0, 2880, 900} &&
                resizing->flight->tangentHalfVertical == distant->flight->tangentHalfVertical &&
                resizing->flightTerrain == distant->flightTerrain && resizing->flightSurface == distant->flightSurface,
            "a resize cropped the live camera or mixed the waiting revision into the held terrain");
    checkFlightLight(*resizing);
    const auto unchanged = settle(terrain, next, camera);
    require(unchanged->flightTerrain->regions == distant->flightTerrain->regions,
            "confirmed unchanged material lost shared exterior products");
    const auto hot = settle(terrain, sample(3, 2400), camera);
    require(hot->flightTerrain->regions.size() == 2 &&
                hot->flightTerrain->regions.front() != distant->flightTerrain->regions.front() &&
                hot->flightTerrain->regions.front()->triangles.front().material.emissionAndGloss !=
                    distant->flightTerrain->regions.front()->triangles.front().material.emissionAndGloss,
            "temperature change at a stationary eye retained old emission");
    const auto fourth = sample(4);
    const auto origin = settle(terrain, fourth, {{0, -1, 1}, {1, 0, 0}, {0, 0, 1}});
    camera.eyeMeters = {510, 4, 4};
    camera.pitchRadians = 0;
    const auto near = settle(terrain, fourth, camera);
    require(!near->flightTerrain->pages.empty() && origin->terrain && near->terrain &&
                origin->terrain != near->terrain &&
                std::ranges::any_of(near->flightTerrain->pages,
                                    [](const auto& page) {
                                        return page.appearance && render::faceCount(*page.appearance) > 0 &&
                                               !page.excluded.empty();
                                    }),
            "visible 8 metre box has no compact walls with the native window excluded");
    const auto heated = settle(terrain, sample(5, 2400), camera);
    require(!heated->flightTerrain->pages.empty(), "thermal change lost native display detail");
    for (const auto& page : heated->flightTerrain->pages) {
        for (const auto& tile : page.tiles) {
            require(tile->source.revision == heated->flight->revision &&
                        tile->source.matter == heated->snapshot->sample->matter,
                    "surface page retained an old snapshot");
        }
    }
    const auto gone = settle(terrain, sample(6, 1000, 516, false), camera);
    require(gone->flightTerrain->pages.empty() && !gone->appearance && !gone->terrain &&
                gone->flightTerrain->regions.empty(),
            "a disappeared volume retained native walls or exterior at a stationary eye");
    camera.eyeMeters = {256, 0, 1024};
    camera.pitchRadians = -std::numbers::pi / 2;
    const auto replacement = sample(1, 1000, 517);
    terrain.update(replacement, viewport, camera);
    require(terrain.frame() && terrain.frame()->snapshot == replacement && !terrain.frame()->flightTerrain,
            "new run drew previous appearance");
    const auto restored = settle(terrain, replacement, camera);
    require(restored->flightTerrain->regions.front() != distant->flightTerrain->regions.front(),
            "old run survived restoration at the same revision");
    terrain.update(snapshot, viewport, camera);
    require(terrain.frame() == restored, "obsolete run request displaced the restored image");
    terrain.reset();
    require(!terrain.frame(), "reset retained an earlier flight frame");
}
} // namespace derivean::application::test
