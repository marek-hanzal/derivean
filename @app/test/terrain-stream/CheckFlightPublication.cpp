#include "terrain-stream/CheckFlightPublication.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include "terrain-stream/CheckFlightLight.hpp"
#include "terrain-stream/CheckFlightRecovery.hpp"
#include "terrain-stream/CheckFlightReturn.hpp"
#include "voxel-control/IronMatter.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include <chrono>
#include <cstdio>
#include <format>
#include <numbers>
#include <thread>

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
    using Sample = engine::seededPlanet::Store::Sample;
    auto committed = std::make_shared<const Sample>(Sample{source.matter, source.revision.time, {}});
    return std::make_shared<const engine::planetRun::Snapshot>(
        runIdentity, std::move(committed),
        engine::planetRun::MaterialColumn::States(source.material->begin(), source.material->end()),
        simulation::gravity::GravityMechanics{}, std::vector<std::size_t>(source.material->size()),
        world::SurfaceReference{});
}

LocalTerrainControl::Frame settle(LocalTerrainControl& terrain, const LocalTerrainControl::Snapshot& snapshot,
                                  const engine::camera::FlightState& camera) {
    const auto started = std::chrono::steady_clock::now();
    auto lastProgress = started;
    std::shared_ptr<const engine::terrainStream::SurfaceSet> previous;
    std::size_t batches = 0;
    for (;;) {
        terrain.update(snapshot, viewport, camera);
        const auto frame = terrain.frame();
        require(frame && frame->error.empty(), frame ? frame->error : "missing flight terrain publication");
        const auto now = std::chrono::steady_clock::now();
        if (previous != frame->flightSurface) {
            previous = frame->flightSurface;
            lastProgress = now;
            ++batches;
        }
        if (frame->flightTerrain) {
            checkFlightLight(*frame);
        }
        if (frame->phase == LocalTerrainPhase::ready) {
            if (now - started >= 10s) {
                std::printf("[flight-stream] %.2f seconds for %zu batches at (%.3f, %.3f, %.3f) m\n",
                            std::chrono::duration<double>(now - started).count(), batches, camera.eyeMeters.coordinateX,
                            camera.eyeMeters.coordinateY, camera.eyeMeters.coordinateZ);
            }
            require(frame->flight && !frame->projection && frame->flightTerrain &&
                        frame->flightTerrain->native == frame->appearance &&
                        frame->flight->revision == engine::planetRun::describeRevision(*frame->snapshot) &&
                        frame->snapshot == snapshot && frame->flightTerrain->revision == frame->flight->revision &&
                        frame->flight->eyeMeters == camera.eyeMeters && frame->flight->right == camera.right &&
                        frame->flight->pitchRadians == camera.pitchRadians,
                    "published flight terrain mixes revisions or camera modes");
            return frame;
        }
        if (now - lastProgress >= 10s || now - started >= 30s) {
            throw std::runtime_error(std::format(
                "flight timeout for revision {} at ({}, {}, {}) m, phase {}, displayed revision {} at ({}, {}, {}) m, "
                "native {}, exterior {}, tiles {}/{} after {} batches, last progress {:.3f} seconds ago",
                frame->requestedRevision, camera.eyeMeters.coordinateX, camera.eyeMeters.coordinateY,
                camera.eyeMeters.coordinateZ, static_cast<int>(frame->phase),
                engine::planetRun::describeRevision(*frame->snapshot).revision, frame->focusMeters.coordinateX,
                frame->focusMeters.coordinateY, frame->focusMeters.coordinateZ, frame->terrain != nullptr,
                frame->flightTerrain != nullptr, previous ? previous->tiles.size() : 0,
                previous ? previous->requestedCount : 0, batches,
                std::chrono::duration<double>(now - lastProgress).count()));
        }
        std::this_thread::sleep_for(1ms);
    }
}
} // namespace

void checkFlightPublication() {
    checkFlightRecovery(sample(), sample(2), sample(3));
    checkFlightReturn();
    const auto snapshot = sample();
    LocalTerrainControl terrain;
    const auto entered = terrain.enter({{0, 0, 1}, {0, 0, 1}, {}}, viewport, true);
    require(entered.has_value(), entered ? "" : entered.error());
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
    auto retained = *moved->flight;
    retained.viewport = {2, 3, 640, 480};
    const auto waiting = terrain.frame();
    require(waiting && waiting->phase == LocalTerrainPhase::stale && waiting->flight == retained &&
                waiting->terrain == moved->terrain && waiting->appearance == moved->appearance &&
                waiting->snapshot == moved->snapshot,
            "flight fallback after a 10 m jump and resize must use the covered eye and viewport (2,3,640,480)");
    const auto arrived = settle(terrain, snapshot, camera);
    require(!arrived->terrain && !arrived->appearance && arrived->flightTerrain,
            "new native viewport retained the old region products");
    camera.right = {0, -1, 0};
    terrain.update(snapshot, viewport, camera);
    const auto turning = terrain.frame();
    require(turning && turning->phase == LocalTerrainPhase::stale && turning->flight == arrived->flight &&
                turning->flightTerrain == arrived->flightTerrain,
            "a turn displayed a previously culled volume before its appearance was ready");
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
    auto restricted = *distant->flight;
    restricted.viewport = {0, 0, 2880, 900};
    restricted.tangentHalfVertical *= 0.5;
    const auto resizing = terrain.frame();
    require(resizing && resizing->phase == LocalTerrainPhase::stale && resizing->requestedRevision == 2 &&
                resizing->snapshot == snapshot && resizing->flight == restricted &&
                resizing->flightTerrain == distant->flightTerrain && resizing->flightSurface == distant->flightSurface,
            "a wider viewport exposed unselected rays or mixed the waiting revision into the held image");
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
    camera.eyeMeters = {510, 4, 4};
    camera.pitchRadians = 0;
    const auto near = settle(terrain, sample(4), camera);
    require(!near->flightTerrain->pages.empty() && near->terrain &&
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
