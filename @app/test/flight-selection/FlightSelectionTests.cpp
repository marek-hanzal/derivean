#include "camera/fn/FlightProjection.hpp"
#include "gravity/fn/Gravity.hpp"
#include "mcp/fn/DescribeLocalTerrain.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include <chrono>
#include <cstdio>
#include <thread>

namespace derivean::application::test {
namespace {
using namespace std::chrono_literals;
using engine::test::compare;
using engine::test::require;
using engine::test::terrainChecks::addBox;
using engine::test::terrainChecks::checked;
using engine::test::terrainChecks::ControlPoints;
using nlohmann::json;

LocalTerrainControl::Snapshot snapshotFor(ControlPoints points, std::uint64_t revision) {
    auto source = engine::test::terrainChecks::makeSource(std::move(points), revision);
    const auto& matter = source.matter;
    using Sample = engine::seededPlanet::Store::Sample;
    auto mechanics = checked(
        simulation::gravity::assembleGravityField(matter->fields).and_then(simulation::gravity::gravityMechanics));
    auto states = engine::planetRun::MaterialColumn::States(source.material->begin(), source.material->end());
    auto sample = std::make_shared<const Sample>(Sample{matter, source.revision.time, {}});
    return std::make_shared<const engine::planetRun::Snapshot>(516, sample, std::move(states), std::move(mechanics),
                                                               std::vector<std::size_t>(source.material->size()),
                                                               checked(world::measureSurfaceReference(matter)));
}

LocalTerrainControl::Frame submit(LocalTerrainControl& terrain, const LocalTerrainControl::Snapshot& snapshot,
                                  SDL_Rect viewport, double eyeY) {
    const engine::camera::FlightState pose{{0.0625, eyeY, 6371001.0625}, {1, 0, 0}, {0, 0, 1}, 0, 1024};
    const auto deadline = std::chrono::steady_clock::now() + 30s;
    do {
        terrain.update(snapshot, viewport, pose);
        const auto frame = terrain.frame();
        require(frame && frame->error.empty(), frame ? frame->error : "missing flight frame");
        if (frame->phase == LocalTerrainPhase::ready) {
            require(frame->flight && frame->snapshot == snapshot && frame->flightTerrain && frame->terrain &&
                        frame->terrain->collision && frame->appearance,
                    "missing native flight coverage");
            return frame;
        }
        std::this_thread::sleep_for(1ms);
    } while (std::chrono::steady_clock::now() < deadline);
    throw std::runtime_error("native selection publication timed out");
}

json readScreen(const LocalTerrainFrame& frame, double horizontal, double vertical) {
    json data;
    describeLocalTerrainRay(data, &frame, {{"screen", {horizontal, vertical}}});
    return data;
}

void checkDistantSelection() {
    ControlPoints points;
    addBox(points, {-1, 450, 6370999}, {1, 451, 6371002});
    addBox(points, {-1, 512, 6370999}, {1, 513, 6371002});
    const auto snapshot = snapshotFor(std::move(points), 1);
    LocalTerrainControl terrain;
    constexpr SDL_Rect screen{0, 0, 3456, 2168};
    terrain.enter({{0, 450, 6371001}, {0, 0, 1}, {}}, screen, true).value();
    for (double eyeY : {150., 0.}) {
        const auto frame = submit(terrain, snapshot, screen, eyeY);
        for (double offsetPixels : {0., -1.5, 2.5}) {
            const double horizontal = 0.5 + offsetPixels / screen.w;
            const auto ray = checked(engine::camera::cameraRay(*frame->flight, horizontal, 0.5));
            const double distance = (450. - ray.originMeters.coordinateY) / ray.direction.coordinateY;
            const auto data = readScreen(*frame, horizontal, 0.5);
            auto extended = ray;
            extended.maximumDistanceMeters = 500;
            const auto comparison = engine::voxelView::pick(extended, frame->terrain->collision.get()).matter;
            require(comparison.contact.has_value(), "500 m control missed the first wall");
            compare(comparison.contact->distanceMeters, distance, "500 m ray (m)", 1e-10);
            compare(data.at("matter").at("distanceMeters"), distance, "S01 distance (m)", 1e-10);
            require(data.at("selection").at("status") == "hit" && terrain.pick(frame, ray).has_value(),
                    std::format("Missed visible wall at {} m for {} pixel offset", distance, offsetPixels));
            compare(data.at("collision").at("distanceMeters"), distance, "native distance from near plane (m)", 1e-10);
            require(data.at("selection").at("voxelCoordinates")[1] == "3600", "selected the wrong native wall");
        }
        const auto empty = readScreen(*frame, 0.99, 0.5);
        require(empty.at("collision").at("status") == "unavailable" &&
                    empty.at("selection").at("status") == "unavailable",
                "a ray leaving coverage reported a clear path");
    }
}
} // namespace
} // namespace derivean::application::test

int main() {
    try {
        derivean::application::test::checkDistantSelection();
        std::puts("Flight selection passed");
        return 0;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "Flight selection failed: %s\n", failure.what());
        return 1;
    }
}
