#include "FlightSelectionControls.hpp"
#include "gravity/fn/Gravity.hpp"
#include "mcp/fn/DescribeLocalTerrain.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <chrono>
#include <thread>

namespace derivean::application::test {
using namespace std::chrono_literals;
using engine::test::require;
using engine::test::terrainChecks::checked;
using engine::test::terrainChecks::ControlPoints;
using nlohmann::json;

LocalTerrainControl::Snapshot snapshotFor(ControlPoints points, std::uint64_t revision,
                                          FlightMeasurements measurements) {
    return snapshotFor(engine::test::terrainChecks::makeSource(std::move(points), revision), measurements);
}

LocalTerrainControl::Snapshot snapshotFor(const engine::voxelStream::Source& source, FlightMeasurements measurements) {
    const auto& matter = source.matter;
    using Sample = engine::seededPlanet::Store::Sample;
    simulation::gravity::GravityMechanics mechanics{};
    if (measurements == FlightMeasurements::withGravity) {
        mechanics = checked(
            simulation::gravity::assembleGravityField(matter->fields).and_then(simulation::gravity::gravityMechanics));
    }
    auto states = engine::planetRun::MaterialColumn::States(source.material->begin(), source.material->end());
    auto sample = std::make_shared<const Sample>(Sample{matter, source.revision.time, {}});
    return std::make_shared<const engine::planetRun::Snapshot>(516, sample, std::move(states), std::move(mechanics),
                                                               std::vector<std::size_t>(source.material->size()),
                                                               checked(world::measureSurfaceReference(matter)));
}

LocalTerrainControl::Frame submit(LocalTerrainControl& terrain, const LocalTerrainControl::Snapshot& snapshot,
                                  SDL_Rect viewport, double eyeY, double sign) {
    const engine::camera::FlightState pose{{0.0625, eyeY, 6371001.0625}, {sign, 0, 0}, {0, 0, 1}, 0, 1024};
    return submit(terrain, snapshot, viewport, pose);
}

LocalTerrainControl::Frame submit(LocalTerrainControl& terrain, const LocalTerrainControl::Snapshot& snapshot,
                                  SDL_Rect viewport, const engine::camera::FlightState& pose) {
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
    const auto frame = terrain.frame();
    throw std::runtime_error(std::format("Publication timed out for eye Y {} m, right X {}, revision {}, phase {}, "
                                         "native {}, exterior {}",
                                         pose.eyeMeters.coordinateY, pose.right.coordinateX, frame->requestedRevision,
                                         static_cast<int>(frame->phase), frame->terrain != nullptr,
                                         frame->flightTerrain != nullptr));
}

json readScreen(const LocalTerrainFrame& frame, double horizontal, double vertical) {
    json data;
    describeLocalTerrainRay(data, &frame, {{"screen", {horizontal, vertical}}});
    return data;
}

} // namespace derivean::application::test
