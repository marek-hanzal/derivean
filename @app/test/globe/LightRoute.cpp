#include "globe/StellarTests.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-terrain/ControlMaterial.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include <chrono>
#include <format>
#include <numbers>
#include <thread>

namespace derivean::application::test::globe {
namespace {
namespace view = engine::voxelView;

LocalTerrainControl::Snapshot illuminatedCube() {
    namespace control = engine::test::voxelControl;
    using Store = engine::seededPlanet::Store;
    const auto cube =
        voxelTerrain::readMaterial(control::commit(voxelTerrain::assignMaterial(control::separatedLayers(true))));
    const auto epoch = simulation::time::deepTimeBoundary(0, 8).value();
    auto sample = std::make_shared<const Store::Sample>(Store::Sample{cube.matter, epoch, {}});
    engine::planetRun::MaterialColumn::States material{cube.column->begin(), cube.column->end()};
    std::vector<std::size_t> layers(material.size());
    return std::make_shared<const engine::planetRun::Snapshot>(
        1, std::move(sample), std::move(material), simulation::gravity::GravityMechanics{}, std::move(layers),
        checked(world::measureSurfaceReference(cube.matter)));
}

LocalTerrainControl::Frame observe(LocalTerrainControl& terrain, const LocalTerrainControl::Snapshot& snapshot,
                                   const view::View& camera) {
    constexpr SDL_Rect viewport{0, 0, 801, 601};
    const auto edited =
        terrain.camera() ? terrain.changeCamera(camera, viewport) : terrain.enter(camera, viewport, true);
    require(edited.has_value(), edited ? "" : edited.error());
    using Clock = std::chrono::steady_clock;
    const auto deadline = Clock::now() + std::chrono::seconds(30);
    while (Clock::now() < deadline) {
        terrain.update(snapshot, viewport);
        const auto frame = terrain.frame();
        require(frame && frame->error.empty(), frame ? frame->error : "missing local terrain frame");
        if (frame->phase == LocalTerrainPhase::ready) {
            return frame;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    throw std::runtime_error("local lighting never reached the displayed revision");
}
} // namespace

void checkLightRoute() {
    const auto snapshot = illuminatedCube();
    LocalTerrainControl terrain;
    // At elevation zero camera up is +X. Pan one metre through the cube, then re-enter at +X.
    const view::View lower{{0, 0.5, 0.5}, {1, 0, 0}, {}, 0, 0, 1};
    const auto shadow = observe(terrain, snapshot, checked(view::orbit(lower, 0, -std::numbers::pi / 2)));
    const auto buried = observe(terrain, snapshot, checked(view::orbit(lower, 0, std::numbers::pi / 2)));
    const auto moved = observe(terrain, snapshot, checked(view::pan(lower, 0, 1)));
    terrain.leave();
    auto upper = lower;
    upper.surfaceMeters.coordinateX = 1;
    const auto direct = observe(terrain, snapshot, upper);
    const auto& first = *direct->projection;
    const auto& second = *moved->projection;
    require(first.originMeters == second.originMeters && first.centerRelativeMeters == second.centerRelativeMeters &&
                first.towardCamera == second.towardCamera && first.up == second.up &&
                direct->focusMeters == moved->focusMeters,
            "light comparison needs the same projection");
    for (const auto& frame : {shadow, buried, moved, direct}) {
        const auto flux = frame->lighting.irradianceWattsPerSquareMeter;
        require(std::abs(flux - 954.725294435875) < 5e-10,
                std::format("unattenuated source at origin was {} W/m², expected 954.725294435875 ± 5e-10", flux));
    }
    require(shadow->lighting.occluded && !moved->lighting.occluded && !direct->lighting.occluded,
            std::format("unexpected cube shadow at -X {}, panned +X {}, direct +X {}", shadow->lighting.occluded,
                        moved->lighting.occluded, direct->lighting.occluded));
    require(!buried->lighting.occluded, "the camera sees the sunward face even with a focus behind it");
}
} // namespace derivean::application::test::globe
