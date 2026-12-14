#include "CheckSurfaceAdmission.hpp"
#include "TerrainControls.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <numbers>

namespace derivean::engine::test::terrainChecks {
void checkInclinedLimit() {
    // At 145 m the ray 120 pixels from the right edge intersects a resolvable
    // surface outside the initial stream's near-first prefix.
    const world::MaterialVolume support{{Vector3Double{-1024, -1024, 1028.03125},
                                         Vector3Double{2048, -1024, 1028.03125},
                                         Vector3Double{-1024, 2048, -2043.96875}, Vector3Double{2, 2, 2048}}};
    const auto source = makeSource({voxelControl::uniformMatter(support, 0)}, 1);
    using Sample = seededPlanet::Store::Sample;
    const auto sample = std::make_shared<const Sample>(Sample{source.matter, source.revision.time, {}});
    const auto snapshot = std::make_shared<const planetRun::Snapshot>(
        source.revision.runIdentity, sample,
        planetRun::MaterialColumn::States(source.material->begin(), source.material->end()),
        simulation::gravity::GravityMechanics{}, std::vector<std::size_t>{0}, world::SurfaceReference{});
    camera::FlightState state{{}, {1, 0, 0}, {0, 0, 1}, std::numbers::pi / 4};
    state.eyeMeters = world::subtractVectors({2, 2, 2.03125}, world::scaleVector(camera::flightForward(state), 145.));
    for (const auto viewport : {camera::FlightViewport{0, 0, 2880, 1800}, camera::FlightViewport{0, 0, 3456, 2168}}) {
        const auto view = checked(camera::projectFlight(state, source.revision, viewport));
        const auto ray = checked(camera::pixelRay(view, viewport.widthPixels - 120, viewport.heightPixels / 2));
        const auto surface = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
        require(!surface.crossings.empty(), "missing inclined reference surface");
        const auto index = voxelGrid::voxelIndexAt(surface.crossings.front().positionMeters).value();
        const auto anchor = [](auto value) {
            constexpr auto side = terrainDetail::surfaceEdgeVoxels;
            return value - (value % side + side) % side;
        };
        const voxelGrid::VoxelIndex target{anchor(index.coordinateX), anchor(index.coordinateY),
                                           anchor(index.coordinateZ)};
        std::printf("inclined 145 m | pixel %u,%u | ", viewport.widthPixels - 120, viewport.heightPixels / 2);
        checkSurfaceAdmission(snapshot, view, target);
    }
}
} // namespace derivean::engine::test::terrainChecks
