#pragma once
#include "flight-terrain/FlightControls.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::application::test::flightTerrain {
namespace grid = engine::voxelGrid;
using engine::voxelStream::Source;

inline Source layers(ControlPoints front, ControlPoints rear, double frontKelvin = 2700, double rearKelvin = 1800,
                     unsigned revision = 1) {
    engine::test::voxelControl::assignIron(front, frontKelvin);
    engine::test::voxelControl::assignIron(rear, rearKelvin);
    front.append_range(rear);
    const world::SpatialLayout layout{{{-8e6, -8e6, -8e6}, {8e6, 8e6, 8e6}}, 1024, 500000};
    const auto matter = checked(world::makeMatterView(front, revision, layout));
    return {{517, revision, simulation::time::deepTimeBoundary(revision, 128).value()},
            matter,
            engine::test::voxelControl::ironColumn(matter)};
}

inline grid::VoxelBox foregroundWindow(double sign = 1) {
    return {grid::voxelIndexAt({-0.25, sign > 0 ? 0.75 : -2.25, 6371000.75}).value(),
            grid::voxelIndexAt({0.375, sign > 0 ? 2.25 : -0.75, 6371001.375}).value()};
}

struct WallView {
    Coverage coverage;
    engine::voxelStream::Frame frame;
    FlightView view;
    std::vector<world::SurfaceCrossing> crossings;
    engine::voxelCollision::CollisionContact contact;
};

// Match the centre pixel used by checkSelection. S01 and Jolt query the same near-plane origin independently.
inline WallView wallView(const Source& source, grid::VoxelBox box, const engine::camera::FlightState& camera,
                         Vector3Double end) {
    const auto view = checked(engine::camera::projectFlight(camera, source.revision, {0, 0, 1089, 725}));
    const auto ray = checked(engine::camera::pixelRay(view, 544, 362));
    auto frame = nativeFrame(source, box);
    const auto hit = frame.collision->castRay(ray.originMeters, end);
    require(hit.contact.has_value(), "missing raw native wall");
    return {checked(buildCoverage(source)), std::move(frame), view,
            checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction)).crossings, *hit.contact};
}

inline const grid::Voxel& wallVoxel(const WallView& wall) {
    const auto* voxel = grid::findVoxel(*wall.frame.regions.front().product->geometry, wall.contact.voxel);
    require(voxel, "missing source cell for the native wall");
    return *voxel;
}

inline auto wallMaterial(const WallView& wall) {
    const auto& geometry = *wall.frame.regions.front().product->geometry;
    return checked(render::selectVoxelMaterial(grid::exposedContributions(geometry, wallVoxel(wall)),
                                               *wall.frame.source.material));
}

// Invert reversed depth in binary64, then express distance along the ray from its near plane.
inline double wallDistance(const FlightView& view, const engine::voxelView::Ray& ray, float depth) {
    const auto forward =
        view.nearMeters * view.farMeters / (depth * (view.farMeters - view.nearMeters) + view.nearMeters);
    return (forward - view.nearMeters) / world::computeDotProduct(ray.direction, view.forward);
}

struct WallColors {
    Color exterior;
    Color native;
    Color combined;
};

inline WallColors sampleWall(GraphicsDevice& graphics, const WallView& wall, const render::VoxelLighting& lighting) {
    const auto sample = [&](const auto& terrain) {
        return pixel(renderImage(graphics, wall.view, *terrain, lighting), 544, 362);
    };
    const auto exterior = sample(prepare(wall.coverage));
    const auto native = sample(checked(render::prepareFlightTerrain(wall.coverage, {}, &wall.frame)));
    require(native != Color{} && native != exterior, "indistinguishable wall controls");
    return {exterior, native, sample(prepare(wall.coverage, &wall.frame))};
}
} // namespace derivean::application::test::flightTerrain
