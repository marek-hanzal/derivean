#include "flight-terrain/FlightControls.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-grid/fn/UniqueVolumePoint.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <cstdio>
#include <numbers>

namespace derivean::application::test::flightTerrain {
namespace {
namespace grid = engine::voxelGrid;

void sideMiss(GraphicsDevice& graphics, bool inside) {
    // The true ray is 20 mm outside the second body. Its first voxel still
    // has 60.8 percent occupied volume and a real exposed -Z wall.
    ControlPoints points;
    if (inside) {
        addBox(points, {-0.5, -0.5, -0.04}, {0.5, 0.5, 0.05});
    }
    addBox(points, {0.03, -0.5, 0.15}, {0.5, 0.5, 0.5});
    const auto source = makeSource(points, 1);
    const auto coverage = checked(buildCoverage(source));
    const auto frame = nativeFrame(source, {{-1, -1, -1}, {3, 3, 5}});
    const auto view = checked(
        engine::camera::projectFlight({{0.01, 0.06, -0.015625}, {1, 0, 0}, {0, 0, 1}, std::numbers::pi / 2, 1024},
                                      source.revision, {0, 0, 1089, 725}));
    const auto ray = checked(engine::camera::pixelRay(view, 544, 362));
    const auto physical = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
    require(physical.crossings.size() == static_cast<unsigned>(inside), "wrong number of side-miss crossings");
    if (inside) {
        require(!physical.crossings.front().entering, "expected an exit");
        requireNear(physical.crossings.front().distanceMeters, 0.05, 1e-10, "side-miss exit (m)");
    }
    const auto hit = frame.collision->castRay(ray.originMeters, {0.01, 0.06, 0.5},
                                              engine::voxelCollision::CollisionSurface::matterBoundary);
    require(hit.contact && hit.contact->voxel == grid::VoxelIndex{0, 0, 1} &&
                hit.contact->face == grid::VoxelFace::negativeZ,
            "missing lateral native silhouette");
    requireNear(hit.contact->distanceMeters, 0.125, 1e-6, "lateral native contact (m)");
    const auto& geometry = *frame.regions.front().product->geometry;
    const auto* voxel = grid::findVoxel(geometry, hit.contact->voxel);
    double occupied = 0;
    for (const auto& part : grid::volumeContributions(geometry, *voxel)) {
        occupied += part.occupiedCubicMeters;
    }
    requireNear(occupied / 0.001953125, 0.608, 1e-10, "lateral voxel occupancy");
    const render::VoxelLighting illumination{200000, {0, 0, 1}, 10000};
    const auto sample = [&](const auto& terrain) {
        return pixel(renderImage(graphics, view, *terrain, illumination), 544, 362);
    };
    const auto coarse = sample(prepare(coverage));
    const auto native = sample(checked(render::prepareFlightTerrain(coverage, {}, &frame)));
    const auto actual = sample(prepare(coverage, &frame));
    std::printf("[flight-terrain] side miss | inside %d | red coarse %d native %d combined %d\n", inside, coarse[0],
                native[0], actual[0]);
    require(coarse != native && native != Color{}, "indistinguishable silhouette controls");
    requireSameColor(actual, inside ? coarse : native, 0, "side miss at the first native silhouette");
    checkSelection(frame, view, !inside, inside);
}
} // namespace

void checkGrazing(GraphicsDevice& graphics) {
    sideMiss(graphics, false);
    sideMiss(graphics, true);
}
} // namespace derivean::application::test::flightTerrain
