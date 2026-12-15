#include "flight-terrain/FlightControls.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <cmath>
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
        engine::camera::projectFlight({{0.01, 0.06, 0.004375}, {1, 0, 0}, {0, 0, 1}, std::numbers::pi / 2, 1024},
                                      source.revision, {0, 0, 1089, 725}));
    const auto ray = checked(engine::camera::pixelRay(view, 544, 362));
    const auto physical = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
    require(physical.crossings.size() == static_cast<unsigned>(inside), "wrong number of side-miss crossings");
    if (inside) {
        require(!physical.crossings.front().entering, "expected an exit");
        requireNear(physical.crossings.front().distanceMeters, 0.03, 1e-10, "side-miss exit (m)");
    }
    const auto hit = frame.collision->castRay(ray.originMeters, {0.01, 0.06, 0.5},
                                              engine::voxelCollision::CollisionSurface::matterBoundary);
    require(hit.contact && hit.contact->voxel == grid::VoxelIndex{0, 0, 1} &&
                hit.contact->face == grid::VoxelFace::negativeZ,
            "missing lateral native silhouette");
    requireNear(hit.contact->distanceMeters, 0.105, 1e-6, "lateral native contact (m)");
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
    checkSelection(frame, view, coverage, !inside, inside);
}

// Build true parallel slabs in (X,Z) with an affine shear of every tetrahedron.
void incline(ControlPoints& points, double sine, double intersection, double minimum, double maximum, double bottom,
             double top) {
    const auto offset = points.size();
    addBox(points, {minimum, -0.5, bottom}, {maximum, 0.5, top});
    for (auto& point : std::span(points).subspan(offset)) {
        for (auto& corner : point.extent.cornersMeters) {
            corner.coordinateX =
                0.005 + (corner.coordinateX - (corner.coordinateZ - intersection) * sine) / std::sqrt(1 - sine * sine);
        }
    }
}

void grazing(GraphicsDevice& graphics, bool inside, bool foreground) {
    ControlPoints points;
    if (inside) {
        addBox(points, {-0.5, -0.5, 0.95}, {0.5, 0.5, 1.025});
        incline(points, 0.15, 1.5, 0, 0.5, 1.05, 2);
    } else {
        if (foreground) {
            incline(points, 0.12, 2.92, 0, 0.005, 2.75, 3.5);
        }
        incline(points, 0.12, 2.92, 0.01116, 0.5, 2, 3.5);
    }
    const auto source = makeSource(points, 1);
    const auto coverage = checked(buildCoverage(source));
    const auto frame = nativeFrame(source, {{-1, -1, 7}, {3, 3, 28}});
    const auto view = checked(engine::camera::projectFlight(
        {{0.005, 0.06, (inside ? 1.02 : 0.) - 0.015625}, {1, 0, 0}, {0, 0, 1}, std::numbers::pi / 2, 1024},
        source.revision, {0, 0, 1089, 725}));
    const auto ray = checked(engine::camera::pixelRay(view, 544, 362));
    const auto physical = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
    const auto& crossings = physical.crossings;
    require(crossings.size() == (inside ? 3 : foreground ? 4 : 2), "wrong number of grazing crossings");
    requireNear(crossings.front().distanceMeters,
                inside       ? 0.005
                : foreground ? 2.92
                             : 3.013,
                1e-10, "grazing first crossing (m)");
    if (foreground) {
        requireNear(crossings[1].distanceMeters, inside ? 0.48 : 2.92 + 0.005 / 0.12, 1e-10,
                    "grazing second crossing (m)");
    }
    const auto hit = frame.collision->castRay(ray.originMeters, {0.005, 0.06, 3.375},
                                              engine::voxelCollision::CollisionSurface::matterBoundary);
    require(hit.contact && hit.contact->voxel == grid::VoxelIndex{0, 0, inside ? 9 : 20} &&
                hit.contact->face == grid::VoxelFace::negativeZ,
            "missing grazing native wall");
    requireNear(hit.contact->distanceMeters, inside ? 0.105 : 2.5, 1e-6, "grazing native contact (m)");
    const auto& geometry = *frame.regions.front().product->geometry;
    const auto* voxel = grid::findVoxel(geometry, hit.contact->voxel);
    double occupied = 0;
    for (const auto& part : grid::volumeContributions(geometry, *voxel)) {
        require(!foreground || part.point >= 6, "foreground contributed volume to the rear voxel");
        occupied += part.occupiedCubicMeters;
    }
    const auto selected =
        checked(render::selectVoxelMaterial(grid::exposedContributions(geometry, *voxel), *source.material));
    require(selected && (inside || foreground || (crossings.front().point == 5 && selected->sourcePoint == 3)),
            "expected the grazing control to cross the triangulation seam");
    requireNear(occupied / 0.001953125, inside ? 0.58070870 : 0.52437211, 1e-7, "grazing voxel occupancy");
    const render::VoxelLighting illumination{200000, inside ? Vector3Double{0, 0, 1} : Vector3Double{0, 0, -1}, 10000,
                                             0, true};
    const auto sample = [&](const auto& terrain) {
        return pixel(renderImage(graphics, view, *terrain, illumination), 544, 362);
    };
    const auto coarse = sample(prepare(coverage));
    const auto native = sample(checked(render::prepareFlightTerrain(coverage, {}, &frame)));
    const auto actual = sample(prepare(coverage, &frame));
    std::printf("[flight-terrain] grazing | inside %d foreground %d | S01 %.6f m Jolt %.6f m | owner %u native %u | "
                "contributions %zu | red coarse %d native %d combined %d\n",
                inside, foreground, crossings[0].distanceMeters, hit.contact->distanceMeters, crossings[0].point,
                selected->sourcePoint, voxel->volumeContributionCount, coarse[0], native[0], actual[0]);
    require(coarse != native && native != Color{}, "indistinguishable grazing controls");
    requireSameColor(actual, foreground ? coarse : native, 0, "wrong layer at grazing incidence");
    checkSelection(frame, view, coverage, !foreground);
}
} // namespace

void checkInsideSlope(GraphicsDevice& graphics) {
    grazing(graphics, true, true);
}

void checkOutsideSlope(GraphicsDevice& graphics) {
    grazing(graphics, false, false);
    grazing(graphics, false, true);
}

void checkGrazing(GraphicsDevice& graphics) {
    sideMiss(graphics, false);
    sideMiss(graphics, true);
}
} // namespace derivean::application::test::flightTerrain
