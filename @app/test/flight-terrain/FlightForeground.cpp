#include "flight-terrain/FlightControls.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <cstdio>

namespace derivean::application::test::flightTerrain {
namespace {
namespace grid = engine::voxelGrid;
namespace collision = engine::voxelCollision;
namespace streaming = engine::voxelStream;

void behind(GraphicsDevice& graphics, double foreground) {
    // A real, detached 1/32 m sheet occupies only a quarter of its voxel.
    // The colder rear slab is visible in S09b. Identify each layer by its own S04 emission.
    ControlPoints front, rear;
    addBox(front, {-1, foreground, 6370999}, {1, foreground + 0.03125, 6371002});
    addBox(rear, {-1, 2, 6370999}, {1, 3, 6371002});
    auto source = makeSource(front, 1, 2700);
    engine::test::voxelControl::assignIron(front, 2700);
    engine::test::voxelControl::assignIron(rear, 1800);
    front.append_range(rear);
    source.matter = checked(world::makeMatterView(front, 1, source.matter->layout));
    source.material = engine::test::voxelControl::ironColumn(source.matter);
    const auto coverage = checked(buildCoverage(source));
    const auto view = checked(engine::camera::projectFlight({{0.0625, 0, 6371001.0625}, {1, 0, 0}, {0, 0, 1}, 0, 1024},
                                                            source.revision, {0, 0, 1089, 725}));
    const auto ray = checked(engine::camera::pixelRay(view, 544, 362));
    const auto physical = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
    require(physical.crossings.size() == 4, "missing detached foreground in S01");
    const auto first = physical.crossings.front().distanceMeters;
    requireNear(first, foreground - view.nearMeters, 1e-10, "foreground entry (m)");
    requireNear(physical.crossings[1].distanceMeters, first + 0.03125, 1e-10, "foreground exit (m)");

    const grid::VoxelBox box{*grid::voxelIndexAt({-0.25, 0.75, 6371000.75}),
                             *grid::voxelIndexAt({0.375, 2.25, 6371001.375})};
    auto product = std::make_shared<streaming::RegionProduct>();
    product->geometry = checked(grid::buildGeometry(source.matter, box));
    streaming::Frame frame{};
    frame.source = source;
    frame.regions.push_back({{}, streaming::RegionStatus::ready, product, {}});
    frame.collision = checked(
        collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), std::array{product->geometry}, box.lower));
    const auto contact = frame.collision->castRay(ray.originMeters, {0.0625, 2.25, 6371001.0625});
    require(contact.contact && contact.contact->voxel.coordinateY == 16, "expected the rear native wall");
    const double nativeDistance = contact.contact->distanceMeters;
    requireNear(nativeDistance, 2 - view.nearMeters, 1e-6, "rear native contact (m)");

    const render::VoxelLighting emission{0, {0, -1, 0}, 10000};
    const auto exterior = prepare(coverage);
    const auto combined = prepare(coverage, &frame);
    const auto native = checked(render::prepareFlightTerrain(coverage, {}, &frame));
    const auto exact = pixel(renderImage(graphics, view, *exterior, emission), 544, 362);
    const auto cold = pixel(renderImage(graphics, view, *native, emission), 544, 362);
    const auto actual = pixel(renderImage(graphics, view, *combined, emission), 544, 362);
    std::printf("[flight-terrain] separated foreground | S01 %.6f m Jolt %.6f m | front red %d rear %d composite %d\n",
                first, nativeDistance, exact[0], cold[0], actual[0]);
    require(exact[0] > cold[0] && cold[0] > 0, "missing distinct optical controls");
    requireSameColor(actual, exact, 0, "a voxel behind a separate S01 sheet must remain hidden");
}
} // namespace

void checkForeground(GraphicsDevice& graphics) {
    behind(graphics, 1.);
    behind(graphics, 1.875);
}
} // namespace derivean::application::test::flightTerrain
