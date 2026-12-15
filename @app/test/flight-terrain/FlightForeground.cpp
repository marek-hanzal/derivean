#include "flight-terrain/FlightWalls.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include <cmath>

namespace derivean::application::test::flightTerrain {
namespace {
namespace collision = engine::voxelCollision;
namespace streaming = engine::voxelStream;

void behind(GraphicsDevice& graphics, double sign, bool inside) {
    // A detached 1/32 m sheet occupies only a quarter of its voxel. From inside,
    // the rear slab rounds forward into the gap but must still lose to the sheet's exit.
    constexpr double foreground = 1.875;
    constexpr double exit = foreground + 0.03125;
    const double rearEntry = inside ? 2.03125 : 2;
    ControlPoints front, rear;
    const auto slab = [sign](ControlPoints& points, double lower, double upper) {
        addBox(points, {-1, sign > 0 ? lower : -upper, 6370999}, {1, sign > 0 ? upper : -lower, 6371002});
    };
    slab(front, foreground, exit);
    slab(rear, rearEntry, 3);
    const double origin = inside ? foreground + 0.00390625 : 0;
    const auto wall = wallView(layers(front, rear), foregroundWindow(sign),
                               {{0.0625, sign * origin, 6371001.0625}, {sign, 0, 0}, {0, 0, 1}, 0, 1024},
                               {0.0625, sign * 2.25, 6371001.0625});
    require(wall.crossings.size() == (inside ? 3 : 4), "missing detached foreground in S01");
    const double start = origin + wall.view.nearMeters;
    requireNear(wall.crossings.front().distanceMeters, (inside ? exit : foreground) - start, 1e-10,
                "first foreground crossing (m)");
    requireNear(wall.crossings[1].distanceMeters, (inside ? rearEntry : exit) - start, 1e-10, "next crossing (m)");
    require(wall.contact.voxel.coordinateY == (sign > 0 ? 16 : -17), "expected the rear native wall");
    requireNear(wall.contact.distanceMeters, 2 - start, 1e-6, "rear native contact (m)");
    const auto [exact, cold, actual] = sampleWall(graphics, wall, {0, {0, -1, 0}, 10000});
    require(exact[0] > cold[0] && cold[0] > 0, "missing distinct optical controls");
    requireSameColor(actual, exact, 0, "a voxel behind a separate S01 sheet must remain hidden");
    checkSelection(wall.frame, wall.view, wall.coverage, false);
}

enum class Aperture { closed, firstWall, open };

void diagonal(GraphicsDevice& graphics, Aperture aperture, double slope = 1) {
    // At 45 degrees the two closed cases have identical S01 distances but different owners.
    // The steeper rays need a wider rear slab and start closer to the same native wall.
    const bool steep = slope > 1;
    ControlPoints front, rear;
    const auto sheet = [&](double left, double right, double bottom, double top) {
        addBox(front, {left, 2.03125, bottom}, {right, 2.046875, top});
    };
    if (aperture == Aperture::firstWall) {
        addBox(front, {-1, 2.03125, 6370999}, {0.03125, 3, 6371002});
        addBox(rear, {0.03515625, 2.0546875, 6370999}, {0.0546875, 3, 6371002});
    } else {
        if (aperture == Aperture::closed) {
            sheet(0.0078125, 1, 6370999, 6371002);
        } else {
            sheet(0.0078125, 0.01171875, 6370999, 6371002);
            sheet(0.046875, 1, 6370999, 6371002);
            sheet(0.01171875, 0.046875, 6370999, 6371001);
            sheet(0.01171875, 0.046875, 6371001.125, 6371002);
        }
        addBox(rear, {-1, 2.0546875, 6370999}, {steep ? 1 : 0.0546875, 3, 6371002});
    }
    const double scale = std::hypot(1., slope);
    const double run = steep ? 0.125 : 2;
    const double end = steep ? 2.125 : 2.25;
    const Vector3Double eye{-0.015625 - slope * run, 2 - run, 6371001.0625};
    const auto wall =
        wallView(layers(front, rear), foregroundWindow(), {eye, {1 / scale, -slope / scale, 0}, {0, 0, 1}, 0, 1024},
                 {eye.coordinateX + slope * (end - eye.coordinateY), end, eye.coordinateZ});
    require(wall.contact.voxel == grid::VoxelIndex{-1, 16, 50968008} && wall.contact.face == grid::VoxelFace::negativeY,
            "missing diagonal contact");
    requireNear(wall.contact.distanceMeters, run * scale - wall.view.nearMeters, 1e-6, "diagonal native wall (m)");
    const bool open = aperture == Aperture::open;
    require(wall.crossings.size() == (open ? 2 : 4), "wrong number of diagonal crossings");
    const auto& first = wall.crossings.front();
    const double entry = (open ? 0.0546875 : 0.03125) * scale;
    requireNear(first.distanceMeters, run * scale + entry - wall.view.nearMeters, 1e-9, "diagonal S01 wall (m)");
    if (steep) {
        requireNear(first.distanceMeters - wall.contact.distanceMeters, entry, 1e-6, "first crossing displacement (m)");
        requireNear(wall.crossings[1].distanceMeters - wall.contact.distanceMeters, 0.046875 * scale, 1e-6,
                    "exit displacement (m)");
    }
    const auto selected = wallMaterial(wall);
    const bool visible = aperture != Aperture::closed;
    require(selected && (selected->sourcePoint == first.point) == visible, "unexpected diagonal wall owner");
    const auto [coarse, native, actual] = sampleWall(graphics, wall, {200000, {0, -1, 0}, 10000, 0, true});
    requireSameColor(actual, visible ? native : coarse, 0, "diagonal physical owner mismatch");
    if (!visible) {
        require(readNativeDistance(graphics, wall.view, 544, 362) == 0, "rejected native depth still written");
    }
    checkSelection(wall.frame, wall.view, wall.coverage, visible);
}

void displacement(GraphicsDevice& graphics, bool inside) {
    ControlPoints points;
    const double first = inside ? 0 : 1.953125;
    const double last = inside ? 2.078125 : 2.125;
    addBox(points, {-1, first, 6370999}, {1, last, 6371002});
    const auto wall =
        wallView(makeSource(points, 1), foregroundWindow(), {{0.0625, 1, 6371001.0625}, {1, 0, 0}, {0, 0, 1}, 0, 1024},
                 {0.0625, 2.25, 6371001.0625});
    require(!wall.crossings.empty(), "missing displaced native interface");
    requireNear(wall.contact.distanceMeters - wall.crossings.front().distanceMeters, 0.046875, 1e-6,
                "displaced first wall (m)");
    require(inside || wallVoxel(wall).volumeContributionCount == 3, "the connected control must span three tetrahedra");
    // Direct reflection distinguishes the fallback from the displaced voxel in shadow.
    const auto colors = sampleWall(graphics, wall, {200000, {0, inside ? 1. : -1., 0}, 10000, 0, true});
    requireSameColor(colors.combined, colors.native, 0, "valid displaced first wall must survive");
    checkSelection(wall.frame, wall.view, wall.coverage, true);
}
} // namespace

streaming::Frame nativeFrame(const streaming::Source& source, grid::VoxelBox box) {
    auto product = std::make_shared<streaming::RegionProduct>();
    product->geometry = checked(grid::buildGeometry(source.matter, box));
    streaming::Frame frame{};
    frame.source = source;
    frame.regions.push_back({{}, streaming::RegionStatus::ready, product, {}});
    frame.collision = checked(
        collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), std::array{product->geometry}, box.lower));
    return frame;
}

void checkConnected(GraphicsDevice& graphics) {
    displacement(graphics, false);
}

void checkDiagonal(GraphicsDevice& graphics) {
    for (const auto aperture : {Aperture::firstWall, Aperture::open, Aperture::closed}) {
        diagonal(graphics, aperture);
    }
    // One voxel diagonal beyond the raw contact lies after, within, then before the sheet.
    for (double slope : {4., 6., 7.}) {
        diagonal(graphics, Aperture::closed, slope);
    }
}

void checkForeground(GraphicsDevice& graphics) {
    for (const double sign : {1., -1.}) {
        behind(graphics, sign, false);
        behind(graphics, sign, true);
    }
    displacement(graphics, true);
}
} // namespace derivean::application::test::flightTerrain
