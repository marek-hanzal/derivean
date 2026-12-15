#include "flight-terrain/FlightWalls.hpp"
#include <cmath>
#include <numbers>

namespace derivean::application::test::flightTerrain {
namespace {
double occupiedFraction(const WallView& wall, int height, double distance, bool foreground) {
    require(wall.contact.voxel == grid::VoxelIndex{0, 0, height} && wall.contact.face == grid::VoxelFace::negativeZ,
            "missing native silhouette");
    requireNear(wall.contact.distanceMeters, distance, 1e-6, "silhouette distance (m)");
    const auto& geometry = *wall.frame.regions.front().product->geometry;
    double occupied = 0;
    for (const auto& part : grid::volumeContributions(geometry, wallVoxel(wall))) {
        require(!foreground || part.point >= 6, "foreground contributed volume to the rear voxel");
        occupied += part.occupiedCubicMeters;
    }
    return occupied / (0.125 * 0.125 * 0.125);
}

void sideMiss(GraphicsDevice& graphics, bool inside) {
    // The true ray is 20 mm outside the second body. Its first voxel still
    // has 60.8 percent occupied volume and a real exposed -Z wall.
    ControlPoints points;
    if (inside) {
        addBox(points, {-0.5, -0.5, -0.04}, {0.5, 0.5, 0.05});
    }
    addBox(points, {0.03, -0.5, 0.15}, {0.5, 0.5, 0.5});
    const auto wall =
        wallView(makeSource(points, 1), {{-1, -1, -1}, {3, 3, 5}},
                 {{0.01, 0.06, 0.004375}, {1, 0, 0}, {0, 0, 1}, std::numbers::pi / 2, 1024}, {0.01, 0.06, 0.5});
    require(wall.crossings.size() == static_cast<unsigned>(inside), "wrong number of side-miss crossings");
    if (inside) {
        require(!wall.crossings.front().entering, "expected an exit");
        requireNear(wall.crossings.front().distanceMeters, 0.03, 1e-10, "side-miss exit (m)");
    }
    requireNear(occupiedFraction(wall, 1, 0.105, false), 0.608, 1e-10, "lateral voxel occupancy");
    const auto [coarse, native, actual] = sampleWall(graphics, wall, {200000, {0, 0, 1}, 10000});
    requireSameColor(actual, inside ? coarse : native, 0, "side miss at the first native silhouette");
    checkSelection(wall.frame, wall.view, wall.coverage, !inside, inside);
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
    const auto wall =
        wallView(makeSource(points, 1), {{-1, -1, 7}, {3, 3, 28}},
                 {{0.005, 0.06, (inside ? 1.02 : 0.) - 0.015625}, {1, 0, 0}, {0, 0, 1}, std::numbers::pi / 2, 1024},
                 {0.005, 0.06, 3.375});
    const auto& crossings = wall.crossings;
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
    requireNear(occupiedFraction(wall, inside ? 9 : 20, inside ? 0.105 : 2.5, foreground),
                inside ? 0.58070870 : 0.52437211, 1e-7, "grazing voxel occupancy");
    const auto selected = wallMaterial(wall);
    require(selected && (foreground || (crossings.front().point == 5 && selected->sourcePoint == 3)),
            "expected the grazing control to cross the triangulation seam");
    const auto [coarse, native, actual] =
        sampleWall(graphics, wall, {200000, {0, 0, inside ? 1. : -1.}, 10000, 0, true});
    requireSameColor(actual, foreground ? coarse : native, 0, "wrong layer at grazing incidence");
    checkSelection(wall.frame, wall.view, wall.coverage, !foreground);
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
