#include "TerrainControls.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::engine::test::terrainChecks {
namespace {
double area(const Coverage& coverage) {
    double sum = 0;
    for (const auto& region : coverage.regions) {
        const double halfWidth = std::ldexp(voxelGrid::RegionEdgeVoxels * voxelGrid::VoxelEdgeMeters,
                                            static_cast<int>(region->identifier.level));
        for (const auto& triangle : region->triangles) {
            const auto& corners = triangle.cornersMeters;
            const auto cross = world::computeCrossProduct(world::subtractVectors(corners[1], corners[0]),
                                                          world::subtractVectors(corners[2], corners[0]));
            require(world::computeDotProduct(cross, triangle.outward) > 0, "inverted or flat terrain triangle");
            compare(world::computeVectorLength(triangle.outward), 1, "unit exterior normal", 1e-14);
            for (const auto vertex : corners) {
                require(world::containsBox(region->bounds, {vertex, vertex}), "region excludes its own triangle");
                for (auto axis : world::coordinateAxes) {
                    require(std::abs(vertex.*axis - region->originMeters.*axis) <= halfWidth, "unstable region origin");
                }
            }
            sum += 0.5 * world::computeVectorLength(cross);
        }
    }
    return sum;
}

// Vertical lines through triangle interiors, independent of the contact clipping algorithm.
void compareColumn(const Coverage& coverage, double horizontal, double depth, std::size_t count) {
    const Vector3Double start{horizontal, depth, 0};
    const auto reference = checked(world::readSurfaceRay(coverage.source.matter, {horizontal, depth, 16}, {0, 0, -1}));
    std::vector<std::pair<double, std::uint32_t>> crossings;
    for (const auto& region : coverage.regions) {
        for (const auto& triangle : region->triangles) {
            if (triangle.outward.coordinateZ == 0) {
                continue;
            }
            const auto& corners = triangle.cornersMeters;
            bool inside = true;
            for (unsigned index = 0; index < 3; ++index) {
                const auto edge = world::subtractVectors(corners[(index + 1) % 3], corners[index]);
                const auto offset = world::subtractVectors(start, corners[index]);
                inside &= world::computeCrossProduct(edge, offset).coordinateZ * triangle.outward.coordinateZ >= 0;
            }
            if (inside) {
                const auto offset = world::subtractVectors(corners.front(), start);
                crossings.emplace_back(
                    world::computeDotProduct(triangle.outward, offset) / triangle.outward.coordinateZ, triangle.point);
            }
        }
    }
    std::ranges::sort(crossings, std::ranges::greater{});
    require(reference.crossings.size() == count && crossings.size() == count,
            std::format("column ({}, {}) got {} walls, S01 {}, expected {}", horizontal, depth, crossings.size(),
                        reference.crossings.size(), count));
    for (std::size_t index = 0; index < count; ++index) {
        const auto& expected = reference.crossings[index];
        // Axis-aligned faces have unit coordinate normals and exactly representable test heights.
        compare(crossings[index].first, expected.positionMeters.coordinateZ, "terrain crossing Z [m]");
        require(crossings[index].second == expected.point, "S04 owner differs from S01 ray crossing");
    }
}
} // namespace

void checkBoundary() {
    const auto layers = checked(terrainDetail::buildCoverage(makeSource(voxelControl::separatedLayers(), 1)));
    compareColumn(layers, 0.37, 0.61, 4);
    compare(area(layers), 6, "two disconnected layers [m²]");
    const auto joined =
        checked(terrainDetail::buildCoverage(makeSource(voxelControl::separatedLayers(true), 2), &layers));
    compareColumn(joined, 0.37, 0.61, 2);
    compare(area(joined), 6, "one solid cube [m²]");

    ControlPoints shell;
    addBox(shell, {-1, -1, 0}, {2, 2, 1});
    addBox(shell, {-1, -1, 2}, {2, 2, 3});
    addBox(shell, {-1, -1, 1}, {0, 2, 2});
    addBox(shell, {1, -1, 1}, {2, 2, 2});
    addBox(shell, {0, -1, 1}, {1, 0, 2});
    addBox(shell, {0, 1, 1}, {1, 2, 2});
    const auto cavity = checked(terrainDetail::buildCoverage(makeSource(shell, 3)));
    // A three-metre cube outside and a one-metre cube inside. Rational cuts round once per corner.
    compare(area(cavity), 60, "cavity area including nonconforming contacts [m²]", 1e-12);
    compareColumn(cavity, 0.37, 0.61, 4);
    compareColumn(cavity, -0.37, 0.61, 2);

    ControlPoints ledge;
    addBox(ledge, {0, 0, 0}, {4, 1, 1});
    addBox(ledge, {0, 0, 1}, {1, 1, 2});
    addBox(ledge, {0, 0, 2}, {3, 1, 3});
    addBox(ledge, {1, 0, std::nextafter(3., 4.)}, {2, 1, 4});
    const auto overhang = checked(terrainDetail::buildCoverage(makeSource(ledge, 4)));
    compareColumn(overhang, 0.37, 0.61, 2);
    compareColumn(overhang, 1.37, 0.61, 6);
    compareColumn(overhang, 2.37, 0.61, 4);
    compareColumn(overhang, 3.37, 0.61, 2);
    compareColumn(overhang, 4.37, 0.61, 0);
    compare(area(overhang), 40, "ledge with one-spacing air gap [m²]", 1e-12);
}
} // namespace derivean::engine::test::terrainChecks
