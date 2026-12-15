#pragma once
#include "planet-run/RunExpectations.hpp"
#include "terrain-detail/fn/BuildCoverage.hpp"
#include "terrain-detail/schema/Selection.hpp"
#include "voxel-control/IronMatter.hpp"

namespace derivean::engine::test::terrainChecks {
using planetChecks::checked;
using terrainDetail::Coverage;
using voxelControl::ControlPoints;
using world::Vector3Double;

inline void addBox(ControlPoints& points, Vector3Double lower, Vector3Double upper) {
    simulation::test::appendLayer(
        points, lower.coordinateX, upper.coordinateX - lower.coordinateX,
        [&](double) {
            return lower.coordinateZ;
        },
        [&](double) {
            return upper.coordinateZ;
        },
        [&](world::MaterialVolume extent) {
            for (auto& vertex : extent.cornersMeters) {
                vertex.coordinateY = vertex.coordinateY == 0 ? lower.coordinateY : upper.coordinateY;
            }
            return voxelControl::uniformMatter(extent, 0);
        });
}

inline voxelStream::Source makeSource(ControlPoints points, std::uint64_t revision, double temperatureKelvin = 1800) {
    voxelControl::assignIron(points, temperatureKelvin);
    const world::SpatialLayout layout{{{-8e6, -8e6, -8e6}, {8e6, 8e6, 8e6}}, 1024, 500000};
    const auto matter = checked(world::makeMatterView(points, revision, layout));
    return {{517, revision, simulation::time::deepTimeBoundary(revision, 128).value()},
            matter,
            voxelControl::ironColumn(matter)};
}

void checkBoundary();
void checkRevisions();
void checkMotion();
[[nodiscard]] double triangleDistance(const terrainDetail::Triangle& triangle, Vector3Double eye,
                                      Vector3Double direction);
[[nodiscard]] double selectedHit(const Coverage& coverage, const terrainDetail::Selection& selection, Vector3Double eye,
                                 Vector3Double direction);
[[nodiscard]] double firstSurface(const Coverage& coverage, Vector3Double eye, Vector3Double direction);
void checkSelection();
void checkSurfaceTile();
void checkPlanetVisibility(const Coverage& coverage, Vector3Double center, Vector3Double right, Vector3Double normal);
} // namespace derivean::engine::test::terrainChecks
