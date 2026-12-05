#include "game/type/Player.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "terrain/fn/Terrain.hpp"

#include <algorithm>
#include <cmath>

namespace derivean {
namespace {

constexpr double FloatingFeet = 1.3;
constexpr double StandOff = 0.1;

} // namespace

SphereStart findSphereStart(const planet::World& sphere, const std::optional<std::array<double, 2>>& wish,
                            double floorMeters, core::Workers* workers,
                            const std::optional<geometry::Vec3>& landingSphere) {
    geometry::Vec3 startDir{};
    if (landingSphere && geometry::length(*landingSphere) > 1e-6) {
        startDir = geometry::normalized(*landingSphere);
    } else {
        startDir = planet::findSpawn(sphere, workers);
    }
    geometry::TangentAnchor anchor = geometry::anchorAt(startDir);
    double lx = 0, lz = 0;
    if (wish) {
        lx = (*wish)[0];
        lz = (*wish)[1];
        const geometry::Vec3 u = geometry::normalized(anchor.up * anchor.radius + anchor.east * lx + anchor.south * lz);
        anchor = geometry::anchorAt(u);
        lx = lz = 0;
    }
    const terrain::TerrainColumn col = planet::samplePlanetTerrain(sphere, anchor.up);
    const double solidTop = terrain::solidSurface(col);
    double feet = std::max(solidTop, terrain::waterSurface(col) - FloatingFeet);
    // Never spawn below the shared voxel floor boundary (DREV-036).
    feet = std::max(feet, floorMeters + 2.0);
    return {anchor, {lx, feet + StandOff, lz}};
}

} // namespace derivean
