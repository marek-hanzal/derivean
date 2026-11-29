#include "game/type/Player.hpp"

#include <algorithm>
#include <cmath>

namespace derivean {
namespace {

constexpr double FloatingFeet = 1.3;
constexpr double StandOff = 0.1;

} // namespace

SphereStart findSphereStart(const sim::SphereWorld& sphere, const std::optional<std::array<double, 2>>& wish,
                            double floorMeters, sim::Workers* workers) {
    sim::TangentAnchor anchor = sim::anchorAt(sim::findSphereSpawn(sphere, workers));
    double lx = 0, lz = 0;
    if (wish) {
        lx = (*wish)[0];
        lz = (*wish)[1];
        const sim::Vec3 u = sim::normalized(anchor.up * anchor.radius + anchor.east * lx + anchor.south * lz);
        anchor = sim::anchorAt(u);
        lx = lz = 0;
    }
    const sim::SphereTerrainColumn col = sim::sampleSphereTerrain(sphere.planet, anchor.up);
    double feet = (col.oceanConnected && col.seaLevel > col.ground)
        ? std::max(col.ground, col.seaLevel - FloatingFeet)
        : col.ground;
    // Never spawn below the shared voxel floor boundary (DREV-036).
    feet = std::max(feet, floorMeters + 2.0);
    return {anchor, {lx, feet + StandOff, lz}};
}

} // namespace derivean
