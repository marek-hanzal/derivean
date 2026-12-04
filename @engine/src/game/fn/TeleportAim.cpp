#include "planet/fn/SurfaceContext.hpp"
#include "game/fn/TeleportAim.hpp"
#include "terrain/fn/Terrain.hpp"

#include "planet/fn/WorldQuery.hpp"
#include "geometry/fn/TangentAnchor.hpp"

#include <algorithm>
#include <cmath>

namespace derivean {
namespace {

constexpr float NearVoxelReach = 120.0f;
constexpr double FarTerrainReach = 60000.0;
constexpr double RecenterDistance = 3500.0;

} // namespace

std::optional<AimDestination> resolveAimTeleport(const Game& game, Position direction) {
    const double len = std::sqrt(direction[0] * direction[0] + direction[1] * direction[1] + direction[2] * direction[2]);
    if (len < 1e-6) return std::nullopt;
    const geometry::Vec3 dir{direction[0] / len, direction[1] / len, direction[2] / len};

    // 1. Near exact voxel / debris contact (caves, tunnels, bridges, close terrain).
    if (const auto contact = game.physics.aimContact({dir.x, dir.y, dir.z}, NearVoxelReach)) {
        const auto& [hit, normal] = *contact;
        Position feet{
            hit[0] + normal[0] * 0.65,
            normal[1] < -0.25 ? (hit[1] - double(PlayerHeight) - 0.15) : (hit[1] + std::max(0.15, normal[1] * 0.45)),
            hit[2] + normal[2] * 0.65,
        };
        return AimDestination{.recenter = false, .localFeet = feet};
    }

    // 2. Long-range curved-Earth raymarch matching the renderer's spherical horizon drop up to 60 km.
    const Position eye = game.physics.eye();
    const planet::Planet& planet = game.nature.sphere.planet;
    const geometry::TangentAnchor& anchor = game.anchor;
    int32_t hint = -1;

    auto sampleAt = [&](double t, double filterMeters, geometry::Vec3& outU) -> double {
        const double px = eye[0] + dir.x * t;
        const double pz = eye[2] + dir.z * t;
        const double horiz = std::hypot(dir.x * t, dir.z * t);
        const double rayAlt = (eye[1] + dir.y * t) + geometry::horizonDrop(horiz, anchor.radius);
        outU = geometry::normalized(anchor.up * anchor.radius + anchor.east * px + anchor.south * pz);
        const terrain::TerrainColumn col = terrain::sampleTerrain(planet::planetTerrainContext(planet), outU, &hint, filterMeters);
        const double surface = std::max(col.ground, terrain::waterSurface(col));
        return rayAlt - surface;
    };

    double tPrev = 0.0;
    double t = 4.0;
    geometry::Vec3 hitU{};
    bool hit = false;
    for (int step = 0; step < 340 && t <= FarTerrainReach; ++step) {
        const double filterMeters = std::min(120.0, t * 0.0025);
        const double clearance = sampleAt(t, filterMeters, hitU);
        if (clearance <= 0.0) {
            hit = true;
            break;
        }
        tPrev = t;
        t += std::clamp(std::max(3.0, clearance * 0.42), 3.0, 260.0);
    }
    if (!hit) return std::nullopt;

    // 12-iteration bisection pinpoints the exact curved-Earth surface intersection to < 0.2 m.
    double lo = tPrev;
    double hi = t;
    for (int i = 0; i < 12; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (sampleAt(mid, 0.0, hitU) <= 0.0) hi = mid;
        else lo = mid;
    }

    const double hitX = eye[0] + dir.x * hi;
    const double hitZ = eye[2] + dir.z * hi;
    hitU = geometry::normalized(anchor.up * anchor.radius + anchor.east * hitX + anchor.south * hitZ);
    const terrain::TerrainColumn col = terrain::sampleTerrain(planet::planetTerrainContext(planet), hitU, &hint, 0.0);
    const double surface = std::max(col.ground, terrain::waterSurface(col));
    const double pad = game.flying ? 6.0 : 1.5;

    if (std::hypot(hitX, hitZ) > RecenterDistance) {
        return AimDestination{
            .recenter = true,
            .sphereDir = hitU,
            .localFeet = {0.0, surface + pad, 0.0},
        };
    }
    return AimDestination{
        .recenter = false,
        .sphereDir = hitU,
        .localFeet = {hitX, surface + pad, hitZ},
    };
}

} // namespace derivean
