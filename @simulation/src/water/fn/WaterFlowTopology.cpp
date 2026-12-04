#include "water/fn/WaterFlowInternal.hpp"

#include "terrain/fn/Terrain.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::water {

WaterFlowTerrain::Column terrainAt(const terrain::TerrainContext& ctx, const geometry::TangentAnchor& anchor,
                                   double x, double z, int32_t& hint, double footprint) {
    const auto col = terrain::sampleTerrain(ctx, localUnitDir(anchor, x, z), &hint, footprint);
    return {col.ground, col.freshwaterLevel, col.riverDischarge, col.oceanConnected, col.surface, col.marinePool,
            col.riverLevel, col.riverVelocity};
}

bool sameAnchor(const geometry::TangentAnchor& a, const geometry::TangentAnchor& b) {
    const auto same = [](geometry::Vec3 u, geometry::Vec3 v) { return u.x == v.x && u.y == v.y && u.z == v.z; };
    return a.radius == b.radius && same(a.up, b.up) && same(a.east, b.east) && same(a.south, b.south);
}

// Limited local fetch along connected cardinal chords. Interpolate the inverse
// reach by the wind direction so a wind turn does not switch fetch abruptly.
void estimateInlandWindFetch(WaterFlowGrid& grid, double windX, double windZ) {
    const double directionSum = std::abs(windX) + std::abs(windZ);
    const double wx = directionSum > 1e-5 ? std::abs(windX) / directionSum : 0.5;
    const double wz = 1.0 - wx;
    const int sx = windX >= 0.0 ? 1 : -1;
    const int sz = windZ >= 0.0 ? 1 : -1;
    const Face xUpwind = sx > 0 ? West : East;
    const Face zUpwind = sz > 0 ? North : South;
    const int n = grid.size;
    constexpr float maxFetch = 192.0f;
    const float cell = float(grid.cell);
    std::vector<float> reachX(size_t(n) * size_t(n));
    std::vector<float> reachZ(size_t(n) * size_t(n));
    for (int j = 0; j < n; ++j) {
        const int z = sz > 0 ? j : n - 1 - j;
        for (int i = 0; i < n; ++i) {
            const int x = sx > 0 ? i : n - 1 - i;
            const FlowCell at{x, z};
            const size_t idx = indexOf(grid, at);
            if (grid.medium[idx] != WaterMedium::Fresh) continue;
            const float fromX = allows(grid, at, xUpwind) ? reachX[indexOf(grid, {x - sx, z})] : 0.0f;
            const float fromZ = allows(grid, at, zUpwind) ? reachZ[indexOf(grid, {x, z - sz})] : 0.0f;
            // A wet connection plus the half-cell to the local center. The half-cell
            // also keeps the wind-fetch estimate strictly positive at a bank.
            reachX[idx] = std::min(maxFetch, (fromX > 0.0f ? fromX + cell : 0.5f * cell));
            reachZ[idx] = std::min(maxFetch, (fromZ > 0.0f ? fromZ + cell : 0.5f * cell));
            grid.windFetch[idx] = float(1.0 / (wx / reachX[idx] + wz / reachZ[idx]));
        }
    }
}

void connectWetFacesAndBodies(WaterFlowGrid& g, const terrain::TerrainContext& ctx, const geometry::TangentAnchor& anchor,
                              WaterFlowTerrain& cached, const std::vector<double>& ground,
                              const std::vector<double>& surface, const std::vector<WetOwner>& owner,
                              bool hasOcean, double baseSea) {
    const int n = g.size;
    int32_t hint = -1;
    // Standing water needs a shared liquid interval. Probe shallow faces and
    // rivers at their midpoint to catch dry ground between the 8 m centres.
    for (int z = 0; z < n; ++z) {
        for (int x = 0; x < n; ++x) {
            const FlowCell here{x, z};
            const size_t idx = indexOf(g, here);
            if (g.medium[idx] == WaterMedium::Any) continue;
            for (const size_t d : {1u, 3u}) {
                const auto& nb = neighbors[d];
                const FlowCell there = here + nb.offset;
                if (!inside(g, there)) continue;
                const size_t next = indexOf(g, there);
                if (g.medium[next] == WaterMedium::Any) continue;
                const bool retainedFace = owner[idx] == WetOwner::RetainedSea || owner[next] == WetOwner::RetainedSea;
                // A retained sea only shares a face at its standing head
                // with another inland cell. Ordinary estuaries use the wet interval.
                if (retainedFace && (owner[idx] != owner[next] || surface[idx] != surface[next])) continue;
                const bool riverHere = owner[idx] == WetOwner::River, riverThere = owner[next] == WetOwner::River;
                const bool channelFace = riverHere && riverThere;
                const double top = std::min(surface[idx], surface[next]);
                const double bottom = std::max(ground[idx], ground[next]);
                if (top <= bottom && !channelFace) continue;
                if (top - bottom < 24.0 || g.medium[idx] != g.medium[next] || riverHere || riverThere) {
                    auto& column = cached.midpoints[idx * 2 + (d == 3u)];
                    if (!column) {
                        const double wx = g.originX + (x + 0.5 + 0.5 * nb.offset.x) * g.cell;
                        const double wz = g.originZ + (z + 0.5 + 0.5 * nb.offset.z) * g.cell;
                        column = terrainAt(ctx, anchor, wx, wz, hint, 0.0);
                    }
                    const Surface mid = wetSurface(*column, hasOcean, baseSea);
                    if (mid.owner == WetOwner::Dry) continue;
                    if (retainedFace && (mid.owner != WetOwner::RetainedSea || mid.height != top)) continue;
                    // A sloping channel can be wet at the face even when
                    // the elevations of its two centre intervals are disjoint.
                    const bool connectedChannel = channelFace && mid.owner == WetOwner::River;
                    if (!connectedChannel && std::min(mid.height, top) <= std::max(column->ground, bottom)) continue;
                }
                g.openFaces[idx] |= nb.face;
                g.openFaces[next] |= nb.reverse;
            }
        }
    }

    std::vector<FlowCell> queue;
    queue.reserve(size_t(n) * size_t(n));
    uint16_t body = 0;
    for (int z = 0; z < n; ++z) {
        for (int x = 0; x < n; ++x) {
            const size_t idx = indexOf(g, {x, z});
            if (g.medium[idx] == WaterMedium::Any || g.waterBody[idx] != 0) continue;
            g.waterBody[idx] = ++body;
            queue.assign(1, {x, z});
            for (size_t i = 0; i < queue.size(); ++i) {
                const FlowCell here = queue[i];
                for (const auto& nb : neighbors) {
                    if (!allows(g, here, nb.face)) continue;
                    const FlowCell there = here + nb.offset;
                    auto& label = g.waterBody[indexOf(g, there)];
                    if (label != 0) continue;
                    label = body;
                    queue.push_back(there);
                }
            }
        }
    }
}

} // namespace derivean::water
