#include "sphere/fn/SphereQuery.hpp"

#include "geometry/constant/Sphere.hpp"
#include "sphere/fn/IcoGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <unordered_map>

namespace derivean::sim {
namespace {

uint64_t edgePairKey(uint32_t a, uint32_t b) {
    const uint32_t lo = std::min(a, b), hi = std::max(a, b);
    return (uint64_t(lo) << 32) | uint64_t(hi);
}

// 1x Loop-style midpoint subdivision of the icosahedral mesh (~55 km visual vertices for L6) so zoomed-in
// coastlines, peninsulas, islands and contour lines follow organic terrain instead of 110 km straight edges.
void subdivideVisual(std::vector<Vec3>& verts, std::vector<std::array<uint32_t, 3>>& tris) {
    std::unordered_map<uint64_t, uint32_t> mid;
    mid.reserve(tris.size() * 2);
    const auto split = [&](uint32_t a, uint32_t b) -> uint32_t {
        const auto [it, inserted] = mid.emplace(edgePairKey(a, b), uint32_t(verts.size()));
        if (inserted) verts.push_back(normalized(verts[a] + verts[b]));
        return it->second;
    };
    std::vector<std::array<uint32_t, 3>> next;
    next.reserve(tris.size() * 4);
    for (const auto& t : tris) {
        const uint32_t m01 = split(t[0], t[1]);
        const uint32_t m12 = split(t[1], t[2]);
        const uint32_t m20 = split(t[2], t[0]);
        next.push_back({t[0], m01, m20});
        next.push_back({t[1], m12, m01});
        next.push_back({t[2], m20, m12});
        next.push_back({m01, m12, m20});
    }
    tris = std::move(next);
}

} // namespace

GlobeMeshData buildGlobeMesh(const SphereWorld& world) {
    const SpherePlanet& planet = world.planet;
    const IcoGrid& grid = *planet.grid;

    std::vector<Vec3> verts = grid.centre;
    std::vector<std::array<uint32_t, 3>> tris;
    tris.reserve(grid.triangles.size());
    for (const IcoTriangle& t : grid.triangles) {
        tris.push_back({uint32_t(t.v[0]), uint32_t(t.v[1]), uint32_t(t.v[2])});
    }
    // Subdivide once on L5/L6 so visual coastlines, contour lines and offshore islets match surface terrain cleanly!
    if (grid.level <= 6) subdivideVisual(verts, tris);

    const size_t n = verts.size();
    GlobeMeshData mesh;
    mesh.radius = PlanetRadius;
    mesh.seaLevel = planet.seaLevel;
    mesh.positions.resize(n * 3);
    mesh.elevations.resize(n);
    mesh.crust.resize(n);
    mesh.colors.resize(n * 3);
    mesh.indices.reserve(tris.size() * 3);

    const bool hasOcean = planet.surfaceWater > 0.0;
    int32_t hint = -1;
    for (size_t i = 0; i < n; ++i) {
        const Vec3 u = verts[i];
        const TriangleSample tri = locateTriangle(grid, u, hint);
        hint = tri.v[0];
        const SphereTerrainColumn col = sampleSphereTerrain(planet, u, &hint);
        const double elev = col.ground;

        mesh.positions[i * 3 + 0] = float(u.x);
        mesh.positions[i * 3 + 1] = float(u.y);
        mesh.positions[i * 3 + 2] = float(u.z);
        mesh.elevations[i] = float(elev);
        const double hf = tri.w[0] * (planet.felsic[size_t(tri.v[0])] / grid.area[size_t(tri.v[0])])
                        + tri.w[1] * (planet.felsic[size_t(tri.v[1])] / grid.area[size_t(tri.v[1])])
                        + tri.w[2] * (planet.felsic[size_t(tri.v[2])] / grid.area[size_t(tri.v[2])]);
        mesh.crust[i] = float(hf);

        const double above = hasOcean ? (elev - planet.seaLevel) : (elev + 4000.0);
        const double temp = sampleField(planet.temperature, tri);
        const double prec = sampleField(planet.precipitation, tri);
        const float magma = float(sampleField(planet.magmaShare, tri));

        float r = 0.24f, g = 0.38f, b = 0.18f;
        if (magma > 0.35f) {
            const float glow = std::clamp((magma - 0.35f) / 0.65f, 0.0f, 1.0f);
            r = 0.22f + 0.76f * glow;
            g = 0.06f + 0.36f * glow * glow;
            b = 0.04f + 0.06f * glow;
        } else if (!hasOcean) {
            r = 0.22f, g = 0.21f, b = 0.20f;
        } else if (temp < 269.0 || above > 2800.0) {
            r = 0.87f, g = 0.90f, b = 0.94f;
        } else {
            const float lush = float(std::clamp((prec - 0.55) / 1.25, 0.0, 1.0));
            const float arid = float(std::clamp((0.58 - prec) / 0.34, 0.0, 1.0));
            const float high = float(std::clamp(std::max(0.0, above) / 1800.0, 0.0, 1.0));
            const float rock = float(std::clamp((above - 1350.0) / 1400.0, 0.0, 1.0));
            float gr = 0.30f - 0.14f * lush;
            float gg = 0.43f - 0.05f * lush;
            float gb = 0.19f - 0.07f * lush;
            gr = gr * (1.0f - arid) + 0.72f * arid;
            gg = gg * (1.0f - arid) + 0.61f * arid;
            gb = gb * (1.0f - arid) + 0.39f * arid;
            const float rMix = std::clamp(0.20f * high + 0.72f * rock, 0.0f, 0.92f);
            r = gr * (1.0f - rMix) + 0.48f * rMix;
            g = gg * (1.0f - rMix) + 0.44f * rMix;
            b = gb * (1.0f - rMix) + 0.38f * rMix;
        }
        mesh.colors[i * 3 + 0] = r;
        mesh.colors[i * 3 + 1] = g;
        mesh.colors[i * 3 + 2] = b;
    }
    for (const auto& t : tris) {
        mesh.indices.push_back(t[0]);
        mesh.indices.push_back(t[1]);
        mesh.indices.push_back(t[2]);
    }
    return mesh;
}

} // namespace derivean::sim
