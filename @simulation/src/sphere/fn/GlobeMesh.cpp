// Cohesive 3D orbital globe vertex/normal/diagnostic/ocean-flow mesh builder on subdivided IcoGrid (~260 lines).
#include "sphere/fn/SphereQuery.hpp"

#include "core/fn/Noise.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SpherePlates.hpp"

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

GlobeMeshData buildGlobeMesh(const SphereWorld& world, Workers* workers) {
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
    mesh.normals.resize(n * 3);
    mesh.elevations.resize(n);
    mesh.ocean.resize(n);
    mesh.crust.resize(n);
    mesh.tectonics.resize(n * 2);
    mesh.diagnostics.resize(n * 4);
    mesh.oceanFlow.assign(n * 4, 0.0f);
    mesh.colors.resize(n * 3);
    mesh.indices.reserve(tris.size() * 3);

    std::vector<float> fineValley(n, 0.0f);
    std::vector<float> fineRidge(n, 0.0f);

    const std::vector<GlobalPlate> globalPlates = buildGlobalPlates(planet);
    const bool hasOcean = planet.surfaceWater > 0.0;
    const double globeFilter = (grid.level <= 6) ? 55000.0 : 28000.0;
    const auto sampleRange = [&](int begin, int end) {
        int32_t hint = -1;
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            const Vec3 u = verts[i];
            const TriangleSample tri = locateTriangle(grid, u, hint);
            hint = tri.v[0];
            const double macroElev = sampleField(planet.elevation, tri);
            // Match Nyquist filterMeters to the actual subdivided L6 vertex spacing (~55.75 km) for clean macro relief,
            // plus sample regional canyon/rift detail (~16 km) for inspector diagnostics so major continental rifts &
            // gorges are visible from orbit on the Holes/Ridges and Slope lenses.
            const SphereTerrainColumn col = sampleSphereTerrain(planet, u, &hint, globeFilter);
            const SphereTerrainColumn diagCol = sampleSphereTerrain(planet, u, &hint, 16000.0);
            const double elev = col.ground;

            mesh.positions[i * 3 + 0] = float(u.x);
            mesh.positions[i * 3 + 1] = float(u.y);
            mesh.positions[i * 3 + 2] = float(u.z);
            mesh.elevations[i] = float(elev);
            const bool isSeaVertex = hasOcean && col.oceanConnected && elev <= planet.seaLevel + 0.5;
            mesh.ocean[i] = isSeaVertex ? 1.0f : 0.0f;
            const double hf = tri.w[0] * (planet.felsic[size_t(tri.v[0])] / grid.area[size_t(tri.v[0])])
                            + tri.w[1] * (planet.felsic[size_t(tri.v[1])] / grid.area[size_t(tri.v[1])])
                            + tri.w[2] * (planet.felsic[size_t(tri.v[2])] / grid.area[size_t(tri.v[2])]);
            mesh.crust[i] = float(hf);
            // Closed global plate mosaic: continuous boundary distance (>= 0, 0 on fault) + kinematic kind [-1..+1].
            const PlateBoundarySample pb = sampleGlobalPlate(planet, globalPlates, u);
            mesh.tectonics[i * 2 + 0] = float(pb.margin);
            mesh.tectonics[i * 2 + 1] = float(pb.kind);

            const double above = hasOcean ? (elev - planet.seaLevel) : (elev + 4000.0);
            // On open ocean use coupled SST; on land use signed lapse-rated air temperature matching 3D terrain 1:1.
            const bool hasSst = isSeaVertex && planet.seaSurfaceTemp.size() == size_t(grid.cells);
            const double temp = hasSst
                ? sampleField(planet.seaSurfaceTemp, tri)
                : (sampleField(planet.temperature, tri) - 0.0065 * (elev - macroElev));
            const double precVar = 0.11 * gradientNoise3(planet.seed ^ 0x50524543ULL, u.x * 26.0, u.y * 26.0, u.z * 26.0)
                                 + 0.05 * gradientNoise3(planet.seed ^ 0x50524544ULL, u.x * 68.0, u.y * 68.0, u.z * 68.0);
            const double prec = std::clamp(sampleField(planet.precipitation, tri) + precVar, 0.03, 3.0);
            const float magma = float(sampleField(planet.magmaShare, tri));

            float r = 0.24f, g = 0.38f, b = 0.18f;
            if (magma > 0.35f) {
                const float glow = std::clamp((magma - 0.35f) / 0.65f, 0.0f, 1.0f);
                r = 0.22f + 0.76f * glow;
                g = 0.06f + 0.36f * glow * glow;
                b = 0.04f + 0.06f * glow;
            } else if (!hasOcean) {
                r = 0.22f, g = 0.21f, b = 0.20f;
            } else {
                const float bio = float(std::clamp(planet.state.landFlora, 0.0, 1.0));
                const bool drySubSea = !col.oceanConnected && above < -10.0;
                const float lush = float(std::clamp((prec - 0.40) / 1.10, 0.0, 1.0));
                const float arid = std::max(
                    drySubSea ? float(std::clamp((-above - 10.0) / 120.0, 0.0, 0.85)) : 0.0f,
                    float(std::clamp((0.44 - prec) / 0.28, 0.0, 1.0)) * float(std::clamp((temp - 274.0) / 15.0, 0.0, 1.0)));
                const float tundra = float(std::clamp((278.0 - temp) / 7.5, 0.0, 1.0));
                const float snow = drySubSea ? 0.0f : float(sphereSnowCover(temp, above, col.slope, prec));
                const float rock = std::max(
                    float(std::clamp((above - 1450.0) / 1300.0, 0.0, 1.0)),
                    float(std::clamp((std::max(col.slope, diagCol.slope) - 0.45) / 0.38, 0.0, 1.0)));
                // Pre-biosphere continents (landFlora == 0) are barren volcanic/crystalline rock & regolith, not green forests!
                const bool primordial = (col.basement == Basement::Primordial);
                const float bareR = primordial ? (0.19f - 0.04f * lush) : (0.38f - 0.08f * lush);
                const float bareG = primordial ? (0.18f - 0.04f * lush) : (0.34f - 0.07f * lush);
                const float bareB = primordial ? (0.17f - 0.03f * lush) : (0.29f - 0.06f * lush);
                const float vegR = 0.28f - 0.14f * lush;
                const float vegG = 0.42f - 0.05f * lush;
                const float vegB = 0.17f - 0.06f * lush;
                float gr = bareR * (1.0f - bio) + vegR * bio;
                float gg = bareG * (1.0f - bio) + vegG * bio;
                float gb = bareB * (1.0f - bio) + vegB * bio;
                const float aridMix = arid * (primordial ? 0.25f : (0.55f + 0.45f * bio));
                gr = gr * (1.0f - aridMix) + (drySubSea ? 0.68f : 0.72f) * aridMix;
                gg = gg * (1.0f - aridMix) + (drySubSea ? 0.47f : 0.59f) * aridMix;
                gb = gb * (1.0f - aridMix) + (drySubSea ? 0.32f : 0.37f) * aridMix;
                const float tundraMix = tundra * bio;
                gr = gr * (1.0f - tundraMix) + 0.43f * tundraMix;
                gg = gg * (1.0f - tundraMix) + 0.45f * tundraMix;
                gb = gb * (1.0f - tundraMix) + 0.38f * tundraMix;
                const float rMix = std::clamp(0.82f * rock, 0.0f, 0.88f);
                const float rockR = primordial ? 0.17f : 0.44f;
                const float rockG = primordial ? 0.16f : 0.40f;
                const float rockB = primordial ? 0.16f : 0.36f;
                r = gr * (1.0f - rMix) + rockR * rMix;
                g = gg * (1.0f - rMix) + rockG * rMix;
                b = gb * (1.0f - rMix) + rockB * rMix;
                r = r * (1.0f - snow) + 0.90f * snow;
                g = g * (1.0f - snow) + 0.93f * snow;
                b = b * (1.0f - snow) + 0.96f * snow;
            }
            mesh.colors[i * 3 + 0] = r;
            mesh.colors[i * 3 + 1] = g;
            mesh.colors[i * 3 + 2] = b;
            mesh.diagnostics[i * 4 + 0] = float(std::max(col.slope, diagCol.slope));
            mesh.diagnostics[i * 4 + 2] = float(temp - 273.15);
            mesh.diagnostics[i * 4 + 3] = float(prec);
            if (isSeaVertex) {
                const SurfaceFrame frame = geographicFrame(u);
                const Vec3 cur = (planet.oceanCurrent.size() == size_t(grid.cells))
                    ? (planet.oceanCurrent[size_t(tri.v[0])] * tri.w[0]
                     + planet.oceanCurrent[size_t(tri.v[1])] * tri.w[1]
                     + planet.oceanCurrent[size_t(tri.v[2])] * tri.w[2])
                    : Vec3{};
                const double ice = (planet.seaIce.size() == size_t(grid.cells))
                    ? std::clamp(sampleField(planet.seaIce, tri), 0.0, 1.0) : 0.0;
                const double upw = (planet.oceanUpwelling.size() == size_t(grid.cells))
                    ? sampleField(planet.oceanUpwelling, tri) * 86400.0 : 0.0;
                mesh.oceanFlow[i * 4 + 0] = float(dot(cur, frame.first));
                mesh.oceanFlow[i * 4 + 1] = float(dot(cur, frame.second));
                mesh.oceanFlow[i * 4 + 2] = float(ice);
                mesh.oceanFlow[i * 4 + 3] = float(upw);
            }
            fineValley[i] = float(std::max(col.valley, diagCol.valley));
            fineRidge[i] = float(std::max(col.ridge, diagCol.ridge));
        }
    };
    if (workers) {
        workers->parallelFor(int(n), sampleRange, 512);
    } else {
        sampleRange(0, int(n));
    }

    // Compute smooth area-weighted displaced surface normals AND multi-ring Topographic Position Index
    // (TPI = elev - 4-pass smoothed regional reference) so the globe inspector exposes every real hole,
    // canyon, rift graben, trench, and mountain crest WITHOUT artificial 1-ring L6 triangle-midpoint hexagons!
    std::vector<Vec3> disp(n);
    std::vector<Vec3> normAcc(n, Vec3{});
    std::vector<double> nbSlopeMax(n, 0.0);
    std::vector<uint32_t> nbCount(n, 0);
    for (size_t i = 0; i < n; ++i) {
        const double elev = double(mesh.elevations[i]);
        const bool isSea = mesh.ocean[i] > 0.5f;
        const double relElev = hasOcean ? (isSea ? 0.0 : (elev - planet.seaLevel)) : (elev + 4000.0);
        const double r = 1.0 + std::clamp(relElev / PlanetRadius, -0.002, 0.0028) * 5.0;
        disp[i] = verts[i] * r;
    }
    for (const auto& t : tris) {
        mesh.indices.push_back(t[0]);
        mesh.indices.push_back(t[1]);
        mesh.indices.push_back(t[2]);
        const Vec3 a = disp[t[0]], b = disp[t[1]], c = disp[t[2]];
        Vec3 fn = cross(b - a, c - a);
        if (dot(fn, a) < 0.0) fn = fn * -1.0;
        normAcc[t[0]] = normAcc[t[0]] + fn;
        normAcc[t[1]] = normAcc[t[1]] + fn;
        normAcc[t[2]] = normAcc[t[2]] + fn;

        const uint32_t edges[3][2] = {{t[0], t[1]}, {t[1], t[2]}, {t[2], t[0]}};
        for (const auto& e : edges) {
            const uint32_t u0 = e[0], u1 = e[1];
            const double dh = std::abs(double(mesh.elevations[u0]) - double(mesh.elevations[u1]));
            const double dist = std::max(1000.0, length(verts[u0] - verts[u1]) * PlanetRadius);
            const double edgeSlope = dh / dist;
            nbCount[u0] += 1;
            nbCount[u1] += 1;
            nbSlopeMax[u0] = std::max(nbSlopeMax[u0], edgeSlope);
            nbSlopeMax[u1] = std::max(nbSlopeMax[u1], edgeSlope);
        }
    }
    // 4-pass Jacobi smoothing builds a ~180 km regional reference elevation free of L6 midpoint/vertex kinks.
    std::vector<double> refElev(n);
    std::vector<double> refAcc(n, 0.0);
    for (size_t i = 0; i < n; ++i) refElev[i] = double(mesh.elevations[i]);
    for (int pass = 0; pass < 4; ++pass) {
        std::fill(refAcc.begin(), refAcc.end(), 0.0);
        for (const auto& t : tris) {
            const uint32_t edges[3][2] = {{t[0], t[1]}, {t[1], t[2]}, {t[2], t[0]}};
            for (const auto& e : edges) {
                refAcc[e[0]] += refElev[e[1]];
                refAcc[e[1]] += refElev[e[0]];
            }
        }
        for (size_t i = 0; i < n; ++i) {
            if (nbCount[i] > 0) refElev[i] = 0.25 * refElev[i] + 0.75 * (refAcc[i] / double(nbCount[i]));
        }
    }
    // 1-pass gentle vertex TPI smoothing removes residual single-vertex triangulation spikes while keeping canyons crisp.
    std::vector<double> rawTpi(n);
    for (size_t i = 0; i < n; ++i) {
        rawTpi[i] = (double(mesh.elevations[i]) - refElev[i]) - 240.0 * double(fineValley[i]) + 115.0 * double(fineRidge[i]);
    }
    std::fill(refAcc.begin(), refAcc.end(), 0.0);
    for (const auto& t : tris) {
        const uint32_t edges[3][2] = {{t[0], t[1]}, {t[1], t[2]}, {t[2], t[0]}};
        for (const auto& e : edges) {
            refAcc[e[0]] += rawTpi[e[1]];
            refAcc[e[1]] += rawTpi[e[0]];
        }
    }
    for (size_t i = 0; i < n; ++i) {
        const Vec3 sn = length(normAcc[i]) > 1e-12 ? normalized(normAcc[i]) : verts[i];
        mesh.normals[i * 3 + 0] = float(sn.x);
        mesh.normals[i * 3 + 1] = float(sn.y);
        mesh.normals[i * 3 + 2] = float(sn.z);

        // Combine analytic fine slope with regional mesh relief slope so mountain walls & escarpments read accurately.
        const double regionalSlope = nbSlopeMax[i] * 8.5;
        mesh.diagnostics[i * 4 + 0] = float(std::max(double(mesh.diagnostics[i * 4 + 0]), regionalSlope));
        const double smoothTpi = nbCount[i] > 0 ? (0.62 * rawTpi[i] + 0.38 * (refAcc[i] / double(nbCount[i]))) : rawTpi[i];
        mesh.diagnostics[i * 4 + 1] = float(smoothTpi);
    }
    return mesh;
}

} // namespace derivean::sim
