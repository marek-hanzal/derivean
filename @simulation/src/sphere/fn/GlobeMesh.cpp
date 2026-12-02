// Globe mesh assembly (368 lines). The mesh samples authoritative terrain and
// water before deriving diagnostics on the same render geometry.
#include "sphere/fn/SphereQuery.hpp"

#include "core/fn/Approx.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "material/constant/Materials.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereMarine.hpp"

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
// Records exact parent-triangle barycentric coordinates for each midpoint vertex so sampling skips locateTriangle.
void subdivideVisual(std::vector<Vec3>& verts, std::vector<std::array<uint32_t, 3>>& tris,
                     std::vector<TriangleSample>& samples) {
    std::unordered_map<uint64_t, uint32_t> mid;
    mid.reserve(tris.size() * 2);
    verts.reserve(verts.size() + tris.size() * 3 / 2);
    samples.reserve(samples.size() + tris.size() * 3 / 2);
    const auto split = [&](const std::array<uint32_t, 3>& t, int ia, int ib) -> uint32_t {
        const uint32_t a = t[ia], b = t[ib];
        const auto [it, inserted] = mid.emplace(edgePairKey(a, b), uint32_t(verts.size()));
        if (inserted) {
            verts.push_back(normalized(verts[a] + verts[b]));
            TriangleSample s{{int32_t(t[0]), int32_t(t[1]), int32_t(t[2])}, {0.0, 0.0, 0.0}};
            s.w[ia] = 0.5;
            s.w[ib] = 0.5;
            samples.push_back(s);
        }
        return it->second;
    };
    std::vector<std::array<uint32_t, 3>> next;
    next.reserve(tris.size() * 4);
    for (const auto& t : tris) {
        const uint32_t m01 = split(t, 0, 1);
        const uint32_t m12 = split(t, 1, 2);
        const uint32_t m20 = split(t, 2, 0);
        next.push_back({t[0], m01, m20});
        next.push_back({t[1], m12, m01});
        next.push_back({t[2], m20, m12});
        next.push_back({m01, m12, m20});
    }
    tris = std::move(next);
}

} // namespace

GlobeMeshData buildGlobeMesh(const SpherePlanet& planet, Workers* workers, bool subdivide) {
    const IcoGrid& grid = *planet.grid;

    std::vector<Vec3> verts = grid.centre;
    std::vector<std::array<uint32_t, 3>> tris;
    tris.reserve(grid.triangles.size());
    std::vector<TriangleSample> samples(size_t(grid.cells));
    std::vector<uint8_t> hasSample(size_t(grid.cells), 0);
    for (const IcoTriangle& t : grid.triangles) {
        tris.push_back({uint32_t(t.v[0]), uint32_t(t.v[1]), uint32_t(t.v[2])});
        for (int k = 0; k < 3; ++k) {
            const size_t vi = size_t(t.v[k]);
            if (!hasSample[vi]) {
                hasSample[vi] = 1;
                samples[vi] = {{t.v[0], t.v[1], t.v[2]},
                               {k == 0 ? 1.0 : 0.0, k == 1 ? 1.0 : 0.0, k == 2 ? 1.0 : 0.0}};
            }
        }
    }
    // Subdivide once on L5/L6 so visual coastlines, contour lines and offshore islets match surface terrain cleanly!
    const bool didSubdivide = subdivide && grid.level <= 6;
    if (didSubdivide) subdivideVisual(verts, tris, samples);

    const size_t n = verts.size();
    GlobeMeshData mesh;
    mesh.radius = PlanetRadius;
    mesh.seaLevel = planet.seaLevel;
    mesh.surfaceKelvin = planet.surfaceKelvin;
    mesh.positions.resize(n * 3);
    mesh.normals.resize(n * 3);
    mesh.elevations.resize(n);
    mesh.waterLevel.resize(n);
    mesh.crust.resize(n);
    mesh.tectonics.resize(n * 3);
    mesh.meltShare.resize(n);
    mesh.diagnostics.resize(n * 4);
    mesh.oceanFlow.assign(n * 4, 0.0f);
    mesh.colors.resize(n * 3);
    mesh.indices.resize(tris.size() * 3);

    std::vector<float> fineValley(n, 0.0f);
    std::vector<float> fineRidge(n, 0.0f);

    const double globeFilter = grid.meanSpacing * std::sqrt(double(grid.cells) / double(n));
    const auto parallel = [&](int count, const auto& fn, int grain = 512) {
        if (workers && count >= grain) {
            workers->parallelFor(count, fn, grain);
        } else {
            fn(0, count);
        }
    };
    parallel(int(n), [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            const Vec3 u = verts[i];
            const TriangleSample& tri = samples[i];
            const SphereTerrainColumn col = sampleSphereTerrain(planet, tri, u, globeFilter);
            const double elev = col.ground;

            mesh.positions[i * 3 + 0] = float(u.x);
            mesh.positions[i * 3 + 1] = float(u.y);
            mesh.positions[i * 3 + 2] = float(u.z);
            mesh.elevations[i] = float(elev);
            const double water = sphereWaterSurface(col);
            mesh.waterLevel[i] = float(water);
            const double marineHead = sphereMarineSurface(col);
            auto marine = tri;
            const bool marineSample = marineHead != DryWaterLevel && restrictMarineTriangle(planet, marineHead, marine);
            const double hf = tri.w[0] * (planet.felsic[size_t(tri.v[0])] / grid.area[size_t(tri.v[0])])
                            + tri.w[1] * (planet.felsic[size_t(tri.v[1])] / grid.area[size_t(tri.v[1])])
                            + tri.w[2] * (planet.felsic[size_t(tri.v[2])] / grid.area[size_t(tri.v[2])]);
            mesh.crust[i] = float(hf);
            const double divergence = sampleField(planet.divergence, tri);
            const double shear = sampleField(planet.shearRate, tri);
            // Rates in % per Myr. A zero crossing in volume change alone
            // can't appear as shear. The deviatoric field must dominate.
            mesh.tectonics[i * 3 + 0] = float(std::max(0.0, -divergence) * 1.0e8);
            mesh.tectonics[i * 3 + 1] = float(std::max(0.0, divergence) * 1.0e8);
            mesh.tectonics[i * 3 + 2] = float(std::max(0.0, shear - 0.5 * std::abs(divergence)) * 1.0e8);

            const bool hasSst = marineSample && planet.seaSurfaceTemp.size() == size_t(grid.cells);
            const double temp = hasSst ? sampleField(planet.seaSurfaceTemp, marine) : col.temperatureK;
            const double prec = col.precipitation;
            const double relief = std::max(1.0, col.slope * globeFilter);
            double lavaCover = 0.0;
            const bool lavaSurface = col.geologicalLavaM > 0.0 && voxelIsMolten(col.surface);
            if (lavaSurface) {
                for (int k = 0; k < 3; ++k) {
                    const size_t cell = size_t(tri.v[k]);
                    const auto& lava = planet.magmaticCrust[cell].lava;
                    const double moltenVolume = std::min(lava.volume, lava.enthalpy / (BasaltDensity * SilicateFusionJkg));
                    // Bound each cell's footprint before blending so a deep local lava pool
                    // cannot bleed 100% glow across cold neighbouring cells.
                    const double cover = std::clamp(moltenVolume / (grid.area[cell] * relief), 0.0, 1.0);
                    lavaCover += tri.w[k] * cover;
                }
            }
            const float magma = float(std::clamp(std::max(lavaCover, sampleField(planet.magmaShare, tri)), 0.0, 1.0));
            mesh.meltShare[i] = magma;
            const Material surface = lavaSurface ? col.preVolcanicSurface : col.surface;
            const auto& material = definitionOf(surface);
            uint32_t substrate = material.color;
            float coverage = 1.0f;
            if ((surface == Material::Gravel || surface == Material::Silt) && col.preVolcanicCoverM > 0.0) {
                // Vertical projected area of opaque grains (Johnson et al. 2006, Eq. 5, credits/rendering.md),
                // attenuated on steep mountain/canyon slopes where bedrock outcrops shed loose talus.
                constexpr double filling = SedimentDensity / (0.5 * (BasaltDensity + FelsicDensity));
                const double thickness = 1.5 * filling * col.preVolcanicCoverM / material.grainSize;
                const double slopeExpose = approx::exp(-col.slope / 0.030);
                coverage = float(-approx::expm1(-thickness) * slopeExpose);
                if (coverage < 1.0f) substrate = definitionOf(sphereBedrockAt(planet, col, u)).color;
            }
            const double aboveSea = (planet.surfaceWater > 0.0 && planet.seaLevel > -50000.0)
                ? (col.ground - planet.seaLevel) : 0.0;
            const float snow = (!marineSample && magma < 0.1f)
                ? float(sphereSnowCover(col.temperatureK, aboveSea, col.slope, col.precipitation))
                : 0.0f;
            const uint32_t snowRgb = definitionOf(Material::Snow).color;
            const uint32_t melt = definitionOf(Material::Magma).color;
            for (int channel = 0; channel < 3; ++channel) {
                const int shift = 16 - 8 * channel;
                const float rockColor = float((substrate >> shift) & 0xff) / 255.0f;
                const float coverColor = float((material.color >> shift) & 0xff) / 255.0f;
                const float dryColor = std::lerp(rockColor, coverColor, coverage);
                const float snowColor = float((snowRgb >> shift) & 0xff) / 255.0f;
                const float solidColor = std::lerp(dryColor, snowColor, snow);
                const float meltColor = float((melt >> shift) & 0xff) / 255.0f;
                mesh.colors[i * 3 + channel] = std::lerp(solidColor, meltColor, magma);
            }
            mesh.diagnostics[i * 4 + 0] = float(col.slope);
            mesh.diagnostics[i * 4 + 2] = float(temp - 273.15);
            mesh.diagnostics[i * 4 + 3] = float(prec);
            if (marineSample) {
                const SurfaceFrame frame = geographicFrame(u);
                const Vec3 cur = (planet.oceanCurrent.size() == size_t(grid.cells))
                    ? (planet.oceanCurrent[size_t(marine.v[0])] * marine.w[0]
                     + planet.oceanCurrent[size_t(marine.v[1])] * marine.w[1]
                     + planet.oceanCurrent[size_t(marine.v[2])] * marine.w[2])
                    : Vec3{};
                const double ice = (planet.seaIce.size() == size_t(grid.cells))
                    ? std::clamp(sampleField(planet.seaIce, marine), 0.0, 1.0) : 0.0;
                const double upw = (planet.oceanUpwelling.size() == size_t(grid.cells))
                    ? sampleField(planet.oceanUpwelling, marine) * 86400.0 : 0.0;
                mesh.oceanFlow[i * 4 + 0] = float(dot(cur, frame.first));
                mesh.oceanFlow[i * 4 + 1] = float(dot(cur, frame.second));
                mesh.oceanFlow[i * 4 + 2] = float(ice);
                mesh.oceanFlow[i * 4 + 3] = float(upw);
            }
            fineValley[i] = float(col.valley);
            fineRidge[i] = float(col.ridge);
        }
    }, 512);

    // Compute smooth area-weighted displaced surface normals AND multi-ring Topographic Position Index
    // (TPI = elev - 4-pass smoothed regional reference) so the globe inspector exposes every real hole,
    // canyon, rift graben, trench, and mountain crest WITHOUT artificial 1-ring L6 triangle-midpoint hexagons!
    std::vector<Vec3> disp(n);
    parallel(int(n), [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            const double elev = double(mesh.elevations[i]);
            // Match the exaggerated globe projection used by GlobeMesh.vert.slang.
            const double relElev = std::max(elev, double(mesh.waterLevel[i])) + 4000.0;
            const double r = 1.0 + std::clamp(relElev / PlanetRadius, -0.002, 0.0028) * 5.0;
            disp[i] = verts[i] * r;
        }
    }, 2048);

    const size_t faceCount = tris.size();
    std::vector<Vec3> faceNorm(faceCount);
    parallel(int(faceCount), [&](int begin, int end) {
        for (int fi = begin; fi < end; ++fi) {
            const size_t f = size_t(fi);
            const auto& t = tris[f];
            mesh.indices[f * 3 + 0] = t[0];
            mesh.indices[f * 3 + 1] = t[1];
            mesh.indices[f * 3 + 2] = t[2];
            const Vec3 a = disp[t[0]], b = disp[t[1]], c = disp[t[2]];
            Vec3 fn = cross(b - a, c - a);
            if (dot(fn, a) < 0.0) fn = fn * -1.0;
            faceNorm[f] = fn;
        }
    }, 2048);

    // Build vertex -> incident-triangle CSR once so vertex normal gather, slope max, and
    // Jacobi smoothing all run in parallel with zero write contention.
    std::vector<uint32_t> triHead(n + 1, 0);
    for (const auto& t : tris) {
        ++triHead[t[0] + 1];
        ++triHead[t[1] + 1];
        ++triHead[t[2] + 1];
    }
    for (size_t i = 0; i < n; ++i) triHead[i + 1] += triHead[i];
    std::vector<uint32_t> triCursor(triHead.begin(), triHead.begin() + ptrdiff_t(n));
    std::vector<uint32_t> triList(faceCount * 3);
    for (size_t f = 0; f < faceCount; ++f) {
        const auto& t = tris[f];
        triList[triCursor[t[0]]++] = uint32_t(f);
        triList[triCursor[t[1]]++] = uint32_t(f);
        triList[triCursor[t[2]]++] = uint32_t(f);
    }

    std::vector<Vec3> normAcc(n);
    std::vector<double> nbSlopeMax(n, 0.0);
    std::vector<std::array<uint32_t, 6>> nbVert(n);
    std::vector<uint8_t> nbDeg(n, 0);
    std::vector<double> refElev(n);
    parallel(int(n), [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            refElev[i] = double(mesh.elevations[i]);
            Vec3 na{};
            uint8_t deg = 0;
            std::array<uint32_t, 6> nbs{};
            const uint32_t tb = triHead[i], te = triHead[i + 1];
            for (uint32_t p = tb; p < te; ++p) {
                const uint32_t f = triList[p];
                na = na + faceNorm[f];
                const auto& t = tris[f];
                for (int k = 0; k < 3; ++k) {
                    const uint32_t v = t[k];
                    if (v == uint32_t(i)) continue;
                    bool seen = false;
                    for (uint8_t j = 0; j < deg; ++j) {
                        if (nbs[j] == v) { seen = true; break; }
                    }
                    if (!seen && deg < 6) nbs[deg++] = v;
                }
            }
            normAcc[i] = na;
            nbVert[i] = nbs;
            nbDeg[i] = deg;
            double sMax = 0.0;
            const double hi = double(mesh.elevations[i]);
            const Vec3 vi = verts[i];
            for (uint8_t j = 0; j < deg; ++j) {
                const uint32_t u1 = nbs[j];
                const double dh = std::abs(hi - double(mesh.elevations[u1]));
                const double dist = std::max(1000.0, length(vi - verts[u1]) * PlanetRadius);
                sMax = std::max(sMax, dh / dist);
            }
            nbSlopeMax[i] = sMax;
        }
    }, 2048);

    // 4-pass Jacobi smoothing builds a ~180 km regional reference elevation free of L6 midpoint/vertex kinks.
    std::vector<double> refNext(n);
    for (int pass = 0; pass < 4; ++pass) {
        parallel(int(n), [&](int begin, int end) {
            for (int idx = begin; idx < end; ++idx) {
                const size_t i = size_t(idx);
                const uint8_t deg = nbDeg[i];
                if (deg == 0) {
                    refNext[i] = refElev[i];
                    continue;
                }
                double sum = 0.0;
                const auto& nbs = nbVert[i];
                for (uint8_t j = 0; j < deg; ++j) sum += refElev[nbs[j]];
                refNext[i] = 0.25 * refElev[i] + 0.75 * (sum / double(deg));
            }
        }, 2048);
        refElev.swap(refNext);
    }

    // 1-pass gentle vertex TPI smoothing removes residual single-vertex triangulation spikes while keeping canyons crisp.
    std::vector<double> rawTpi(n);
    parallel(int(n), [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            rawTpi[i] = (double(mesh.elevations[i]) - refElev[i])
                      - 240.0 * double(fineValley[i]) + 115.0 * double(fineRidge[i]);
        }
    }, 2048);

    parallel(int(n), [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            const Vec3 sn = length(normAcc[i]) > 1e-12 ? normalized(normAcc[i]) : verts[i];
            mesh.normals[i * 3 + 0] = float(sn.x);
            mesh.normals[i * 3 + 1] = float(sn.y);
            mesh.normals[i * 3 + 2] = float(sn.z);

            // Combine analytic fine slope with regional mesh relief slope so mountain walls & escarpments read accurately.
            const double regionalSlope = nbSlopeMax[i] * 8.5;
            mesh.diagnostics[i * 4 + 0] = float(std::max(double(mesh.diagnostics[i * 4 + 0]), regionalSlope));
            const uint8_t deg = nbDeg[i];
            double smoothTpi = rawTpi[i];
            if (deg > 0) {
                double sum = 0.0;
                const auto& nbs = nbVert[i];
                for (uint8_t j = 0; j < deg; ++j) sum += rawTpi[nbs[j]];
                smoothTpi = 0.62 * rawTpi[i] + 0.38 * (sum / double(deg));
            }
            mesh.diagnostics[i * 4 + 1] = float(smoothTpi);
        }
    }, 2048);
    return mesh;
}

GlobeMeshData buildGlobeMesh(const SphereWorld& world, Workers* workers) {
    return buildGlobeMesh(world.planet, workers, true);
}

} // namespace derivean::sim
