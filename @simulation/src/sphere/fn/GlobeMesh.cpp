// Globe mesh assembly (582 lines). The mesh samples authoritative terrain and
// water before deriving diagnostics on the same render geometry.
#include "mantle/constant/Mantle.hpp"
#include "sphere/fn/SphereQuery.hpp"

#include "core/fn/Approx.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "material/constant/Materials.hpp"
#include "petrology/constant/Crust.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "ocean/fn/Marine.hpp"
#include "terrain/fn/Terrain.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <memory>
#include <mutex>
#include <unordered_map>

namespace derivean::sim {
namespace {

struct GlobeTopology {
    int32_t coarseCells{};
    size_t coarseTris{};
    size_t coarseEdges{};
    geometry::Vec3 firstCentre{};
    geometry::Vec3 lastCentre{};
    std::vector<geometry::Vec3> verts;
    std::vector<std::array<uint32_t, 3>> tris;
    std::vector<uint32_t> indices;
    std::vector<grid::TriangleSample> samples;
    std::vector<int32_t> coarseFace;
    std::vector<uint32_t> triHead;
    std::vector<uint32_t> triList;
    std::vector<std::array<uint32_t, 6>> nbVert;
    std::vector<std::array<float, 6>> nbInvDist;
    std::vector<uint8_t> nbDeg;
};

uint64_t edgePairKey(uint32_t a, uint32_t b) {
    const uint32_t lo = std::min(a, b), hi = std::max(a, b);
    return (uint64_t(lo) << 32) | uint64_t(hi);
}

int32_t findEdgeBetween(const grid::IcoGrid& grid, int32_t a, int32_t b) {
    const uint8_t deg = grid.degree[size_t(a)];
    for (uint8_t k = 0; k < deg; ++k) {
        if (grid.neighbors[size_t(a)][k] == b) return grid.cellEdges[size_t(a)][k];
    }
    return -1;
}

std::shared_ptr<const GlobeTopology> buildGlobeTopology(const grid::IcoGrid& grid, int subdivideSteps) {
    auto topo = std::make_shared<GlobeTopology>();
    topo->coarseCells = grid.cells;
    topo->coarseTris = grid.triangles.size();
    topo->coarseEdges = grid.edges.size();
    if (!grid.centre.empty()) {
        topo->firstCentre = grid.centre.front();
        topo->lastCentre = grid.centre.back();
    }

    topo->verts = grid.centre;
    topo->samples.resize(size_t(grid.cells));
    topo->coarseFace.assign(size_t(grid.cells), -1);
    std::vector<double> coeffSum(size_t(grid.cells), 1.0);
    std::vector<int32_t> triCoarseFace;
    std::vector<uint8_t> hasSample(size_t(grid.cells), 0);
    for (size_t f = 0; f < grid.triangles.size(); ++f) {
        const grid::IcoTriangle& t = grid.triangles[f];
        for (int k = 0; k < 3; ++k) {
            const size_t vi = size_t(t.v[k]);
            if (!hasSample[vi]) {
                hasSample[vi] = 1;
                topo->samples[vi] = {{t.v[0], t.v[1], t.v[2]},
                                     {k == 0 ? 1.0 : 0.0, k == 1 ? 1.0 : 0.0, k == 2 ? 1.0 : 0.0}};
                topo->coarseFace[vi] = int32_t(f);
            }
        }
    }

    if (subdivideSteps <= 0) {
        topo->tris.reserve(grid.triangles.size());
        for (const grid::IcoTriangle& t : grid.triangles)
            topo->tris.push_back({uint32_t(t.v[0]), uint32_t(t.v[1]), uint32_t(t.v[2])});
    } else if (grid.cellEdges.size() == size_t(grid.cells)
               && grid.degree.size() == size_t(grid.cells)
               && grid.neighbors.size() == size_t(grid.cells)
               && !grid.edges.empty()) {
        // Direct O(E + F) edge-indexed 1x midpoint subdivision (zero hash map allocations).
        const size_t baseVerts = size_t(grid.cells);
        const size_t edgeCount = grid.edges.size();
        topo->verts.resize(baseVerts + edgeCount);
        topo->samples.resize(baseVerts + edgeCount);
        topo->coarseFace.resize(baseVerts + edgeCount, -1);
        coeffSum.resize(baseVerts + edgeCount, 1.0);
        for (size_t ei = 0; ei < edgeCount; ++ei) {
            const grid::IcoEdge& e = grid.edges[ei];
            const size_t mv = baseVerts + ei;
            const geometry::Vec3 chord = grid.centre[size_t(e.left)] + grid.centre[size_t(e.right)];
            const double norm = length(chord);
            topo->verts[mv] = chord * (1.0 / norm);
            coeffSum[mv] = 2.0 / norm;
            const int32_t f = e.triA;
            assert(f >= 0 && size_t(f) < grid.triangles.size());
            topo->coarseFace[mv] = f;
            const grid::IcoTriangle& t = grid.triangles[size_t(f)];
            grid::TriangleSample s{{t.v[0], t.v[1], t.v[2]}, {0.0, 0.0, 0.0}};
            for (int k = 0; k < 3; ++k) {
                if (t.v[k] == e.left || t.v[k] == e.right) s.w[k] = 0.5;
            }
            topo->samples[mv] = s;
        }
        topo->tris.reserve(grid.triangles.size() * 4);
        if (subdivideSteps >= 2) triCoarseFace.reserve(grid.triangles.size() * 4);
        for (size_t f = 0; f < grid.triangles.size(); ++f) {
            const grid::IcoTriangle& t = grid.triangles[f];
            const uint32_t v0 = uint32_t(t.v[0]), v1 = uint32_t(t.v[1]), v2 = uint32_t(t.v[2]);
            const int32_t e01 = findEdgeBetween(grid, t.v[0], t.v[1]);
            const int32_t e12 = findEdgeBetween(grid, t.v[1], t.v[2]);
            const int32_t e20 = findEdgeBetween(grid, t.v[2], t.v[0]);
            assert(e01 >= 0 && e12 >= 0 && e20 >= 0);
            const uint32_t m01 = uint32_t(baseVerts) + uint32_t(e01);
            const uint32_t m12 = uint32_t(baseVerts) + uint32_t(e12);
            const uint32_t m20 = uint32_t(baseVerts) + uint32_t(e20);
            topo->tris.push_back({v0, m01, m20});
            topo->tris.push_back({v1, m12, m01});
            topo->tris.push_back({v2, m20, m12});
            topo->tris.push_back({m01, m12, m20});
            if (subdivideSteps >= 2) {
                for (int c = 0; c < 4; ++c) triCoarseFace.push_back(int32_t(f));
            }
        }
    } else {
        std::unordered_map<uint64_t, uint32_t> mid;
        mid.reserve(grid.triangles.size() * 2);
        topo->verts.reserve(topo->verts.size() + grid.triangles.size() * 3 / 2);
        topo->samples.reserve(topo->samples.size() + grid.triangles.size() * 3 / 2);
        topo->coarseFace.reserve(topo->coarseFace.size() + grid.triangles.size() * 3 / 2);
        coeffSum.reserve(coeffSum.size() + grid.triangles.size() * 3 / 2);
        topo->tris.reserve(grid.triangles.size() * 4);
        if (subdivideSteps >= 2) triCoarseFace.reserve(grid.triangles.size() * 4);
        const auto split = [&](const grid::IcoTriangle& t, int32_t f, int ia, int ib) -> uint32_t {
            const uint32_t a = uint32_t(t.v[ia]), b = uint32_t(t.v[ib]);
            const auto [it, inserted] = mid.emplace(edgePairKey(a, b), uint32_t(topo->verts.size()));
            if (inserted) {
                const geometry::Vec3 chord = topo->verts[a] + topo->verts[b];
                const double norm = length(chord);
                topo->verts.push_back(chord * (1.0 / norm));
                coeffSum.push_back(2.0 / norm);
                grid::TriangleSample s{{t.v[0], t.v[1], t.v[2]}, {0.0, 0.0, 0.0}};
                s.w[ia] = 0.5;
                s.w[ib] = 0.5;
                topo->samples.push_back(s);
                topo->coarseFace.push_back(f);
            }
            return it->second;
        };
        for (size_t f = 0; f < grid.triangles.size(); ++f) {
            const grid::IcoTriangle& t = grid.triangles[f];
            const uint32_t v0 = uint32_t(t.v[0]), v1 = uint32_t(t.v[1]), v2 = uint32_t(t.v[2]);
            const uint32_t m01 = split(t, int32_t(f), 0, 1);
            const uint32_t m12 = split(t, int32_t(f), 1, 2);
            const uint32_t m20 = split(t, int32_t(f), 2, 0);
            topo->tris.push_back({v0, m01, m20});
            topo->tris.push_back({v1, m12, m01});
            topo->tris.push_back({v2, m20, m12});
            topo->tris.push_back({m01, m12, m20});
            if (subdivideSteps >= 2) {
                for (int c = 0; c < 4; ++c) triCoarseFace.push_back(int32_t(f));
            }
        }
    }

    if (subdivideSteps >= 2) {
        // Second midpoint subdivision preserves exact spherical homogeneous barycentrics on
        // each coarse face so vertices align 1:1 with SphereDetailGrid (55.8 km at L5).
        const size_t parentTris = topo->tris.size();
        const size_t estEdges = parentTris * 3 / 2;
        std::unordered_map<uint64_t, uint32_t> mid;
        mid.reserve(estEdges + estEdges / 4);
        topo->verts.reserve(topo->verts.size() + estEdges);
        topo->samples.reserve(topo->samples.size() + estEdges);
        topo->coarseFace.reserve(topo->coarseFace.size() + estEdges);
        coeffSum.reserve(coeffSum.size() + estEdges);
        std::vector<std::array<uint32_t, 3>> nextTris;
        nextTris.reserve(parentTris * 4);
        const auto addHomog = [&](uint32_t v, const std::array<int32_t, 3>& orig, std::array<double, 3>& c) {
            const grid::TriangleSample& s = topo->samples[v];
            const double cs = coeffSum[v];
            for (int k = 0; k < 3; ++k) {
                if (s.w[k] == 0.0) continue;
                for (int j = 0; j < 3; ++j) {
                    if (orig[j] == s.v[k]) {
                        c[j] += s.w[k] * cs;
                        break;
                    }
                }
            }
        };
        const auto split2 = [&](uint32_t a, uint32_t b, int32_t cf) -> uint32_t {
            const auto [it, inserted] = mid.emplace(edgePairKey(a, b), uint32_t(topo->verts.size()));
            if (inserted) {
                const geometry::Vec3 chord = topo->verts[a] + topo->verts[b];
                const double norm = length(chord);
                topo->verts.push_back(chord * (1.0 / norm));
                const auto& orig = grid.triangles[size_t(cf)].v;
                std::array<double, 3> c{0.0, 0.0, 0.0};
                addHomog(a, orig, c);
                addHomog(b, orig, c);
                const double sum = c[0] + c[1] + c[2];
                coeffSum.push_back(sum / norm);
                const double w1 = c[1] / sum;
                const double w2 = c[0] == 0.0 ? (1.0 - w1) : (c[2] / sum);
                const double w0 = std::max(0.0, 1.0 - (w1 + w2));
                topo->samples.push_back({orig, {w0, w1, w2}});
                topo->coarseFace.push_back(cf);
            }
            return it->second;
        };
        for (size_t f = 0; f < parentTris; ++f) {
            const auto [v0, v1, v2] = topo->tris[f];
            const int32_t cf = triCoarseFace[f];
            const uint32_t m01 = split2(v0, v1, cf);
            const uint32_t m12 = split2(v1, v2, cf);
            const uint32_t m20 = split2(v2, v0, cf);
            nextTris.push_back({v0, m01, m20});
            nextTris.push_back({v1, m12, m01});
            nextTris.push_back({v2, m20, m12});
            nextTris.push_back({m01, m12, m20});
        }
        topo->tris.swap(nextTris);
    }

    const size_t n = topo->verts.size();
    const size_t faceCount = topo->tris.size();
    topo->indices.resize(faceCount * 3);
    topo->triHead.assign(n + 1, 0);
    for (size_t f = 0; f < faceCount; ++f) {
        const auto& t = topo->tris[f];
        topo->indices[f * 3 + 0] = t[0];
        topo->indices[f * 3 + 1] = t[1];
        topo->indices[f * 3 + 2] = t[2];
        ++topo->triHead[t[0] + 1];
        ++topo->triHead[t[1] + 1];
        ++topo->triHead[t[2] + 1];
    }
    for (size_t i = 0; i < n; ++i) topo->triHead[i + 1] += topo->triHead[i];
    std::vector<uint32_t> triCursor(topo->triHead.begin(), topo->triHead.begin() + ptrdiff_t(n));
    topo->triList.resize(faceCount * 3);
    for (size_t f = 0; f < faceCount; ++f) {
        const auto& t = topo->tris[f];
        topo->triList[triCursor[t[0]]++] = uint32_t(f);
        topo->triList[triCursor[t[1]]++] = uint32_t(f);
        topo->triList[triCursor[t[2]]++] = uint32_t(f);
    }

    topo->nbVert.resize(n);
    topo->nbInvDist.resize(n);
    topo->nbDeg.assign(n, 0);
    for (size_t i = 0; i < n; ++i) {
        uint8_t deg = 0;
        std::array<uint32_t, 6> nbs{};
        const uint32_t tb = topo->triHead[i], te = topo->triHead[i + 1];
        for (uint32_t p = tb; p < te; ++p) {
            const auto& t = topo->tris[topo->triList[p]];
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
        topo->nbVert[i] = nbs;
        topo->nbDeg[i] = deg;
        const geometry::Vec3 vi = topo->verts[i];
        std::array<float, 6> invD{};
        for (uint8_t j = 0; j < deg; ++j) {
            const double dist = std::max(1000.0, length(vi - topo->verts[nbs[j]]) * geometry::PlanetRadius);
            invD[j] = float(1.0 / dist);
        }
        topo->nbInvDist[i] = invD;
    }
    return topo;
}

std::shared_ptr<const GlobeTopology> cachedGlobeTopology(const grid::IcoGrid& grid, int subdivideSteps) {
    assert(subdivideSteps >= 0 && subdivideSteps <= 2);
    if (grid.level >= 0 && grid.level <= 7 && !grid.centre.empty()) {
        const size_t scale = size_t(1) << (2 * grid.level);
        const bool isStandardIco = grid.cells == int32_t(10 * scale + 2)
            && grid.triangles.size() == 20 * scale
            && grid.edges.size() == 30 * scale;
        if (!isStandardIco) return buildGlobeTopology(grid, subdivideSteps);
        static std::mutex cacheMutex;
        static std::array<std::shared_ptr<const GlobeTopology>, 24> cache;
        const size_t slot = size_t(grid.level * 3 + subdivideSteps);
        std::lock_guard<std::mutex> lock(cacheMutex);
        auto& entry = cache[slot];
        if (entry && entry->coarseCells == grid.cells && entry->coarseTris == grid.triangles.size()
            && entry->coarseEdges == grid.edges.size()
            && entry->firstCentre.x == grid.centre.front().x
            && entry->firstCentre.y == grid.centre.front().y
            && entry->firstCentre.z == grid.centre.front().z
            && entry->lastCentre.x == grid.centre.back().x
            && entry->lastCentre.y == grid.centre.back().y
            && entry->lastCentre.z == grid.centre.back().z) {
            return entry;
        }
        auto built = buildGlobeTopology(grid, subdivideSteps);
        entry = built;
        return built;
    }
    return buildGlobeTopology(grid, subdivideSteps);
}

} // namespace

GlobeMeshData buildGlobeMesh(const planet::Planet& planet, core::Workers* workers, bool subdivide) {
    const grid::IcoGrid& grid = *planet.grid;

    // Authoritative L5 (~223 km) subdivides 2x -> ~55.8 km (1:1 vertex-aligned with SphereDetailGrid),
    // L6 (~112 km) subdivides 1x -> ~55.8 km, and L7+ renders without extra subdivision.
    const int subdivideSteps = !subdivide ? 0 : (grid.level <= 5 ? 2 : (grid.level == 6 ? 1 : 0));
    const auto topoPtr = cachedGlobeTopology(grid, subdivideSteps);
    const GlobeTopology& topo = *topoPtr;
    const auto& verts = topo.verts;
    const auto& tris = topo.tris;
    const auto& samples = topo.samples;

    const size_t n = verts.size();
    GlobeMeshData mesh;
    mesh.radius = geometry::PlanetRadius;
    mesh.seaLevel = planet.ocean.seaLevel;
    mesh.surfaceKelvin = planet.climate.surfaceKelvin;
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
    mesh.indices = topo.indices;

    std::vector<float> fineValley(n, 0.0f);
    std::vector<float> fineRidge(n, 0.0f);

    // Vertex spacing of the rendered globe mesh; passing Nyquist half-spacing (0.5 * meshSpacing)
    // surfaces SphereDetailGrid relief at full strength when 2x-subdivided (1:1 vertex-aligned)
    // while culling sub-Nyquist landform relief on unsubdivided preview or coarser meshes.
    const double meshSpacing = grid.meanSpacing * std::sqrt(double(grid.cells) / double(n));
    const double globeFilter = 0.5 * meshSpacing;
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
            const geometry::Vec3 u = verts[i];
            const grid::TriangleSample& tri = samples[i];
            const terrain::TerrainColumn col = terrain::sampleTerrain(planet, tri, u, globeFilter, topo.coarseFace[i]);
            const double elev = col.ground;

            mesh.positions[i * 3 + 0] = float(u.x);
            mesh.positions[i * 3 + 1] = float(u.y);
            mesh.positions[i * 3 + 2] = float(u.z);
            mesh.elevations[i] = float(elev);
            const double water = terrain::waterSurface(col);
            mesh.waterLevel[i] = float(water);
            const double marineHead = terrain::marineSurface(col);
            auto marine = tri;
            const bool marineSample = marineHead != ocean::DryWaterLevel && ocean::restrictMarineTriangle(planet, marineHead, marine);
            const double hf = tri.w[0] * (planet.crust.felsic[size_t(tri.v[0])] / grid.area[size_t(tri.v[0])])
                            + tri.w[1] * (planet.crust.felsic[size_t(tri.v[1])] / grid.area[size_t(tri.v[1])])
                            + tri.w[2] * (planet.crust.felsic[size_t(tri.v[2])] / grid.area[size_t(tri.v[2])]);
            mesh.crust[i] = float(hf);
            const double divergence = planet.lid.divergence.size() == size_t(grid.cells) ? grid::sampleField(planet.lid.divergence, tri) : 0.0;
            const double shear = planet.lid.shearRate.size() == size_t(grid.cells) ? grid::sampleField(planet.lid.shearRate, tri) : 0.0;
            // Rates in % per Myr. A zero crossing in volume change alone
            // can't appear as shear. The deviatoric field must dominate.
            mesh.tectonics[i * 3 + 0] = float(std::max(0.0, -divergence) * 1.0e8);
            mesh.tectonics[i * 3 + 1] = float(std::max(0.0, divergence) * 1.0e8);
            mesh.tectonics[i * 3 + 2] = float(std::max(0.0, shear - 0.5 * std::abs(divergence)) * 1.0e8);

            const bool hasSst = marineSample && planet.ocean.seaSurfaceTemp.size() == size_t(grid.cells);
            const double temp = hasSst ? grid::sampleField(planet.ocean.seaSurfaceTemp, marine) : col.temperatureK;
            const double prec = col.precipitation;
            const double relief = std::max(1.0, col.slope * meshSpacing);
            double lavaCover = 0.0;
            const bool lavaSurface = col.geologicalLavaM > 0.0 && material::voxelIsMolten(col.surface);
            if (lavaSurface) {
                for (int k = 0; k < 3; ++k) {
                    const size_t cell = size_t(tri.v[k]);
                    const auto& lava = planet.crust.magmaticCrust[cell].lava;
                    const double moltenVolume = std::min(lava.volume, lava.enthalpy / (petrology::BasaltDensity * mantle::SilicateFusionJkg));
                    // Bound each cell's footprint before blending so a deep local lava pool
                    // cannot bleed 100% glow across cold neighbouring cells.
                    const double cover = std::clamp(moltenVolume / (grid.area[cell] * relief), 0.0, 1.0);
                    lavaCover += tri.w[k] * cover;
                }
            }
            const float magma = float(std::clamp(std::max(lavaCover, grid::sampleField(planet.crust.magmaShare, tri)), 0.0, 1.0));
            mesh.meltShare[i] = magma;
            const material::Material surface = lavaSurface ? col.preVolcanicSurface : col.surface;
            const auto& material = material::definitionOf(surface);
            uint32_t substrate = material.color;
            float coverage = 1.0f;
            if ((surface == material::Material::Gravel || surface == material::Material::Silt) && col.preVolcanicCoverM > 0.0) {
                // Vertical projected area of opaque grains (Johnson et al. 2006, Eq. 5, credits/rendering.md),
                // attenuated on steep mountain/canyon slopes where bedrock outcrops shed loose talus.
                constexpr double filling = petrology::SedimentDensity / (0.5 * (petrology::BasaltDensity + petrology::FelsicDensity));
                const double thickness = 1.5 * filling * col.preVolcanicCoverM / material.grainSize;
                const double slopeExpose = core::approx::exp(-col.slope / 0.030);
                coverage = float(-core::approx::expm1(-thickness) * slopeExpose);
                if (coverage < 1.0f) substrate = material::definitionOf(terrain::bedrockAt(planet, col, u)).color;
            }
            const double aboveSea = (planet.ocean.surfaceWater > 0.0 && planet.ocean.seaLevel > -50000.0)
                ? (col.ground - planet.ocean.seaLevel) : 0.0;
            const float snow = (!marineSample && magma < 0.1f)
                ? float(terrain::snowCover(col.temperatureK, aboveSea, col.slope, col.precipitation))
                : 0.0f;
            const uint32_t snowRgb = material::definitionOf(material::Material::Snow).color;
            const uint32_t melt = material::definitionOf(material::Material::Magma).color;
            for (int channel = 0; channel < 3; ++channel) {
                const int shift = 16 - 8 * channel;
                const float rockColor = float((substrate >> shift) & 0xff) / 255.0f;
                const float coverColor = float((material.color >> shift) & 0xff) / 255.0f;
                const float dryColor = std::fma(coverage, coverColor - rockColor, rockColor);
                const float snowColor = float((snowRgb >> shift) & 0xff) / 255.0f;
                const float solidColor = std::fma(snow, snowColor - dryColor, dryColor);
                const float meltColor = float((melt >> shift) & 0xff) / 255.0f;
                mesh.colors[i * 3 + channel] = std::fma(magma, meltColor - solidColor, solidColor);
            }
            mesh.diagnostics[i * 4 + 0] = float(col.slope);
            mesh.diagnostics[i * 4 + 2] = float(temp - 273.15);
            mesh.diagnostics[i * 4 + 3] = float(prec);
            if (marineSample) {
                const geometry::SurfaceFrame frame = geometry::geographicFrame(u);
                const geometry::Vec3 cur = (planet.ocean.oceanCurrent.size() == size_t(grid.cells))
                    ? (planet.ocean.oceanCurrent[size_t(marine.v[0])] * marine.w[0]
                     + planet.ocean.oceanCurrent[size_t(marine.v[1])] * marine.w[1]
                     + planet.ocean.oceanCurrent[size_t(marine.v[2])] * marine.w[2])
                    : geometry::Vec3{};
                const double ice = (planet.ocean.seaIce.size() == size_t(grid.cells))
                    ? std::clamp(grid::sampleField(planet.ocean.seaIce, marine), 0.0, 1.0) : 0.0;
                const double upw = (planet.ocean.oceanUpwelling.size() == size_t(grid.cells))
                    ? grid::sampleField(planet.ocean.oceanUpwelling, marine) * 86400.0 : 0.0;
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
    // canyon, rift graben, trench, and mountain crest without artificial 1-ring coarse midpoint hexagons.
    std::vector<geometry::Vec3> disp(n);
    parallel(int(n), [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            const double elev = double(mesh.elevations[i]);
            // Match the exaggerated globe projection used by GlobeMesh.vert.slang.
            const double relElev = std::max(elev, double(mesh.waterLevel[i])) + 4000.0;
            const double r = 1.0 + std::clamp(relElev / geometry::PlanetRadius, -0.002, 0.0028) * 5.0;
            disp[i] = verts[i] * r;
        }
    }, 2048);

    const size_t faceCount = tris.size();
    std::vector<geometry::Vec3> faceNorm(faceCount);
    parallel(int(faceCount), [&](int begin, int end) {
        for (int fi = begin; fi < end; ++fi) {
            const size_t f = size_t(fi);
            const auto& t = tris[f];
            const geometry::Vec3 a = disp[t[0]], b = disp[t[1]], c = disp[t[2]];
            geometry::Vec3 fn = cross(b - a, c - a);
            if (dot(fn, a) < 0.0) fn = fn * -1.0;
            faceNorm[f] = fn;
        }
    }, 2048);

    std::vector<geometry::Vec3> normAcc(n);
    std::vector<float> nbSlopeMax(n, 0.0f);
    std::vector<float> refElev(n);
    parallel(int(n), [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            const float hi = mesh.elevations[i];
            refElev[i] = hi;
            geometry::Vec3 na{};
            const uint32_t tb = topo.triHead[i], te = topo.triHead[i + 1];
            for (uint32_t p = tb; p < te; ++p) na = na + faceNorm[topo.triList[p]];
            normAcc[i] = na;
            const uint8_t deg = topo.nbDeg[i];
            const auto& nbs = topo.nbVert[i];
            const auto& invD = topo.nbInvDist[i];
            float sMax = 0.0f;
            for (uint8_t j = 0; j < deg; ++j) {
                const float dh = std::abs(hi - mesh.elevations[nbs[j]]);
                sMax = std::max(sMax, dh * invD[j]);
            }
            nbSlopeMax[i] = sMax;
        }
    }, 2048);

    // 4-pass Jacobi smoothing builds a ~180 km regional reference elevation on the ~55 km subdivided mesh.
    std::vector<float> refNext(n);
    for (int pass = 0; pass < 4; ++pass) {
        parallel(int(n), [&](int begin, int end) {
            for (int idx = begin; idx < end; ++idx) {
                const size_t i = size_t(idx);
                const uint8_t deg = topo.nbDeg[i];
                if (deg == 0) {
                    refNext[i] = refElev[i];
                    continue;
                }
                float sum = 0.0f;
                const auto& nbs = topo.nbVert[i];
                for (uint8_t j = 0; j < deg; ++j) sum += refElev[nbs[j]];
                refNext[i] = std::fma(0.75f, sum / float(deg), 0.25f * refElev[i]);
            }
        }, 2048);
        refElev.swap(refNext);
    }

    // 1-pass gentle vertex TPI smoothing removes residual single-vertex triangulation spikes while keeping canyons crisp.
    std::vector<float> rawTpi(n);
    parallel(int(n), [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            rawTpi[i] = (mesh.elevations[i] - refElev[i])
                      - 240.0f * fineValley[i] + 115.0f * fineRidge[i];
        }
    }, 2048);

    parallel(int(n), [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            const geometry::Vec3 sn = length(normAcc[i]) > 1e-12 ? normalized(normAcc[i]) : verts[i];
            mesh.normals[i * 3 + 0] = float(sn.x);
            mesh.normals[i * 3 + 1] = float(sn.y);
            mesh.normals[i * 3 + 2] = float(sn.z);

            // Combine analytic fine slope with regional mesh relief slope so mountain walls & escarpments read accurately.
            const float regionalSlope = nbSlopeMax[i] * 8.5f;
            mesh.diagnostics[i * 4 + 0] = std::max(mesh.diagnostics[i * 4 + 0], regionalSlope);
            const uint8_t deg = topo.nbDeg[i];
            float smoothTpi = rawTpi[i];
            if (deg > 0) {
                float sum = 0.0f;
                const auto& nbs = topo.nbVert[i];
                for (uint8_t j = 0; j < deg; ++j) sum += rawTpi[nbs[j]];
                smoothTpi = std::fma(0.38f, sum / float(deg), 0.62f * rawTpi[i]);
            }
            mesh.diagnostics[i * 4 + 1] = smoothTpi;
        }
    }, 2048);
    return mesh;
}

GlobeMeshData buildGlobeMesh(const SphereWorld& world, core::Workers* workers) {
    return buildGlobeMesh(world.planet, workers, true);
}

} // namespace derivean::sim
