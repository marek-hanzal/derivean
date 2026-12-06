// The binary mesher and collider boxes against a cell-by-cell walk, the oracle: the
// same voxels must give the same quads and boxes in the same order, over chunks of every kind of ground.
#include "voxel/type/Mesh.hpp"
#include "game/type/Game.hpp"
#include "geomorphology/fn/CascadeSample.hpp"
#include "geometry/fn/TangentAnchor.hpp"
#include "horizon/fn/HorizonHandoff.hpp"
#include "horizon/type/CubeChunk.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "terrain/fn/BuildHorizonMesh.hpp"
#include "terrain/fn/Terrain.hpp"
#include "volcanism/fn/VolcanicDeposit.hpp"
#include "voxel/constant/Materials.hpp"

#include "Expect.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <thread>
#include <unordered_set>

using namespace derivean;

namespace {

int32_t walkedOcclusion(const Voxels& voxels, Cell front, int u, int v) {
    int32_t packed = 0;
    for (int corner = 0; corner < 4; ++corner) {
        Cell alongU{}, alongV{};
        alongU[u] = corner & 1 ? 1 : -1;
        alongV[v] = corner & 2 ? 1 : -1;
        const bool first = voxels[front + alongU] != Material::Air, second = voxels[front + alongV] != Material::Air;
        const int solid = first && second ? 3 : int(first) + int(second) + int(voxels[front + alongU + alongV] != Material::Air);
        packed |= solid << (2 * corner);
    }
    return packed;
}

bool walkedAlongU(int32_t entry) { const int32_t shade = std::abs(entry) >> 8; return (shade & 0x33) == ((shade >> 2) & 0x33); }
bool walkedAlongV(int32_t entry) { const int32_t shade = std::abs(entry) >> 8; return (shade & 0x0f) == (shade >> 4); }

FaceMesh walkedFaces(const Voxels& voxels, Bounds inner) {
    const Cell size = inner.size();
    FaceMesh result;
    for (int axis = 0; axis < 3; ++axis) {
        const int u = (axis + 1) % 3, v = (axis + 2) % 3, width = size[u], height = size[v];
        std::vector<int32_t> mask(size_t(width) * height);
        for (int plane = 0; plane <= size[axis]; ++plane) {
            Cell point = inner.min;
            point[axis] += plane;
            Cell step{};
            step[axis] = 1;
            bool any = false;
            for (int j = 0; j < height; ++j) {
                point[v] = inner.min[v] + j;
                for (int i = 0; i < width; ++i) {
                    point[u] = inner.min[u] + i;
                    const Material before = voxels[point - step], after = voxels[point];
                    int32_t entry = 0;
                    if (plane > 0 && after == Material::Air && before != Material::Air) entry = int32_t(before) + (walkedOcclusion(voxels, point, u, v) << 8);
                    if (plane < size[axis] && before == Material::Air && after != Material::Air) entry = -(int32_t(after) + (walkedOcclusion(voxels, point - step, u, v) << 8));
                    mask[size_t(j) * width + i] = entry;
                    any |= entry != 0;
                }
            }
            if (!any) continue;
            mergeMask(mask, width, height, walkedAlongU, walkedAlongV, [&](int i, int j, int w, int h, int32_t entry) {
                const int32_t face = std::abs(entry);
                result.insert(result.end(), {int16_t(axis), int16_t(entry > 0 ? 1 : -1), int16_t(plane), int16_t(i), int16_t(j),
                                             int16_t(w), int16_t(h), int16_t(face & 0xff), int16_t(face >> 8)});
            });
        }
    }
    return result;
}

bool walkedSolid(const Voxels& voxels, Bounds slice) {
    for (int y = slice.min.y; y < slice.max.y; ++y)
        for (int z = slice.min.z; z < slice.max.z; ++z)
            for (int x = slice.min.x; x < slice.max.x; ++x)
                if (voxels[{x, y, z}] == Material::Air) return false;
    return true;
}

std::vector<Bounds> walkedSolids(Voxels voxels) {
    const Bounds area = voxels.bounds;
    std::vector<Bounds> result;
    for (int y = area.min.y; y < area.max.y; ++y)
        for (int z = area.min.z; z < area.max.z; ++z)
            for (int x = area.min.x; x < area.max.x; ++x) {
                const Cell p{x, y, z};
                if (voxels[p] == Material::Air) continue;
                Bounds box{p, p + Cell{1, 1, 1}};
                for (int axis : {0, 2, 1})
                    while (box.max[axis] < area.max[axis]) {
                        Bounds next{box.min, box.max};
                        next.min[axis] = box.max[axis];
                        ++next.max[axis];
                        if (!walkedSolid(voxels, next)) break;
                        ++box.max[axis];
                    }
                for (int yy = box.min.y; yy < box.max.y; ++yy)
                    for (int zz = box.min.z; zz < box.max.z; ++zz)
                        std::fill_n(voxels.cells.begin() + voxels.index({box.min.x, yy, zz}), box.size().x, Material::Air);
                result.push_back(box);
                x = box.max.x - 1;
            }
    return result;
}

constexpr Material Layers[] = {Material::Bedrock, Material::Shale, Material::Soil, Material::Sand, Material::Gravel};

// Ground the way chunks hold it: a surface of a given slope and roughness with layered material, and optionally
// holes (caves, digging) and loose cells (stones, debris). Off-lattice origins and sizes test the word edges.
Voxels ground(std::mt19937& random, Bounds inner, double slope, double rough, double holes, double loose, int pad = 1) {
    Voxels voxels(inner.padded(pad));
    std::uniform_real_distribution<double> unit(0, 1);
    const double angle = unit(random) * 6.2832, phase = unit(random) * 100, base = inner.min.y + inner.size().y * (0.2 + 0.6 * unit(random));
    const Bounds box = voxels.bounds;
    for (int z = box.min.z; z < box.max.z; ++z)
        for (int x = box.min.x; x < box.max.x; ++x) {
            const double along = x * std::cos(angle) + z * std::sin(angle);
            const double top = base + slope * (along - inner.min.x) * 0.25 + rough * (std::sin(x * 0.37 + phase) + std::cos(z * 0.23 - phase) * std::sin(x * 0.11));
            for (int y = box.min.y; y < box.max.y; ++y) {
                const double depth = top - y;
                Material material = depth < 0 ? Material::Air : Layers[std::min(4, int(depth / 3))];
                if (material != Material::Air && unit(random) < holes) material = Material::Air;
                if (material == Material::Air && depth > -3 && unit(random) < loose) material = Layers[random() % 5];
                voxels[{x, y, z}] = material;
            }
        }
    return voxels;
}

double since(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
}

} // namespace

void testMesh() {
    std::mt19937 random(20261127);
    std::vector<std::pair<Voxels, Bounds>> chunks;
    std::vector<bool> clean;   // ground without holes or loose cells, as most terrain chunks are
    const Bounds chunk{{-32, 64, 96}, {0, 96, 128}};
    // Flat, gentle, stepped and steep ground, rough or smooth, whole, dug and strewn: 360 chunks.
    for (double slope : {0.0, 0.3, 1.0, 3.0})
        for (double rough : {0.0, 2.0, 6.0})
            for (double holes : {0.0, 0.02, 0.3})
                for (double loose : {0.0, 0.05})
                    for (int copy = 0; copy < 5; ++copy) {
                        chunks.emplace_back(ground(random, chunk, slope, rough, holes, loose), chunk);
                        clean.push_back(holes == 0 && loose == 0);
                    }
    // Sizes off the 64-cell word and wider than a word, and the plain cases.
    for (const Bounds odd : {Bounds{{3, -5, 7}, {66, 12, 20}}, Bounds{{0, 0, 0}, {1, 1, 1}}, Bounds{{-70, 2, -3}, {1, 9, 64}}, Bounds{{5, 5, 5}, {37, 100, 9}}})
        for (double holes : {0.0, 0.5}) chunks.emplace_back(ground(random, odd, 1.0, 3.0, holes, 0.1), odd);
    // Volumes wider than the padded chunk, as far cube chunks hand them, and dense noise.
    for (int pad : {2, 3})
        for (double holes : {0.0, 0.5, 0.9}) chunks.emplace_back(ground(random, chunk, 1.0, 3.0, holes, 0.3, pad), chunk);
    for (Material fill : {Material::Air, Material::Bedrock}) {
        Voxels plain(chunk.padded(1));
        std::fill(plain.cells.begin(), plain.cells.end(), fill);
        chunks.emplace_back(std::move(plain), chunk);
    }

    clean.resize(chunks.size(), false);
    size_t quads = 0, boxes = 0, cleanCount = 0;
    double walkedMs = 0, binaryMs = 0, walkedBoxMs = 0, binaryBoxMs = 0;
    double cleanMs[4]{};
    for (size_t at = 0; at < chunks.size(); ++at) {
        const auto& [voxels, inner] = chunks[at];
        auto start = std::chrono::steady_clock::now();
        const FaceMesh walked = walkedFaces(voxels, inner);
        walkedMs += since(start);
        start = std::chrono::steady_clock::now();
        const FaceMesh binary = meshFaces(voxels, inner);
        binaryMs += since(start);
        expect(walked == binary, "The binary mesher must make the walked mesher's quads, in its order");
        quads += binary.size() / FaceWords;
        start = std::chrono::steady_clock::now();
        const std::vector<Bounds> walkedBoxes = walkedSolids(voxels);
        walkedBoxMs += since(start);
        start = std::chrono::steady_clock::now();
        const std::vector<Bounds> binaryBoxes = mergeSolids(voxels);
        binaryBoxMs += since(start);
        expect(walkedBoxes.size() == binaryBoxes.size() && std::equal(walkedBoxes.begin(), walkedBoxes.end(), binaryBoxes.begin(),
                   [](Bounds a, Bounds b) { return a.min == b.min && a.max == b.max; }),
               "The binary collider must make the walked collider's boxes, in its order");
        boxes += binaryBoxes.size();
        if (!clean[at]) continue;
        ++cleanCount;
        // Timed again alone, so a clean chunk's share is not hidden among the noisy ones.
        for (int pass = 0; pass < 4; ++pass) {
            start = std::chrono::steady_clock::now();
            if (pass == 0) (void)walkedFaces(voxels, inner);
            else if (pass == 1) (void)meshFaces(voxels, inner);
            else if (pass == 2) (void)walkedSolids(voxels);
            else (void)mergeSolids(voxels);
            cleanMs[pass] += since(start);
        }
    }
    const double count = double(chunks.size());
    std::cout << "mesh: " << chunks.size() << " chunks, " << quads << " quads, " << boxes << " boxes agree; per chunk mesh "
              << walkedMs / count << " -> " << binaryMs / count << " ms, boxes " << walkedBoxMs / count << " -> " << binaryBoxMs / count << " ms; clean ground (" << cleanCount << ") mesh "
              << cleanMs[0] / double(cleanCount) << " -> " << cleanMs[1] / double(cleanCount) << " ms, boxes "
              << cleanMs[2] / double(cleanCount) << " -> " << cleanMs[3] / double(cleanCount) << " ms\n";

    // Authoritative concentric distant 3D terrain & ocean horizon mesh (#69) tests:
    // 1. Exact spherical curvature drop at ~50 km (< 1 m error vs -d^2 / (2 R)).
    // 2. 100% topological watertightness & zero T-junctions across all concentric power-of-2 rings.
    // 3. Zero-hole inner voxel-radius cutout + downward overlap skirt continuity.
    // 4. Authoritative land / ice / ocean material distinction & zero NaN/Inf vertices.
    {
        planet::Planet p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const size_t nCells = size_t(p.grid->cells);
        p.landform.reset();
        p.riverWater.reset();
        p.state.magmaOceanClosed = true;
        p.climate.surfaceKelvin = 288.0;
        p.crust.magmaShare.assign(nCells, 0.0f);
        p.crust.primordialMafic.assign(nCells, 0.0);
        p.ocean.surfaceWater = 1.4e21;
        p.ocean.seaLevel = 0.0;
        p.ocean.oceanWet.assign(nCells, 0u);
        p.ocean.oceanMask.assign(nCells, 1.0f);
        p.ocean.seaIce.assign(nCells, 0.0f);
        p.topography.elevation.assign(nCells, 800.0f);
        p.ice.thicknessM.assign(nCells, 0.0f);
        p.climate.temperature.assign(nCells, 290.0f);
        p.climate.precipitation.assign(nCells, 1.0f);

        // Place anchor on the coastline inside triangle 0: v0 = deep ocean, v1/v2 = warm bare land.
        const auto tri = p.grid->triangles[0];
        const auto v0 = size_t(tri.v[0]), v1 = size_t(tri.v[1]), v2 = size_t(tri.v[2]);
        p.topography.elevation[v0] = -1000.0f;
        p.ocean.oceanWet[v0] = 1u;
        p.climate.temperature[v0] = 285.0f;
        p.topography.elevation[v1] = 1000.0f;
        p.climate.temperature[v1] = 296.0f;
        p.topography.elevation[v2] = 1000.0f;
        p.climate.temperature[v2] = 296.0f;

        const geometry::Vec3 coastDir = geometry::normalized(
            p.grid->centre[v0] * 0.50 + p.grid->centre[v1] * 0.25 + p.grid->centre[v2] * 0.25);
        const geometry::TangentAnchor anchor = geometry::anchorAt(coastDir);
        const HorizonMeshConfig cfg{};
        const HorizonMeshData mesh = buildHorizonMesh(p, anchor, 0.0, 0.0, cfg);

        expect(!mesh.empty(), "HorizonMesh must produce non-empty vertices and indices");
        expect(mesh.terrainIndexCount > 0 && mesh.terrainIndexCount < mesh.indices.size(),
               "HorizonMesh must emit both terrain surface triangles and inner/outer skirt triangles");
        expect(mesh.outerHalfExtentM >= 80000.0 && mesh.outerHalfExtentM <= 150000.0,
               "HorizonMesh must extend out to the 80..150 km planetary horizon");

        // Check zero NaN/Inf, unit normals, no vertices inside inner cutout, and material diversity.
        size_t landCount = 0, waterCount = 0, deepWaterCount = 0, iceCount = 0, skirtCount = 0;
        size_t curvatureSamples50km = 0;
        double maxCurvErr50km = 0.0;
        double landLumSum = 0.0, iceLumSum = 0.0, deepWaterBlueSum = 0.0, deepWaterRedSum = 0.0;
        planet::QueryHint hint{};

        for (const HorizonVertex& v : mesh.vertices) {
            for (int k = 0; k < 3; ++k) {
                expect(std::isfinite(v.pos[k]), "HorizonVertex position must be finite");
                expect(std::isfinite(v.normal[k]), "HorizonVertex normal must be finite");
                expect(std::isfinite(v.color[k]) && v.color[k] >= 0.0f, "HorizonVertex color must be finite and non-negative");
            }
            expect(std::isfinite(v.distanceFade) && v.distanceFade >= 0.0f && v.distanceFade <= 1.0f,
                   "HorizonVertex distanceFade must lie in [0, 1]");
            const double nLen = std::sqrt(double(v.normal[0]) * v.normal[0] + double(v.normal[1]) * v.normal[1] + double(v.normal[2]) * v.normal[2]);
            expect(std::abs(nLen - 1.0) < 1e-3, "HorizonVertex normal must be unit length");

            const double cheb = std::max(std::abs(double(v.pos[0])), std::abs(double(v.pos[2])));
            expect(cheb >= mesh.innerHalfExtentM - 2.0, "HorizonVertex must not intrude inside the inner voxel cutout");

            const bool isSkirt = (v.flags & HorizonFlagSkirt) != 0u;
            const bool isWater = (v.flags & HorizonFlagWater) != 0u;
            const bool isIce = (v.flags & HorizonFlagIce) != 0u;
            if (isSkirt) {
                ++skirtCount;
                continue;
            }
            const double d = std::hypot(double(v.pos[0]), double(v.pos[2]));
            if (isWater) {
                ++waterCount;
                if (d >= 20000.0) {
                    ++deepWaterCount;
                    deepWaterRedSum += double(v.color[0]);
                    deepWaterBlueSum += double(v.color[2]);
                }
            } else if (isIce) {
                ++iceCount;
                iceLumSum += 0.2126 * v.color[0] + 0.7152 * v.color[1] + 0.0722 * v.color[2];
            } else {
                ++landCount;
                landLumSum += 0.2126 * v.color[0] + 0.7152 * v.color[1] + 0.0722 * v.color[2];
            }

            // Exact spherical curvature drop verification near d = 50 km (45..58 km): y_drop ≈ -d^2 / (2 R) within < 1 m.
            if (d >= 45000.0 && d <= 58000.0) {
                // Recover authoritative surface elevation at the same sphere direction to isolate exact curvature drop.
                const double R = mesh.planetRadiusM;
                const geometry::Vec3 u = geometry::normalized(anchor.up * R + anchor.east * double(v.pos[0]) + anchor.south * double(v.pos[2]));
                const terrain::TerrainColumn col = planet::samplePlanetTerrain(p, u, &hint);
                const double elev = std::max(terrain::solidSurface(col), terrain::waterSurface(col));
                const double actualDrop = double(v.pos[1]) - elev;
                const double expectedDrop = -(d * d) / (2.0 * R);
                // Allow tiny height/radial projection delta while checking curvature accuracy well inside < 1 m.
                if (isWater) {
                    const double err = std::abs(actualDrop - expectedDrop);
                    maxCurvErr50km = std::max(maxCurvErr50km, err);
                    ++curvatureSamples50km;
                }
            }
        }

        expect(curvatureSamples50km > 0, "Expected ocean vertices near 50 km to verify exact spherical curvature drop");
        expect(maxCurvErr50km < 1.0, "Spherical curvature drop at ~50 km must agree with -d^2/(2R) within < 1 m");
        expect(landCount > 100 && waterCount > 100 && deepWaterCount > 100,
               "Coastal HorizonMesh must distinguish bare land and ocean water vertices");
        expect(skirtCount > 0, "HorizonMesh must emit inner and outer downward skirt vertices");
        expect((deepWaterBlueSum / double(deepWaterCount)) > (deepWaterRedSum / double(deepWaterCount)) * 2.0,
               "Deep ocean vertices must carry stronger blue scatter than red absorption");

        // Verify glacier / snow ice material classification and bright linear albedo on a polar ice sheet.
        p.ice.thicknessM.assign(nCells, 220.0f);
        p.climate.temperature.assign(nCells, 248.0f);
        p.topography.elevation.assign(nCells, 1200.0f);
        p.ocean.oceanWet.assign(nCells, 0u);
        HorizonMeshConfig iceCfg = cfg;
        iceCfg.ringCount = 4;
        iceCfg.cellsPerHalfRing = 6;
        const HorizonMeshData iceMesh = buildHorizonMesh(p, anchor, 0.0, 0.0, iceCfg);
        for (const HorizonVertex& v : iceMesh.vertices) {
            if ((v.flags & HorizonFlagSkirt) != 0u) continue;
            if ((v.flags & HorizonFlagIce) != 0u) {
                ++iceCount;
                iceLumSum += 0.2126 * v.color[0] + 0.7152 * v.color[1] + 0.0722 * v.color[2];
            }
        }
        expect(iceCount > 100, "Glaciated HorizonMesh must classify snow/ice vertices with HorizonFlagIce");
        expect((iceLumSum / double(iceCount)) > (landLumSum / double(landCount)) * 1.4,
               "Ice/snow vertices must be substantially brighter than bare rock/soil land");

        // Verify valid indices, upward CCW winding on all terrain triangles, and 100% topological watertightness
        // (zero unmatched inter-ring edges / zero T-junctions).
        auto packEdge = [](uint32_t a, uint32_t b) noexcept -> uint64_t {
            return (uint64_t(a) << 32) | uint64_t(b);
        };
        std::unordered_set<uint64_t> halfEdges;
        halfEdges.reserve(mesh.terrainIndexCount);
        for (size_t t = 0; t + 2 < mesh.indices.size(); t += 3) {
            const uint32_t i0 = mesh.indices[t + 0];
            const uint32_t i1 = mesh.indices[t + 1];
            const uint32_t i2 = mesh.indices[t + 2];
            expect(i0 < mesh.vertices.size() && i1 < mesh.vertices.size() && i2 < mesh.vertices.size(),
                   "All HorizonMesh indices must be in bounds");
            expect(i0 != i1 && i1 != i2 && i2 != i0, "HorizonMesh must contain zero degenerate triangles");
            if (t < mesh.terrainIndexCount) {
                const auto& p0 = mesh.vertices[i0].pos;
                const auto& p1 = mesh.vertices[i1].pos;
                const auto& p2 = mesh.vertices[i2].pos;
                const double e1x = double(p1[0]) - double(p0[0]);
                const double e1z = double(p1[2]) - double(p0[2]);
                const double e2x = double(p2[0]) - double(p0[0]);
                const double e2z = double(p2[2]) - double(p0[2]);
                const double crossY = e1z * e2x - e1x * e2z;
                expect(crossY > 0.0, "Every HorizonMesh surface triangle must have upward CCW (+Y) winding");
                expect(halfEdges.insert(packEdge(i0, i1)).second, "HorizonMesh must have no duplicate half-edges");
                expect(halfEdges.insert(packEdge(i1, i2)).second, "HorizonMesh must have no duplicate half-edges");
                expect(halfEdges.insert(packEdge(i2, i0)).second, "HorizonMesh must have no duplicate half-edges");
            }
        }

        size_t innerBoundaryEdges = 0, outerBoundaryEdges = 0, interRingCracks = 0;
        for (uint64_t e : halfEdges) {
            const uint32_t a = uint32_t(e >> 32);
            const uint32_t b = uint32_t(e & 0xFFFFFFFFu);
            if (halfEdges.contains(packEdge(b, a))) continue;
            const double ra = std::max(std::abs(double(mesh.vertices[a].pos[0])), std::abs(double(mesh.vertices[a].pos[2])));
            const double rb = std::max(std::abs(double(mesh.vertices[b].pos[0])), std::abs(double(mesh.vertices[b].pos[2])));
            const bool onInner = std::abs(ra - mesh.innerHalfExtentM) < 4.0 && std::abs(rb - mesh.innerHalfExtentM) < 4.0;
            const bool onOuter = std::abs(ra - mesh.outerHalfExtentM) < 1200.0 && std::abs(rb - mesh.outerHalfExtentM) < 1200.0;
            if (onInner) ++innerBoundaryEdges;
            else if (onOuter) ++outerBoundaryEdges;
            else ++interRingCracks;
        }
        expect(interRingCracks == 0, "HorizonMesh must have ZERO inter-ring cracks or T-junctions");
        expect(innerBoundaryEdges == size_t(8 * cfg.cellsPerHalfRing),
               "Inner cutout perimeter must have an unbroken closed ring of boundary edges");
        expect(outerBoundaryEdges == size_t(16 * cfg.cellsPerHalfRing),
               "Outer horizon perimeter must have an unbroken closed ring of boundary edges");

        // Verify off-center local tangent placement preserves origin and exact curvature drop near player.
        const HorizonMeshData shifted = buildHorizonMesh(p, anchor, 512.0, -256.0, cfg);
        expect(!shifted.empty() && shifted.origin[0] == 512.0 && shifted.origin[2] == -256.0,
               "Off-center HorizonMesh must preserve origin and valid geometry");

        std::cout << "horizon-mesh: " << mesh.vertices.size() << " verts, " << (mesh.indices.size() / 3)
                  << " tris (" << (mesh.terrainIndexCount / 3) << " surface + "
                  << ((mesh.indices.size() - mesh.terrainIndexCount) / 3) << " skirt), build="
                  << mesh.buildMs << " ms, curvErr50km=" << maxCurvErr50km << " m (land=" << landCount
                  << ", ocean=" << waterCount << ", ice=" << iceCount << "), 0 inter-ring cracks\n";

        // 5. Verify live CascadeSampleProvider feeds into near-field FarCubes (`buildCubes`).
        {
            struct OffsetCascade final : geomorphology::CascadeSampleProvider {
                const planet::Planet* basePlanet{};
                double deltaM{40.0};
                geomorphology::CascadeSurfaceSample sampleCascade(geometry::Vec3 u, double) const noexcept override {
                    const terrain::TerrainColumn base = planet::samplePlanetTerrain(*basePlanet, u, nullptr, 0.0, nullptr);
                    geomorphology::CascadeSurfaceSample s{};
                    s.valid = true;
                    s.elevationM = base.ground + deltaM;
                    s.bedrockM = base.ground + deltaM;
                    s.iceThicknessM = base.iceThicknessM;
                    s.seaLevelM = base.seaLevel;
                    return s;
                }
                uint64_t cascadeRevision() const noexcept override { return 1u; }
            };
            OffsetCascade mockCascade{};
            mockCascade.basePlanet = &p;
            const auto maxTopFaceY = [](const CubeColumn& col, int level) {
                const double yEdge = yEdgeOf(level);
                double best = -1e9;
                for (const CubeChunk& ch : col.chunks) {
                    const double baseY = double(ch.at.y) * CubeSide * yEdge;
                    for (size_t i = 0; i < ch.faces.size(); i += FaceWords) {
                        if (ch.faces[i] == 1 && ch.faces[i + 1] > 0) {
                            best = std::max(best, baseY + double(ch.faces[i + 2]) * yEdge);
                        }
                    }
                }
                return best;
            };
            const CubeColumn bareCubes = buildCubes(p, anchor, {FinestCubes, 0, 0}, nullptr);
            const CubeColumn casCubes = buildCubes(p, anchor, {FinestCubes, 0, 0}, &mockCascade);
            const double topBare = maxTopFaceY(bareCubes, FinestCubes);
            const double topCas = maxTopFaceY(casCubes, FinestCubes);
            expect(topCas > topBare + 35.0 && topCas < topBare + 45.0,
                   "Near-field FarCubes must sample live CascadeSampleProvider elevation deltas");
        }
    }

    // 6. Authoritative FarCubes <-> HorizonTerrain handoff (moving, loading, partly loaded, fully settled)
    //    AND stationary-observer invalidation + stale-job rejection on planetSnapshotRevision/deposit updates.
    {
        planet::Planet p = planet::evolveStandardPlanet(42, 0.0);
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.state.magmaOceanClosed = true;
        p.crust.magmaShare.assign(n, 0.0f);
        p.crust.primordialMafic.assign(n, 0.0);
        p.crust.felsic.resize(n);
        p.crust.basalt.resize(n);
        p.crust.sediment.resize(n);
        p.crust.basaltSediment.assign(n, 0.0);
        p.climate.surfaceKelvin = 288.0;
        p.climate.temperature.assign(n, 288.0f);
        p.climate.precipitation.assign(n, 0.8f);
        p.ocean.seaLevel = 0.0;
        p.ocean.surfaceWater = 0.0;
        p.ocean.oceanWet.assign(n, 0u);
        p.ocean.oceanMask.assign(n, 0.0f);
        p.ocean.seaIce.assign(n, 0.0f);
        p.ice.thicknessM.assign(n, 0.0f);
        p.landform.reset();
        p.riverWater.reset();
        for (size_t i = 0; i < n; ++i) {
            p.topography.elevation[i] = 450.0f;
            p.crust.felsic[i] = 28'000.0 * g.area[i];
            p.crust.basalt[i] = 8'000.0 * g.area[i];
            p.crust.sediment[i] = 2.0 * g.area[i];
        }

        PlanetOptions opts{};
        opts.seed = 42;
        opts.age = p.time + p.pendingYears;
        opts.cubeReach = 192;
        opts.checkpointPublished = true;
        opts.landingSphere = geometry::normalized({0.65, 0.55, 0.52});
        Game game(opts, &p);
        game.nature.sphere.geoSites.clear();
        game.nature.sphere.volcanicFlows = {};
        game.nature.sphere.volcanicFlows.initialized = true;
        game.nature.sphere.volcanicFlows.solvedSeconds = game.calendar.seconds;
        game.nature.sphere.planet.volcanicDeposits.reset();
        game.nature.publishPlanetSnapshot();

        const auto countVisibleVerts = [](const HorizonMeshData& m, const HorizonInnerClipBox& clip, double& maxVisDist) {
            size_t vis = 0;
            maxVisDist = 0.0;
            for (const HorizonVertex& v : m.vertices) {
                const double wx = m.origin[0] + double(v.pos[0]);
                const double wz = m.origin[2] + double(v.pos[2]);
                if (!clip.containsXZ(wx, wz)) {
                    ++vis;
                    maxVisDist = std::max(maxVisDist, std::hypot(double(v.pos[0]), double(v.pos[2])));
                }
            }
            return vis;
        };

        Command cmd{};
        cmd.active = true;
        cmd.elapsed = 1.0 / 60.0;
        cmd.direction = {0.0, 0.0, -1.0};

        // Advance until horizon mesh arrives and FarCubes fully settles.
        Frame frame{};
        bool sawLoadingOrPartial = false;
        size_t settledSteps = 0;
        for (int i = 0; i < 600; ++i) {
            frame = advance(game, cmd);
            if (!frame.farReady) {
                sawLoadingOrPartial = true;
                const HorizonInnerClipBox partialClip = computeHorizonInnerClipBox(frame);
                if (partialClip.active()) {
                    const double halfX = 0.5 * (partialClip.maxX - partialClip.minX);
                    const double halfZ = 0.5 * (partialClip.maxZ - partialClip.minZ);
                    expect(halfX <= HorizonHandoffHalfExtentM + 1e-6 && halfZ <= HorizonHandoffHalfExtentM + 1e-6,
                           "Loading/partial clip box must never exceed HorizonHandoffHalfExtentM");
                }
            }
            if (frame.farReady && frame.horizonMesh && frame.horizonMeshRevision > 0 && frame.voxelBox) {
                settledSteps = size_t(i + 1);
                break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
        expect(frame.farReady && frame.horizonMesh != nullptr && frame.horizonMeshRevision > 0 && frame.voxelBox,
               "Landed Game must settle FarCubes and publish HorizonMeshData");
        expect(frame.cubeLevels.size() == size_t(CubeLevelCount),
               "Frame must publish only near-field FarCubes levels FinestCubes..CoarsestCubes");

        double maxCubeHalfExtent = 0.0;
        for (const auto& lv : frame.cubeLevels) {
            expect(lv.level >= FinestCubes && lv.level <= CoarsestCubes,
                   "FarCubes levels must stay capped at CoarsestCubes");
            if (lv.box) {
                maxCubeHalfExtent = std::max(maxCubeHalfExtent, 0.5 * (lv.box->max[0] - lv.box->min[0]));
                maxCubeHalfExtent = std::max(maxCubeHalfExtent, 0.5 * (lv.box->max[2] - lv.box->min[2]));
            }
        }
        expect(maxCubeHalfExtent <= HorizonHandoffHalfExtentM + 1e-6 && maxCubeHalfExtent >= HorizonHandoffHalfExtentM - 64.0,
               "Settled FarCubes must span the near-field bridge up to HorizonHandoffHalfExtentM");

        // Exercise synthetic empty/loading, voxel-only, partly-loaded, and oversized-level-14 frames.
        {
            const HorizonMeshData& hm = *frame.horizonMesh;
            double maxD = 0.0;
            Frame emptyF{};
            emptyF.eye = frame.eye;
            const HorizonInnerClipBox emptyClip = computeHorizonInnerClipBox(emptyF);
            expect(!emptyClip.active() && countVisibleVerts(hm, emptyClip, maxD) == hm.vertices.size(),
                   "Empty loading frame must leave 100% of HorizonMesh vertices visible");

            Frame voxelOnlyF = emptyF;
            voxelOnlyF.voxelBox = frame.voxelBox;
            const HorizonInnerClipBox voxelClip = computeHorizonInnerClipBox(voxelOnlyF);
            expect(voxelClip.active() && countVisibleVerts(hm, voxelClip, maxD) == hm.vertices.size(),
                   "Voxel-only loading frame must fall back to voxelBox and keep all HorizonMesh vertices visible");

            Frame partialF = voxelOnlyF;
            partialF.cubeLevels.push_back({CoarsestCubes, 10, 5, 5,
                LevelBox{{frame.eye[0] - 320.0, frame.eye[1] - 320.0, frame.eye[2] - 320.0},
                         {frame.eye[0] + 320.0, frame.eye[1] + 320.0, frame.eye[2] + 320.0}}});
            const HorizonInnerClipBox partClip = computeHorizonInnerClipBox(partialF);
            expect(partClip.active() && (partClip.maxX - partClip.minX) < 650.0
                       && countVisibleVerts(hm, partClip, maxD) > 18000,
                   "Partly loaded frame must clip only the partial FarCubes box and render distant HorizonMesh");

            Frame giantF = frame;
            giantF.cubeLevels.push_back({14, 1, 1, 1,
                LevelBox{{frame.eye[0] - 260e3, frame.eye[1] - 260e3, frame.eye[2] - 260e3},
                         {frame.eye[0] + 260e3, frame.eye[1] + 260e3, frame.eye[2] + 260e3}}});
            const HorizonInnerClipBox cappedClip = computeHorizonInnerClipBox(giantF);
            expect(cappedClip.active() && 0.5 * (cappedClip.maxX - cappedClip.minX) <= HorizonHandoffHalfExtentM + 1e-6
                       && countVisibleVerts(hm, cappedClip, maxD) > 15000,
                   "HorizonInnerClipBox must reject/cap any oversized cube level to HorizonHandoffHalfExtentM");
        }

        // Fully settled landed frame: majority of 23,520 vertices (> 10,000, all outer rings out to 114.7 km) MUST be visible!
        const HorizonInnerClipBox settledClip = computeHorizonInnerClipBox(frame);
        expect(settledClip.active(), "Fully settled landed frame must have an active inner clip box");
        expect(0.5 * (settledClip.maxX - settledClip.minX) <= HorizonHandoffHalfExtentM + 1e-6
                   && 0.5 * (settledClip.maxZ - settledClip.minZ) <= HorizonHandoffHalfExtentM + 1e-6,
               "Fully settled inner clip box half-extent must stay <= HorizonHandoffHalfExtentM");
        double settledMaxVisDist = 0.0;
        const size_t settledVisVerts = countVisibleVerts(*frame.horizonMesh, settledClip, settledMaxVisDist);
        expect(frame.horizonMesh->vertices.size() == 23520, "Default HorizonMesh must have 23,520 vertices");
        expect(settledVisVerts > 15000 && settledMaxVisDist >= 110000.0,
               "Fully settled landed frame must render the majority (> 15,000 of 23,520) horizon vertices out to 114.7 km");

        // Moving player: sub-threshold (64 m) keeps inner cutout sealed inside FarCubes; > 96 m (160 m) rebuilds.
        {
            const uint64_t revBeforeMove = frame.horizonMeshRevision;
            Command moveNear = cmd;
            moveNear.teleport = {frame.eye[0] + 64.0, frame.eye[1], frame.eye[2]};
            Frame movedFrame = advance(game, moveNear);
            for (int i = 0; i < 300 && !movedFrame.farReady; ++i) {
                movedFrame = advance(game, cmd);
                std::this_thread::sleep_for(std::chrono::milliseconds(5));
            }
            const HorizonInnerClipBox movedClip = computeHorizonInnerClipBox(movedFrame);
            double movedMaxD = 0.0;
            const size_t movedVis = countVisibleVerts(*movedFrame.horizonMesh, movedClip, movedMaxD);
            expect(movedVis > 15000 && movedMaxD >= 110000.0,
                   "Moving player frame must keep > 15,000 distant horizon vertices visible");
            // Verify the 112 m inner cutout around mesh.origin remains enclosed by settled FarCubes.
            const auto& hm = *movedFrame.horizonMesh;
            expect(movedClip.minX < hm.origin[0] - hm.innerHalfExtentM
                       && movedClip.maxX > hm.origin[0] + hm.innerHalfExtentM
                       && movedClip.minZ < hm.origin[2] - hm.innerHalfExtentM
                       && movedClip.maxZ > hm.origin[2] + hm.innerHalfExtentM,
                   "Settled near-field FarCubes must fully enclose the HorizonMesh inner cutout during movement");

            Command moveFar = cmd;
            moveFar.teleport = {movedFrame.eye[0] + 160.0, movedFrame.eye[1], movedFrame.eye[2]};
            frame = advance(game, moveFar);
            for (int i = 0; i < 300; ++i) {
                if (frame.farReady && frame.horizonMesh && frame.horizonMeshRevision > revBeforeMove) break;
                frame = advance(game, cmd);
                std::this_thread::sleep_for(std::chrono::milliseconds(5));
            }
            expect(frame.horizonMeshRevision > revBeforeMove,
                   "Horizontal travel > 96 m must rebuild and re-center HorizonMesh");
        }

        // Stationary observer + authoritative surface/deposit update (`planetSnapshotRevision`) + stale-job rejection.
        {
            const Position eyeBefore = frame.eye;
            const uint64_t geoRevBefore = game.nature.sphere.geologyRevision;
            const uint64_t casRevBefore = game.cascadeRevision;
            const uint64_t horizonRevBefore = frame.horizonMeshRevision;
            const auto preMesh = frame.horizonMesh;
            expect(preMesh != nullptr, "Pre-deposit horizon mesh must exist");

            // Locate a non-skirt vertex inside the visible distant band (~2000 m east of mesh origin, outside 768 m clip).
            const HorizonInnerClipBox preClip = computeHorizonInnerClipBox(frame);
            size_t targetIdx = preMesh->vertices.size();
            double bestDistSq = 1e30;
            for (size_t i = 0; i < preMesh->vertices.size(); ++i) {
                const HorizonVertex& v = preMesh->vertices[i];
                if ((v.flags & HorizonFlagSkirt) != 0u) continue;
                const double wx = preMesh->origin[0] + double(v.pos[0]);
                const double wz = preMesh->origin[2] + double(v.pos[2]);
                if (preClip.containsXZ(wx, wz)) continue;
                const double d2 = (double(v.pos[0]) - 2000.0) * (double(v.pos[0]) - 2000.0)
                                + double(v.pos[2]) * double(v.pos[2]);
                if (d2 < bestDistSq) {
                    bestDistSq = d2;
                    targetIdx = i;
                }
            }
            expect(targetIdx < preMesh->vertices.size(), "Must find a visible distant vertex near +2000 m east");
            const HorizonVertex vBefore = preMesh->vertices[targetIdx];
            expect((vBefore.flags & HorizonFlagMolten) == 0u, "Pre-deposit distant vertex must not be molten");
            const double targetWx = preMesh->origin[0] + double(vBefore.pos[0]);
            const double targetWz = preMesh->origin[2] + double(vBefore.pos[2]);
            const geometry::Vec3 depDir = geometry::normalized(
                game.anchor.up * game.anchor.radius + game.anchor.east * targetWx + game.anchor.south * targetWz);

            // Publish an authoritative molten volcanic deposit patch at that visible distant vertex.
            auto deposited = std::make_shared<volcanism::VolcanicDepositSnapshot>();
            deposited->revision = 1;
            auto region = std::make_shared<volcanism::VolcanicDepositRegion>();
            region->anchor = geometry::anchorAt(depDir);
            const Material moltenBasalt = material::moltenMaterial(Material::Basalt);
            for (int dz = -2; dz <= 2; ++dz) {
                for (int dx = -2; dx <= 2; ++dx) {
                    auto& cell = volcanism::editVolcanicDepositCell(*region, volcanism::volcanicFlowCell(dx, dz));
                    cell.lavaM = 35.0f;
                    cell.lavaMaterial = moltenBasalt;
                    cell.surfaceMaterial = moltenBasalt;
                    cell.contactSeconds = 200.0f;
                    cell.peakContactK = 1420.0f;
                }
            }
            deposited->regions.push_back(std::move(region));
            game.nature.sphere.volcanicFlows.deposits = deposited;
            game.nature.sphere.planet.volcanicDeposits = deposited;
            ++game.nature.sphere.snapshotRevision;
            game.nature.publishPlanetSnapshot();

            // Inject a stale pre-deposit job result matching the old ticket & revision: MUST be rejected!
            auto staleSentinel = std::make_shared<HorizonMeshData>(*preMesh);
            staleSentinel->origin[1] = -9999.0;
            game.horizonJobs.inFlight = true;
            game.horizonJobs.finished->post(HorizonMeshJobResult{
                game.horizonJobs.tickets,
                game.anchorEpoch,
                game.horizonJobs.lastGeologyRevision,
                game.cascadeRevision,
                staleSentinel,
            });

            // Step stationary frames (zero movement, zero teleport, unchanged geologyRevision & cascadeRevision).
            Command stationary{};
            stationary.active = true;
            stationary.elapsed = 1.0 / 60.0;
            stationary.direction = {0.0, 0.0, -1.0};
            for (int i = 0; i < 200; ++i) {
                frame = advance(game, stationary);
                expect(frame.horizonMesh && frame.horizonMesh->origin[1] != -9999.0,
                       "Stale pre-deposit HorizonMeshJobResult must be rejected and never published");
                if (frame.horizonMeshRevision > horizonRevBefore) break;
                std::this_thread::sleep_for(std::chrono::milliseconds(5));
            }

            expect(std::hypot(frame.eye[0] - eyeBefore[0], frame.eye[2] - eyeBefore[2]) < 1e-2,
                   "Observer must remain stationary during deposit invalidation test");
            expect(game.nature.sphere.geologyRevision == geoRevBefore && game.cascadeRevision == casRevBefore,
                   "Deposit update test must invalidate via planetSnapshotRevision without geology or cascade bump");
            expect(frame.horizonMeshRevision > horizonRevBefore,
                   "Stationary observer must automatically rebuild HorizonMesh when planetSnapshotRevision/deposit updates");

            // Locate the corresponding vertex in the rebuilt mesh and verify the new molten deposit appears!
            const auto& postMesh = *frame.horizonMesh;
            double bestPostD2 = 1e30;
            HorizonVertex vAfter{};
            for (const HorizonVertex& v : postMesh.vertices) {
                if ((v.flags & HorizonFlagSkirt) != 0u) continue;
                const double wx = postMesh.origin[0] + double(v.pos[0]);
                const double wz = postMesh.origin[2] + double(v.pos[2]);
                const double d2 = (wx - targetWx) * (wx - targetWx) + (wz - targetWz) * (wz - targetWz);
                if (d2 < bestPostD2) {
                    bestPostD2 = d2;
                    vAfter = v;
                }
            }
            expect(bestPostD2 < 4.0 && (vAfter.flags & HorizonFlagMolten) != 0u
                       && vAfter.color != vBefore.color,
                   "Rebuilt HorizonMesh must reflect the newly published molten volcanic deposit at the visible distant location");

            // Also verify stale cascadeRevision results are rejected and trigger a fresh rebuild.
            const uint64_t revBeforeCascadeStale = frame.horizonMeshRevision;
            const uint64_t oldCasRev = game.cascadeRevision;
            auto staleCascadeMesh = std::make_shared<HorizonMeshData>(postMesh);
            staleCascadeMesh->origin[1] = -8888.0;
            game.cascade->setFocus(game.anchor.up, game.cascadeSource);
            game.horizonJobs.inFlight = true;
            game.horizonJobs.finished->post(HorizonMeshJobResult{
                game.horizonJobs.tickets,
                game.anchorEpoch,
                game.horizonJobs.lastGeologyRevision,
                oldCasRev,
                staleCascadeMesh,
            });
            for (int i = 0; i < 200; ++i) {
                frame = advance(game, stationary);
                expect(frame.horizonMesh && frame.horizonMesh->origin[1] != -8888.0,
                       "Stale pre-cascade HorizonMeshJobResult must be rejected and never published");
                if (frame.horizonMeshRevision > revBeforeCascadeStale) break;
                std::this_thread::sleep_for(std::chrono::milliseconds(5));
            }
            expect(frame.horizonMeshRevision > revBeforeCascadeStale,
                   "Stationary observer must rebuild HorizonMesh when cascadeRevision advances");

            // Verify rapid cascadeRevision increments while an async HorizonMesh job is in flight do NOT starve
            // `frame.horizonMesh` (completed newer same-epoch job must be accepted even when casRev bumped mid-flight).
            {
                const uint64_t revBeforeStorm = frame.horizonMeshRevision;
                const uint64_t baseCasRev = game.cascadeRevision;
                const uint64_t midFlightTicket = ++game.horizonJobs.tickets;
                game.horizonJobs.inFlight = true;
                game.horizonJobs.lastCascadeRevision = baseCasRev + 1;
                game.horizonJobs.lastCascadeBuildClock = game.clock;
                auto midFlightMesh = std::make_shared<HorizonMeshData>(*frame.horizonMesh);
                midFlightMesh->revision = midFlightTicket;
                // Simulate background E-cores advancing cascadeRevision multiple times BEFORE the in-flight job returns.
                game.cascadeRevision = baseCasRev + 5;
                game.horizonJobs.finished->post(HorizonMeshJobResult{
                    midFlightTicket,
                    game.anchorEpoch,
                    game.horizonJobs.lastGeologyRevision,
                    baseCasRev + 1, // older than current cascadeRevision (+5), but strictly newer than published!
                    midFlightMesh,
                });
                frame = advance(game, stationary);
                expect(frame.horizonMesh != nullptr && frame.horizonMeshRevision > revBeforeStorm,
                       "Rapid cascadeRevision increments during an in-flight HorizonMesh build must NOT starve publication");
                expect(game.horizonJobs.publishedCascadeRevision >= baseCasRev + 1,
                       "Published cascadeRevision must advance when a mid-flight job completes under cascade churn");

                // Also verify an empty horizon (e.g. right after recenter/landing) NEVER starves under cascade churn.
                const uint64_t revBeforeEmpty = frame.horizonMeshRevision;
                const uint64_t emptyTicket = ++game.horizonJobs.tickets;
                game.horizonJobs.latest.reset();
                game.horizonJobs.publishedEpoch = 0;
                game.horizonJobs.inFlight = true;
                game.cascadeRevision = baseCasRev + 9;
                game.horizonJobs.finished->post(HorizonMeshJobResult{
                    emptyTicket,
                    game.anchorEpoch,
                    game.horizonJobs.lastGeologyRevision,
                    baseCasRev + 6,
                    midFlightMesh,
                });
                frame = advance(game, stationary);
                expect(frame.horizonMesh != nullptr && frame.horizonMeshRevision > revBeforeEmpty,
                       "Empty horizon must adopt the first valid same-epoch mesh even if cascadeRevision bumped in flight");
            }

            // Verify trace sub-slab geologicalLavaM (< 0.5 * yEdgeOf(CoarsestCubes)) does NOT flag a cool continent molten.
            {
                planet::Planet traceLava = p;
                traceLava.crust.magmaticCrust.resize(n);
                for (size_t i = 0; i < n; ++i) {
                    traceLava.crust.magmaticCrust[i].lava.volume = 0.002 * g.area[i]; // 2 mm residual trace melt
                }
                HorizonMeshConfig traceCfg{};
                traceCfg.ringCount = 4;
                traceCfg.cellsPerHalfRing = 6;
                const HorizonMeshData traceMesh = buildHorizonMesh(traceLava, game.anchor, 0.0, 0.0, traceCfg);
                size_t traceMolten = 0;
                for (const HorizonVertex& v : traceMesh.vertices) {
                    if ((v.flags & HorizonFlagMolten) != 0u) ++traceMolten;
                }
                expect(traceMolten == 0,
                       "Sub-slab trace geologicalLavaM must resolve to solid rock in HorizonMesh matching FarCubes");
            }

            std::cout << "horizon-handoff: settledSteps=" << settledSteps
                      << " (sawLoading=" << (sawLoadingOrPartial ? "yes" : "no") << ")"
                      << ", maxCubeHalf=" << maxCubeHalfExtent << " m"
                      << ", settledVisibleVerts=" << settledVisVerts << "/" << frame.horizonMesh->vertices.size()
                      << " (maxDist=" << settledMaxVisDist << " m)"
                      << ", stationaryDepositFlags=" << vBefore.flags << "->" << vAfter.flags
                      << " (rev " << horizonRevBefore << "->" << revBeforeCascadeStale
                      << "->" << frame.horizonMeshRevision << ")\n";
        }
    }
}
