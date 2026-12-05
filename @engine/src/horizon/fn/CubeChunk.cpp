// Direct column-surface LOD chunk builder with anisotropic vertical resolution (`yEdgeOf`),
// analytic Nyquist mip-filtering (`filterMeters = edge`), per-cube thermal & water bathymetry
// encoding, and curvature-safe merged water sheets (452 lines).
#include "horizon/type/CubeChunk.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "terrain/fn/Terrain.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace derivean {
namespace {

constexpr int Halo = 1;
constexpr int Side = CubeSide + 2 * Halo;
constexpr double WetDepth = 0.15;
constexpr float HeldSlope = 1.0f;

struct CubeColumnSample {
    terrain::TerrainColumn col;
    geometry::Vec3 dir;
    Material topMaterial{};
    int top{};
    double riverStage{ocean::DryWaterLevel};
    bool wet{};
    uint8_t thermal{};
};

void pushFace(FaceMesh& out, int axis, int sign, int plane, int lowU, int lowV, int sizeU, int sizeV,
              Material mat, uint8_t occ, uint8_t thermal = 0) {
    out.insert(out.end(), {
        int16_t(axis), int16_t(sign), int16_t(plane), int16_t(lowU), int16_t(lowV),
        int16_t(sizeU), int16_t(sizeV), packMaterialThermal(mat, thermal), int16_t(occ)
    });
}

bool evenU(uint8_t occ) { return (occ & 0x33) == ((occ >> 2) & 0x33); }
bool evenV(uint8_t occ) { return (occ & 0x0f) == (occ >> 4); }

uint8_t cornerOcc(bool e1, bool e2, bool diag) {
    return uint8_t((e1 && e2) ? 3 : int(e1) + int(e2) + int(diag));
}

} // namespace

CubeColumn buildCubes(const planet::Planet& planet, const geometry::TangentAnchor& anchor, CubeKey key,
                      const geomorphology::CascadeSampleProvider* cascade) {
    const auto start = std::chrono::steady_clock::now();
    CubeColumn result;
    result.key = key;
    result.detail = 1;

    const double edge = edgeOf(key.level);
    const double yEdge = yEdgeOf(key.level);
    const double riverStep = yEdge / CoverSteps;
    const double originX = key.x * CubeSide * edge;
    const double originZ = key.z * CubeSide * edge;
    const planet::PlanetSummary pSum = planet::planetMeta(planet);
    const double sea = pSum.seaLevel;

    std::vector<CubeColumnSample> grid(size_t(Side) * Side);
    const auto at = [&](int i, int j) -> CubeColumnSample& {
        return grid[size_t(j + Halo) * Side + size_t(i + Halo)];
    };

    planet::QueryHint hint{};
    const int seaAbove = int(std::ceil(sea / yEdge));

    const double bulkLavaK = std::clamp(pSum.surfaceKelvin, 1320.0, 1780.0);

    for (int j = -Halo; j < CubeSide + Halo; ++j) {
        const double lz = originZ + (j + 0.5) * edge;
        for (int i = -Halo; i < CubeSide + Halo; ++i) {
            const double lx = originX + (i + 0.5) * edge;
            CubeColumnSample& cell = at(i, j);
            cell.dir = geometry::normalized(anchor.up * anchor.radius + anchor.east * lx + anchor.south * lz);
            cell.col = planet::samplePlanetTerrain(planet, cell.dir, &hint, edge, cascade);
            cell.wet = cell.col.oceanConnected && cell.col.ground < sea - WetDepth;
            cell.top = int(std::floor(cell.col.ground / yEdge + 0.5));
            if (!cell.wet && cell.col.riverLevel > cell.col.ground) {
                const double stage = std::round(cell.col.riverLevel / riverStep) * riverStep;
                // A subpixel river can be resolved by a finer LOD. The
                // coarser quantized terrain keeps the same solid column.
                if (stage > std::max(cell.col.ground, cell.top * yEdge)) cell.riverStage = stage;
            } else if (cell.col.oceanConnected && key.level <= 4) {
                cell.top = cell.wet ? std::min(cell.top, seaAbove - 1) : std::max(cell.top, seaAbove);
            }
            cell.topMaterial = cell.col.surface;
            if (cell.col.geologicalLavaM > 0.0 && material::voxelIsMolten(cell.topMaterial)
                && cell.col.volcanicDeposit.lavaM + cell.col.volcanicDeposit.pyroclastM <= 0.0) {
                // Use the middle of the occupied interval of the quantized top cube.
                // A coastal height adjustment can move that interval above the true bed.
                const double low = (double(cell.top) - 1.0) * yEdge;
                const double high = std::min(double(cell.top) * yEdge, cell.col.ground);
                const double altitude = low < high ? 0.5 * (low + high) : cell.col.ground - 0.5 * yEdge;
                cell.topMaterial = terrain::solidAt(cell.col, cell.dir, altitude);
            }
            if (material::voxelIsMolten(cell.topMaterial)) {
                const geometry::Vec3 ecef = cell.dir * (anchor.radius + cell.col.ground);
                cell.thermal = encodeThermal(convectiveLavaKelvin(
                    ecef.x, ecef.y, ecef.z, bulkLavaK, moltenSolidusKelvin(cell.topMaterial), edge, 1, cell.col.primordialExposure));
            } else if (cell.col.primordialMeltFraction > 0.35) {
                const geometry::Vec3 ecef = cell.dir * (anchor.radius + cell.col.ground);
                cell.thermal = encodeThermal(thinCrustOverLavaKelvin(
                    ecef.x, ecef.y, ecef.z, bulkLavaK, moltenSolidusKelvin(cell.topMaterial), edge, 1, cell.col.primordialExposure));
            } else if (cell.col.impactHeatK > 300.0) {
                cell.thermal = encodeThermal(cell.col.temperatureK + cell.col.impactHeatK);
            }
        }
    }

    // Warm the solid Hadean crust bordering exposed primordial magma.
    const auto primordialLava = [](const CubeColumnSample& neighbor) {
        return neighbor.col.primordialMeltFraction > 0.35 && material::voxelIsMolten(neighbor.topMaterial);
    };
    for (int j = 0; j < CubeSide; ++j) {
        for (int i = 0; i < CubeSide; ++i) {
            CubeColumnSample& cell = at(i, j);
            if (cell.thermal != 0 || cell.wet) continue;
            if (primordialLava(at(i - 1, j)) || primordialLava(at(i + 1, j))
                || primordialLava(at(i, j - 1)) || primordialLava(at(i, j + 1))) {
                const geometry::Vec3 ecef = cell.dir * (anchor.radius + cell.col.ground);
                cell.thermal = encodeThermal(thinCrustOverLavaKelvin(
                    ecef.x, ecef.y, ecef.z, bulkLavaK, moltenSolidusKelvin(cell.topMaterial), edge, 1,
                    std::max(cell.col.primordialExposure, 0.38)));
            }
        }
    }

    // Precompute exact 4-corner ambient occlusion for every top face (U = z, V = x).
    std::array<uint8_t, size_t(CubeSide) * CubeSide> topOcc{};
    for (int j = 0; j < CubeSide; ++j) {
        for (int i = 0; i < CubeSide; ++i) {
            const int h = at(i, j).top;
            const auto higher = [&](int di, int dj) { return at(i + di, j + dj).top > h; };
            const bool xm = higher(-1, 0), xp = higher(1, 0), zm = higher(0, -1), zp = higher(0, 1);
            const uint8_t c0 = cornerOcc(zm, xm, higher(-1, -1));
            const uint8_t c1 = cornerOcc(zp, xm, higher(-1, 1));
            const uint8_t c2 = cornerOcc(zm, xp, higher(1, -1));
            const uint8_t c3 = cornerOcc(zp, xp, higher(1, 1));
            topOcc[size_t(j) * CubeSide + size_t(i)] = uint8_t(c0 | (c1 << 2) | (c2 << 4) | (c3 << 6));
        }
    }

    std::map<int, FaceMesh> slabs;

    // 1. Greedy-merged +Y top faces (axis = 1, U = z, V = x).
    std::array<uint8_t, size_t(CubeSide) * CubeSide> visited{};
    for (int i = 0; i < CubeSide; ++i) {
        for (int j = 0; j < CubeSide; ++j) {
            if (visited[size_t(j) * CubeSide + size_t(i)]) continue;
            const CubeColumnSample& cell = at(i, j);
            const int h = cell.top;
            const Material mat = cell.topMaterial;
            const uint8_t therm = cell.thermal;
            const uint8_t occ = topOcc[size_t(j) * CubeSide + size_t(i)];
            const auto same = [&](int ci, int cj) {
                if (visited[size_t(cj) * CubeSide + size_t(ci)]) return false;
                const CubeColumnSample& other = at(ci, cj);
                return other.top == h && other.topMaterial == mat && other.thermal == therm
                    && topOcc[size_t(cj) * CubeSide + size_t(ci)] == occ;
            };
            int sizeU = 1;
            if (evenU(occ)) {
                while (j + sizeU < CubeSide && same(i, j + sizeU)) ++sizeU;
            }
            int sizeV = 1;
            if (evenV(occ)) {
                while (i + sizeV < CubeSide) {
                    bool rowOk = true;
                    for (int dj = 0; dj < sizeU; ++dj) {
                        if (!same(i + sizeV, j + dj)) { rowOk = false; break; }
                    }
                    if (!rowOk) break;
                    ++sizeV;
                }
            }
            for (int di = 0; di < sizeV; ++di)
                for (int dj = 0; dj < sizeU; ++dj)
                    visited[size_t(j + dj) * CubeSide + size_t(i + di)] = 1;

            const int slab = floorDiv(h - 1, CubeSide);
            pushFace(slabs[slab], 1, 1, h - slab * CubeSide, j, i, sizeU, sizeV, mat, occ, therm);
        }
    }

    // 2. Exposed side risers (+/-X and +/-Z) emitted directly over [neighbor.top, cell.top) with zero 3D volume.
    for (int j = 0; j < CubeSide; ++j) {
        for (int i = 0; i < CubeSide; ++i) {
            const CubeColumnSample& cell = at(i, j);
            const double dx = at(i + 1, j).col.ground - at(i - 1, j).col.ground;
            const double dz = at(i, j + 1).col.ground - at(i, j - 1).col.ground;
            const float slope = float(std::hypot(dx, dz) / (2.0 * edge));
            // The loose-cover approximation must not extend a molten skin into deeper solid rock.
            const bool covered = slope <= HeldSlope && cell.col.cover > 0.25 && !material::voxelIsMolten(cell.col.surface);

            const auto matAt = [&](int y) {
                if (y == cell.top - 1) return cell.topMaterial;
                if (covered) return cell.col.surface;
                const double alt = std::min(cell.col.ground - 0.05, (double(y) + 0.5) * yEdge);
                const Material m = terrain::solidAt(cell.col, cell.dir, alt);
                return m == Material::Air ? Material::Limestone : m;
            };
            const auto thermAt = [&](int y, Material m) -> uint8_t {
                if (y == cell.top - 1) return cell.thermal;
                if (!material::voxelIsMolten(m)) return 0;
                const double alt = (double(y) + 0.5) * yEdge;
                const geometry::Vec3 ecef = cell.dir * (anchor.radius + alt);
                return encodeThermal(convectiveLavaKelvin(ecef.x, ecef.y, ecef.z, bulkLavaK, moltenSolidusKelvin(m), edge, 2, cell.col.primordialExposure));
            };
            const auto emitWall = [&](int axis, int sign, int plane, int fixedCoord, int yStart, int yEnd) {
                if (yStart >= yEnd) return;
                const int sMin = floorDiv(yStart, CubeSide);
                const int sMax = floorDiv(yEnd - 1, CubeSide);
                for (int slab = sMin; slab <= sMax; ++slab) {
                    const int slabBase = slab * CubeSide;
                    const int lo = std::max(yStart, slabBase);
                    const int hi = std::min(yEnd, slabBase + CubeSide);
                    FaceMesh& mesh = slabs[slab];
                    int y = lo;
                    while (y < hi) {
                        const Material m = matAt(y);
                        const uint8_t therm = thermAt(y, m);
                        int yRun = y + 1;
                        if (covered && therm == 0 && (hi < cell.top || cell.thermal == 0)) yRun = hi;
                        else while (yRun < hi && matAt(yRun) == m && thermAt(yRun, m) == therm) ++yRun;
                        const int localLo = y - slabBase;
                        const int spanY = yRun - y;
                        // Subtle bottom crease AO where a riser meets the step floor at yStart.
                        const bool touchesFloor = (y == yStart);
                        if (axis == 0) {
                            // X face: U = y, V = z; lowU corners are bits 0..1 and 4..5.
                            const uint8_t occ = (touchesFloor && spanY == 1) ? 0x11 : 0;
                            pushFace(mesh, 0, sign, plane, localLo, fixedCoord, spanY, 1, m, occ, therm);
                        } else {
                            // Z face: U = x, V = y; lowV corners are bits 0..1 and 2..3.
                            const uint8_t occ = (touchesFloor && spanY == 1) ? 0x05 : 0;
                            pushFace(mesh, 2, sign, plane, fixedCoord, localLo, 1, spanY, m, occ, therm);
                        }
                        y = yRun;
                    }
                }
            };

            emitWall(0, -1, i,     j, at(i - 1, j).top, cell.top);
            emitWall(0, +1, i + 1, j, at(i + 1, j).top, cell.top);
            emitWall(2, -1, j,     i, at(i, j - 1).top, cell.top);
            emitWall(2, +1, j + 1, i, at(i, j + 1).top, cell.top);
        }
    }

    for (auto& [slab, faces] : slabs) {
        if (faces.empty()) continue;
        result.faces += faces.size() / FaceWords;
        result.chunks.push_back(CubeChunk{0, key.level, {key.x, slab, key.z}, std::move(faces), {}, 4});
    }

    // Helper emitting merged water quads capped to <= 1024 m span so spherical curvature sagitta
    // stays <= 2 cm (down from +84 m on unsplit level-14 chunk quads).
    const int maxWaterSpan = std::max(1, std::min(CubeSide, int(std::floor(1024.0 / edge))));
    const auto emitWaterQuads = [&](FaceMesh& faces, int u0, int v0, int w, int h, uint8_t bedCode) {
        const int16_t matWord = packMaterialThermal(Material::Water, bedCode);
        for (int dv = 0; dv < h; dv += maxWaterSpan) {
            const int sh = std::min(maxWaterSpan, h - dv);
            for (int du = 0; du < w; du += maxWaterSpan) {
                const int sw = std::min(maxWaterSpan, w - du);
                faces.insert(faces.end(), {1, 1, 0, int16_t(u0 + du), int16_t(v0 + dv), int16_t(sw), int16_t(sh), matWord, 0});
            }
        }
    };
    // Quantizes local water depth into 6 free GPU face bits (1 = 0 m dry apron, 2..63 = 1..62 m)
    // so Water.vert.slang clamps waves & tsunamis accurately beyond the 512 m WaterFlowGrid.
    const auto encodeBedDepthCode = [](double depthM) -> uint8_t {
        if (depthM <= 0.0) return 1;
        return uint8_t(std::clamp(1 + int(std::ceil(depthM)), 2, 63));
    };

    // Ocean water sheet at sea level over wet columns + fine-LOD coastal run-up apron only where
    // directly adjacent to real open ocean (prevents apron flooding behind coastal dunes/cliffs).
    const bool hasOcean = sea > -50000.0;
    const double runupLimit = sea + 3.6;
    bool anyWet = false;
    std::vector<int32_t> mask(size_t(CubeSide) * CubeSide, 0);
    if (hasOcean) {
        const bool allowApron = key.level <= 3;
        for (int j = 0; j < CubeSide; ++j) {
            for (int i = 0; i < CubeSide; ++i) {
                const CubeColumnSample& cell = at(i, j);
                bool emit = cell.wet;
                if (!emit && allowApron && cell.col.oceanConnected && cell.col.ground < runupLimit) {
                    emit = at(i - 1, j).wet || at(i + 1, j).wet || at(i, j - 1).wet || at(i, j + 1).wet;
                }
                if (!emit) continue;
                const uint8_t bedCode = encodeBedDepthCode(sea - cell.col.ground);
                // On coarse levels >= 5, bucket bedCode to reduce face count while keeping shallow vs deep accurate.
                const uint8_t bucket = key.level <= 4 ? bedCode : uint8_t(bedCode <= 6 ? bedCode : 63);
                mask[size_t(i) * CubeSide + j] = int32_t(bucket);
                anyWet = true;
            }
        }
    }
    if (anyWet && !result.chunks.empty()) {
        WaterSheet sheet{sea, {}, true, true};
        if (key.level <= 7) {
            // Chunk-aligned uniform ocean grid across levels 1..7 (cardinal reach 3072 m): exact 2:1
            // dyadic quad steps (1..64 m) with zero T-junction cracks; oceanVertexFade reaches 0 before level 8.
            const int fineMax = 4;
            const auto always = [](int32_t) { return true; };
            mergeMask(mask, CubeSide, CubeSide, always, always, [&](int u, int v, int width, int height, int32_t code) {
                const int16_t matWord = packMaterialThermal(Material::Water, uint8_t(code));
                for (int cv = v; cv < v + height; ) {
                    const int nextV = std::min(v + height, ((cv / fineMax) + 1) * fineMax);
                    for (int cu = u; cu < u + width; ) {
                        const int nextU = std::min(u + width, ((cu / fineMax) + 1) * fineMax);
                        sheet.faces.insert(sheet.faces.end(),
                            {1, 1, 0, int16_t(cu), int16_t(cv), int16_t(nextU - cu), int16_t(nextV - cv), matWord, 0});
                        cu = nextU;
                    }
                    cv = nextV;
                }
            });
        } else {
            const auto always = [](int32_t) { return true; };
            mergeMask(mask, CubeSide, CubeSide, always, always, [&](int u, int v, int width, int height, int32_t code) {
                emitWaterQuads(sheet.faces, u, v, width, height, uint8_t(code));
            });
        }
        result.chunks.back().water.push_back(std::move(sheet));
    }

    // Inland standing heads and channel sections come from the same terrain snapshot.
    if (!result.chunks.empty()) {
        std::array<double, size_t(Side) * Side> stageGrid{};
        std::array<uint8_t, size_t(Side) * Side> freshWet{};
        std::array<uint8_t, size_t(Side) * Side> freshSaline{};
        const auto sIdx = [&](int i, int j) -> size_t { return size_t(j + Halo) * Side + size_t(i + Halo); };
        bool anyFresh = false;
        for (int j = -Halo; j < CubeSide + Halo; ++j) {
            for (int i = -Halo; i < CubeSide + Halo; ++i) {
                const CubeColumnSample& cell = at(i, j);
                const bool river = cell.riverStage != ocean::DryWaterLevel;
                if (cell.wet || (!river && cell.col.freshwaterLevel <= cell.col.ground + WetDepth)) continue;
                const size_t idx = sIdx(i, j);
                freshWet[idx] = 1;
                stageGrid[idx] = river ? cell.riverStage : std::round(cell.col.freshwaterLevel * 2.0) * 0.5;
                freshSaline[idx] = !river && cell.col.marinePool ? 1 : 0;
                if (i >= 0 && i < CubeSide && j >= 0 && j < CubeSide) anyFresh = true;
            }
        }
        if (anyFresh) {
            // Contain interpolated standing heads. Channel footprints are already clipped by the simulation.
            for (int pass = 0; pass < 2; ++pass) {
                std::array<uint8_t, size_t(Side) * Side> nextWet = freshWet;
                for (int j = 0; j < CubeSide; ++j) {
                    for (int i = 0; i < CubeSide; ++i) {
                        const size_t idx = sIdx(i, j);
                        if (!freshWet[idx] || at(i, j).riverStage != ocean::DryWaterLevel) continue;
                        const double stageM = stageGrid[idx];
                        const auto leaks = [&](int ni, int nj) {
                            const size_t nIdx = sIdx(ni, nj);
                            if (freshWet[nIdx] || at(ni, nj).wet) return false;
                            return at(ni, nj).col.ground < stageM - 0.35;
                        };
                        if (leaks(i - 1, j) || leaks(i + 1, j) || leaks(i, j - 1) || leaks(i, j + 1)) {
                            nextWet[idx] = 0;
                        }
                    }
                }
                freshWet = nextWet;
            }

            using SheetKey = std::pair<double, bool>;
            std::map<SheetKey, std::vector<int32_t>> freshMasks;
            std::map<SheetKey, FaceMesh> freshFaces;
            for (int j = 0; j < CubeSide; ++j) {
                for (int i = 0; i < CubeSide; ++i) {
                    const size_t idx = sIdx(i, j);
                    if (!freshWet[idx]) continue;
                    const CubeColumnSample& cell = at(i, j);
                    const bool river = cell.riverStage != ocean::DryWaterLevel;
                    const bool saline = freshSaline[idx] != 0;
                    const double stageM = stageGrid[idx];
                    const SheetKey sheetKey{stageM, saline};
                    const uint8_t bedCode = encodeBedDepthCode(stageM - cell.col.ground);
                    if (river) {
                        emitWaterQuads(freshFaces[sheetKey], j, i, 1, 1, bedCode);
                    } else {
                        auto& fm = freshMasks[sheetKey];
                        if (fm.empty()) fm.assign(size_t(CubeSide) * CubeSide, 0);
                        fm[size_t(i) * CubeSide + size_t(j)] = int32_t(bedCode);
                    }

                    // Emit vertical waterfall/step risers onto lower adjacent river/lake bins or wet sea.
                    const auto checkStep = [&](int axis, int sign, int plane, int fixedCoord, int ni, int nj) {
                        const size_t nIdx = sIdx(ni, nj);
                        double lowerM = stageM;
                        if (freshWet[nIdx]) {
                            if (stageGrid[nIdx] >= stageM) return;
                            lowerM = stageGrid[nIdx];
                        } else if (at(ni, nj).wet && sea < stageM - 0.10) {
                            lowerM = sea;
                        } else {
                            return;
                        }
                        const auto emitStep = [&](int bottom, int height, uint16_t fraction) {
                            const int u = axis == 0 ? bottom : fixedCoord;
                            const int v = axis == 0 ? fixedCoord : bottom;
                            const int width = axis == 0 ? height : 1;
                            const int depth = axis == 0 ? 1 : height;
                            auto& faces = freshFaces[sheetKey];
                            faces.insert(faces.end(), {int16_t(axis), int16_t(sign), int16_t(plane), int16_t(u),
                                int16_t(v), int16_t(width), int16_t(depth),
                                packMaterialThermal(Material::Water, bedCode), int16_t(fraction)});
                        };
                        if (river || at(ni, nj).riverStage != ocean::DryWaterLevel) {
                            // Clip the stepped interface to the rendered solid top face and paid bed.
                            const double exposed = stageM - std::max(lowerM, std::min(cell.col.ground, double(cell.top) * yEdge));
                            const int steps = std::clamp(int(std::floor(exposed / riverStep + 1e-6)), 0, 32000 * CoverSteps);
                            const int full = steps / CoverSteps, partial = steps % CoverSteps;
                            if (full > 0) emitStep(-full, full, 0);
                            if (partial > 0) emitStep(-full - 1, 1, coverFace(CoverSteps - partial, CoverSteps));
                        } else {
                            const int steps = std::clamp(int(std::ceil((stageM - lowerM) / yEdge)), 1, 32000);
                            emitStep(-steps, steps, 0);
                        }
                    };
                    checkStep(0, -1, i,     j, i - 1, j);
                    checkStep(0, +1, i + 1, j, i + 1, j);
                    checkStep(2, -1, j,     i, i, j - 1);
                    checkStep(2, +1, j + 1, i, i, j + 1);
                }
            }
            const auto always = [](int32_t) { return true; };
            for (auto& [stage, fm] : freshMasks) {
                auto& faces = freshFaces[stage];
                mergeMask(fm, CubeSide, CubeSide, always, always, [&](int u, int v, int width, int height, int32_t code) {
                    emitWaterQuads(faces, u, v, width, height, uint8_t(code));
                });
            }
            for (auto& [stage, faces] : freshFaces) {
                if (!faces.empty()) result.chunks.back().water.push_back({stage.first, std::move(faces), false, stage.second});
            }
        }
    }

    result.milliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    return result;
}

} // namespace derivean
