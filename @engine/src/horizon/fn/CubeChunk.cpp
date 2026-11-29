// Direct column-surface LOD chunk builder with anisotropic vertical resolution (`yEdgeOf`),
// analytic Nyquist mip-filtering (`filterMeters = edge`), and per-cube thermal encoding. Emits
// greedy-merged tops and only exposed side risers without allocating a dense 3D Voxels volume (~340 lines).
#include "horizon/type/CubeChunk.hpp"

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
    sim::SphereTerrainColumn col;
    sim::Vec3 dir;
    int top{};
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

CubeColumn buildCubes(const sim::SpherePlanet& planet, const sim::TangentAnchor& anchor, CubeKey key) {
    const auto start = std::chrono::steady_clock::now();
    CubeColumn result;
    result.key = key;
    result.detail = 1;

    const double edge = edgeOf(key.level);
    const double yEdge = yEdgeOf(key.level);
    const double originX = key.x * CubeSide * edge;
    const double originZ = key.z * CubeSide * edge;
    const double sea = planet.seaLevel;

    std::vector<CubeColumnSample> grid(size_t(Side) * Side);
    const auto at = [&](int i, int j) -> CubeColumnSample& {
        return grid[size_t(j + Halo) * Side + size_t(i + Halo)];
    };

    int32_t hint = -1;
    const int seaAbove = int(std::ceil(sea / yEdge));

    const double bulkLavaK = std::clamp(planet.surfaceKelvin, 1320.0, 1780.0);

    for (int j = -Halo; j < CubeSide + Halo; ++j) {
        const double lz = originZ + (j + 0.5) * edge;
        for (int i = -Halo; i < CubeSide + Halo; ++i) {
            const double lx = originX + (i + 0.5) * edge;
            CubeColumnSample& cell = at(i, j);
            cell.dir = sim::normalized(anchor.up * anchor.radius + anchor.east * lx + anchor.south * lz);
            cell.col = sim::sampleSphereTerrain(planet, cell.dir, &hint, edge);
            cell.wet = cell.col.oceanConnected && cell.col.ground < sea - WetDepth;
            cell.top = int(std::floor(cell.col.ground / yEdge + 0.5));
            if (cell.col.oceanConnected) {
                cell.top = cell.wet ? std::min(cell.top, seaAbove - 1) : std::max(cell.top, seaAbove);
            }
            if (sim::voxelIsMolten(cell.col.surface)) {
                const sim::Vec3 ecef = cell.dir * (anchor.radius + cell.col.ground);
                cell.thermal = encodeThermal(convectiveLavaKelvin(
                    ecef.x, ecef.y, ecef.z, bulkLavaK, moltenSolidusKelvin(cell.col.surface), edge, 1));
            } else if (cell.col.primordialMeltFraction > 0.35
                       && sim::voxelIsMolten(sim::sphereSolidAt(planet, cell.col, cell.dir, cell.col.ground - double(VoxelSize) * 1.5))) {
                const sim::Vec3 ecef = cell.dir * (anchor.radius + cell.col.ground);
                cell.thermal = encodeThermal(thinCrustOverLavaKelvin(
                    ecef.x, ecef.y, ecef.z, bulkLavaK, moltenSolidusKelvin(cell.col.surface), edge, 1));
            } else if (cell.col.impactHeatK > 300.0) {
                cell.thermal = encodeThermal(cell.col.temperatureK + cell.col.impactHeatK);
            }
        }
    }

    // Warm solid crust columns bordering molten magma so Hadean crust margins transition smoothly.
    for (int j = 0; j < CubeSide; ++j) {
        for (int i = 0; i < CubeSide; ++i) {
            CubeColumnSample& cell = at(i, j);
            if (cell.thermal != 0 || cell.wet) continue;
            const bool touchesMolten = sim::voxelIsMolten(at(i - 1, j).col.surface)
                                    || sim::voxelIsMolten(at(i + 1, j).col.surface)
                                    || sim::voxelIsMolten(at(i, j - 1).col.surface)
                                    || sim::voxelIsMolten(at(i, j + 1).col.surface);
            if (touchesMolten) {
                const sim::Vec3 ecef = cell.dir * (anchor.radius + cell.col.ground);
                cell.thermal = encodeThermal(thinCrustOverLavaKelvin(
                    ecef.x, ecef.y, ecef.z, bulkLavaK, moltenSolidusKelvin(cell.col.surface), edge, 1));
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
            const Material mat = cell.col.surface;
            const uint8_t therm = cell.thermal;
            const uint8_t occ = topOcc[size_t(j) * CubeSide + size_t(i)];
            const auto same = [&](int ci, int cj) {
                if (visited[size_t(cj) * CubeSide + size_t(ci)]) return false;
                const CubeColumnSample& other = at(ci, cj);
                return other.top == h && other.col.surface == mat && other.thermal == therm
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
            const bool covered = slope <= HeldSlope && cell.col.cover > 0.25 && !sim::voxelIsMolten(cell.col.surface);

            const auto matAt = [&](int y) {
                if (covered || y == cell.top - 1) return cell.col.surface;
                const double alt = std::min(cell.col.ground - 0.05, (double(y) + 0.5) * yEdge);
                const Material m = sim::sphereSolidAt(planet, cell.col, cell.dir, alt);
                return m == Material::Air ? Material::Limestone : m;
            };
            const auto thermAt = [&](int y, Material m) -> uint8_t {
                if (y == cell.top - 1) return cell.thermal;
                if (!sim::voxelIsMolten(m)) return 0;
                const double alt = (double(y) + 0.5) * yEdge;
                const sim::Vec3 ecef = cell.dir * (anchor.radius + alt);
                return encodeThermal(convectiveLavaKelvin(ecef.x, ecef.y, ecef.z, bulkLavaK, moltenSolidusKelvin(m), edge, 2));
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

    // Ocean water sheet at sea level over wet columns + 2.8 m coastal run-up apron connected to real ocean.
    const bool hasOcean = sea > -50000.0;
    const double runupLimit = sea + 2.8;
    bool anyWet = false;
    std::vector<int32_t> mask(size_t(CubeSide) * CubeSide, 0);
    if (hasOcean) {
        bool nearSea = false;
        bool hasLowBeach = false;
        for (int j = -Halo; j < CubeSide + Halo; ++j)
            for (int i = -Halo; i < CubeSide + Halo; ++i) {
                if (at(i, j).wet) nearSea = true;
                else if (at(i, j).col.oceanConnected && at(i, j).col.ground < runupLimit) hasLowBeach = true;
            }
        if (!nearSea && hasLowBeach) {
            const double cx = originX + 0.5 * CubeSide * edge;
            const double cz = originZ + 0.5 * CubeSide * edge;
            constexpr double ProbeDist = 48.0;
            constexpr std::array<std::pair<double, double>, 4> Probes{{{ProbeDist, 0}, {-ProbeDist, 0}, {0, ProbeDist}, {0, -ProbeDist}}};
            for (auto [ox, oz] : Probes) {
                const sim::Vec3 pDir = sim::normalized(anchor.up * anchor.radius + anchor.east * (cx + ox) + anchor.south * (cz + oz));
                const sim::SphereTerrainColumn probe = sim::sampleSphereTerrain(planet, pDir, &hint, edge);
                if (probe.oceanConnected && probe.ground < sea - WetDepth) {
                    nearSea = true;
                    break;
                }
            }
        }
        if (nearSea) {
            for (int j = 0; j < CubeSide; ++j)
                for (int i = 0; i < CubeSide; ++i)
                    if (at(i, j).wet || (at(i, j).col.oceanConnected && at(i, j).col.ground < runupLimit)) {
                        mask[size_t(i) * CubeSide + j] = 1;
                        anyWet = true;
                    }
        }
    }
    if (anyWet && !result.chunks.empty()) {
        WaterSheet sheet{sea, {}, true, true};
        if (key.level <= 3) {
            const int step = key.level <= 1 ? 1 : (key.level == 2 ? 2 : 4);
            for (int u = 0; u < CubeSide; u += step) {
                for (int v = 0; v < CubeSide; v += step) {
                    bool tileWet = false;
                    for (int du = 0; du < step && !tileWet; ++du)
                        for (int dv = 0; dv < step && !tileWet; ++dv)
                            tileWet = mask[size_t(v + dv) * CubeSide + size_t(u + du)] != 0;
                    if (!tileWet) continue;
                    sheet.faces.insert(sheet.faces.end(),
                        {1, 1, 0, int16_t(u), int16_t(v), int16_t(step), int16_t(step), int16_t(Material::Water), 0});
                }
            }
        } else {
            const auto always = [](int32_t) { return true; };
            mergeMask(mask, CubeSide, CubeSide, always, always, [&](int u, int v, int width, int height, int32_t) {
                sheet.faces.insert(sheet.faces.end(), {1, 1, 0, int16_t(u), int16_t(v), int16_t(width), int16_t(height), int16_t(Material::Water), 0});
            });
        }
        result.chunks.back().water.push_back(std::move(sheet));
    }

    // Inland freshwater lake & river WaterSheets from persisted Priority-Flood drainage (DREV-014).
    if (!result.chunks.empty()) {
        std::map<std::pair<int, bool>, std::vector<int32_t>> freshMasks;
        for (int j = 0; j < CubeSide; ++j) {
            for (int i = 0; i < CubeSide; ++i) {
                const CubeColumnSample& cell = at(i, j);
                if (cell.wet || cell.col.freshwaterLevel <= cell.col.ground + WetDepth) continue;
                const int bin = int(std::lround(cell.col.freshwaterLevel * 2.0));
                auto& fm = freshMasks[{bin, cell.col.marinePool}];
                if (fm.empty()) fm.assign(size_t(CubeSide) * CubeSide, 0);
                fm[size_t(i) * CubeSide + size_t(j)] = 1;
            }
        }
        const auto always = [](int32_t) { return true; };
        for (auto& [stage, fm] : freshMasks) {
            const auto [bin, saline] = stage;
            WaterSheet freshSheet{double(bin) * 0.5, {}, false, saline};
            mergeMask(fm, CubeSide, CubeSide, always, always, [&](int u, int v, int width, int height, int32_t) {
                freshSheet.faces.insert(freshSheet.faces.end(),
                    {1, 1, 0, int16_t(u), int16_t(v), int16_t(width), int16_t(height), int16_t(Material::Water), 0});
            });
            if (!freshSheet.faces.empty()) result.chunks.back().water.push_back(std::move(freshSheet));
        }
    }

    result.milliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    return result;
}

} // namespace derivean
