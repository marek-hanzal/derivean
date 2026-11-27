#include "horizon/type/CubeChunk.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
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
};

} // namespace

CubeColumn buildCubes(const sim::SpherePlanet& planet, const sim::TangentAnchor& anchor, CubeKey key) {
    const auto start = std::chrono::steady_clock::now();
    CubeColumn result;
    result.key = key;
    result.detail = 1;

    const double edge = edgeOf(key.level);
    const double originX = key.x * CubeSide * edge;
    const double originZ = key.z * CubeSide * edge;
    const double sea = planet.seaLevel;

    std::vector<CubeColumnSample> grid(size_t(Side) * Side);
    const auto at = [&](int i, int j) -> CubeColumnSample& {
        return grid[size_t(j + Halo) * Side + size_t(i + Halo)];
    };

    int32_t hint = -1;
    int lowest = std::numeric_limits<int>::max();
    int highest = std::numeric_limits<int>::lowest();
    const int seaAbove = int(std::ceil(sea / edge));

    for (int j = -Halo; j < CubeSide + Halo; ++j) {
        const double lz = originZ + (j + 0.5) * edge;
        for (int i = -Halo; i < CubeSide + Halo; ++i) {
            const double lx = originX + (i + 0.5) * edge;
            CubeColumnSample& cell = at(i, j);
            cell.dir = sim::normalized(anchor.up * anchor.radius + anchor.east * lx + anchor.south * lz);
            cell.col = sim::sampleSphereTerrain(planet, cell.dir, &hint);
            cell.wet = cell.col.ground < sea - WetDepth;
            cell.top = int(std::floor(cell.col.ground / edge + 0.5));
            cell.top = cell.wet ? std::min(cell.top, seaAbove - 1) : std::max(cell.top, seaAbove);
            lowest = std::min(lowest, cell.top);
            highest = std::max(highest, cell.top);
        }
    }

    const int below = lowest - 2;
    Voxels cubes({{-Halo, below, -Halo}, {CubeSide + Halo, highest + 1, CubeSide + Halo}});
    for (int j = -Halo; j < CubeSide + Halo; ++j)
        for (int i = -Halo; i < CubeSide + Halo; ++i) {
            const CubeColumnSample& cell = at(i, j);
            for (int y = below; y < cell.top; ++y) cubes[{i, y, j}] = Material::Bedrock;
            if (i < 0 || j < 0 || i >= CubeSide || j >= CubeSide) continue;
            cubes[{i, cell.top - 1, j}] = cell.col.surface;
            const double dx = at(i + 1, j).col.ground - at(i - 1, j).col.ground;
            const double dz = at(i, j + 1).col.ground - at(i, j - 1).col.ground;
            const float slope = float(std::hypot(dx, dz) / (2.0 * edge));
            const bool covered = slope <= HeldSlope && cell.col.cover > 0.25;
            const int open = std::min({at(i - 1, j).top, at(i + 1, j).top, at(i, j - 1).top, at(i, j + 1).top});
            for (int y = open; y < cell.top - 1; ++y)
                cubes[{i, y, j}] = covered ? cell.col.surface : sim::sphereSolidAt(planet, cell.col, cell.dir, (y + 0.5) * edge);
        }

    for (int level = floorDiv(lowest - 1, CubeSide); level <= floorDiv(highest - 1, CubeSide); ++level) {
        const Bounds part{{0, std::max(level * CubeSide, lowest - 1), 0}, {CubeSide, std::min((level + 1) * CubeSide, highest), CubeSide}};
        CubeChunk chunk{0, key.level, {key.x, level, key.z}, meshFaces(cubes, part), {}, 4};
        const int16_t rise = int16_t(part.min.y - level * CubeSide);
        for (size_t face = 0; face < chunk.faces.size(); face += FaceWords)
            chunk.faces[face + (chunk.faces[face] == 1 ? 2 : chunk.faces[face] == 0 ? 3 : 4)] += rise;
        result.faces += chunk.faces.size() / FaceWords;
        if (!chunk.faces.empty()) result.chunks.push_back(std::move(chunk));
    }

    // Ocean water sheet at sea level over wet columns (greedy-merged rectangles).
    bool anyWet = false;
    std::vector<int32_t> mask(size_t(CubeSide) * CubeSide, 0);
    for (int j = 0; j < CubeSide; ++j)
        for (int i = 0; i < CubeSide; ++i)
            if (at(i, j).wet) {
                mask[size_t(i) * CubeSide + j] = 1;
                anyWet = true;
            }
    if (anyWet && !result.chunks.empty()) {
        WaterSheet sheet{sea, {}};
        const auto always = [](int32_t) { return true; };
        mergeMask(mask, CubeSide, CubeSide, always, always, [&](int u, int v, int width, int height, int32_t) {
            sheet.faces.insert(sheet.faces.end(), {1, 1, 0, int16_t(u), int16_t(v), int16_t(width), int16_t(height), int16_t(Material::Water), 0});
        });
        result.chunks.back().water.push_back(std::move(sheet));
    }

    result.milliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    return result;
}

} // namespace derivean
