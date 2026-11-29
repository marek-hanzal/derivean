// Horton (1933) infiltration-excess & Dunne & Black (1970) saturation-excess local rainfall ponding on sky-open voxels.
// See docs/credits/hydrology.md#voxel-water-at-play-time and docs/simulation/voxel-water.md.
#include "water/type/WaterTransfer.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean {
namespace {

constexpr Cell Up{0, 1, 0};
constexpr double UnitsPerMetre = WaterUnits / double(VoxelSize);
constexpr int MaxWaterStack = 16;

struct ColumnSpan {
    int minY{};
    int maxY{};
};

using ColumnExtents = std::unordered_map<Cell, ColumnSpan, CellHash>;

ColumnExtents loadedColumnExtents(const VoxelWorld& world, std::optional<Bounds> chunkWindow = std::nullopt) {
    ColumnExtents out;
    for (const auto& [key, chunk] : world.chunks) {
        if (chunkWindow && (key.x < chunkWindow->min.x || key.x > chunkWindow->max.x
                            || key.z < chunkWindow->min.z || key.z > chunkWindow->max.z)) {
            continue;
        }
        const auto [it, inserted] = out.try_emplace({key.x, 0, key.z}, ColumnSpan{key.y, key.y});
        if (!inserted) {
            it->second.minY = std::min(it->second.minY, key.y);
            it->second.maxY = std::max(it->second.maxY, key.y);
        }
    }
    return out;
}

bool skyKnownAbove(const VoxelWorld& world, Cell colKey, int startChunkY, int maxLoadedY) {
    if (!world.streamed) return true;
    const auto skyIt = world.streamed->sky.find(colKey);
    if (skyIt == world.streamed->sky.end()) return false;
    const int last = std::max(maxLoadedY, skyIt->second - 1);
    for (int cy = startChunkY; cy <= last; ++cy) {
        if (!known(world, {colKey.x, cy, colKey.z})) return false;
    }
    return true;
}

void depositRainColumn(WaterState& state, const VoxelWorld& world, const WaterEnvironment& env,
                       Cell colKey, ColumnSpan span, int x, int z, double dt) {
    const Cell creditKey{x, 0, z};
    auto clearCredit = [&]() { state.rainCredit.erase(creditKey); };

    if (world.streamed && !world.streamed->sky.contains(colKey)) {
        clearCredit();
        return;
    }

    // Locate the highest non-air voxel in this column; unknown chunks above block sky proof.
    bool found = false;
    Cell ground{};
    Material groundMat = Material::Air;
    for (int cy = span.maxY; cy >= span.minY && !found; --cy) {
        const Cell cKey{colKey.x, cy, colKey.z};
        if (!known(world, cKey)) {
            clearCredit();
            return;
        }
        if (!world.chunks.contains(cKey)) continue;
        const auto bounds = chunkBounds(cKey);
        for (int y = bounds.max.y - 1; y >= bounds.min.y; --y) {
            const Material m = materialAt(world, {x, y, z});
            if (m != Material::Air) {
                found = true;
                ground = {x, y, z};
                groundMat = m;
                break;
            }
        }
    }
    if (!found) {
        clearCredit();
        return;
    }

    const auto& soil = materialInfo(groundMat);
    // Reject gas/liquid surfaces (e.g. exposed magma) while permitting loaded Bedrock/solid/granular rock.
    if (soil.matter == Matter::Gas || soil.matter == Matter::Liquid) {
        clearCredit();
        return;
    }

    // Skip underwater ocean beds and unverified sky columns.
    if (double(ground.y + 1) * double(VoxelSize) <= env.rainSeaLevel) {
        clearCredit();
        return;
    }
    const Cell above = ground + Up;
    if (!known(world, chunkOf(above)) || materialAt(world, above) != Material::Air
        || !skyKnownAbove(world, colKey, chunkOf(above).y, span.maxY)) {
        clearCredit();
        return;
    }

    const double rate = env.rainAt ? env.rainAt(ground) : env.rainRateMs;
    if (!(rate > 0.0)) {
        clearCredit();
        return;
    }

    // Walk to top of any existing standing puddle so deep basins keep filling cleanly.
    const bool bareGround = waterAt(state, above) == 0;
    Cell surface = above;
    for (int step = 0; step < MaxWaterStack; ++step) {
        if (waterAt(state, surface) < WaterUnits) break;
        const Cell next = surface + Up;
        if (!known(world, chunkOf(next)) || materialAt(world, next) != Material::Air) break;
        surface = next;
    }
    const int room = std::max(0, WaterUnits - waterAt(state, surface));

    // Only bare porous ground infiltrates rain directly; once a puddle exists, SurfaceExchange owns Darcy infiltration.
    const int cap = bareGround ? poreCapacity(soil) : 0;
    const auto poreIt = cap > 0 ? state.poreWater.find(ground) : state.poreWater.end();
    const int pores = poreIt == state.poreWater.end() ? 0 : poreIt->second;
    const int freePores = cap > 0 ? std::max(0, cap - pores) : 0;

    // Horton (1933) infiltration capacity during dt caps how much rain can infiltrate directly.
    const double kSat = double(soil.conductivity);
    const int maxSoak = freePores > 0
        ? (rate <= kSat ? freePores : std::min(freePores, int(std::floor(kSat * dt * UnitsPerMetre))))
        : 0;
    const int totalRoom = maxSoak + room;
    if (totalRoom <= 0) {
        clearCredit();
        return;
    }

    // Accumulate fractional depth credit (never stores whole water units; exact budget closure).
    double& credit = state.rainCredit[creditKey];
    credit += rate * dt * UnitsPerMetre;
    const int units = int(std::min(double(totalRoom), std::floor(credit)));
    if (units <= 0) return;
    credit = (units == totalRoom) ? 0.0 : (credit - double(units));
    if (credit <= 0.0) state.rainCredit.erase(creditKey);

    // Partition units between Horton/Dunne pore infiltration and overland surface ponding without exceeding K_sat.
    const int directSoak = std::min(units, maxSoak);
    const int pond = std::min(units - directSoak, room);
    if (directSoak > 0) {
        state.poreWater[ground] = pores + directSoak;
        state.budget.infiltrated += uint64_t(directSoak);
        state.budget.rainInflow += uint64_t(directSoak);
    }
    if (pond > 0) {
        addWater(state, surface, pond);
        state.budget.rainInflow += uint64_t(pond);
    }
}

} // namespace

void applyRainPonding(WaterState& state, const VoxelWorld& world, const WaterEnvironment& env) {
    if (!env.rainAt && !(env.rainRateMs > 0.0)) {
        if (!state.rainCredit.empty()) state.rainCredit.clear();
        return;
    }
    if (world.chunks.empty()) {
        if (!state.rainCredit.empty()) state.rainCredit.clear();
        return;
    }

    const uint64_t phase = state.ticks % WaterExchangeTicks;
    const double dt = double(WaterExchangeTicks) * WaterTick;

    if (env.rainCenter.has_value()) {
        const Cell center = *env.rainCenter;
        const int radius = std::clamp(env.rainRadiusVoxels, 0, 128);
        const int64_t r2 = int64_t(radius) * int64_t(radius);
        if (phase == 0 && !state.rainCredit.empty()) {
            const int64_t keep = int64_t(radius) + 16;
            const int64_t keep2 = keep * keep;
            std::erase_if(state.rainCredit, [&](const auto& kv) {
                const int64_t dx = int64_t(kv.first.x) - int64_t(center.x);
                const int64_t dz = int64_t(kv.first.z) - int64_t(center.z);
                return dx * dx + dz * dz > keep2 || !(kv.second > 0.0);
            });
        }
        const Bounds chunkWin{
            {floorDiv(center.x - radius, ChunkSide), 0, floorDiv(center.z - radius, ChunkSide)},
            {floorDiv(center.x + radius, ChunkSide), 0, floorDiv(center.z + radius, ChunkSide)},
        };
        const ColumnExtents extents = loadedColumnExtents(world, chunkWin);
        if (extents.empty()) return;
        for (int dz = -radius; dz <= radius; ++dz) {
            const int z = center.z + dz;
            const int cz = floorDiv(z, ChunkSide);
            for (int dx = -radius; dx <= radius; ++dx) {
                if (int64_t(dx) * int64_t(dx) + int64_t(dz) * int64_t(dz) > r2) continue;
                const int x = center.x + dx;
                if (CellHash{}({x, 0, z}) % WaterExchangeTicks != phase) continue;
                const Cell colKey{floorDiv(x, ChunkSide), 0, cz};
                const auto extIt = extents.find(colKey);
                if (extIt == extents.end()) continue;
                depositRainColumn(state, world, env, colKey, extIt->second, x, z, dt);
            }
        }
        return;
    }

    // Standalone worlds without rainCenter deposit across every loaded column in deterministic chunk order.
    const ColumnExtents extents = loadedColumnExtents(world);
    if (phase == 0 && !state.rainCredit.empty()) {
        std::erase_if(state.rainCredit, [&](const auto& kv) {
            const Cell colKey{floorDiv(kv.first.x, ChunkSide), 0, floorDiv(kv.first.z, ChunkSide)};
            return !(kv.second > 0.0) || !extents.contains(colKey);
        });
    }
    std::vector<Cell> cols;
    cols.reserve(extents.size());
    for (const auto& [colKey, _] : extents) cols.push_back(colKey);
    std::sort(cols.begin(), cols.end(), [](Cell a, Cell b) {
        return a.z != b.z ? a.z < b.z : a.x < b.x;
    });
    for (Cell colKey : cols) {
        const ColumnSpan span = extents.at(colKey);
        const int x0 = colKey.x * ChunkSide;
        const int z0 = colKey.z * ChunkSide;
        for (int z = z0; z < z0 + ChunkSide; ++z) {
            for (int x = x0; x < x0 + ChunkSide; ++x) {
                if (CellHash{}({x, 0, z}) % WaterExchangeTicks != phase) continue;
                depositRainColumn(state, world, env, colKey, span, x, z, dt);
            }
        }
    }
}

} // namespace derivean
