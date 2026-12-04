#include "planet/fn/SurfaceContext.hpp"
#include "game/type/AshFall.hpp"
#include "terrain/fn/Terrain.hpp"

#include "game/type/Game.hpp"
#include "game/type/TerrainCover.hpp"
#include "game/type/WorldProjection.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean {
namespace {

// One horizontal chunk per frame gets at most one full promotion per exposed surface cell.
// This budgets collider work when several hours of fallout arrived during a calendar jump.
constexpr int PassLimit = CoverSteps;
constexpr double RetryPeriod = 0.5;
constexpr size_t NoStamp = std::numeric_limits<size_t>::max();
constexpr double AshStepMass = materialInfo(Material::VolcanicAsh).density * CoverStepHeight;

Cell horizontal(Cell p) { return {p.x, 0, p.z}; }

geometry::Vec3 directionAt(const Game& game, double x, double z) {
    return geometry::normalized(game.anchor.up * game.anchor.radius + game.anchor.east * x + game.anchor.south * z);
}

int doseAt(const weather::SpectralAir& air, geometry::Vec3 direction) {
    const double mass = volcanism::volcanicAshFallAt(air, direction);
    return int(std::min(mass / AshStepMass, double(std::numeric_limits<int>::max())));
}

geometry::Vec3 chunkMidpoint(const Game& game, Cell key) {
    return directionAt(game, (key.x + 0.5) * ChunkMeters, (key.z + 0.5) * ChunkMeters);
}

void plan(Game& game) {
    auto& ash = game.ashFall;
    ash.pending.clear();
    ash.next = 0;
    ash.nextRetry = std::numeric_limits<double>::infinity();
    const auto& air = game.nature.sphere.air;
    std::erase_if(ash.checked, [&](const auto& item) { return !game.stream.columns.contains(item.first); });
    for (const auto& [key, column] : game.stream.columns) {
        if (!column.resolved) continue;
        const int dose = doseAt(air, chunkMidpoint(game, key));
        if (dose == 0) continue;
        const auto checked = ash.checked.find(key);
        if (checked == ash.checked.end() || checked->second.streamTicket != column.surfaceTicket
            || checked->second.sixteenths < dose || checked->second.retryAt <= game.clock) {
            ash.pending.push_back(key);
        } else {
            ash.nextRetry = std::min(ash.nextRetry, checked->second.retryAt);
        }
    }
    const auto distance = [&](Cell key) {
        const Cell offset = key - game.stream.center;
        return std::max(std::abs(offset.x), std::abs(offset.z));
    };
    std::sort(ash.pending.begin(), ash.pending.end(), [&](Cell a, Cell b) {
        const int da = distance(a), db = distance(b);
        return da != db ? da < db : a < b;
    });
}

size_t sourceStamp(const Game& game, Cell surface, size_t fallback) {
    const auto& ash = game.ashFall;
    const auto aliases = ash.aliases.find(horizontal(surface));
    if (aliases == ash.aliases.end()) return fallback;
    auto origin = projectedCoverOrigin(game, surface);
    if (!origin && materialAt(game.world, surface) == Material::VolcanicAsh) {
        const auto keys = game.localEditKeys.find(surface);
        uint64_t sequence = 0;
        if (keys != game.localEditKeys.end()) {
            for (const auto& key : keys->second) {
                const auto edit = game.worldEdits.find(key);
                if (edit != game.worldEdits.end() && edit->second.seq >= sequence) {
                    origin = edit->second.ecef;
                    sequence = edit->second.seq;
                }
            }
        }
    }
    if (!origin) return fallback;
    const auto dir = geometry::normalized(*origin);
    const auto distance = [&](size_t index) {
        const auto offset = geometry::normalized(ash.world[index].position) - dir;
        return geometry::dot(offset, offset);
    };
    // In a rotated chart, count any fresh dose for the original layer that will receive it.
    return *std::min_element(aliases->second.begin(), aliases->second.end(),
                             [&](size_t a, size_t b) { return distance(a) < distance(b); });
}

void settleColumn(Game& game, Cell key) {
    auto& ash = game.ashFall;
    const auto streamColumn = game.stream.columns.find(key);
    if (streamColumn == game.stream.columns.end() || !streamColumn->second.resolved) return;
    const auto mid = chunkMidpoint(game, key);
    const auto& world = game.nature.sphere;
    // Fallout patches are much wider than the 4 m stream column. Represent their cumulative dose
    // once per column. The exposed surface and accepted units are resolved at voxel precision.
    const int target = doseAt(world.air, mid);
    if (target <= 0) return;
    auto& checked = ash.checked[key];
    checked = {streamColumn->second.surfaceTicket, target};
    const auto terrain = terrain::sampleTerrain(planet::planetTerrainContext(world.planet), mid);
    const double standingWater = terrain::waterSurface(terrain);

    std::array<CoverDeposit, ChunkSide * ChunkSide> requests;
    std::array<size_t, ChunkSide * ChunkSide> stamps;
    size_t count = 0;
    bool moreAsh = false;
    for (int z = key.z * ChunkSide; z < (key.z + 1) * ChunkSide; ++z) {
        for (int x = key.x * ChunkSide; x < (key.x + 1) * ChunkSide; ++x) {
            const Cell horizontalCell{x, 0, z};
            const auto stamp = ash.applied.find(horizontalCell);
            const size_t fallback = stamp == ash.applied.end() ? NoStamp : stamp->second;
            if (fallback != NoStamp && target <= ash.world[fallback].sixteenths && !ash.aliases.contains(horizontalCell)) continue;
            const auto surface = coverSurface(game, x, z);
            if (!surface || (surface->y + 1.0) * double(VoxelSize) < standingWater) continue;
            const size_t selected = sourceStamp(game, *surface, fallback);
            const int applied = selected == NoStamp ? 0 : ash.world[selected].sixteenths;
            if (target <= applied) continue;
            requests[count] = {*surface, std::min(PassLimit, target - applied)};
            stamps[count++] = selected;
        }
    }
    if (count == 0) return;
    depositCover(game, Material::VolcanicAsh, std::span(requests).first(count));
    for (size_t i = 0; i < count; ++i) {
        const auto& deposit = requests[i];
        const size_t stamp = stamps[i];
        const int before = stamp == NoStamp ? 0 : ash.world[stamp].sixteenths;
        if (deposit.sixteenths < std::min(PassLimit, target - before)) {
            checked.retryAt = game.clock + RetryPeriod;
            ash.nextRetry = std::min(ash.nextRetry, checked.retryAt);
        }
        if (deposit.sixteenths <= 0) continue;
        const int applied = before + deposit.sixteenths;
        if (stamp == NoStamp) {
            ash.applied.emplace(horizontal(deposit.surface), ash.world.size());
            const auto p = cellCenter(deposit.surface);
            ash.world.push_back({geometry::localToEcef(game.anchor, p[0], p[1], p[2]), applied});
        } else {
            ash.world[stamp].sixteenths = applied;
            auto& preferred = ash.applied.at(horizontal(deposit.surface));
            if (applied > ash.world[preferred].sixteenths) preferred = stamp;
        }
        moreAsh |= deposit.sixteenths == PassLimit && applied < target;
    }
    if (moreAsh) ash.pending.push_back(key);
}

} // namespace

void reanchorAshFall(Game& game) {
    auto& ash = game.ashFall;
    ash.pending.clear();
    ash.next = 0;
    ash.builtColumns = 0;
    ash.fallRevision = 0;
    ash.nextRetry = std::numeric_limits<double>::infinity();
    ash.checked.clear();
    ash.applied.clear();
    ash.aliases.clear();
    // Keep each original ECEF centre even when two fall into the same cell in the new chart.
    for (size_t i = 0; i < ash.world.size(); ++i) {
        const auto& stamp = ash.world[i];
        if (!withinLocalProjection(game.anchor, stamp.position)) continue;
        const auto local = geometry::ecefToLocal(game.anchor, stamp.position);
        const Cell surface = cellAt({local.x, local.y, local.z});
        const auto [it, added] = ash.applied.try_emplace(horizontal(surface), i);
        if (added) continue;
        auto& aliases = ash.aliases[it->first];
        if (aliases.empty()) aliases.push_back(it->second);
        aliases.push_back(i);
        if (stamp.sixteenths > ash.world[it->second].sixteenths) it->second = i;
    }
}

void advanceAshFall(Game& game) {
    auto& ash = game.ashFall;
    const uint64_t revision = game.nature.sphere.air.volcanic.fallRevision;
    if (revision == 0) return;
    const bool finished = ash.next >= ash.pending.size();
    if (finished && (revision != ash.fallRevision || game.stream.center != ash.streamCenter
        || game.stream.builtColumns != ash.builtColumns || game.clock >= ash.nextRetry)) {
        ash.fallRevision = revision;
        ash.builtColumns = game.stream.builtColumns;
        ash.streamCenter = game.stream.center;
        plan(game);
    }
    if (ash.next < ash.pending.size()) settleColumn(game, ash.pending[ash.next++]);
}

} // namespace derivean
