#include "horizon/type/FarCubes.hpp"
#include "geomorphology/fn/CascadeSample.hpp"
#include "nature/service/Nature.hpp"

#include <algorithm>
#include <cmath>

namespace derivean {
namespace {

constexpr int Margin = 1;
constexpr double KeepFactor = 1.25;
constexpr double Foresight = 0.70;
constexpr size_t MaxAddedPerFrame = 64;
constexpr int BelowVoxels = 64;

double reachOf(const FarCubes& far, int level) {
    return level == CoarsestCubes ? CubeView : std::min(far.reach * edgeOf(level), CubeView);
}
double sightOf(const FarCubes& far, int level) { return reachOf(far, level) + CubeBand * edgeOf(level); }
CubeLevel& levelOf(FarCubes& far, int level) { return far.levels[size_t(level - FinestCubes)]; }
int ringOf(Cell a, Cell b) { return std::max(std::abs(a.x - b.x), std::abs(a.z - b.z)); }
int loadOf(const FarCubes& far, int level) { return int(std::ceil(reachOf(far, level) / (CubeSide * edgeOf(level)))) + Margin; }

double squareDistance(Position eye, int level, Cell chunk) {
    const double size = CubeSide * edgeOf(level);
    return std::max({chunk.x * size - eye[0], eye[0] - (chunk.x + 1) * size, chunk.z * size - eye[2], eye[2] - (chunk.z + 1) * size, 0.0});
}

void forget(FarCubes& far, CubeLevel& level, CubeSlot& slot, CubeDelta& delta) {
    if (slot.shown.empty()) return;
    delta.removed.insert(delta.removed.end(), slot.shown.begin(), slot.shown.end());
    far.shownByData[slot.dataLevel] -= slot.shown.size();
    --level.shown;
    slot.shown.clear();
}

void rest(FarCubes& far, CubeLevel& level, CubeDelta& delta) {
    for (auto& [chunk, slot] : level.slots) forget(far, level, slot, delta);
    level.slots.clear();
    level.todo.clear();
    level.active = false;
}

void plan(FarCubes& far, int index, Position eye, CubeDelta& delta) {
    CubeLevel& level = levelOf(far, index);
    const double size = CubeSide * edgeOf(index);
    const Cell centre{int(std::floor(eye[0] / size)), 0, int(std::floor(eye[2] / size))};
    if (level.active && centre == level.centre) return;
    level.active = true;
    level.centre = centre;
    const int load = loadOf(far, index);
    for (auto slot = level.slots.begin(); slot != level.slots.end();) {
        if (ringOf(slot->first, centre) <= load + 1) { ++slot; continue; }
        forget(far, level, slot->second, delta);
        slot = level.slots.erase(slot);
    }
    std::vector<std::pair<int, Cell>> listed;
    for (int z = centre.z - load; z <= centre.z + load; ++z)
        for (int x = centre.x - load; x <= centre.x + load; ++x) {
            const CubeSlot& slot = level.slots[{x, 0, z}];
            if ((slot.shown.empty() || slot.dirty) && !slot.built && !slot.ticket)
                listed.push_back({-ringOf({x, 0, z}, centre), {x, 0, z}});
        }
    std::sort(listed.begin(), listed.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    level.todo.clear();
    for (const auto& [order, chunk] : listed) level.todo.push_back(chunk);
}

void receive(FarCubes& far) {
    for (CubeColumn& column : far.finished->collect()) {
        --far.flying;
        if (column.epoch != far.epoch) continue;
        CubeLevel& level = levelOf(far, column.key.level);
        const auto slot = level.slots.find({column.key.x, 0, column.key.z});
        if (slot == level.slots.end() || slot->second.ticket != column.ticket) continue;
        ++level.builds;
        level.buildMs += column.milliseconds;
        level.faces += column.faces;
        slot->second.ticket = 0;
        far.ready.push_back(column.key);
        slot->second.built = std::make_unique<CubeColumn>(std::move(column));
    }
}

void build(FarCubes& far, Nature& nature, const geometry::TangentAnchor& anchor) {
    core::Workers* pool = nature.bgCrew();
    if (!pool) return;
    const size_t capacity = 2 * size_t(pool->threads());
    for (int index = CoarsestCubes; index >= FinestCubes && far.flying < capacity; --index) {
        CubeLevel& level = levelOf(far, index);
        while (far.flying < capacity && !level.todo.empty()) {
            const Cell chunk = level.todo.back();
            level.todo.pop_back();
            const auto slot = level.slots.find(chunk);
            if (slot == level.slots.end() || slot->second.ticket || slot->second.built ||
                (!slot->second.dirty && !slot->second.shown.empty())) continue;
            slot->second.refreshing = slot->second.dirty;
            slot->second.dirty = false;
            slot->second.ticket = ++far.tickets;
            ++far.flying;
            pool->submit([planet = nature.planetSnapshot, cascade = nature.sphere.cascade, anchor, box = far.finished,
                          key = CubeKey{index, chunk.x, chunk.z}, ticket = far.tickets, epoch = far.epoch] {
                CubeColumn built = buildCubes(*planet, anchor, key, cascade.get());
                built.ticket = ticket;
                built.epoch = epoch;
                box->post(std::move(built));
            }, index - BelowVoxels);
        }
    }
}

void show(FarCubes& far, CubeDelta& delta) {
    size_t taken = 0;
    for (size_t columns = 0; taken < far.ready.size() && columns < MaxAddedPerFrame; ++taken) {
        const CubeKey key = far.ready[taken];
        CubeLevel& level = levelOf(far, key.level);
        const auto found = level.slots.find({key.x, 0, key.z});
        if (found == level.slots.end() || !found->second.built) continue;
        ++columns;
        CubeSlot& slot = found->second;
        forget(far, level, slot, delta);
        slot.detail = slot.built->detail;
        slot.dataLevel = slot.built->chunks.empty() ? 4 : slot.built->chunks.front().dataLevel;
        for (CubeChunk& chunk : slot.built->chunks) {
            slot.shown.push_back(chunk.id = ++far.ids);
            delta.added.push_back(std::move(chunk));
        }
        far.shownByData[slot.dataLevel] += slot.shown.size();
        ++level.shown;
        slot.built.reset();
        slot.refreshing = false;
        if (slot.dirty) level.todo.push_back({key.x, 0, key.z});
    }
    far.ready.erase(far.ready.begin(), far.ready.begin() + std::ptrdiff_t(taken));
}

} // namespace

void advanceCubes(FarCubes& far, Nature& nature, const geometry::TangentAnchor& anchor, uint64_t epoch,
                  Position eye, double clearance, double speed, CubeDelta& delta) {
    far.epoch = epoch;
    receive(far);
    for (int index = CoarsestCubes; index >= FinestCubes; --index) {
        CubeLevel& level = levelOf(far, index);
        const double reach = reachOf(far, index) * (level.active ? KeepFactor : 1.0);
        // Keep the coarsest near-field bridge active under high-flying cameras so the 112 m HorizonMesh
        // inner cutout directly beneath the camera stays covered while finer cube levels rest.
        const bool keepBridge = (index == CoarsestCubes) && (clearance < 50e3) && (speed * Foresight < 2000.0);
        if (keepBridge || (clearance < reach && speed * Foresight < reach)) plan(far, index, eye, delta);
        else if (level.active) rest(far, level, delta);
    }
    build(far, nature, anchor);
    show(far, delta);

    far.missing = 0;
    far.pendingRefresh = 0;
    double outer = CubeView;
    for (int index = CoarsestCubes; index >= FinestCubes; --index) {
        CubeLevel& level = levelOf(far, index);
        level.box.reset();
        level.settled = level.held = level.wanted = 0;
        if (!level.active) { outer = 0; continue; }
        double side = std::min(outer, reachOf(far, index));
        const double sight = sightOf(far, index);
        for (const auto& [chunk, slot] : level.slots) {
            const double distance = squareDistance(eye, index, chunk);
            if (slot.shown.empty()) side = std::min(side, distance - CubeBand * edgeOf(index));
            if (distance >= sight) continue;
            far.pendingRefresh += slot.dirty || slot.refreshing;
            ++level.wanted;
            level.held += !slot.shown.empty();
            level.settled += !slot.shown.empty() && !slot.ticket && !slot.built && !slot.dirty;
        }
        far.missing += level.wanted - level.settled;
        outer = std::max(side, 0.0);
        if (side > 0) level.box = LevelBox{{eye[0] - side, eye[1] - side, eye[2] - side}, {eye[0] + side, eye[1] + side, eye[2] + side}};
    }
    far.whole = far.missing == 0;
}

void resetCubes(FarCubes& far, uint64_t newEpoch, CubeDelta& delta) {
    for (int index = FinestCubes; index <= CoarsestCubes; ++index) rest(far, levelOf(far, index), delta);
    far.ready.clear();
    far.missing = 0;
    far.pendingRefresh = 0;
    far.whole = false;
    far.epoch = newEpoch;
}

void invalidateCubes(FarCubes& far, std::span<const TerrainRegion> regions) {
    if (regions.empty()) return;
    for (int index = FinestCubes; index <= CoarsestCubes; ++index) {
        CubeLevel& level = levelOf(far, index);
        const double edge = edgeOf(index);
        for (auto& [key, slot] : level.slots) {
            if (slot.dirty || !std::any_of(regions.begin(), regions.end(), [&](TerrainRegion r) {
                return overlaps(r, key, CubeSide * edge, 2.0 * edge);
            })) continue;
            slot.dirty = true;
            if (!slot.ticket && !slot.built) level.todo.push_back(key);
        }
    }
}

} // namespace derivean
