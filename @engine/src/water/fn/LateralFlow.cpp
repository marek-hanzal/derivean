#include "water/type/WaterTransfer.hpp"

#include <tuple>

namespace derivean {
namespace {

constexpr Cell Up{0, 1, 0};
constexpr int HeadDivisor = 5;
constexpr std::array<Cell, 4> Sides{{{1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}}};

int64_t headAt(const WaterState& state, Cell point, int amount) {
    while (amount == WaterUnits) {
        const int above = waterAt(state, point + Up);
        if (!above) break;
        point = point + Up;
        amount = above;
    }
    return int64_t(point.y) * WaterUnits + amount;
}

struct Flux {
    Cell from, to;
    int units;
};

struct Demand {
    int outgoing{}, incoming{};
    int sent{}, received{};
};

bool freeSurface(const WaterState& state, const VoxelWorld& world, Cell point) {
    return !waterAt(state, point + Up) && materialAt(world, point + Up) == Material::Air
        && (waterAt(state, point - Up) == WaterUnits || materialAt(world, point - Up) != Material::Air);
}

// See docs/credits/hydrology.md#voxel-water-at-play-time.
// A connected surface can be globally tilted even if every face has a sub-unit flux. When every
// wet face is in that dead band, project the pool onto the closest representable level. Water
// stays within its wet footprint, and any indivisible remainder stays with the deepest cells.
void settleQuantizedPool(WaterState& state, const VoxelWorld& world, Cell seed,
                         std::unordered_set<Cell, CellHash>& visited) {
    if (!waterAt(state, seed) || !freeSurface(state, world, seed) || !visited.insert(seed).second) return;
    std::vector<Cell> pool{seed};
    int lowest = WaterUnits, highest = 0;
    int64_t total = 0;
    bool quiet = true;
    for (size_t i = 0; i < pool.size(); ++i) {
        const Cell point = pool[i];
        const int here = waterAt(state, point);
        lowest = std::min(lowest, here);
        highest = std::max(highest, here);
        total += here;
        for (Cell side : Sides) {
            const Cell other = point + side;
            if (materialAt(world, other) != Material::Air) continue;
            const int there = waterAt(state, other);
            if (there && freeSurface(state, world, other)) {
                if (visited.insert(other).second) pool.push_back(other);
                quiet &= std::abs(here - there) < HeadDivisor;
            } else {
                quiet &= there == 0 && here < HeadDivisor;
            }
        }
    }
    if (!quiet || highest - lowest <= 1) return;

    const int level = int(total / int64_t(pool.size()));
    const size_t remainder = size_t(total % int64_t(pool.size()));
    if (remainder) std::sort(pool.begin(), pool.end(), [&](Cell a, Cell b) {
        const int aWater = waterAt(state, a), bWater = waterAt(state, b);
        return aWater != bWater ? aWater > bWater : a < b;
    });
    for (size_t i = 0; i < pool.size(); ++i)
        addWater(state, pool[i], level + int(i < remainder) - waterAt(state, pool[i]));
}

} // namespace

bool waterCellOrder(Cell a, Cell b) {
    return std::tie(a.y, a.x, a.z) < std::tie(b.y, b.x, b.z);
}

void flowLaterally(WaterState& state, const VoxelWorld& world, std::span<const Cell> active) {
    std::vector<Flux> fluxes;
    std::vector<Flux> downhillTails;
    std::unordered_map<Cell, Demand, CellHash> demand;
    std::vector<Cell> quantized;
    for (Cell from : active) {
        const int held = waterAt(state, from);
        if (!held || materialAt(world, from) != Material::Air) continue;
        const int64_t head = headAt(state, from, held);
        for (Cell side : Sides) {
            const Cell to = from + side;
            if (materialAt(world, to) != Material::Air) continue;
            const int there = waterAt(state, to);
            if (there && to < from && std::binary_search(active.begin(), active.end(), to, waterCellOrder)) continue;
            const int64_t difference = head - headAt(state, to, there);
            if (there && difference != 0 && std::abs(difference) < HeadDivisor) quantized.push_back(from);
            const Cell donor = difference > 0 ? from : to, receiver = difference > 0 ? to : from;
            const int supply = difference > 0 ? held : there;
            const int room = WaterUnits - (difference > 0 ? there : held);
            // Keep below the explicit diffusion stability limit for four faces. Truncating
            // the rate also avoids rounding several small face fluxes up into an overshoot.
            const int units = std::min({int(std::min<int64_t>(std::abs(difference) / HeadDivisor, WaterUnits / 4)), supply, room});
            if (!units) {
                if (difference && supply && room && materialAt(world, receiver - Up) == Material::Air
                    && waterAt(state, receiver - Up) < WaterUnits) downhillTails.push_back({donor, receiver, 1});
                continue;
            }
            fluxes.push_back({donor, receiver, units});
            demand[donor].outgoing += units;
            demand[receiver].incoming += units;
        }
    }

    // Shared face fluxes read one snapshot. Jointly limit each donor and receiver before any write.
    std::unordered_map<Cell, int, CellHash> delta;
    for (const Flux& flux : fluxes) {
        const int supply = waterAt(state, flux.from), room = WaterUnits - waterAt(state, flux.to);
        auto& from = demand.at(flux.from);
        auto& to = demand.at(flux.to);
        const int units = std::min({flux.units, flux.units * supply / from.outgoing, flux.units * room / to.incoming});
        from.sent += units;
        to.received += units;
        delta[flux.from] -= units;
        delta[flux.to] += units;
    }
    // A remnant at an open lip can still fall. Move a whole quantum only if the snapshot has
    // separate donor and receiver room left, so it cannot create another same-tick flow path.
    for (const Flux& tail : downhillTails) {
        demand.try_emplace(tail.from);
        demand.try_emplace(tail.to);
        auto& from = demand.at(tail.from);
        auto& to = demand.at(tail.to);
        if (from.sent >= waterAt(state, tail.from) || to.received >= WaterUnits - waterAt(state, tail.to)) continue;
        ++from.sent;
        ++to.received;
        --delta[tail.from];
        ++delta[tail.to];
    }
    for (const auto& [point, units] : delta) addWater(state, point, units);

    std::unordered_set<Cell, CellHash> visited;
    for (Cell seed : quantized) settleQuantizedPool(state, world, seed, visited);
}

} // namespace derivean
