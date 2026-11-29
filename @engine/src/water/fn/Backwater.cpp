#include "water/type/WaterTransfer.hpp"

#include <cmath>
#include <limits>

namespace derivean {
namespace {

constexpr Cell Up{0, 1, 0};
constexpr double Friction = 0.04; // effective Darcy friction factor for the square voxel passage

struct Donor {
    Cell point;
    Cell contact;
    int available;
};

struct Outlet {
    Cell point;
    int units;
    int stableRise;
};

struct Transfer {
    std::vector<Donor> donors;
    std::vector<Outlet> outlets;
    int64_t available{};
    int64_t limit{};
};

int64_t headAt(Cell point, int amount) {
    return int64_t(point.y) * WaterUnits + amount;
}

bool full(const WaterState& state, const VoxelWorld& world, Cell point) {
    return waterAt(state, point) == WaterUnits && materialAt(world, point) == Material::Air;
}

void limitOutlets(std::span<Outlet*> outlets, int64_t requested, int64_t limit) {
    if (requested <= limit) return;
    struct Share { Outlet* outlet; int64_t remainder; };
    std::vector<Share> shares;
    int64_t assigned = 0;
    for (Outlet* outlet : outlets) {
        const int64_t numerator = outlet->units * limit;
        outlet->units = int(numerator / requested);
        assigned += outlet->units;
        if (const int64_t remainder = numerator % requested) shares.push_back({outlet, remainder});
    }
    // An odd quantum cannot be divided across identical branches. Apportion it by remainder
    // and break exact ties by position so allocatable water never disappears into rounding.
    std::stable_sort(shares.begin(), shares.end(), [](const Share& a, const Share& b) {
        return a.remainder != b.remainder ? a.remainder > b.remainder : a.outlet->point < b.outlet->point;
    });
    for (int64_t i = 0; i < limit - assigned; ++i) ++shares[size_t(i)].outlet->units;
}

Transfer pressureTransfer(const WaterState& state, const VoxelWorld& world, Cell seed,
                          std::unordered_set<Cell, CellHash>& visited) {
    std::vector<Cell> queue{seed};
    Transfer flow;
    int64_t head = std::numeric_limits<int64_t>::min();
    bool confined = false;
    for (size_t i = 0; i < queue.size(); ++i) {
        const Cell point = queue[i];
        const Cell above = point + Up;
        const bool capped = materialAt(world, above) != Material::Air;
        confined |= capped;
        const int aboveFill = waterAt(state, above);
        if (!capped && aboveFill < WaterUnits) {
            const Cell surface = aboveFill ? above : point;
            const int amount = aboveFill ? aboveFill : WaterUnits;
            const int64_t level = headAt(surface, amount);
            if (level > head) {
                flow.donors.clear();
                head = level;
            }
            if (level == head) flow.donors.push_back({surface, point, amount});
        }
        for (Cell direction : Neighbors) {
            const Cell other = point + direction;
            if (full(state, world, other) && visited.insert(other).second) queue.push_back(other);
        }
    }
    if (!confined || flow.donors.empty()) return {};

    struct Step { Cell point; int length; };
    std::vector<Step> path;
    std::unordered_set<Cell, CellHash> seen;
    for (const Donor& donor : flow.donors) {
        path.push_back({donor.contact, 0});
        seen.insert(donor.contact);
        flow.available += donor.available;
    }
    int64_t smallestDrop = std::numeric_limits<int64_t>::max();
    for (size_t i = 0; i < path.size(); ++i) {
        const auto [point, distance] = path[i];
        for (Cell direction : Neighbors) {
            const Cell other = point + direction;
            if (seen.contains(other) || materialAt(world, other) != Material::Air) continue;
            seen.insert(other);
            const int amount = waterAt(state, other);
            const int length = distance + 1;
            if (amount == WaterUnits) {
                path.push_back({other, length});
                continue;
            }
            const int64_t drop = head - headAt(other, amount);
            if (drop <= 0) continue;
            // Shortest wet path, L/D in voxel widths. The Darcy–Weisbach factor attenuates
            // the bounded relaxation rate, including one unit of entrance/exit resistance.
            // See docs/credits/hydrology.md#voxel-water-at-play-time.
            const double resistance = std::sqrt(1.0 + Friction * length);
            const int units = std::min(WaterUnits - amount,
                int(std::min(double(drop) * 0.5, double(WaterUnits / 4)) / resistance));
            if (!units) continue;
            flow.outlets.push_back({other, units, int(std::min<int64_t>(WaterUnits - amount, drop / 2))});
            smallestDrop = std::min(smallestDrop, drop);
        }
    }
    // Bound drawdown even when many nearly level exits compete with a deep, narrow outlet.
    // Both ends may change by at most half their smallest shared head difference.
    if (!flow.outlets.empty()) flow.limit = std::min(flow.available, (smallestDrop / 2) * int64_t(flow.donors.size()));
    return flow;
}

} // namespace

void applyBackwater(WaterState& state, const VoxelWorld& world, std::span<const Cell> active) {
    std::unordered_set<Cell, CellHash> visited;
    std::vector<Transfer> transfers;
    for (Cell point : active) {
        if (!full(state, world, point) || !visited.insert(point).second) continue;
        Transfer transfer = pressureTransfer(state, world, point, visited);
        if (transfer.outlets.empty()) continue;
        transfers.push_back(std::move(transfer));
    }

    // A partial cell can touch several full components. Limit their combined supply to its free
    // volume, and apply the net of all debits and credits after the pressure snapshot is read.
    struct Demand { int64_t units{}; int stableRise{WaterUnits}; std::vector<Outlet*> shares; };
    std::unordered_map<Cell, Demand, CellHash> demand;
    for (Transfer& transfer : transfers) {
        int64_t requested = 0;
        std::vector<Outlet*> outlets;
        for (Outlet& outlet : transfer.outlets) {
            requested += outlet.units;
            outlets.push_back(&outlet);
        }
        limitOutlets(outlets, requested, transfer.limit);
        for (Outlet& outlet : transfer.outlets) {
            if (!outlet.units) continue;
            auto& receiver = demand[outlet.point];
            receiver.units += outlet.units;
            receiver.stableRise = std::min(receiver.stableRise, outlet.stableRise);
            receiver.shares.push_back(&outlet);
        }
    }
    for (auto& [point, receiver] : demand)
        limitOutlets(receiver.shares, receiver.units, receiver.stableRise);

    std::unordered_map<Cell, int, CellHash> delta;
    for (Transfer& transfer : transfers) {
        int64_t shipped = 0;
        for (const Outlet& outlet : transfer.outlets) {
            if (!outlet.units) continue;
            delta[outlet.point] += outlet.units;
            shipped += outlet.units;
        }
        if (!shipped) continue;
        std::sort(transfer.donors.begin(), transfer.donors.end(), [](const Donor& a, const Donor& b) { return a.point < b.point; });
        int64_t capacity = 0, debited = 0;
        for (const Donor& donor : transfer.donors) {
            capacity += donor.available;
            const int64_t next = shipped * capacity / transfer.available;
            delta[donor.point] -= int(next - debited);
            debited = next;
        }
    }
    for (const auto& [point, change] : delta) addWater(state, point, change);
}

} // namespace derivean
