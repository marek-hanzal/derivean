#include "ocean/fn/WaterBasins.hpp"

#include "grid/type/IcoGrid.hpp"
#include "ocean/fn/WaterBasinsInternal.hpp"
#include "profile/fn/StepProfile.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace derivean::ocean {
namespace {

template <class FloorT>
void writeSurface(const grid::IcoGrid& grid, std::span<const FloorT> floor, std::span<const int32_t> ordered,
                  BasinWorkspace& ws, std::span<double> marine, std::span<double> fresh, std::span<double> head) {
    const size_t totalNodes = ws.nodes.size();
    int32_t* __restrict active = ws.ufParent.data();
    ws.surface.assign(totalNodes, BasinSurface{});
    for (int32_t i = 0; i < int32_t(totalNodes); ++i) {
        active[i] = ufFind(active, i);
        const auto& node = ws.nodes[size_t(i)];
        if (active[i] != i || node.volume == 0.0) continue;
        auto& water = ws.surface[size_t(i)];
        water.remaining = node.volume;
        water.saltRemaining = std::clamp(node.saltVolume, 0.0, node.volume);
        water.saltFraction = std::clamp(water.saltRemaining / node.volume, 0.0, 1.0);
        // Seawater-majority basins (>50% saline) publish as marine bodies; freshwater-majority
        // and brackish lakes retain their freshwater identity while carrying strictly proportional
        // saline volume (zero binary-threshold salt teleportation or disconnected-basin dilution).
        water.marineDominated = water.saltRemaining > 0.5 * node.volume;
        if (node.parent != NoBasinNode && node.volume == node.capacity) {
            // Keep the exact sill height so rounding cannot wet a dry outlet.
            water.level = node.sillHeight;
            water.settled = true;
        }
    }

    const FloorT* __restrict floorPtr = floor.data();
    const double* __restrict cellArea = grid.area.data();
    int32_t* __restrict catchPtr = ws.catchment.data();
    for (int32_t cell : ordered) {
        const int32_t owner = active[catchPtr[cell]];
        catchPtr[cell] = owner;
        auto& water = ws.surface[size_t(owner)];
        if (water.remaining == 0.0) continue;
        if (water.lowest == NoBasinNode) water.lowest = cell;
        if (water.settled) continue;
        const double next = double(floorPtr[cell]);
        const double layer = (next - water.level) * water.area;
        if (water.remaining <= layer) {
            water.level = water.remaining == layer ? next : water.level + water.remaining / water.area;
            water.settled = true;
        } else {
            water.remaining -= layer;
            water.level = next;
            water.area += cellArea[cell];
        }
    }
    for (size_t i = 0; i < totalNodes; ++i) {
        auto& water = ws.surface[i];
        if (water.lowest == NoBasinNode) continue;
        const auto& node = ws.nodes[i];
        if (!water.settled) water.level += water.remaining / water.area;
        if (node.parent != NoBasinNode) water.level = std::min(water.level, node.sillHeight);
        water.remaining = node.volume;
    }

    std::fill(marine.begin(), marine.end(), 0.0);
    std::fill(fresh.begin(), fresh.end(), 0.0);
    for (int32_t cell : ordered) {
        const int32_t owner = catchPtr[cell];
        auto& water = ws.surface[size_t(owner)];
        const double z = double(floorPtr[cell]);
        if (water.remaining <= 0.0 || z >= water.level) continue;
        const double placed = std::min(water.remaining, (water.level - z) * cellArea[cell]);
        if (water.marineDominated) {
            marine[size_t(cell)] = placed;
        } else if (water.saltRemaining > 0.0) {
            const double saltPlaced = std::min({placed, water.saltRemaining, placed * water.saltFraction});
            marine[size_t(cell)] = saltPlaced;
            fresh[size_t(cell)] = placed - saltPlaced;
            water.saltRemaining -= saltPlaced;
        } else {
            fresh[size_t(cell)] = placed;
        }
        head[size_t(cell)] = water.level;
        water.remaining -= placed;
    }
    for (auto& water : ws.surface) {
        if (water.lowest == NoBasinNode) continue;
        const size_t low = size_t(water.lowest);
        if (water.remaining > 0.0) {
            if (water.marineDominated) {
                marine[low] += water.remaining;
            } else if (water.saltRemaining > 0.0) {
                const double saltPlaced = std::min(water.remaining, water.saltRemaining);
                marine[low] += saltPlaced;
                fresh[low] += water.remaining - saltPlaced;
                water.saltRemaining -= saltPlaced;
            } else {
                fresh[low] += water.remaining;
            }
            if (water.level > double(floorPtr[low])) head[low] = water.level;
        }
        if (!water.marineDominated && water.saltRemaining > 0.0 && fresh[low] > 0.0) {
            const double adj = std::min(fresh[low], water.saltRemaining);
            marine[low] += adj;
            fresh[low] -= adj;
            water.saltRemaining -= adj;
        }
    }
}

template <class FloorT>
void settleWaterBasinsImpl(const grid::IcoGrid& grid, std::span<const FloorT> floor,
                           std::span<double> marine, std::span<double> fresh, std::span<double> head,
                           core::Workers* workers) {
    const size_t cells = size_t(grid.cells);
    if (floor.size() != cells || marine.size() != cells || fresh.size() != cells || head.size() != cells)
        throw std::invalid_argument("standing-water fields must match the grid");
    bool wet = false;
    for (size_t i = 0; i < cells; ++i) {
        if (!std::isfinite(floor[i]) || !std::isfinite(marine[i]) || !std::isfinite(fresh[i]) ||
            marine[i] < 0.0 || fresh[i] < 0.0)
            throw std::invalid_argument("invalid standing-water cell");
        wet |= marine[i] > 0.0 || fresh[i] > 0.0;
    }
    std::fill(head.begin(), head.end(), DryWaterLevel);
    if (!wet) return;

    auto& ws = basinWorkspace();
    profile::StepProfile* prof = profile::activeProfile();
    bool isAllFloat = true;
    std::span<const int32_t> ordered;
    {
        profile::ScopedTimer t(prof ? &prof->basinSortUs : nullptr);
        ordered = sortCellsByFloor(floor, ws, isAllFloat);
    }
    int32_t leafCount = 0;
    {
        profile::ScopedTimer t(prof ? &prof->basinCatchUs : nullptr);
        leafCount = buildCatchmentsAndTree(grid, floor, ordered, isAllFloat, marine, fresh, ws, workers);
    }
    {
        profile::ScopedTimer t(prof ? &prof->basinSpillUs : nullptr);
        spillBasins(ws, leafCount);
    }
    {
        profile::ScopedTimer t(prof ? &prof->basinWriteUs : nullptr);
        writeSurface(grid, floor, ordered, ws, marine, fresh, head);
    }
}

} // namespace

void settleWaterBasins(const grid::IcoGrid& grid, std::span<const double> floor,
                       std::span<double> marine, std::span<double> fresh, std::span<double> head,
                       core::Workers* workers) {
    settleWaterBasinsImpl(grid, floor, marine, fresh, head, workers);
}

void settleWaterBasins(const grid::IcoGrid& grid, std::span<const float> floor,
                       std::span<double> marine, std::span<double> fresh, std::span<double> head,
                       core::Workers* workers) {
    settleWaterBasinsImpl(grid, floor, marine, fresh, head, workers);
}

} // namespace derivean::ocean
