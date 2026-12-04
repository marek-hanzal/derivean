#include "ocean/fn/SeaLevel.hpp"

#include "grid/type/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/SeaLevelInternal.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>

namespace derivean::ocean {
namespace {

template <class Heights>
MarineFill fillMarine(const grid::IcoGrid& grid, const std::vector<HeapNode>& order,
                      const Heights& floor, double water) {
    if (water <= 0.0) return {order.front().first, 0};
    double area = 0.0, weighted = 0.0;
    for (size_t i = 0; i < order.size();) {
        const double spill = order[i].first;
        const double oldVolume = area * spill - weighted;
        size_t end = i;
        while (end < order.size() && order[end].first <= spill + 1e-9) {
            const size_t c = size_t(order[end++].second);
            area += grid.area[c];
            weighted += grid.area[c] * floor[c];
        }
        const double next = end < order.size() ? order[end].first : std::numeric_limits<double>::infinity();
        if (area * next - weighted >= water) {
            const double stage = (water + weighted) / area;
            if (stage > spill) return {stage, end};
            // The supplier stays at the sill as overflow fills its receiving depression.
            return {spill, i, std::max(0.0, water - oldVolume), end};
        }
        i = end;
    }
    return {(water + weighted) / area, order.size()};
}

template <class Heights>
std::vector<HeapNode> spillFrom(const grid::IcoGrid& grid, const Heights& floor, const std::vector<int32_t>& seeds) {
    std::priority_queue<HeapNode, std::vector<HeapNode>, std::greater<HeapNode>> queue;
    std::vector<uint8_t> queued(size_t(grid.cells), 0);
    std::vector<HeapNode> order;
    order.reserve(size_t(grid.cells));
    for (int32_t seed : seeds) {
        queued[size_t(seed)] = 1;
        queue.push({double(floor[size_t(seed)]), seed});
    }
    while (!queue.empty()) {
        const auto [spill, cell] = queue.top();
        queue.pop();
        order.emplace_back(spill, cell);
        const size_t c = size_t(cell);
        for (uint8_t i = 0; i < grid.degree[c]; ++i) {
            const size_t next = size_t(grid.neighbors[c][i]);
            if (queued[next]) continue;
            queued[next] = 1;
            queue.push({std::max(spill, double(floor[next])), int32_t(next)});
        }
    }
    return order;
}

} // namespace

void solveSeaLevel(const SeaLevelInput& input, bool calculateTides) {
    auto& ocean = input.ocean;
    if (!ocean.marineCellM3.empty()) {
        settleStandingWater({
            .grid = input.grid,
            .elevation = input.elevation,
            .ocean = ocean,
            .freshwater = input.freshwater,
            .runningWaterM3 = input.runningWaterM3,
            .waterInventoryM3 = input.waterInventoryM3,
        }, calculateTides);
        return;
    }

    const grid::IcoGrid& grid = input.grid;
    const auto elevation = input.elevation;
    auto& freshCell = input.freshwater.cellM3;
    auto& freshLevel = input.freshwater.level;
    double& freshVolume = input.freshwater.volume;
    const size_t n = size_t(grid.cells);
    ocean.marinePoolLevel.assign(n, DryWaterLevel);
    freshVolume = 0.0;
    ocean.oceanWet.assign(n, 0);
    ocean.oceanMask.assign(n, 0.0f);
    ocean.seaLevel = DryWaterLevel;
    ocean.tideMoments = {};
    if (ocean.surfaceWater <= 0.0 || n == 0) {
        std::fill(freshLevel.begin(), freshLevel.end(), DryWaterLevel);
        std::fill(freshCell.begin(), freshCell.end(), 0.0);
        return;
    }

    const bool hasStock = freshCell.size() == n;
    if (hasStock && freshLevel.empty()) freshLevel.assign(n, DryWaterLevel);
    const bool hasFresh = freshLevel.size() == n;
    // Priority-Flood reference: docs/credits/landscape.md.
    std::vector<int32_t> seeds;
    std::vector<uint8_t> isSeed(n, 0);
    int32_t deepest = 0;
    // The first ocean collects in the primordial basin and reaches adjacent
    // basins over their sills. A basalt cell does not supply a separate ocean
    // just because it has not developed continental material yet.
    const bool useFelsicSeeds = input.nonPrimordialFelsic.size() == n;
    for (size_t c = 0; c < n; ++c) {
        if (elevation[c] < elevation[size_t(deepest)]) deepest = int32_t(c);
        if (useFelsicSeeds && input.nonPrimordialFelsic[c] / grid.area[c] < 9000.0) seeds.push_back(int32_t(c));
    }
    if (seeds.empty()) seeds.push_back(ocean.marineSourceCell >= 0 ? ocean.marineSourceCell : deepest);
    for (int32_t seed : seeds) isSeed[size_t(seed)] = 1;
    const auto dryOrder = spillFrom(grid, elevation, seeds);

    std::vector<double> baseFloor(elevation.begin(), elevation.end());
    const auto freshAt = [&](size_t cell) {
        if (hasStock) return freshCell[cell];
        return std::max(0.0, freshLevel[cell] - elevation[cell]) * grid.area[cell];
    };
    const auto storeFresh = [&](size_t cell, double volume, double level) {
        if (hasStock) freshCell[cell] = volume;
        baseFloor[cell] = volume > 0.0 ? level : elevation[cell];
        freshLevel[cell] = volume > 0.0 ? baseFloor[cell] : DryWaterLevel;
    };
    double reserved = 0.0;
    if (hasFresh) {
        for (size_t c = 0; c < n; ++c) {
            const double stored = freshAt(c);
            const double bed = elevation[c];
            double level = freshLevel[c];
            if (hasStock) {
                const double projected = bed + stored / grid.area[c];
                // Keep the common head of a settled terrace within floating-point
                // reconstruction error. The liquid stock still owns its volume.
                const double scale = std::max({1.0, std::abs(bed), std::abs(projected)});
                if (std::abs(level - projected) > 4.0 * std::numeric_limits<double>::epsilon() * scale)
                    level = projected;
            }
            storeFresh(c, stored, level);
            reserved += stored;
        }
    }
    if (reserved > ocean.surfaceWater) {
        // Lower all stages by the same amount so a level lake stays level, even
        // when its floor varies and the shallower cells dry first.
        std::vector<std::pair<double, double>> depths;
        for (size_t c = 0; c < n; ++c)
            if (baseFloor[c] > elevation[c]) depths.emplace_back(baseFloor[c] - elevation[c], grid.area[c]);
        std::sort(depths.begin(), depths.end(), std::greater<>{});
        double area = 0.0, volume = 0.0, drawdown = 0.0;
        for (const auto& [depth, cellArea] : depths) {
            if (depth <= drawdown) break;
            area += cellArea;
            volume += depth * cellArea;
            drawdown = std::max(0.0, (volume - ocean.surfaceWater) / area);
        }
        reserved = 0.0;
        for (size_t c = 0; c < n; ++c) {
            const double cellVolume = std::max(0.0, freshAt(c) - drawdown * grid.area[c]);
            const double held = std::min(cellVolume, ocean.surfaceWater - reserved);
            storeFresh(c, held, std::max(double(elevation[c]), baseFloor[c] - drawdown));
            reserved += held;
        }
    }

    size_t outletCount = 0;
    const auto drainLakes = [&] {
        // Drainage needs an actual receiving basin. An eligible but dry crust
        // seed cannot drain a lake through a ridge.
        while (reserved < ocean.surfaceWater) {
            const double provisionalHead = fillMarine(grid, dryOrder, elevation, ocean.surfaceWater - reserved).level;
            std::vector<int32_t> wetSeeds;
            for (int32_t seed : seeds)
                if (baseFloor[size_t(seed)] < provisionalHead) wetSeeds.push_back(seed);
            if (wetSeeds.size() == outletCount) break;
            outletCount = wetSeeds.size();

            // Releasing water can activate another receiving seed. The marine
            // stock only grows here, so each repeat adds at least one outlet.
            std::vector<HeapNode> activeSpills;
            if (wetSeeds.size() != seeds.size()) activeSpills = spillFrom(grid, elevation, wetSeeds);
            const auto& outlets = activeSpills.empty() ? dryOrder : activeSpills;
            reserved = 0.0;
            for (const auto& [spill, cell] : outlets) {
                const size_t c = size_t(cell);
                const double bed = elevation[c];
                double volume = freshAt(c);
                if (baseFloor[c] > spill) {
                    volume = std::min(volume, (spill - bed) * grid.area[c]);
                    storeFresh(c, volume, spill);
                }
                reserved += volume;
            }
        }
    };

    std::vector<HeapNode> effectiveOrder;
    MarineFill fill{};
    if (reserved >= ocean.surfaceWater) {
        freshVolume = reserved;
        return;
    }
    for (;;) {
        if (reserved > 0.0) drainLakes();

        // Preserve disconnected lake storage when a dry marine seed would
        // otherwise become eligible below its current freshwater stage.
        if (std::any_of(dryOrder.begin(), dryOrder.end(),
                        [&](const HeapNode& entry) { return baseFloor[size_t(entry.second)] > entry.first; }))
            effectiveOrder = spillFrom(grid, baseFloor, seeds);
        else
            effectiveOrder.clear();
        const auto& order = effectiveOrder.empty() ? dryOrder : effectiveOrder;
        fill = fillMarine(grid, order, baseFloor, ocean.surfaceWater - reserved);
        if (reserved <= 0.0) break;

        // Once a sill is submerged, its lake loses its separate reserve.
        // The new marine stock can now reach further outlets in this solve.
        bool merged = false;
        for (size_t k = 0; k < fill.wetEnd; ++k) {
            const size_t c = size_t(order[k].second);
            const double bed = elevation[c];
            if (baseFloor[c] <= bed || bed >= fill.level) continue;
            storeFresh(c, 0.0, bed);
            merged = true;
        }
        if (!merged) break;
        reserved = 0.0;
        for (size_t c = 0; c < n; ++c) reserved += freshAt(c);
    }
    freshVolume = reserved;
    const auto& spillOrder = effectiveOrder.empty() ? dryOrder : effectiveOrder;
    ocean.seaLevel = fill.level;
    for (size_t k = 0; k < fill.wetEnd; ++k) {
        const size_t c = size_t(spillOrder[k].second);
        if (elevation[c] < fill.level) ocean.oceanWet[c] = 1;
    }
    distributeMarineOverflow(grid, ocean, spillOrder, baseFloor, isSeed, fill);
    publishMarineGeometry(grid, ocean, calculateTides);
}

} // namespace derivean::ocean
