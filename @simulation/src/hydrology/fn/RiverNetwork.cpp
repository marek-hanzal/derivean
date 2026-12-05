#include "hydrology/fn/RiversInternal.hpp"

#include "hydrology/fn/Evaporation.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "ocean/fn/Marine.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::hydrology::detail {

RiverWorkspace& riverWorkspace() {
    static thread_local RiverWorkspace tlsWs;
    return tlsWs;
}

RiverNetwork& routeWater(HydrologyContext& ctx, double dtYears, bool settling,
                         RiverFunding* riverFunding) {
    const grid::IcoGrid& grid = ctx.grid;
    const size_t n = size_t(grid.cells);
    RiverWorkspace& ws = riverWorkspace();
    RiverNetwork& flow = ws.flow;
    flow.downstream.assign(n, -1);
    flow.downstreamEdge.assign(n, -1);
    flow.lakeOutlet.assign(n, -1); flow.lakeWetMembers.clear();
    flow.lakeMemberBegin.assign(n, 0); flow.lakeMemberEnd.assign(n, 0);
    flow.order.clear();
    if (flow.order.capacity() < n) flow.order.reserve(n);
    flow.discharge.assign(n, 0.0);
    flow.lakeVolumeM3.assign(n, 0.0);
    flow.rains = false;
    if (!settling) {
        ctx.hydrology.riverDischarge.assign(n, 0.0f);
        ctx.hydrology.riverLevel.assign(n, float(ocean::DryWaterLevel));
        ctx.hydrology.downstreamCell.assign(n, -1);
    }
    if (ctx.hydrology.freshwaterLevel.empty()) ctx.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    if (ctx.ocean.surfaceWater <= 0.0 || n == 0) return flow;

    // Committed stocks move over the new bed. A head alone is accepted for
    // older worlds and fixtures with no stored freshwater field.
    auto& carried = ws.carried;
    if (!ctx.hydrology.freshwaterCellM3.empty()) {
        carried.assign(ctx.hydrology.freshwaterCellM3.begin(), ctx.hydrology.freshwaterCellM3.end());
    } else {
        carried.resize(n);
        for (size_t i = 0; i < n; ++i)
            carried[i] = std::max(0.0, ctx.hydrology.freshwaterLevel[i] - ctx.topography.elevation[i]) * grid.area[i];
    }
    const double priorFresh = std::accumulate(carried.begin(), carried.end(), 0.0);
    auto& heap = ws.heap;
    heap.clear();
    if (heap.capacity() < n / 2) heap.reserve(n / 2);

    auto& visited = ws.visited;
    auto& filled = ws.filled;
    auto& own = ws.own;
    visited.assign(n, 0);
    filled.assign(n, ocean::DryWaterLevel);
    own.assign(n, 0.0);
    const auto temperatureAt = [&](size_t cell) {
        return ctx.temperature.empty() ? 288.15f : ctx.temperature[cell];
    };
    const bool hasMarineStock = !ctx.ocean.marineCellM3.empty();
    auto& evaporation = ws.evaporation;
    evaporation.assign(hasMarineStock && dtYears > 0.0 ? n : 0, 0.0);
    const double fundingYears = dtYears > 0.0 ? dtYears : 1.0;
    if (riverFunding) riverFunding->marineAllowanceM3.assign(hasMarineStock ? n : 0, 0.0);
    double marineEvaporation = 0.0, exposedEvaporation = 0.0, fundingExposedEvap = 0.0;
    bool exposedFreshwater = false, hasAnyMarine = false, hasGlacialMeltwater = false;
    const bool hasGlacialMelt = ctx.glacialMeltM3Yr.size() == n;
    auto& marineHead = ws.marineHead;
    marineHead.assign(n, ocean::DryWaterLevel);
    for (int32_t c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        const double head = ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, i);
        const float kelvin = temperatureAt(i);
        if (head != ocean::DryWaterLevel) {
            hasAnyMarine = true;
            visited[i] = 1;
            marineHead[i] = head;
            filled[i] = head;
            // Open seawater supplies moisture even if a fresh layer lies below it.
            if (!settling && head > ctx.hydrology.freshwaterLevel[i] && kelvin > float(radiation::seawaterFreezeKelvin(ctx.ocean.salinity))) {
                const double demand = double(evaporativeDemand(kelvin - 273.15f)) * grid.area[i];
                marineEvaporation += demand;
                if (hasMarineStock && demand > 0.0) {
                    const double cap = std::min(ctx.ocean.marineCellM3[i], demand * fundingYears);
                    if (!evaporation.empty()) { evaporation[i] = demand; exposedEvaporation += cap; }
                    if (riverFunding) { riverFunding->marineAllowanceM3[i] = cap; fundingExposedEvap += cap; }
                }
            }
        } else if (!settling) {
            double runoff = 0.0;
            if (kelvin > 273.15f) {
                runoff = double(runoffOf(ctx.precipitation[i], kelvin - 273.15f)) * grid.area[i];
                exposedFreshwater = exposedFreshwater || carried[i] > 0.0;
            }
            if (hasGlacialMelt && ctx.glacialMeltM3Yr[i] > 0.0) {
                runoff += ctx.glacialMeltM3Yr[i];
                hasGlacialMeltwater = true;
            }
            own[i] = runoff;
        }
    }
    if (hasAnyMarine) {
        for (int32_t c = 0; c < grid.cells; ++c) {
            const size_t i = size_t(c);
            if (!visited[i]) continue;
            bool needSeed = carried[i] > 0.0;
            if (!needSeed) {
                const uint8_t deg = grid.degree[i];
                for (uint8_t k = 0; k < deg; ++k) {
                    if (!visited[size_t(grid.neighbors[i][k])]) { needSeed = true; break; }
                }
            }
            if (needSeed) heap.push_back({marineHead[i], c});
        }
        heap4Build(heap);
    }
    const bool rains = marineEvaporation > 0.0 || exposedFreshwater;
    flow.rains = rains || hasGlacialMeltwater;
    if (!rains) {
        for (size_t i = 0; i < n; ++i)
            own[i] = (!settling && hasGlacialMelt && marineHead[i] == ocean::DryWaterLevel)
                ? std::max(0.0, ctx.glacialMeltM3Yr[i]) : 0.0;
    }
    int32_t dryOutlet = -1;
    if (!hasAnyMarine) {
        // Closed freshwater storage can evaporate or drain before the next
        // marine fill, so its dry receiving basin still anchors the graph.
        const auto deepest = std::min_element(ctx.topography.elevation.begin(), ctx.topography.elevation.end());
        dryOutlet = ctx.ocean.marineSourceCell >= 0 ? ctx.ocean.marineSourceCell : int32_t(deepest - ctx.topography.elevation.begin());
        visited[dryOutlet] = 1;
        // With no receiving sea this is a terminal freshwater basin. The
        // entire stock concentrated in its source cell bounds its possible
        // stage. The local saddle solve still governs all actual flooding.
        double ceiling = ctx.topography.elevation[dryOutlet];
        if (priorFresh > 0.0) {
            constexpr double outside = std::numeric_limits<double>::infinity();
            const double depth = std::nextafter(priorFresh / grid.area[dryOutlet], outside);
            ceiling = std::nextafter(ceiling + depth, outside);
        }
        heap.push_back({ceiling, dryOutlet});
    }
    const bool storing = settling || dtYears > 0.0;
    if (storing) {
        ctx.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        ctx.hydrology.freshwaterCellM3.assign(n, 0.0);
        // Retained marine overflow can cap an existing freshwater layer.
        if (!hasMarineStock && !ctx.ocean.marinePoolLevel.empty()) {
            for (size_t i = 0; i < n; ++i) {
                if (carried[i] <= 0.0 || ctx.ocean.marinePoolLevel[i] <= ctx.topography.elevation[i]) continue;
                ctx.hydrology.freshwaterCellM3[i] = carried[i];
                ctx.hydrology.freshwaterLevel[i] = ctx.topography.elevation[i] + carried[i] / grid.area[i];
                carried[i] = 0.0;
            }
        }
    }
    // Seawater can cycle through the atmosphere many times. Bound the net
    // accumulation in lakes by available marine stock and exposed evaporation.
    const double evaporationSupply = hasMarineStock ? exposedEvaporation : marineEvaporation * std::max(0.0, dtYears);
    const double marineTransferM3 = std::min(std::max(0.0, ctx.ocean.surfaceWater - priorFresh), evaporationSupply);

    // The flood produces a downstream-first DAG, including land below sea level behind divides.
    const bool hasCellEdges = grid.cellEdges.size() == n;
    while (!heap.empty()) {
        const auto [height, cell] = heap4Pop(heap);
        flow.order.push_back(cell);
        filled[cell] = height;
        const uint8_t deg = grid.degree[cell];
        const auto& nbrs = grid.neighbors[cell];
        for (int k = 0; k < deg; ++k) {
            const int32_t other = nbrs[k];
            if (visited[other]) continue;
            visited[other] = 1;
            flow.downstream[other] = cell;
            if (hasCellEdges) flow.downstreamEdge[other] = grid.cellEdges[cell][k];
            heap4Push(heap, {std::max(height, double(ctx.topography.elevation[other])), other});
        }
    }

    auto& lakeOf = ws.lakeOf;
    auto& lakes = ws.lakes;
    lakeOf.assign(n, -1);
    lakes.clear();
    const auto hasStorage = [&](int32_t cell) {
        return (flow.downstream[cell] >= 0 || cell == dryOutlet) && filled[cell] > ctx.topography.elevation[cell];
    };
    for (int32_t cell : flow.order) {
        if (lakeOf[cell] >= 0 || !hasStorage(cell)) continue;
        const int32_t lake = int32_t(lakes.size());
        lakes.push_back({{cell}, filled[cell]});
        auto& floor = lakes.back().floor;
        lakeOf[cell] = lake;
        // The first member supplies the downstream outlet. Other members can
        // receive a different flood-tree parent at the same physical sill.
        for (size_t k = 0; k < floor.size(); ++k) {
            const int32_t member = floor[k];
            for (int d = 0; d < grid.degree[member]; ++d) {
                const int32_t neighbor = grid.neighbors[member][d];
                if (lakeOf[neighbor] >= 0 || filled[neighbor] != filled[cell] || !hasStorage(neighbor)) continue;
                lakeOf[neighbor] = lake;
                floor.push_back(neighbor);
            }
        }
    }

    const RouteContext route{priorFresh, fundingExposedEvap, marineTransferM3, dryOutlet, hasMarineStock, storing};
    accumulateNetworkFlow(ctx, ws, route, dtYears, settling, riverFunding);
    return flow;
}

void reconcileZeroDtHydrology(HydrologyContext& ctx, const RiverWorkspace& ws, const RiverNetwork& flow) {
    const size_t n = size_t(ctx.grid.cells);
    ctx.hydrology.mouthDischargeM3Yr.assign(n, 0.0);
    if (ctx.topography.elevation.size() == n) {
        for (size_t i = 0; i < n; ++i) {
            const int32_t below = flow.downstream[i];
            if (below < 0 || size_t(below) >= n || !(flow.discharge[i] > 0.0)) continue;
            const size_t j = size_t(below);
            if (ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, i) <= ctx.topography.elevation[i]
                && ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, j) > ctx.topography.elevation[j])
                ctx.hydrology.mouthDischargeM3Yr[j] += flow.discharge[i];
        }
    }
    if (ctx.hydrology.transportedSedimentM3.size() != n) {
        ctx.hydrology.transportedSedimentM3.assign(n, SedimentClassBudget{});
        return;
    }
    const bool hadDown = ws.prevDownstream.size() == n;
    const bool hadMouth = ws.prevMouthQ.size() == n;
    for (size_t i = 0; i < n; ++i) {
        const bool wasMouth = hadMouth && ws.prevMouthQ[i] > 0.0;
        const bool isMouth = ctx.hydrology.mouthDischargeM3Yr[i] > 0.0;
        const int32_t oldDown = hadDown ? ws.prevDownstream[i] : -1;
        const int32_t newDown = flow.downstream[i];
        const bool sameDownMouth = (newDown < 0 || size_t(newDown) >= n)
            || ((hadMouth && ws.prevMouthQ[size_t(newDown)] > 0.0)
                == (ctx.hydrology.mouthDischargeM3Yr[size_t(newDown)] > 0.0));
        const bool valid = (wasMouth == isMouth) && (isMouth
            || (oldDown == newDown && newDown >= 0 && flow.discharge[i] > 0.0 && sameDownMouth));
        if (!valid) ctx.hydrology.transportedSedimentM3[i] = {};
    }
}

} // namespace derivean::hydrology::detail
