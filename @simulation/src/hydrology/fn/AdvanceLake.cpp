#include "hydrology/fn/LakeInternal.hpp"

#include "planet/type/Planet.hpp"
#include "ocean/fn/Marine.hpp"
#include "sphere/fn/SphereSurfacePhase.hpp"

#include <algorithm>
#include <deque>
#include <limits>
#include <stdexcept>
#include <vector>

namespace derivean::hydrology {
namespace {

bool recedeThroughSaddle(planet::Planet& planet, detail::Pond& pond, const LakeWater& water,
                         double years, double& available, detail::LakeBalance& discharge) {
    if (pond.connectedAt <= planet.topography.elevation[pond.basin.floor.front()]) return false;
    const auto& bed = planet.topography.elevation;
    const auto& grid = *planet.grid;
    double joinedVolume = 0.0;
    for (int32_t cell : pond.basin.floor) {
        if (bed[cell] >= pond.connectedAt) break;
        joinedVolume += (pond.connectedAt - bed[cell]) * grid.area[cell];
    }
    const double rounding = 8.0 * std::numeric_limits<double>::epsilon() *
        double(pond.basin.floor.size()) * joinedVolume;
    if (pond.water.volume <= joinedVolume + rounding) return false;
    const double atSaddle = std::min(pond.water.volume, joinedVolume);
    const double elapsed = detail::yearsToRecede(pond, atSaddle);
    if (elapsed >= years || elapsed <= 0.0) return false;

    // Re-enter the isolated sub-basins at the instant their shared saddle dries.
    // Cap every cell strictly at its saddle column so FP rounding never re-merges
    // the split sub-basins at pond.connectedAt. Reuse recursion-indexed scratch
    // buffers so nested splits avoid repeated full-grid heap allocations.
    struct SaddleScratch {
        std::vector<double> retained;
        std::vector<int32_t> boundary;
        std::vector<int32_t> localPond;
    };
    // std::deque keeps element references stable across nested resize().
    static thread_local std::deque<SaddleScratch> scratchPool;
    static thread_local size_t scratchDepth = 0;
    const size_t slot = scratchDepth;
    if (scratchPool.size() <= slot) scratchPool.resize(slot + 1);
    auto& sc = scratchPool[slot];
    const size_t nCells = size_t(grid.cells);
    if (sc.retained.size() != nCells || sc.boundary.size() != nCells || sc.localPond.size() != nCells) {
        sc.retained.assign(nCells, 0.0);
        sc.boundary.assign(nCells, -1);
        sc.localPond.assign(nCells, -1);
    }
    struct SaddleGuard {
        size_t& depth;
        SaddleScratch& scratch;
        const std::vector<int32_t>& floor;
        SaddleGuard(size_t& d, SaddleScratch& s, const std::vector<int32_t>& f) : depth(d), scratch(s), floor(f) { ++depth; }
        ~SaddleGuard() {
            for (int32_t cell : floor) {
                scratch.retained[size_t(cell)] = 0.0;
                scratch.boundary[size_t(cell)] = -1;
                scratch.localPond[size_t(cell)] = -1;
            }
            --depth;
        }
    } guard(scratchDepth, sc, pond.basin.floor);
    auto& retained = sc.retained;
    auto& boundary = sc.boundary;
    auto& localPond = sc.localPond;
    double remaining = atSaddle;
    for (int32_t cell : pond.basin.floor) {
        boundary[size_t(cell)] = 0;
        const double maxCol = std::max(0.0, pond.connectedAt - bed[size_t(cell)]) * grid.area[size_t(cell)];
        const double column = maxCol * (atSaddle / joinedVolume);
        retained[size_t(cell)] = std::min({remaining, column, maxCol});
        remaining -= retained[size_t(cell)];
    }
    if (remaining > 0.0) {
        for (int32_t cell : pond.basin.floor) {
            const double maxCol = std::max(0.0, pond.connectedAt - bed[size_t(cell)]) * grid.area[size_t(cell)];
            const double room = std::max(0.0, maxCol - retained[size_t(cell)]);
            const double add = std::min(remaining, room);
            retained[size_t(cell)] += add;
            remaining -= add;
            if (remaining <= 0.0) break;
        }
    }
    const double placedAtSaddle = atSaddle - remaining;
    const double remYears = years - elapsed;
    LakeBasin separated{pond.basin.floor, pond.connectedAt, pond.basin.inflow, placedAtSaddle};
    const LakeWater local{water.runoff, water.inflow, retained, boundary, localPond};
    const LakeRelease rel = advanceLake(planet, separated, local, remYears, available, false);
    discharge.runoffVolume += rel.overflow * remYears;
    discharge.drainage += rel.drainage;
    return true;
}

} // namespace

namespace detail {

void exchangeLakeWater(planet::Planet& planet, std::span<double> evaporation,
                       std::span<double> riverAllowance, double netToLand) {
    auto& marine = planet.ocean.marineCellM3;
    if (netToLand > 0.0) {
        const auto before = riverAllowance.empty() ? std::vector<double>{} : marine;
        const double taken = sim::withdrawSphereLiquid(marine, evaporation, netToLand);
        for (size_t i = 0; i < before.size(); ++i)
            riverAllowance[i] = std::max(0.0, riverAllowance[i] - (before[i] - marine[i]));
        if (netToLand - taken > 1.0e-12 * planet.ocean.surfaceWater)
            throw std::logic_error("lake growth exceeds available marine evaporation");
        return;
    }
    if (netToLand == 0.0) return;

    // The annual climatology closes the hydrological cycle over the open
    // marine surface. In a wholly freshwater world the net loss stays in air.
    const auto& area = planet.grid->area;
    double receivingArea = 0.0;
    size_t last = marine.size();
    for (size_t i = 0; i < marine.size(); ++i) {
        if (marine[i] <= 0.0) continue;
        receivingArea += area[i];
        last = i;
    }
    if (last == marine.size()) {
        planet.ocean.surfaceWater += netToLand;
        return;
    }
    double remaining = -netToLand;
    for (size_t i = 0; i < last; ++i) {
        if (marine[i] <= 0.0) continue;
        const double received = std::min(remaining, -netToLand * (area[i] / receivingArea));
        marine[i] += received;
        remaining -= received;
    }
    marine[last] += remaining;
}

} // namespace detail

LakeRelease advanceLake(planet::Planet& planet, LakeBasin& lake, const LakeWater& water,
                        double dtYears, double& available, bool settling) {
    if (lake.inflow <= 0.0 && lake.retained <= 0.0 &&
        (dtYears <= 0.0 || available <= 0.0)) return {};
    std::sort(lake.floor.begin(), lake.floor.end(),
        [&](int32_t a, int32_t b) { return detail::shallowFirst(planet, a, b); });
    if (dtYears <= 0.0 && !settling) {
        const auto terraces = detail::lakeTerraces(planet, lake, water.runoff, false);
        const bool full = lake.retained >= detail::capacityOf(terraces, lake.spill) * (1.0 - 1e-12);
        return {full ? std::max(0.0, lake.inflow - terraces.back().loss) : 0.0, 0.0};
    }
    auto ponds = detail::localPonds(planet, lake, water);
    if (ponds.size() == 1) {
        const auto terraces = detail::lakeTerraces(planet, lake, water.runoff, settling);
        const double capacity = detail::capacityOf(terraces, lake.spill);
        const auto balance = detail::balanceLake(lake, terraces, capacity, dtYears, available, settling);
        detail::placeLakeWater(planet, lake, terraces, capacity, balance.volume);
        return {dtYears > 0.0 ? balance.runoffVolume / dtYears : 0.0, balance.drainage};
    }
    for (int32_t i = 0; i < int32_t(ponds.size()); ++i) {
        detail::locateSpill(planet, ponds, i, lake, water, settling);
        auto& pond = ponds[i];
        pond.water.volume = std::min(pond.capacity, pond.basin.retained);
        pond.water.drainage = pond.basin.retained - pond.water.volume;
    }
    // A lake already above a saddle must expose its upper terraces to this
    // interval's evaporation. Settle real stock before integrating annual rates.
    detail::LakeBalance discharge = detail::combinePonds(planet, ponds, lake, water, available, 0.0, settling);
    if (!settling) {
        int rootCount = 0;
        for (int32_t i = 0; i < int32_t(ponds.size()); ++i)
            if (ponds[i].parent == i) ++rootCount;
        // Split receding merged ponds at their drying saddle whenever there is no incoming
        // sibling overflow that could subsequently spill into the already-settled split body.
        const bool canSplitWithInflow = lake.inflow <= 0.0 || rootCount == 1;
        for (int32_t i = 0; i < int32_t(ponds.size()); ++i) {
            auto& pond = ponds[i];
            if (pond.parent != i) continue;
            if (canSplitWithInflow && recedeThroughSaddle(planet, pond, water, dtYears, available, discharge)) {
                pond.water = {};
                pond.settledThroughSplit = true;
                continue;
            }
            pond.basin.retained = pond.water.volume;
            pond.water = detail::balanceLake(pond.basin, pond.terraces, pond.capacity, dtYears, available, false);
            pond.marineDebit = pond.water.marineDebit;
        }
        const detail::LakeBalance evolved = detail::combinePonds(planet, ponds, lake, water, available, dtYears, false);
        discharge.drainage += evolved.drainage;
        discharge.runoffVolume += evolved.runoffVolume;
    }
    for (int32_t i = 0; i < int32_t(ponds.size()); ++i) {
        const auto& pond = ponds[i];
        if (pond.parent == i && !pond.settledThroughSplit)
            detail::placeLakeWater(planet, pond.basin, pond.terraces, pond.capacity, pond.water.volume);
    }
    return {dtYears > 0.0 ? discharge.runoffVolume / dtYears : 0.0, discharge.drainage};
}

} // namespace derivean::hydrology
