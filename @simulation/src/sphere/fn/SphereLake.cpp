// Cohesive lake hypsometry, finite annual exchange and local pond settlement (486 lines).
#include "sphere/fn/SphereLake.hpp"

#include "hydrology/fn/Evaporation.hpp"
#include "planet/type/Planet.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace derivean::sim {
namespace {

struct Terrace {
    double floor;
    double volume;
    double area;
    double loss;
};

struct LakeBalance {
    double volume{};
    double drainage{};
    double runoffVolume{};
    double marineDebit{};
};

struct Spill {
    double level;
    int32_t a = -1, b = -1;
    int32_t outlet = -1;

    auto key() const { return std::tuple(level, a, b); }
};

struct Pond {
    LakeBasin basin;
    std::vector<Terrace> terraces;
    Spill spill{};
    LakeBalance water;
    double capacity{};
    double connectedAt = -std::numeric_limits<double>::infinity();
    double incomingRunoff{}, emittedRunoff{}, marineDebit{};
    int32_t parent{};
    bool settledThroughSplit{};
    bool joinedDuringStep{};
};

bool shallowFirst(const planet::Planet& planet, int32_t a, int32_t b) {
    return std::tie(planet.topography.elevation[a], a) < std::tie(planet.topography.elevation[b], b);
}

double exposedLoss(const planet::Planet& planet, size_t cell, std::span<const double> runoff) {
    const float temperature = planet.climate.temperature.empty() ? 15.0f : planet.climate.temperature[cell] - 273.15f;
    if (temperature <= 0.0f) return 0.0;
    // Runoff includes part of the same rain. A lake receives the balance directly.
    const double rain = runoff.empty() ? 0.0 : planet.climate.precipitation[cell];
    return (double(hydrology::evaporativeDemand(temperature)) - rain) * planet.grid->area[cell]
        + (runoff.empty() ? 0.0 : runoff[cell]);
}

std::vector<Terrace> lakeTerraces(const planet::Planet& planet, const LakeBasin& lake,
                                 std::span<const double> runoff, bool settling) {
    std::vector<Terrace> terraces;
    const double lowest = planet.topography.elevation[lake.floor.front()];
    if (lowest >= lake.spill) return {{lake.spill, 0.0, 0.0, 0.0}};
    terraces.reserve(lake.floor.size());
    double area = 0.0, loss = 0.0, volume = 0.0, floor = lowest;
    for (size_t k = 0; k < lake.floor.size();) {
        const double next = planet.topography.elevation[lake.floor[k]];
        if (next >= lake.spill) break;
        volume += area * (next - floor);
        floor = next;
        do {
            const size_t cell = size_t(lake.floor[k++]);
            area += planet.grid->area[cell];
            if (!settling) loss += exposedLoss(planet, cell, runoff);
        } while (k < lake.floor.size() && planet.topography.elevation[lake.floor[k]] == floor);
        terraces.push_back({floor, volume, area, loss});
    }
    return terraces;
}

double capacityOf(const std::vector<Terrace>& terraces, double spill) {
    const auto& last = terraces.back();
    return last.volume + last.area * (spill - last.floor);
}

auto terraceAbove(const std::vector<Terrace>& terraces, double volume) {
    return std::upper_bound(terraces.begin(), terraces.end(), volume,
        [](double v, const Terrace& t) { return v < t.volume; });
}

double integrateLake(const std::vector<Terrace>& terraces, double inflow, double capacity,
                     double limit, double volume, double& years) {
    const auto raised = terraceAbove(terraces, volume) - 1;
    const auto lowered = volume == raised->volume && raised != terraces.begin() ? raised - 1 : raised;
    if (inflow > raised->loss) {
        for (auto top = raised; years > 0.0 && volume < limit; ++top) {
            const double rate = inflow - top->loss;
            if (rate <= 0.0) break;
            const auto next = top + 1;
            const double boundary = std::min(limit, next == terraces.end() ? capacity : next->volume);
            const double elapsed = (boundary - volume) / rate;
            if (elapsed > years) {
                const double result = std::min(boundary, volume + years * rate);
                years = 0.0;
                return result;
            }
            volume = boundary;
            years -= elapsed;
        }
    } else if (inflow < lowered->loss) {
        for (auto bottom = lowered; years > 0.0 && volume > 0.0; --bottom) {
            const double rate = bottom->loss - inflow;
            if (rate <= 0.0) break;
            const double elapsed = (volume - bottom->volume) / rate;
            if (elapsed > years) return std::max(bottom->volume, volume - years * rate);
            volume = bottom->volume;
            years -= elapsed;
            if (bottom == terraces.begin()) break;
        }
    }
    return volume;
}

double fundedVolume(double initial, double available) {
    const double sum = initial + available;
    return sum - initial > available ? std::nextafter(sum, initial) : sum;
}

LakeBalance balanceLake(const LakeBasin& lake, const std::vector<Terrace>& terraces,
                        double capacity, double dtYears, double& available, bool settling) {
    const double initial = std::min(capacity, lake.retained);
    const double limit = std::min(capacity, fundedVolume(initial, available));
    double years = dtYears;
    const double volume = settling ? initial : integrateLake(terraces, lake.inflow, capacity, limit, initial, years);
    const double before = available;
    available -= std::min(available, std::max(0.0, volume - initial));
    const double overflow = volume == capacity
        ? std::max(0.0, lake.inflow - terraces.back().loss) * years : 0.0;
    return {volume, lake.retained - initial, overflow, before - available};
}

void placeLakeWater(planet::Planet& planet, const LakeBasin& lake, const std::vector<Terrace>& terraces,
                    double capacity, double volume) {
    if (volume <= 0.0) return;
    const auto top = terraceAbove(terraces, volume) - 1;
    const double stage = volume == capacity ? lake.spill : top->floor + (volume - top->volume) / top->area;
    double remaining = volume;
    for (int32_t cell : lake.floor) {
        const double bed = planet.topography.elevation[cell];
        if (bed >= stage) break;
        const double inCell = std::min(remaining, (stage - bed) * planet.grid->area[cell]);
        planet.hydrology.freshwaterCellM3[cell] = inCell;
        planet.hydrology.freshwaterLevel[cell] = stage;
        remaining -= inCell;
    }
    planet.hydrology.freshwaterCellM3[lake.floor.front()] += remaining;
}

int32_t rootOf(std::vector<Pond>& ponds, int32_t i) {
    while (ponds[i].parent != i) {
        ponds[i].parent = ponds[ponds[i].parent].parent;
        i = ponds[i].parent;
    }
    return i;
}

std::vector<Pond> localPonds(const planet::Planet& planet, const LakeBasin& outer, const LakeWater& water) {
    std::vector<Pond> ponds;
    const auto& grid = *planet.grid;
    const int32_t outerId = water.basinOf[outer.floor.front()];
    for (int32_t cell : outer.floor) {
        int32_t down = cell;
        for (int d = 0; d < grid.degree[cell]; ++d) {
            const int32_t adjacent = grid.neighbors[cell][d];
            if (water.basinOf[adjacent] == outerId && shallowFirst(planet, adjacent, down))
                down = adjacent;
        }
        if (down == cell) {
            water.pondOf[cell] = int32_t(ponds.size());
            ponds.emplace_back().parent = water.pondOf[cell];
        } else {
            water.pondOf[cell] = water.pondOf[down];
        }
        auto& basin = ponds[water.pondOf[cell]].basin;
        basin.floor.push_back(cell);
        basin.inflow += water.inflow[cell];
        basin.retained += water.retained[cell];
    }
    return ponds;
}

void locateSpill(const planet::Planet& planet, std::vector<Pond>& ponds, int32_t id,
                 const LakeBasin& outer, const LakeWater& water, bool settling) {
    const auto& grid = *planet.grid;
    auto& pond = ponds[id];
    const int32_t outerId = water.basinOf[outer.floor.front()];
    pond.spill = {outer.spill};
    for (int32_t c : pond.basin.floor) {
        for (int d = 0; d < grid.degree[c]; ++d) {
            const int32_t j = grid.neighbors[c][d];
            if (water.basinOf[j] != outerId) continue;
            const int32_t neighbor = rootOf(ponds, water.pondOf[j]);
            if (id == neighbor) continue;
            const Spill saddle{std::max(planet.topography.elevation[c], planet.topography.elevation[j]),
                               std::min(c, j), std::max(c, j), neighbor};
            if (saddle.key() < pond.spill.key()) pond.spill = saddle;
        }
    }
    pond.basin.spill = pond.spill.level;
    pond.terraces = lakeTerraces(planet, pond.basin, water.runoff, settling);
    pond.capacity = capacityOf(pond.terraces, pond.basin.spill);
}

void deliverPondRunoff(Pond& pond, double& available, double dtYears) {
    auto& stock = pond.water;
    if (pond.incomingRunoff <= 0.0 || dtYears <= 0.0) return;
    const double incoming = std::exchange(pond.incomingRunoff, 0.0);
    if (!pond.joinedDuringStep) {
        // Reapply the same interval to its actual starting stock. Incoming
        // runoff can save an old water column from concurrent evaporation.
        pond.basin.inflow += incoming / dtYears;
        available += pond.marineDebit;
        const auto updated = balanceLake(pond.basin, pond.terraces, pond.capacity, dtYears, available, false);
        stock.volume = updated.volume;
        stock.runoffVolume = std::max(0.0, updated.runoffVolume - pond.emittedRunoff);
        pond.marineDebit = updated.marineDebit;
        return;
    }
    if (stock.volume >= pond.capacity) {
        stock.runoffVolume += incoming;
        return;
    }
    const double initial = stock.volume;
    auto wet = terraceAbove(pond.terraces, initial) - 1;
    if (initial == wet->volume && wet != pond.terraces.begin()) --wet;
    // The local balance has already paid for its existing wetted area. The
    // incoming average rate still has to support any area that it newly wets.
    const double priorLoss = initial > 0.0 ? wet->loss : 0.0;
    const double inflow = incoming / dtYears;
    const double limit = std::min(pond.capacity, fundedVolume(initial, std::min(available, incoming)));
    double years = dtYears;
    stock.volume = std::max(initial, integrateLake(pond.terraces, inflow + priorLoss, pond.capacity,
                                                   limit, initial, years));
    const double retained = stock.volume - initial;
    available -= std::min(available, retained);
    const double additionalLoss = std::max(0.0, pond.terraces.back().loss - priorLoss);
    stock.runoffVolume += stock.volume == pond.capacity
        ? std::min(std::max(0.0, incoming - retained), std::max(0.0, inflow - additionalLoss) * years)
        : 0.0;
}

void closePondCapacity(Pond& pond) {
    if (pond.water.volume <= pond.capacity) return;
    pond.water.drainage += pond.water.volume - pond.capacity;
    pond.water.volume = pond.capacity;
}

LakeBalance combinePonds(planet::Planet& planet, std::vector<Pond>& ponds, const LakeBasin& outer,
                         const LakeWater& water, double& available, double dtYears, bool settling) {
    LakeBalance discharge;
    std::vector<size_t> visited(ponds.size(), 0);
    size_t route = 0;
    for (int32_t seed = 0; seed < int32_t(ponds.size()); ++seed) {
        int32_t id = rootOf(ponds, seed);
        ++route;
        for (;;) {
            if (visited[id] == route) throw std::logic_error("pond spill revisited without merging");
            visited[id] = route;
            auto& pond = ponds[id];
            auto& stock = pond.water;
            closePondCapacity(pond);
            const double room = std::max(0.0, pond.capacity - stock.volume);
            const double intoBed = std::min(stock.drainage, room);
            stock.volume = intoBed >= room ? pond.capacity : stock.volume + intoBed;
            stock.drainage -= intoBed;
            if (dtYears > 0.0 && !pond.joinedDuringStep) pond.basin.retained += intoBed;
            deliverPondRunoff(pond, available, dtYears);
            if (stock.drainage <= 0.0 && stock.runoffVolume <= 0.0) break;
            if (pond.spill.outlet < 0) {
                discharge.drainage += stock.drainage;
                discharge.runoffVolume += stock.runoffVolume;
                pond.emittedRunoff += stock.runoffVolume;
                stock.drainage = stock.runoffVolume = 0.0;
                break;
            }
            const int32_t receiver = rootOf(ponds, pond.spill.outlet);
            if (receiver == id) throw std::logic_error("pond spill has no distinct receiver");
            auto& peer = ponds[receiver];
            closePondCapacity(peer);
            peer.water.drainage += stock.drainage;
            peer.incomingRunoff += stock.runoffVolume;
            pond.emittedRunoff += stock.runoffVolume;
            stock.drainage = stock.runoffVolume = 0.0;
            // The pair can share a head only once both sides reach their common
            // saddle. The same ordered edge key on each side rules out longer cycles.
            if (peer.water.volume == peer.capacity && peer.spill.outlet >= 0 &&
                rootOf(ponds, peer.spill.outlet) == id) {
                peer.water.volume += stock.volume;
                peer.basin.inflow += pond.basin.inflow;
                peer.connectedAt = std::max({peer.connectedAt, pond.connectedAt, pond.spill.level});
                peer.joinedDuringStep = dtYears > 0.0;
                peer.incomingRunoff += std::exchange(peer.water.runoffVolume, 0.0);
                const size_t priorCount = peer.basin.floor.size();
                peer.basin.floor.insert(peer.basin.floor.end(), pond.basin.floor.begin(), pond.basin.floor.end());
                std::inplace_merge(peer.basin.floor.begin(), peer.basin.floor.begin() + ptrdiff_t(priorCount),
                                   peer.basin.floor.end(),
                                   [&](int32_t a, int32_t b) { return shallowFirst(planet, a, b); });
                pond.parent = receiver;
                locateSpill(planet, ponds, receiver, outer, water, settling);
                closePondCapacity(peer);
                ++route;
            }
            id = receiver;
        }
    }
    return discharge;
}

double yearsToRecede(const Pond& pond, double targetVolume) {
    double volume = pond.water.volume;
    double years = 0.0;
    auto layer = terraceAbove(pond.terraces, volume) - 1;
    if (volume == layer->volume && layer != pond.terraces.begin()) --layer;
    for (; volume > targetVolume; --layer) {
        const double rate = layer->loss - pond.basin.inflow;
        if (rate <= 0.0) return std::numeric_limits<double>::infinity();
        const double boundary = std::max(targetVolume, layer->volume);
        years += (volume - boundary) / rate;
        volume = boundary;
        if (layer == pond.terraces.begin()) break;
    }
    return years;
}

bool recedeThroughSaddle(planet::Planet& planet, Pond& pond, const LakeWater& water,
                         double years, double& available, LakeBalance& discharge) {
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
    const double elapsed = yearsToRecede(pond, atSaddle);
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
    const LakeRelease rel = advanceSphereLake(planet, separated, local, remYears, available, false);
    discharge.runoffVolume += rel.overflow * remYears;
    discharge.drainage += rel.drainage;
    return true;
}

} // namespace

LakeRelease advanceSphereLake(planet::Planet& planet, LakeBasin& lake, const LakeWater& water,
                              double dtYears, double& available, bool settling) {
    if (lake.inflow <= 0.0 && lake.retained <= 0.0 &&
        (dtYears <= 0.0 || available <= 0.0)) return {};
    std::sort(lake.floor.begin(), lake.floor.end(),
        [&](int32_t a, int32_t b) { return shallowFirst(planet, a, b); });
    if (dtYears <= 0.0 && !settling) {
        const auto terraces = lakeTerraces(planet, lake, water.runoff, false);
        const bool full = lake.retained >= capacityOf(terraces, lake.spill) * (1.0 - 1e-12);
        return {full ? std::max(0.0, lake.inflow - terraces.back().loss) : 0.0, 0.0};
    }
    auto ponds = localPonds(planet, lake, water);
    if (ponds.size() == 1) {
        const auto terraces = lakeTerraces(planet, lake, water.runoff, settling);
        const double capacity = capacityOf(terraces, lake.spill);
        const auto balance = balanceLake(lake, terraces, capacity, dtYears, available, settling);
        placeLakeWater(planet, lake, terraces, capacity, balance.volume);
        return {dtYears > 0.0 ? balance.runoffVolume / dtYears : 0.0, balance.drainage};
    }
    for (int32_t i = 0; i < int32_t(ponds.size()); ++i) {
        locateSpill(planet, ponds, i, lake, water, settling);
        auto& pond = ponds[i];
        pond.water.volume = std::min(pond.capacity, pond.basin.retained);
        pond.water.drainage = pond.basin.retained - pond.water.volume;
    }
    // A lake already above a saddle must expose its upper terraces to this
    // interval's evaporation. Settle real stock before integrating annual rates.
    LakeBalance discharge = combinePonds(planet, ponds, lake, water, available, 0.0, settling);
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
            pond.water = balanceLake(pond.basin, pond.terraces, pond.capacity, dtYears, available, false);
            pond.marineDebit = pond.water.marineDebit;
        }
        const LakeBalance evolved = combinePonds(planet, ponds, lake, water, available, dtYears, false);
        discharge.drainage += evolved.drainage;
        discharge.runoffVolume += evolved.runoffVolume;
    }
    for (int32_t i = 0; i < int32_t(ponds.size()); ++i) {
        const auto& pond = ponds[i];
        if (pond.parent == i && !pond.settledThroughSplit)
            placeLakeWater(planet, pond.basin, pond.terraces, pond.capacity, pond.water.volume);
    }
    return {dtYears > 0.0 ? discharge.runoffVolume / dtYears : 0.0, discharge.drainage};
}

} // namespace derivean::sim
