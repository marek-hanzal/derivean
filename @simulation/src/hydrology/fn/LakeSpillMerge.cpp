#include "hydrology/fn/LakeInternal.hpp"

#include "planet/type/Planet.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace derivean::hydrology::detail {
namespace {

int32_t rootOf(std::vector<Pond>& ponds, int32_t i) {
    while (ponds[i].parent != i) {
        ponds[i].parent = ponds[ponds[i].parent].parent;
        i = ponds[i].parent;
    }
    return i;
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

} // namespace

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

} // namespace derivean::hydrology::detail
