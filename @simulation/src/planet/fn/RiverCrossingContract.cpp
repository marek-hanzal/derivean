#include "planet/fn/PlanetInternal.hpp"

#include "grid/type/IcoGrid.hpp"
#include "hydrology/fn/RiversInternal.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::planet {
namespace {

// Exact read-only reconstruction of the authoritative Priority-Flood downstream DAG
// (RiverNetwork.cpp + lake-interior suppression in ErodeRivers.cpp) without mutating Planet.
std::vector<int32_t> resolvePriorityFloodDownstream(const Planet& p) {
    if (!p.grid) return {};
    const auto& g = *p.grid;
    const size_t n = size_t(g.cells);
    std::vector<int32_t> downstream(n, -1);
    if (n == 0 || p.topography.elevation.size() != n) return downstream;

    std::vector<uint8_t> visited(n, 0);
    std::vector<double> filled(n, ocean::DryWaterLevel);
    std::vector<double> marineHead(n, ocean::DryWaterLevel);
    std::vector<hydrology::detail::HeapEntry> heap;
    heap.reserve(n / 2 + 1);

    double priorFresh = 0.0;
    if (!p.hydrology.freshwaterCellM3.empty()) {
        for (double v : p.hydrology.freshwaterCellM3) priorFresh += v;
    } else if (p.hydrology.freshwaterLevel.size() == n) {
        for (size_t i = 0; i < n; ++i)
            priorFresh += std::max(0.0, p.hydrology.freshwaterLevel[i] - double(p.topography.elevation[i])) * g.area[i];
    }

    const auto hasCarriedFresh = [&](size_t i) noexcept {
        if (!p.hydrology.freshwaterCellM3.empty()) {
            return i < p.hydrology.freshwaterCellM3.size() && p.hydrology.freshwaterCellM3[i] > 0.0;
        }
        return i < p.hydrology.freshwaterLevel.size()
            && p.hydrology.freshwaterLevel[i] > double(p.topography.elevation[i]);
    };

    bool hasAnyMarine = false;
    if (p.ocean.surfaceWater > 0.0) {
        for (int32_t c = 0; c < g.cells; ++c) {
            const size_t i = size_t(c);
            const double head = ocean::marineLevelAt(p.ocean, p.topography.elevation, i);
            if (head != ocean::DryWaterLevel) {
                hasAnyMarine = true;
                visited[i] = 1;
                marineHead[i] = head;
                filled[i] = head;
            }
        }
    }

    int32_t dryOutlet = -1;
    if (hasAnyMarine) {
        for (int32_t c = 0; c < g.cells; ++c) {
            const size_t i = size_t(c);
            if (!visited[i]) continue;
            bool needSeed = hasCarriedFresh(i);
            for (uint8_t k = 0; !needSeed && k < g.degree[i]; ++k)
                needSeed = !visited[size_t(g.neighbors[i][k])];
            if (needSeed) heap.push_back({marineHead[i], c});
        }
        hydrology::detail::heap4Build(heap);
    } else {
        // Match RiverNetwork.cpp exactly: closed freshwater storage anchors at marineSourceCell
        // when valid (regardless of whether another dry cell is deeper), seeded with priorFresh ceiling.
        const auto deepest = std::min_element(p.topography.elevation.begin(), p.topography.elevation.end());
        const int32_t deepestCell = int32_t(deepest - p.topography.elevation.begin());
        const int32_t src = p.ocean.marineSourceCell;
        dryOutlet = (src >= 0 && src < g.cells) ? src : deepestCell;
        visited[size_t(dryOutlet)] = 1;
        double ceiling = double(p.topography.elevation[size_t(dryOutlet)]);
        if (priorFresh > 0.0) {
            constexpr double outside = std::numeric_limits<double>::infinity();
            const double depth = std::nextafter(priorFresh / g.area[size_t(dryOutlet)], outside);
            ceiling = std::nextafter(ceiling + depth, outside);
        }
        heap.push_back({ceiling, dryOutlet});
    }

    std::vector<int32_t> order;
    order.reserve(n);
    while (!heap.empty()) {
        const auto [height, cell] = hydrology::detail::heap4Pop(heap);
        order.push_back(cell);
        filled[size_t(cell)] = height;
        const uint8_t deg = g.degree[size_t(cell)];
        const auto& nbrs = g.neighbors[size_t(cell)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int32_t other = nbrs[k];
            if (visited[size_t(other)]) continue;
            visited[size_t(other)] = 1;
            downstream[size_t(other)] = cell;
            hydrology::detail::heap4Push(heap, {std::max(height, double(p.topography.elevation[size_t(other)])), other});
        }
    }

    std::vector<int32_t> lakeOf(n, -1);
    std::vector<int32_t> floor;
    const auto hasStorage = [&](int32_t cell) noexcept {
        return (downstream[size_t(cell)] >= 0 || cell == dryOutlet)
            && filled[size_t(cell)] > double(p.topography.elevation[size_t(cell)]);
    };
    int32_t lakeId = 0;
    for (int32_t cell : order) {
        if (lakeOf[size_t(cell)] >= 0 || !hasStorage(cell)) continue;
        floor.clear();
        floor.push_back(cell);
        lakeOf[size_t(cell)] = lakeId;
        for (size_t k = 0; k < floor.size(); ++k) {
            const int32_t member = floor[k];
            const uint8_t deg = g.degree[size_t(member)];
            for (uint8_t d = 0; d < deg; ++d) {
                const int32_t nb = g.neighbors[size_t(member)][d];
                if (lakeOf[size_t(nb)] >= 0 || filled[size_t(nb)] != filled[size_t(cell)] || !hasStorage(nb)) continue;
                lakeOf[size_t(nb)] = lakeId;
                floor.push_back(nb);
            }
        }
        // Only the outlet member sends overflow downstream; interior lake cells terminate locally.
        for (size_t k = 1; k < floor.size(); ++k) downstream[size_t(floor[k])] = -1;
        ++lakeId;
    }
    return downstream;
}

} // namespace

std::shared_ptr<const std::vector<RiverCrossingContract>> buildPlanetRiverCrossings(const Planet& p, uint64_t rev) {
    auto list = std::make_shared<std::vector<RiverCrossingContract>>();
    if (!p.grid) return list;
    const size_t n = size_t(p.grid->cells);
    const bool hasQ = p.hydrology.riverDischarge.size() == n;
    const bool hasMouth = p.hydrology.mouthDischargeM3Yr.size() == n;
    const bool hasTransportedSed = p.hydrology.transportedSedimentM3.size() == n;
    const bool hasSed = p.hydrology.sedimentBudgetM3.size() == n;
    const bool hasAuthDown = p.hydrology.downstreamCell.size() == n;
    const bool hasElev = p.topography.elevation.size() == n;
    const bool hasRiverLvl = p.hydrology.riverLevel.size() == n;
    if (!hasQ && !hasMouth) return list;

    const std::vector<int32_t> fallbackDown = hasAuthDown ? std::vector<int32_t>{} : resolvePriorityFloodDownstream(p);
    const std::vector<int32_t>& downstream = hasAuthDown ? p.hydrology.downstreamCell : fallbackDown;
    const bool hasMarine = p.ocean.surfaceWater > 0.0 && hasElev;
    for (size_t i = 0; i < n; ++i) {
        const double mouthQ = hasMouth ? p.hydrology.mouthDischargeM3Yr[i] : 0.0;
        const double chanQ = hasQ ? double(p.hydrology.riverDischarge[i]) : 0.0;
        const double q = mouthQ > 0.0 ? mouthQ : chanQ;
        if (q <= 0.0) continue;
        const int32_t down = i < downstream.size() ? downstream[i] : -1;
        const bool marineWet = hasMarine && ocean::marineWetAt(p.ocean, p.topography.elevation, i);
        const bool isMarineOutlet = mouthQ > 0.0 || (down < 0 && marineWet);
        // Interior wet lake members and closed endorheic sinks store water internally (not boundary outflow).
        if (down < 0 && !isMarineOutlet) continue;
        const double bed = hasElev ? double(p.topography.elevation[i]) : 0.0;
        const double waterLvl = (hasRiverLvl && p.hydrology.riverLevel[i] > float(bed))
            ? double(p.hydrology.riverLevel[i]) : std::max(bed, p.ocean.seaLevel);
        RiverCrossingContract c{};
        c.reachId = uint64_t(i + 1); c.revision = rev; c.crossingDir = p.grid->centre[i];
        c.waterSurfaceElevationM = waterLvl; c.bedElevationM = bed; c.dischargeM3Yr = q;
        if (hasTransportedSed) c.sedimentBudgetM3 = p.hydrology.transportedSedimentM3[i];
        else if (hasSed) c.sedimentBudgetM3 = p.hydrology.sedimentBudgetM3[i];
        c.isMarineOutlet = isMarineOutlet;
        c.downstreamCell = down;
        if (down >= 0 && size_t(down) < n) c.downstreamDir = p.grid->centre[size_t(down)];
        list->push_back(c);
    }
    return list;
}

std::shared_ptr<const std::vector<RiverCrossingContract>> buildIntervalMeanRiverCrossings(
    const Planet& prev, const Planet& curr, uint64_t rev,
    std::span<const RiverCrossingContract> currCrossings) {
    auto merged = std::make_shared<std::vector<RiverCrossingContract>>();
    if (!curr.grid) return merged;
    const size_t n = size_t(curr.grid->cells);
    auto prevCrossings = buildPlanetRiverCrossings(prev, rev);

    std::vector<int32_t> prevIdx(n, -1), currIdx(n, -1);
    for (size_t k = 0; k < prevCrossings->size(); ++k) {
        const uint64_t id = (*prevCrossings)[k].reachId;
        if (id >= 1 && id <= uint64_t(n)) prevIdx[size_t(id - 1)] = int32_t(k);
    }
    for (size_t k = 0; k < currCrossings.size(); ++k) {
        const uint64_t id = currCrossings[k].reachId;
        if (id >= 1 && id <= uint64_t(n)) currIdx[size_t(id - 1)] = int32_t(k);
    }

    const bool hasPrevElev = prev.topography.elevation.size() == n;
    const bool hasCurrElev = curr.topography.elevation.size() == n;
    const bool hasCurrTransportedSed = curr.hydrology.transportedSedimentM3.size() == n;
    const bool hasCurrSed = curr.hydrology.sedimentBudgetM3.size() == n;
    merged->reserve(std::max(prevCrossings->size(), currCrossings.size()));
    for (size_t i = 0; i < n; ++i) {
        const int32_t pi = prevIdx[i], ci = currIdx[i];
        if (pi < 0 && ci < 0) continue;
        // Key IntervalMean crossings by directed edge (srcCell, dstCell): when a reach switches
        // downstream branches across the interval, emit both edges at half endpoint discharge.
        if (pi >= 0 && ci >= 0 && (*prevCrossings)[size_t(pi)].downstreamCell != currCrossings[size_t(ci)].downstreamCell) {
            RiverCrossingContract oldEdge = (*prevCrossings)[size_t(pi)];
            oldEdge.revision = rev;
            oldEdge.dischargeM3Yr = 0.5 * oldEdge.dischargeM3Yr;
            if (hasCurrElev) oldEdge.bedElevationM = 0.5 * (oldEdge.bedElevationM + double(curr.topography.elevation[i]));
            oldEdge.sedimentBudgetM3 = {};
            if (oldEdge.dischargeM3Yr > 0.0) merged->push_back(oldEdge);

            RiverCrossingContract newEdge = currCrossings[size_t(ci)];
            newEdge.revision = rev;
            newEdge.dischargeM3Yr = 0.5 * newEdge.dischargeM3Yr;
            if (hasPrevElev) newEdge.bedElevationM = 0.5 * (double(prev.topography.elevation[i]) + newEdge.bedElevationM);
            if (newEdge.dischargeM3Yr > 0.0) merged->push_back(newEdge);
            continue;
        }
        RiverCrossingContract c = (ci >= 0) ? currCrossings[size_t(ci)] : (*prevCrossings)[size_t(pi)];
        c.revision = rev;
        const double pQ = pi >= 0 ? (*prevCrossings)[size_t(pi)].dischargeM3Yr : 0.0;
        const double cQ = ci >= 0 ? currCrossings[size_t(ci)].dischargeM3Yr : 0.0;
        c.dischargeM3Yr = 0.5 * (pQ + cQ);
        if (pi >= 0 && ci >= 0) {
            c.waterSurfaceElevationM = 0.5 * ((*prevCrossings)[size_t(pi)].waterSurfaceElevationM
                + currCrossings[size_t(ci)].waterSurfaceElevationM);
            c.bedElevationM = 0.5 * ((*prevCrossings)[size_t(pi)].bedElevationM
                + currCrossings[size_t(ci)].bedElevationM);
        } else if (pi >= 0) {
            if (hasCurrElev) c.bedElevationM = 0.5 * ((*prevCrossings)[size_t(pi)].bedElevationM + double(curr.topography.elevation[i]));
            if (hasCurrTransportedSed) c.sedimentBudgetM3 = curr.hydrology.transportedSedimentM3[i];
            else if (hasCurrSed) c.sedimentBudgetM3 = curr.hydrology.sedimentBudgetM3[i];
        } else if (hasPrevElev) {
            c.bedElevationM = 0.5 * (double(prev.topography.elevation[i]) + currCrossings[size_t(ci)].bedElevationM);
        }
        if (c.dischargeM3Yr > 0.0) merged->push_back(c);
    }
    return merged;
}

} // namespace derivean::planet
