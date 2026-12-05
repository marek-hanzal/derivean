#include "planet/fn/PlanetInternal.hpp"

#include "grid/type/IcoGrid.hpp"
#include "hydrology/fn/RiversInternal.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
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
        const auto deepest = std::min_element(p.topography.elevation.begin(), p.topography.elevation.end());
        const int32_t deepestCell = int32_t(deepest - p.topography.elevation.begin());
        const int32_t src = p.ocean.marineSourceCell;
        dryOutlet = (p.ocean.surfaceWater > 0.0 && src >= 0 && src < g.cells
                     && p.topography.elevation[size_t(src)] <= p.topography.elevation[size_t(deepestCell)])
            ? src
            : deepestCell;
        visited[size_t(dryOutlet)] = 1;
        heap.push_back({double(p.topography.elevation[size_t(dryOutlet)]), dryOutlet});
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

// Exact spherical minor great-circle segment [p, q] vs spherical cap (center, cosRad) intersection.
bool geodesicSegmentIntersectsCap(geometry::Vec3 p, geometry::Vec3 q, geometry::Vec3 center,
                                  double cosRad, geometry::Vec3& hitDir) noexcept {
    if (geometry::dot(p, center) >= cosRad) { hitDir = p; return true; }
    if (geometry::dot(q, center) >= cosRad) { hitDir = q; return true; }
    const geometry::Vec3 nRaw = geometry::cross(p, q);
    const double nLen = geometry::length(nRaw);
    if (!(nLen > 1.0e-15)) return false;
    const geometry::Vec3 n = nRaw * (1.0 / nLen);
    const geometry::Vec3 proj = center - n * geometry::dot(center, n);
    const double projLen = geometry::length(proj);
    if (!(projLen > 1.0e-15)) return false;
    const geometry::Vec3 closest = proj * (1.0 / projLen);
    if (geometry::dot(closest, center) < cosRad) return false;
    if (geometry::dot(geometry::cross(p, closest), n) >= -1.0e-12
        && geometry::dot(geometry::cross(closest, q), n) >= -1.0e-12) {
        hitDir = closest;
        return true;
    }
    return false;
}

} // namespace

std::shared_ptr<const std::vector<RiverCrossingContract>> buildPlanetRiverCrossings(const Planet& p, uint64_t rev) {
    auto list = std::make_shared<std::vector<RiverCrossingContract>>();
    if (!p.grid) return list;
    const size_t n = size_t(p.grid->cells);
    const bool hasQ = p.hydrology.riverDischarge.size() == n;
    const bool hasMouth = p.hydrology.mouthDischargeM3Yr.size() == n;
    const bool hasSed = p.hydrology.sedimentBudgetM3.size() == n;
    const bool hasElev = p.topography.elevation.size() == n;
    const bool hasRiverLvl = p.hydrology.riverLevel.size() == n;
    if (!hasQ && !hasMouth) return list;

    const std::vector<int32_t> downstream = resolvePriorityFloodDownstream(p);
    for (size_t i = 0; i < n; ++i) {
        const double mouthQ = hasMouth ? p.hydrology.mouthDischargeM3Yr[i] : 0.0;
        const double chanQ = hasQ ? double(p.hydrology.riverDischarge[i]) : 0.0;
        const double q = mouthQ > 0.0 ? mouthQ : chanQ;
        if (q <= 0.0) continue;
        const double bed = hasElev ? double(p.topography.elevation[i]) : 0.0;
        const double waterLvl = (hasRiverLvl && p.hydrology.riverLevel[i] > float(bed))
            ? double(p.hydrology.riverLevel[i])
            : std::max(bed, p.ocean.seaLevel);
        const int32_t down = i < downstream.size() ? downstream[i] : -1;
        RiverCrossingContract c{};
        c.reachId = uint64_t(i + 1);
        c.revision = rev;
        c.crossingDir = p.grid->centre[i];
        c.waterSurfaceElevationM = waterLvl;
        c.bedElevationM = bed;
        c.dischargeM3Yr = q;
        if (hasSed) c.sedimentBudgetM3 = p.hydrology.sedimentBudgetM3[i];
        c.isMarineOutlet = mouthQ > 0.0;
        c.downstreamCell = down;
        if (down >= 0 && size_t(down) < n) c.downstreamDir = p.grid->centre[size_t(down)];
        list->push_back(c);
    }
    return list;
}

void collectPatchBoundaryRiverCrossings(const grid::IcoGrid& g,
                                        std::span<const RiverCrossingContract> allCrossings,
                                        geometry::Vec3 center, double cosRad,
                                        std::vector<RiverCrossingContract>& out,
                                        double* netOutflowM3Yr) {
    const size_t n = size_t(g.cells);
    std::vector<uint8_t> activeCell(n, 0);
    for (const auto& rc : allCrossings) {
        if (rc.reachId >= 1 && rc.reachId <= uint64_t(n) && rc.dischargeM3Yr > 0.0)
            activeCell[size_t(rc.reachId - 1)] = 1;
    }
    const auto isInside = [&](int32_t cell) noexcept {
        return cell >= 0 && size_t(cell) < n && geometry::dot(g.centre[size_t(cell)], center) >= cosRad;
    };

    double outflowSum = 0.0;
    for (const auto& rc : allCrossings) {
        const bool cellIn = geometry::dot(rc.crossingDir, center) >= cosRad;
        // Custom/republished crossings outside grid reachId range 1..n.
        if (rc.reachId == 0 || rc.reachId > uint64_t(n)) {
            if (cellIn) {
                out.push_back(rc);
                outflowSum += rc.dischargeM3Yr;
            }
            continue;
        }
        const int32_t down = rc.downstreamCell;
        const bool downValid = down >= 0 && size_t(down) < n;
        const bool downActive = downValid && activeCell[size_t(down)] != 0;
        const bool downIn = downValid && isInside(down);

        // Marine outlets, impounded reaches, Priority-Flood terminals, or inside -> outside outflows.
        if (cellIn && (rc.isMarineOutlet || rc.impounded || !downValid || !downActive || !downIn)) {
            out.push_back(rc);
            outflowSum += rc.dischargeM3Yr;
            continue;
        }
        // Inflow crossing: active reach outside the patch discharging directly into the patch.
        if (!cellIn && downValid && downIn) {
            out.push_back(rc);
            continue;
        }
        // Through-crossing: both endpoints outside the patch, but geodesic edge [cell, down] cuts the cap.
        if (!cellIn && downValid && !downIn) {
            geometry::Vec3 hitDir{};
            if (geodesicSegmentIntersectsCap(rc.crossingDir, rc.downstreamDir, center, cosRad, hitDir)) {
                RiverCrossingContract through = rc;
                through.crossingDir = hitDir;
                out.push_back(through);
                outflowSum += rc.dischargeM3Yr;
            }
        }
    }
    if (netOutflowM3Yr) *netOutflowM3Yr = outflowSum;
}

void collectPatchBoundaryRiverCrossings(const Planet& p, std::span<const RiverCrossingContract> allCrossings,
                                        geometry::Vec3 center, double cosRad,
                                        std::vector<RiverCrossingContract>& out) {
    if (!p.grid) return;
    collectPatchBoundaryRiverCrossings(*p.grid, allCrossings, center, cosRad, out, nullptr);
}

} // namespace derivean::planet
