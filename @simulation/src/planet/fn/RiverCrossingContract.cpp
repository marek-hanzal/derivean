#include "planet/fn/PlanetInternal.hpp"

#include "grid/type/IcoGrid.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::planet {
namespace {

bool cellHasRiverFlow(const Planet& p, size_t idx) noexcept {
    if (idx < p.hydrology.mouthDischargeM3Yr.size() && p.hydrology.mouthDischargeM3Yr[idx] > 0.0) return true;
    return idx < p.hydrology.riverDischarge.size() && p.hydrology.riverDischarge[idx] > 0.0f;
}

double cellWaterHeadM(const Planet& p, size_t idx) noexcept {
    const double bed = idx < p.topography.elevation.size() ? double(p.topography.elevation[idx]) : 0.0;
    if (idx < p.hydrology.riverLevel.size() && double(p.hydrology.riverLevel[idx]) > bed)
        return double(p.hydrology.riverLevel[idx]);
    return bed;
}

int32_t steepestDownstreamNeighbor(const Planet& p, int32_t cell) noexcept {
    const auto& g = *p.grid;
    const double h0 = cellWaterHeadM(p, size_t(cell));
    int32_t best = -1;
    double bestH = h0;
    const uint8_t deg = g.degree[size_t(cell)];
    for (uint8_t k = 0; k < deg; ++k) {
        const int32_t nb = g.neighbors[size_t(cell)][k];
        if (nb < 0 || nb >= g.cells) continue;
        const double hn = cellWaterHeadM(p, size_t(nb));
        if (hn < bestH || (hn == bestH && best >= 0 && nb < best)) {
            bestH = hn;
            best = nb;
        }
    }
    return best;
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
    for (size_t i = 0; i < n; ++i) {
        const double mouthQ = hasMouth ? p.hydrology.mouthDischargeM3Yr[i] : 0.0;
        const double chanQ = hasQ ? double(p.hydrology.riverDischarge[i]) : 0.0;
        const double q = mouthQ > 0.0 ? mouthQ : chanQ;
        if (q <= 0.0) continue;
        const double bed = hasElev ? double(p.topography.elevation[i]) : 0.0;
        const double waterLvl = (hasRiverLvl && p.hydrology.riverLevel[i] > float(bed))
            ? double(p.hydrology.riverLevel[i])
            : std::max(bed, p.ocean.seaLevel);
        RiverCrossingContract c{};
        c.reachId = uint64_t(i + 1);
        c.revision = rev;
        c.crossingDir = p.grid->centre[i];
        c.waterSurfaceElevationM = waterLvl;
        c.bedElevationM = bed;
        c.dischargeM3Yr = q;
        if (hasSed) c.sedimentBudgetM3 = p.hydrology.sedimentBudgetM3[i];
        c.isMarineOutlet = mouthQ > 0.0;
        list->push_back(c);
    }
    return list;
}

void collectPatchBoundaryRiverCrossings(const Planet& p, std::span<const RiverCrossingContract> allCrossings,
                                        geometry::Vec3 center, double cosRad,
                                        std::vector<RiverCrossingContract>& out) {
    if (!p.grid) return;
    const auto& g = *p.grid;
    const size_t n = size_t(g.cells);
    const auto isInside = [&](int32_t cell) noexcept {
        return cell >= 0 && size_t(cell) < n && geometry::dot(g.centre[size_t(cell)], center) >= cosRad;
    };

    for (const auto& rc : allCrossings) {
        if (geometry::dot(rc.crossingDir, center) < cosRad) continue;
        // Always include republished/custom crossings (reachId outside 1..n), impounded reaches, or marine outlets.
        if (rc.isMarineOutlet || rc.impounded || rc.reachId == 0 || rc.reachId > uint64_t(n)) {
            out.push_back(rc);
            continue;
        }
        const int32_t cell = int32_t(rc.reachId - 1);
        const int32_t down = steepestDownstreamNeighbor(p, cell);
        // Terminal reach (endorheic sink or enters dry/ocean cell) or true outflow crossing (inside -> outside).
        if (down < 0 || !cellHasRiverFlow(p, size_t(down)) || !isInside(down)) {
            out.push_back(rc);
            continue;
        }
        // True inflow crossing: an outside river cell discharges directly into `cell`.
        bool entersFromOutside = false;
        const uint8_t deg = g.degree[size_t(cell)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int32_t nb = g.neighbors[size_t(cell)][k];
            if (nb < 0 || size_t(nb) >= n || isInside(nb) || !cellHasRiverFlow(p, size_t(nb))) continue;
            if (steepestDownstreamNeighbor(p, nb) == cell) {
                entersFromOutside = true;
                break;
            }
        }
        if (entersFromOutside) out.push_back(rc);
    }
}

} // namespace derivean::planet
