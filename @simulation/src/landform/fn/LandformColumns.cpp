#include "landform/fn/LandformFlow.hpp"

#include "core/service/Workers.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "hydrology/fn/Evaporation.hpp"
#include "landform/fn/LandformCoastline.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::landform {

LandformWorkspace& landformWorkspace() {
    static thread_local LandformWorkspace ws;
    return ws;
}

std::span<const int32_t> ownedVertices(const grid::DetailGrid& detail, int owner) {
    return std::span(detail.ownedVertices).subspan(
        size_t(detail.ownerOffsets[owner]), size_t(detail.ownerOffsets[owner + 1] - detail.ownerOffsets[owner]));
}

void buildRegionalColumns(const LandformColumnContext& ctx, const grid::DetailGrid& detail,
                          bool routing, core::Workers* workers, std::vector<RegionalColumn>& columns) {
    const auto& grid = ctx.grid;
    const int n = grid.cells;
    columns.resize(size_t(n));
    const bool hasSea = ctx.ocean.seaLevel != ocean::DryWaterLevel;
    const double deepSeaCutoff = ctx.ocean.seaLevel - 1.0;
    static thread_local std::vector<uint8_t> tlsOpenOcean, tlsRingOcean;
    auto& openOcean = tlsOpenOcean;
    auto& ringOcean = tlsRingOcean;
    openOcean.resize(size_t(n));
    ringOcean.resize(size_t(n));
    const auto build = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double inverseArea = 1.0 / grid.area[i];
            auto& column = columns[i];
            column.base = {
                float(ctx.crust.felsic[i] * inverseArea), float(ctx.crust.basalt[i] * inverseArea),
                float(ctx.crust.sediment[i] * inverseArea * BulkScale[2]),
                float(ctx.crust.basaltSediment.empty() ? 0.0 : ctx.crust.basaltSediment[i] * inverseArea * BulkScale[3]),
            };
            const double fresh = ctx.hydrology.freshwaterLevel.empty() ? ocean::DryWaterLevel : ctx.hydrology.freshwaterLevel[i];
            column.head = std::max(ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, i), fresh > ctx.topography.elevation[i] ? fresh : ocean::DryWaterLevel);
            column.solid = ctx.crust.magmaShare[i] < 0.35f ? 1.0f : 0.0f;
            column.stable = column.solid > 0.0f && (column.head != ocean::DryWaterLevel
                || ctx.ocean.seaLevel == ocean::DryWaterLevel || ctx.topography.elevation[i] > ctx.ocean.seaLevel);
            column.deepOceanOwner = false;
            openOcean[size_t(i)] = (hasSea && column.stable && column.head == ctx.ocean.seaLevel
                && double(ctx.topography.elevation[i]) < deepSeaCutoff) ? 1 : 0;
            column.runoff = 0.0;
            if (!routing) continue;
            const float kelvin = ctx.temperature[i];
            if (column.head > ctx.topography.elevation[i] || kelvin <= 273.15f || ctx.ocean.surfaceWater <= 0.0) continue;
            column.runoff = hydrology::runoffOf(ctx.precipitation[i], kelvin - 273.15f) * detail.runoffAreaScale[i];
        }
    };
    if (workers && n >= 1024) workers->parallelFor(n, build, 256);
    else build(0, n);
    if (!hasSea) return;
    const auto passRing = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            uint8_t ok = openOcean[size_t(i)];
            if (ok) {
                for (int k = 0; k < grid.degree[size_t(i)]; ++k)
                    if (!openOcean[size_t(grid.neighbors[size_t(i)][size_t(k)])]) { ok = 0; break; }
            }
            ringOcean[size_t(i)] = ok;
        }
    };
    const auto passDeep = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            bool ok = ringOcean[size_t(i)] != 0;
            if (ok) {
                for (int k = 0; k < grid.degree[size_t(i)]; ++k)
                    if (!ringOcean[size_t(grid.neighbors[size_t(i)][size_t(k)])]) { ok = false; break; }
            }
            columns[size_t(i)].deepOceanOwner = ok;
        }
    };
    if (workers && n >= 2048) {
        workers->parallelFor(n, passRing, 256);
        workers->parallelFor(n, passDeep, 256);
    } else {
        passRing(0, n);
        passDeep(0, n);
    }
}

LandformColumn readColumn(const LandformColumnContext& ctx, const grid::DetailGrid& detail,
                          std::span<const RegionalColumn> regional, int vertex, const grid::TriangleSample& anchor) {
    const int ownerIdx = detail.anchors[vertex].owner;
    const auto& owner = regional[ownerIdx];
    LandformColumn column;
    column.ground = float(grid::sampleField(ctx.topography.elevation, anchor));
    if (ctx.ocean.marineCellM3.size() == size_t(ctx.grid.cells)) {
        const bool detachedPool = !ctx.ocean.marinePoolLevel.empty()
            && ctx.ocean.marinePoolLevel[size_t(ownerIdx)] != ocean::DryWaterLevel
            && (ctx.ocean.oceanWet.empty() || !ctx.ocean.oceanWet[size_t(ownerIdx)]);
        column.allocatedMarineM3 = detachedPool ? 0.0 : std::max(0.0, ctx.ocean.marineCellM3[size_t(ownerIdx)]);
    }
    if (owner.deepOceanOwner) {
        for (size_t k = 0; k < anchor.v.size(); ++k) {
            const double weight = anchor.w[k];
            if (weight <= 0.0) continue;
            const auto& source = regional[anchor.v[k]];
            for (size_t layer = 0; layer < column.base.size(); ++layer)
                column.base[layer] += float(weight * source.base[layer]);
        }
        column.head = float(ctx.ocean.seaLevel);
        column.dryOrWetMargin = column.ground - column.head;
        column.submerged = true;
        column.solid = true;
        column.stableBasin = true;
        column.coastalMarine = false;
        column.oceanConnected = true;
        return column;
    }
    column.stableBasin = true;
    const bool hasSea = ctx.ocean.seaLevel != ocean::DryWaterLevel;
    bool marineCoastEligible = hasSea;
    bool hasMarineSupport = false;
    const auto checkSupport = [&](int index) {
        const auto& source = regional[index];
        column.stableBasin &= source.stable && owner.head == source.head;
        hasMarineSupport |= (hasSea && source.head == ctx.ocean.seaLevel);
        // Only solid dry land above sea level (stable) or open ocean at seaLevel may participate
        // in marine coastline refinement; dry endorheic depressions below sea level stay excluded.
        marineCoastEligible &= source.solid > 0.0f &&
            ((source.head == ocean::DryWaterLevel && source.stable) || (hasSea && source.head == ctx.ocean.seaLevel));
    };
    double solid = 0.0;
    for (size_t k = 0; k < anchor.v.size(); ++k) {
        const auto& source = regional[anchor.v[k]];
        checkSupport(anchor.v[k]);
        const double weight = anchor.w[k];
        if (weight <= 0.0) continue;
        solid += weight * source.solid;
        for (size_t layer = 0; layer < column.base.size(); ++layer)
            column.base[layer] += float(weight * source.base[layer]);
    }
    // Every triangle that samples an offset stays in the same basin.
    // An edge vertex contributes on both sides of its coarse triangle.
    if (vertex < detail.coarse->cells) {
        for (int neighbor : detail.coarse->neighbors[vertex])
            if (neighbor >= 0) checkSupport(neighbor);
    } else if (detail.acrossSeam[vertex] >= 0) {
        checkSupport(detail.acrossSeam[vertex]);
    }
    const auto water = evaluateMarineStillWater(ctx.ocean, ctx.hydrology, anchor);
    double head = ocean::DryWaterLevel;
    if (water.wetShare > 0.5) head = water.stillLevel;
    else if (water.oceanConnected) head = ctx.ocean.seaLevel;
    column.oceanConnected = water.oceanConnected;
    column.solid = solid >= 0.99;
    column.head = head == ocean::DryWaterLevel ? -std::numeric_limits<float>::infinity() : float(head);
    column.dryOrWetMargin = head == ocean::DryWaterLevel
        ? std::numeric_limits<float>::infinity() : column.ground - float(head);
    column.submerged = column.dryOrWetMargin < 0.0f;
    if (!column.submerged && column.solid)
        column.runoff = float(owner.runoff * detail.area[vertex]);
    if (column.submerged != (owner.head != ocean::DryWaterLevel)) column.stableBasin = false;
    column.coastalMarine = !column.stableBasin && column.solid && marineCoastEligible && hasMarineSupport;
    return column;
}

void limitVertexRelief(const grid::DetailGrid& grid, const LandformColumn& column, std::array<double, 4>& h) {
    // The normalized chord weights used by the coarse and fine triangles
    // have slightly different denominators. Reserve grid.layerGuard on each
    // layer thickness and on the total standing-water head margin so positivity
    // and basin membership extend from fine vertices to every interior sample,
    // without an artificial 0.24 per-layer cap blocking deep gorge incision.
    const double guard = grid.layerGuard * LayerFloatGuard;
    for (size_t layer = 0; layer < h.size(); ++layer) {
        const double minOffset = -double(column.base[layer]) * guard;
        if (h[layer] < minOffset) h[layer] = minOffset;
    }
    if (!std::isfinite(column.dryOrWetMargin)) return;
    const double margin = guard * std::abs(double(column.dryOrWetMargin));
    // Bound the signed side alone (downward cuts on dry land, upward deposition
    // underwater) so any subsequent conservative shrink factor in [0, 1] keeps
    // the total elevation strictly inside the basin partition.
    if (!column.submerged) {
        double negSum = 0.0;
        for (double v : h)
            if (v < 0.0) negSum -= v;
        if (negSum > margin) {
            const double scale = negSum > 0.0 ? margin / negSum : 0.0;
            for (double& v : h)
                if (v < 0.0) v *= scale;
        }
    } else {
        double posSum = 0.0;
        for (double v : h)
            if (v > 0.0) posSum += v;
        if (posSum > margin) {
            const double scale = posSum > 0.0 ? margin / posSum : 0.0;
            for (double& v : h)
                if (v > 0.0) v *= scale;
        }
    }
}

std::vector<LandformColumn> readRiverTerrain(const LandformColumnContext& ctx, core::Workers* workers) {
    const auto& detail = *ctx.landform->grid;
    auto& ws = landformWorkspace();
    buildRegionalColumns(ctx, detail, true, workers, ws.regional);
    const auto& regional = ws.regional;
    std::vector<LandformColumn> columns(detail.centre.size());
    const auto read = [&](int begin, int end) {
        for (int i = begin; i < end; ++i)
            columns[size_t(i)] = readColumn(ctx, detail, regional, i, grid::detailAnchorAt(detail, i));
    };
    const int count = int(columns.size());
    if (workers && count >= 4096) workers->parallelFor(count, read, 1024);
    else read(0, count);
    return columns;
}

} // namespace derivean::landform
