#include "hydrology/fn/RiversInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "hydrology/constant/Fluvial.hpp"
#include "hydrology/fn/LakeInternal.hpp"
#include "mantle/constant/Mantle.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace derivean::hydrology {
namespace detail {

void accumulateNetworkFlow(HydrologyContext& ctx, RiverWorkspace& ws, const RouteContext& route,
                           double dtYears, bool settling, RiverFunding* riverFunding) {
    const grid::IcoGrid& grid = ctx.grid;
    const size_t n = size_t(grid.cells);
    RiverNetwork& flow = ws.flow;
    auto& own = ws.own;
    auto& carried = ws.carried;
    auto& lakeOf = ws.lakeOf;
    auto& lakes = ws.lakes;
    auto& pondOf = ws.pondOf;
    const auto rainRunoff = flow.rains ? std::span<const double>(own) : std::span<const double>{};

    flow.discharge.assign(own.begin(), own.end());
    pondOf.assign(n, -1);
    const LakeWater lakeWater{rainRunoff, flow.discharge, carried, lakeOf, pondOf};
    double marineTransferM3 = route.marineTransferM3;
    double toMarine = 0.0;
    double tectonicChannelVolM3 = 0.0;
    for (auto it = flow.order.rbegin(); it != flow.order.rend(); ++it) {
        const int32_t cell = *it;
        const int32_t below = flow.downstream[cell];
        double& water = flow.discharge[cell];
        double stock = carried[cell];
        const int32_t lakeIndex = lakeOf[cell];
        if (lakeIndex >= 0) {
            auto& lake = lakes[lakeIndex];
            lake.inflow += water;
            lake.retained += stock;
            if (lake.floor.front() != cell) {
                // Keep member runoff for the lake balance and settle its load
                // at this receiving floor. Only the outlet sends overflow.
                flow.downstream[cell] = -1;
                continue;
            }
            const auto release = advanceLake(ctx, lake, lakeWater, dtYears, marineTransferM3, settling);
            double basinVol = 0.0;
            for (int32_t member : lake.floor) {
                const size_t mi = size_t(member);
                basinVol += std::max(0.0, ctx.hydrology.freshwaterLevel[mi] - double(ctx.topography.elevation[mi])) * grid.area[mi];
            }
            flow.lakeVolumeM3[size_t(cell)] = basinVol;
            // Only this outlet carries the solved outer-basin overflow. Loads
            // intercepted on other floors stay there at this resolution.
            water = release.overflow;
            stock = release.drainage;
        }
        if (below >= 0) {
            flow.discharge[below] += water;
            carried[below] += stock;
        } else if (route.storing && route.hasMarineStock && cell != route.dryOutlet && stock > 0.0) {
            ctx.ocean.marineCellM3[cell] += stock;
            toMarine += stock;
        }
        // Channel depth follows Leopold & Maddock (1953) hydraulic width W_c = 4 sqrt(Q_s)
        // and Manning's equation h = (n Q_s / (W_c sqrt(S)))^(3/5) (credits/landscape.md).
        if (!settling && below >= 0 && lakeIndex < 0 && water > 0.0) {
            const int32_t edgeIdx = flow.downstreamEdge[size_t(cell)];
            const double reach = edgeIdx >= 0 ? grid.edges[size_t(edgeIdx)].distance : grid.meanSpacing;
            const double slope = std::max(1.0e-5,
                (double(ctx.topography.elevation[size_t(cell)]) - double(ctx.topography.elevation[size_t(below)])) / std::max(reach, 1.0));
            const double qS = water / astronomy::JulianYear;
            const double widthM = std::max(1.0, FluvialChannelWidthCoeff * std::sqrt(qS));
            const double stageRaw = core::approx::pow(BedRoughness * qS / (widthM * std::sqrt(slope)), 0.6);
            tectonicChannelVolM3 += widthM * std::clamp(stageRaw, 0.0, 18.0) * reach;
            if (water > 5e9) {
                const double stage = std::clamp(stageRaw, 0.3, 18.0);
                ctx.hydrology.riverLevel[size_t(cell)] = float(ctx.topography.elevation[size_t(cell)] + stage);
            }
        }
    }
    if (route.storing) {
        ctx.hydrology.freshwaterVolume = std::accumulate(ctx.hydrology.freshwaterCellM3.begin(), ctx.hydrology.freshwaterCellM3.end(), 0.0);
        if (route.hasMarineStock && dtYears > 0.0)
            exchangeLakeWater(ctx, ws.evaporation,
                              riverFunding ? std::span(riverFunding->marineAllowanceM3) : std::span<double>{},
                              toMarine + (ctx.hydrology.freshwaterVolume - route.priorFresh));
    }
    if (!settling)
        for (size_t i = 0; i < n; ++i) ctx.hydrology.riverDischarge[i] = float(flow.discharge[i]);
    if (riverFunding && route.hasMarineStock) {
        if (!ws.evaporation.empty()) {
            riverFunding->availableM3 = marineTransferM3;
        } else {
            const double annualRunoff = std::accumulate(own.begin(), own.end(), 0.0);
            riverFunding->availableM3 = std::min(route.fundingExposedEvap, annualRunoff);
        }
        double exposed = 0.0;
        const size_t marineN = std::min(riverFunding->marineAllowanceM3.size(), ctx.ocean.marineCellM3.size());
        for (size_t i = 0; i < marineN; ++i)
            exposed += std::min(riverFunding->marineAllowanceM3[i], ctx.ocean.marineCellM3[i]);
        // Authoritative TectonicGrid river budget: strictly independent of downstream CatchmentGrid resolution.
        riverFunding->reservedBudgetM3 = std::min({tectonicChannelVolM3, riverFunding->availableM3, exposed});
        ctx.hydrology.riverWaterBudgetM3 = riverFunding->reservedBudgetM3;
        ctx.hydrology.riverWaterAllowanceM3 = riverFunding->marineAllowanceM3;
    }
}

} // namespace detail

void settleLakes(HydrologyContext& ctx) {
    if (ctx.hydrology.freshwaterVolume <= 0.0) return;
    if (ctx.ocean.marineCellM3.empty()) detail::routeWater(ctx, 0.0, true);
    else ocean::settleStandingWater({
        ctx.grid, ctx.topography.elevation, ctx.ocean,
        {ctx.hydrology.freshwaterCellM3, ctx.hydrology.freshwaterLevel, ctx.hydrology.freshwaterVolume},
        ctx.riverWaterVolumeM3, ctx.waterInventory}, false);
}

void erodeSurface(HydrologyContext& ctx, double dtYears, std::span<tectonics::SurfaceExchange> exchange,
                  RiverFunding* riverFunding) {
    const grid::IcoGrid& grid = ctx.grid;
    const size_t n = size_t(grid.cells);
    if (dtYears > 0.0 && !exchange.empty() && exchange.size() != n)
        throw std::invalid_argument("river exchanges must have one entry per cell");
    const detail::RiverNetwork& flow = detail::routeWater(ctx, dtYears, false, riverFunding);
    if (dtYears <= 0.0 || ctx.topography.elevation.size() != n) return;
    detail::RiverWorkspace& ws = detail::riverWorkspace();
    if (ctx.crust.basaltSediment.empty()) ctx.crust.basaltSediment.assign(n, 0.0);
    double releasedWater = 0.0;
    auto& preCover = ws.filled; // reuse scratch vector (no longer needed after routeWater)
    preCover.resize(n);
    for (size_t i = 0; i < n; ++i) preCover[i] = tectonics::sedimentVolume(ctx.crust, i);
    if (!flow.order.empty()) {
        ws.load.assign(n, detail::SedimentLoad{});
        ws.marineMouthQ.assign(n, 0.0);
        ws.marineMouthLoad.assign(n, detail::SedimentLoad{});
        if (ws.sinkRingSpill.size() != n) ws.sinkRingSpill.assign(n, detail::SedimentLoad{});
        ws.dirtySpillCells.clear();
        ws.activeMouths.clear();
        ws.iceFlux.assign(n, 0.0);
        const bool hasSpatialIceField = ctx.iceThicknessM.size() == n;
        // Precipitation-derived iceFlux proxy is reserved strictly for synthetic inputs without
        // an authoritative spatial IceState (when IceState exists, thicknessM == 0 means zero ice).
        if (!hasSpatialIceField && flow.rains && !ctx.precipitation.empty()) {
            for (size_t i = 0; i < n; ++i) {
                const float kelvin = ctx.temperature.empty() ? 288.15f : ctx.temperature[i];
                if (kelvin > 273.15f) continue;
                if (std::max(ctx.hydrology.freshwaterLevel[i], ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, i)) > double(ctx.topography.elevation[i])) continue;
                if (!ctx.crust.magmaShare.empty() && ctx.crust.magmaShare[i] >= float(mantle::CriticalMeltFraction)) continue;
                if (ctx.precipitation[i] > 0.0f) {
                    const double netSnowMYr = std::max(0.0, double(ctx.precipitation[i]) - detail::snowSublimationMYr(double(kelvin)));
                    ws.iceFlux[i] = netSnowMYr * grid.area[i];
                }
            }
        }
        for (auto it = flow.order.rbegin(); it != flow.order.rend(); ++it) {
            const size_t i = size_t(*it);
            const int32_t below = flow.downstream[i];
            auto* transfers = exchange.empty() ? nullptr : &exchange[i];
            const detail::SedimentLoad incoming = ws.load[i];
            tectonics::SurfaceCut entrained;
            detail::SedimentLoad outgoing;
            const bool hasSpatialIce = hasSpatialIceField && ctx.iceThicknessM[i] > 0.0f;
            const bool isGlacial = hasSpatialIceField ? hasSpatialIce : (ws.iceFlux[i] > 0.0);
            if (below >= 0 && flow.discharge[i] > 0.0 && !isGlacial) {
                detail::routeFluvialCell(ctx, ws, i, below, dtYears, incoming, transfers, entrained, outgoing, releasedWater);
            } else if (below >= 0 && isGlacial) {
                detail::routeGlacialCell(ctx, ws, i, below, dtYears, incoming, transfers, entrained, outgoing, releasedWater);
            }
            // Record remaining pre-existing cover before in-step deposition so the subsequent
            // hillslope pass never cannibalizes freshly deposited same-step fluvial sediment.
            preCover[i] = tectonics::sedimentVolume(ctx.crust, i);
            const double laidFelsic = (incoming.felsic + entrained.felsic) - outgoing.felsic;
            const double laidBasalt = (incoming.basalt + entrained.basalt) - outgoing.basalt;
            detail::depositRiverLoad(ctx, ws, i, below, laidFelsic, laidBasalt, transfers);
        }
        detail::flushSinkRingSpill(ctx, ws, exchange);
        // Publish authoritative TectonicGrid mouth discharge & composition x grain-size sediment
        // budget before routeMarineMouths consumes/deposits the marine mouth loads.
        ctx.hydrology.mouthDischargeM3Yr.assign(ws.marineMouthQ.begin(), ws.marineMouthQ.end());
        ctx.hydrology.sedimentBudgetM3.assign(n, SedimentClassBudget{});
        for (size_t i = 0; i < n; ++i) {
            const double qYr = std::max(flow.discharge[i], ws.marineMouthQ[i]);
            const double totF = ws.marineMouthLoad[i].felsic + (exchange.empty() ? 0.0 : exchange[i].depositedM3[0]);
            const double totB = ws.marineMouthLoad[i].basalt + (exchange.empty() ? 0.0 : exchange[i].depositedM3[1]);
            if (totF <= 0.0 && totB <= 0.0) continue;
            // Rouse (1937) / Davy & Lague (2009) suspension partition between fine silt-clay
            // and coarse sand-gravel bedload (credits/landscape.md).
            const int32_t below = flow.downstream[i];
            const double reach = (below >= 0 && flow.downstreamEdge[i] >= 0)
                ? grid.edges[size_t(flow.downstreamEdge[i])].distance : grid.meanSpacing;
            const double drop = below >= 0 ? std::max(0.0, double(ctx.topography.elevation[i]) - double(ctx.topography.elevation[size_t(below)])) : 0.0;
            const double slope = std::max(1.0e-5, drop / std::max(reach, 1.0));
            const double widthM = std::max(1.0, detail::riverChannelWidthM(qYr, grid.meanSpacing));
            const double wEffMYr = detail::channelEffectiveSettlingMYr(qYr, widthM, slope);
            const double wRefMYr = detail::channelEffectiveSettlingMYr(0.0, widthM, slope);
            const double fineShare = wEffMYr > 0.0 ? std::clamp(wRefMYr / wEffMYr, 0.05, 0.95) : 0.5;
            const double coarseShare = 1.0 - fineShare;
            ctx.hydrology.sedimentBudgetM3[i].volumeM3 = {
                totF * coarseShare, totF * fineShare,
                totB * coarseShare, totB * fineShare,
            };
        }
        detail::routeMarineMouths(ctx, ws, dtYears, exchange, releasedWater);
    }
    detail::erodeHillslopes(ctx, ws, preCover, dtYears, exchange, releasedWater);
    tectonics::releaseBoundWaterToSurface(ctx.crust.alteredCrust, ctx.boundWater, ctx.ocean.surfaceWater, releasedWater);
}

} // namespace derivean::hydrology
