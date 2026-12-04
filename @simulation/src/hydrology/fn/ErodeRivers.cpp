#include "hydrology/fn/RiversInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "hydrology/constant/Fluvial.hpp"
#include "hydrology/fn/LakeInternal.hpp"
#include "hydrology/type/RiverWater.hpp"
#include "mantle/constant/Mantle.hpp"
#include "planet/type/Planet.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace derivean::hydrology {
namespace detail {

void accumulateNetworkFlow(planet::Planet& planet, RiverWorkspace& ws, const RouteContext& ctx,
                           double dtYears, bool settling, RiverFunding* riverFunding) {
    const grid::IcoGrid& grid = *planet.grid;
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
    double marineTransferM3 = ctx.marineTransferM3;
    double toMarine = 0.0;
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
            const auto release = advanceLake(planet, lake, lakeWater, dtYears, marineTransferM3, settling);
            double basinVol = 0.0;
            for (int32_t member : lake.floor) {
                const size_t mi = size_t(member);
                basinVol += std::max(0.0, planet.hydrology.freshwaterLevel[mi] - double(planet.topography.elevation[mi])) * grid.area[mi];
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
        } else if (ctx.storing && ctx.hasMarineStock && cell != ctx.dryOutlet && stock > 0.0) {
            planet.ocean.marineCellM3[cell] += stock;
            toMarine += stock;
        }
        // Channel depth follows Leopold & Maddock (1953) hydraulic width W_c = 4 sqrt(Q_s)
        // and Manning's equation h = (n Q_s / (W_c sqrt(S)))^(3/5) (credits/landscape.md).
        if (!settling && below >= 0 && lakeIndex < 0 && water > 5e9) {
            const int32_t edgeIdx = flow.downstreamEdge[size_t(cell)];
            const double reach = edgeIdx >= 0 ? grid.edges[size_t(edgeIdx)].distance : grid.meanSpacing;
            const double slope = std::max(1.0e-5,
                (double(planet.topography.elevation[size_t(cell)]) - double(planet.topography.elevation[size_t(below)])) / std::max(reach, 1.0));
            const double qS = water / astronomy::JulianYear;
            const double widthM = std::max(1.0, FluvialChannelWidthCoeff * std::sqrt(qS));
            const double stage = std::clamp(core::approx::pow(BedRoughness * qS / (widthM * std::sqrt(slope)), 0.6), 0.3, 18.0);
            planet.hydrology.riverLevel[size_t(cell)] = float(planet.topography.elevation[size_t(cell)] + stage);
        }
    }
    if (ctx.storing) {
        planet.hydrology.freshwaterVolume = std::accumulate(planet.hydrology.freshwaterCellM3.begin(), planet.hydrology.freshwaterCellM3.end(), 0.0);
        if (ctx.hasMarineStock && dtYears > 0.0)
            exchangeLakeWater(planet, ws.evaporation,
                              riverFunding ? std::span(riverFunding->marineAllowanceM3) : std::span<double>{},
                              toMarine + (planet.hydrology.freshwaterVolume - ctx.priorFresh));
    }
    if (!settling)
        for (size_t i = 0; i < n; ++i) planet.hydrology.riverDischarge[i] = float(flow.discharge[i]);
    if (riverFunding && ctx.hasMarineStock) {
        if (!ws.evaporation.empty()) {
            riverFunding->availableM3 = marineTransferM3;
        } else {
            const double annualRunoff = std::accumulate(own.begin(), own.end(), 0.0);
            riverFunding->availableM3 = std::min(ctx.fundingExposedEvap, annualRunoff);
        }
    }
}

} // namespace detail

void settleLakes(planet::Planet& planet) {
    if (planet.hydrology.freshwaterVolume <= 0.0) return;
    if (planet.ocean.marineCellM3.empty()) detail::routeWater(planet, 0.0, true);
    else ocean::settleStandingWater({
        *planet.grid, planet.topography.elevation, planet.ocean,
        {planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, planet.hydrology.freshwaterVolume},
        planet.riverWater ? planet.riverWater->volumeM3 : 0.0, planet.ledger.waterInventory}, false);
}

void erodeSurface(planet::Planet& planet, double dtYears, std::span<tectonics::SurfaceExchange> exchange,
                  RiverFunding* riverFunding) {
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (dtYears > 0.0 && !exchange.empty() && exchange.size() != n)
        throw std::invalid_argument("river exchanges must have one entry per cell");
    const detail::RiverNetwork& flow = detail::routeWater(planet, dtYears, false, riverFunding);
    if (dtYears <= 0.0 || planet.topography.elevation.size() != n) return;
    detail::RiverWorkspace& ws = detail::riverWorkspace();
    if (planet.crust.basaltSediment.empty()) planet.crust.basaltSediment.assign(n, 0.0);
    double releasedWater = 0.0;
    auto& preCover = ws.filled; // reuse scratch vector (no longer needed after routeWater)
    preCover.resize(n);
    for (size_t i = 0; i < n; ++i) preCover[i] = tectonics::sedimentVolume(planet.crust, i);
    if (!flow.order.empty()) {
        ws.load.assign(n, detail::SedimentLoad{});
        ws.marineMouthQ.assign(n, 0.0);
        ws.marineMouthLoad.assign(n, detail::SedimentLoad{});
        if (ws.sinkRingSpill.size() != n) ws.sinkRingSpill.assign(n, detail::SedimentLoad{});
        ws.dirtySpillCells.clear();
        ws.activeMouths.clear();
        ws.iceFlux.assign(n, 0.0);
        if (flow.rains && !planet.climate.precipitation.empty()) {
            for (size_t i = 0; i < n; ++i) {
                const float kelvin = planet.climate.temperature.empty() ? 288.15f : planet.climate.temperature[i];
                if (kelvin > 273.15f) continue;
                if (std::max(planet.hydrology.freshwaterLevel[i], ocean::marineLevelAt(planet.ocean, planet.topography.elevation, i)) > double(planet.topography.elevation[i])) continue;
                if (!planet.crust.magmaShare.empty() && planet.crust.magmaShare[i] >= float(mantle::CriticalMeltFraction)) continue;
                if (planet.climate.precipitation[i] > 0.0f) {
                    const double netSnowMYr = std::max(0.0, double(planet.climate.precipitation[i]) - detail::snowSublimationMYr(double(kelvin)));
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
            if (below >= 0 && flow.discharge[i] > 0.0) {
                detail::routeFluvialCell(planet, ws, i, below, dtYears, incoming, transfers, entrained, outgoing, releasedWater);
            } else if (below >= 0 && ws.iceFlux[i] > 0.0) {
                detail::routeGlacialCell(planet, ws, i, below, dtYears, incoming, transfers, entrained, outgoing, releasedWater);
            }
            // Record remaining pre-existing cover before in-step deposition so the subsequent
            // hillslope pass never cannibalizes freshly deposited same-step fluvial sediment.
            preCover[i] = tectonics::sedimentVolume(planet.crust, i);
            const double laidFelsic = (incoming.felsic + entrained.felsic) - outgoing.felsic;
            const double laidBasalt = (incoming.basalt + entrained.basalt) - outgoing.basalt;
            detail::depositRiverLoad(planet, ws, i, below, laidFelsic, laidBasalt, transfers);
        }
        detail::flushSinkRingSpill(planet, ws, exchange);
        detail::routeMarineMouths(planet, ws, dtYears, exchange, releasedWater);
    }
    detail::erodeHillslopes(planet, ws, preCover, dtYears, exchange, releasedWater);
    tectonics::releaseBoundWaterToSurface(planet.crust.alteredCrust, planet.ledger.boundWater, planet.ocean.surfaceWater, releasedWater);
}

} // namespace derivean::hydrology
