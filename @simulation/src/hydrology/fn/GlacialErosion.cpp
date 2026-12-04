#include "hydrology/fn/RiversInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "glaciology/constant/Ice.hpp"
#include "glaciology/fn/GlacialBasalHeat.hpp"
#include "hydrology/fn/Evaporation.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "ocean/fn/Marine.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::hydrology::detail {
namespace {

// Physical glacial basal sliding, thermal regime & abrasion state (Weertman 1957; Robin 1955;
// Hallet 1979; Paterson 1994; Cuffey & Paterson 2010; Herman et al. 2015; Koppes et al. 2015;
// Alley et al. 1997, credits/landscape.md).
struct GlacialBasalState {
    double slideSpeedMYr{};
    double iceThicknessM{};
    double basalMeltMYr{};
};

float cellTemperatureK(const HydrologyContext& ctx, size_t cell) {
    return ctx.temperature.empty() ? 288.15f : ctx.temperature[cell];
}

GlacialBasalState evaluateGlacialBasalState(const HydrologyContext& ctx, size_t cell,
                                            double iceFluxM3Yr, double slope, double reach,
                                            double surfaceK, double netAccumMYr) {
    const bool hasSpatialIceField = ctx.iceThicknessM.size() == size_t(ctx.grid.cells);
    const double spatialIceM = hasSpatialIceField ? std::max(0.0, double(ctx.iceThicknessM[cell])) : 0.0;
    if (hasSpatialIceField) {
        if (!(spatialIceM > 0.0) || !(slope > 0.0)) return {};
    } else if (!(iceFluxM3Yr > 0.0) || !(slope > 0.0)) {
        return {};
    }

    const double rhoIceG = glaciology::IceDensityKgM3 * physics::Gravity;
    double hIceM = 0.0;
    double tauBPa = 0.0;
    double uTempMYr = 0.0;
    if (hasSpatialIceField) {
        hIceM = spatialIceM;
        tauBPa = std::min(glaciology::IceBasalYieldStressPa, rhoIceG * hIceM * slope);
        uTempMYr = glaciology::WeertmanSlidingCoeff * tauBPa * tauBPa;
    } else {
        // Fallback steady shallow-ice flux balance for synthetic fixtures without spatial IceState.
        const double area = ctx.grid.area[cell];
        const double cellWidthM = std::max(1.0, area / std::max(reach, 1.0));
        const double unitIceFluxM2Yr = iceFluxM3Yr / cellWidthM;
        const double hPlasticCapM = std::sqrt((2.0 * glaciology::IceBasalYieldStressPa * std::max(reach, 1.0)) / rhoIceG);
        const double cbrtQs = core::approx::cbrt(unitIceFluxM2Yr * slope);
        uTempMYr = core::approx::cbrt(glaciology::WeertmanSlidingCoeff * rhoIceG * rhoIceG) * cbrtQs * cbrtQs;
        if (!(uTempMYr > 0.0)) return {};
        const double maxSlideMYr = glaciology::WeertmanSlidingCoeff * glaciology::IceBasalYieldStressPa * glaciology::IceBasalYieldStressPa;
        uTempMYr = std::min(uTempMYr, maxSlideMYr);
        hIceM = std::min(unitIceFluxM2Yr / uTempMYr, hPlasticCapM);
        tauBPa = std::min(glaciology::IceBasalYieldStressPa, rhoIceG * hIceM * slope);
        uTempMYr = std::min(uTempMYr, glaciology::WeertmanSlidingCoeff * tauBPa * tauBPa);
    }

    // Geothermal heat flux from local geotherm or Jaupart & Mareschal (2015) Table 1 fallback.
    double qGeoWm2 = 0.065;
    if (cell < ctx.crust.geotherm.size() && ctx.crust.geotherm[cell] > 0.0f) {
        qGeoWm2 = petrology::FelsicConductivity * double(ctx.crust.geotherm[cell]);
    } else if (cell < ctx.crust.basement.size() && ctx.crust.basement[cell] == petrology::Basement::Craton) {
        qGeoWm2 = 0.045;
    }

    // Evaluate air temperature at the ice-sheet surface z_bed + h_ice using the unified
    // environmental lapse rate (matching glaciology/fn/IceMassBalance.cpp & ClimateTemperature.cpp).
    const double iceTopK = radiation::airTemperatureAtHeight(
        surfaceK, ctx.lapseKelvinPerM, hIceM, ctx.tropopauseKelvin);

    // Internal Glen creep dissipation prior to sliding onset; SIA shear concentrates near the warm
    // basal boundary layer (Paterson 1994 Ch. 10; Cuffey & Paterson 2010), not the cold surface top.
    constexpr double CreepCoeff = 2.0 / (glaciology::GlenExponentN + 2.0);
    const double basalEstK = std::min(glaciology::IceMeltingPointK,
        iceTopK + (qGeoWm2 * hIceM) / glaciology::IceConductivityWmK);
    const double aGlenYr = glaciology::glenRateFactorPa3S(basalEstK) * astronomy::JulianYear;
    const double uDefMYr = CreepCoeff * aGlenYr * (tauBPa * tauBPa * tauBPa) * hIceM;
    const double qDefWm2 = tauBPa * (uDefMYr / astronomy::JulianYear);
    const auto preSlide = glaciology::evaluateBasalThermalState({
        .iceThicknessM = hIceM,
        .surfaceKelvin = iceTopK,
        .geothermalFluxWm2 = qGeoWm2,
        .frictionalFluxWm2 = qDefWm2,
        .netAccumMYr = netAccumMYr,
    });
    if (preSlide.warmBedFactor <= 0.0) return {0.0, hIceM, 0.0};

    const double uSlideMYr = uTempMYr * preSlide.warmBedFactor;
    const double fricFluxWm2 = tauBPa * (uSlideMYr / astronomy::JulianYear);
    const auto postSlide = glaciology::evaluateBasalThermalState({
        .iceThicknessM = hIceM,
        .surfaceKelvin = iceTopK,
        .geothermalFluxWm2 = qGeoWm2,
        .frictionalFluxWm2 = fricFluxWm2,
        .netAccumMYr = netAccumMYr,
    });
    return {uSlideMYr, hIceM, postSlide.basalMeltMPerYr};
}

tectonics::SurfaceCut entrainGlacialBed(HydrologyContext& ctx, size_t cell, double drop,
                                  double slideSpeedMYr, double dtYears, tectonics::SurfaceExchange* exchange) {
    if (!(drop > 0.0) || !(slideSpeedMYr > 0.0) || !(dtYears > 0.0)) return {};
    // Hallet (1979) / Herman et al. (2015) / Koppes et al. (2015) sliding-velocity abrasion law
    // E_g = K_g * u_s^2 with K_g = 2.7e-7 yr/m (Herman et al. 2015 Science, l ≈ 2.02).
    constexpr double HermanGlacialAbrasionCoeff = 2.7e-7; // yr/m
    const double area = ctx.grid.area[cell];
    const petrology::Basement basement = ctx.crust.basement.empty() ? petrology::Basement::Oceanic : ctx.crust.basement[cell];
    const double rockK = rockErodibilityRelative(basement);
    const double rockDensity = ctx.crust.felsic[cell] > 0.0 ? petrology::FelsicDensity : petrology::BasaltDensity;
    const double fIso = std::max(0.05, 1.0 - rockDensity / petrology::AsthenosphereDensity);
    const double erosionRateMYr = HermanGlacialAbrasionCoeff * rockK * slideSpeedMYr * slideSpeedMYr;
    const double deltaZ = drop * -core::approx::expm1(-fIso * erosionRateMYr * dtYears / drop);
    const double removed = area * std::min(deltaZ / fIso, 2.0 * drop);
    if (!(removed > 0.0)) return {};
    const auto stocks = [&] {
        const double res = ctx.crust.alteredCrust.empty()
            ? 0.0 : ctx.crust.alteredCrust[cell].residue + ctx.crust.alteredCrust[cell].granulite;
        return std::array{ctx.crust.felsic[cell], ctx.crust.basalt[cell] + res,
                          ctx.crust.sediment[cell], ctx.crust.basaltSediment[cell]};
    };
    const auto prior = exchange ? stocks() : std::array<double, 4>{};
    const auto coverCut = tectonics::cutCover(ctx.crust, cell, removed);
    const auto rockCut = tectonics::cutBedrock(ctx.crust, ctx.grid.area, cell, std::max(0.0, removed - coverCut.volume));
    if (exchange) {
        const auto after = stocks();
        for (size_t part = 0; part < prior.size(); ++part) exchange->removedM3[part] += prior[part] - after[part];
    }
    return {coverCut.felsic + rockCut.felsic, coverCut.basalt + rockCut.basalt, rockCut.water,
            coverCut.volume + rockCut.volume};
}

} // namespace

// Clausius-Clapeyron ice sublimation scaled from Priestley-Taylor 0 °C evaporation over
// snow albedo (0.80 vs open water 0.06) and latent heat of sublimation vs vaporization
// (L_s = 2.834 MJ/kg, L_v = 2.45 MJ/kg, R_v = 461.52 J/(kg K); Murphy & Koop 2005).
double snowSublimationMYr(double kelvin) {
    constexpr double SnowAlbedoFactor = (1.0 - 0.80) / (1.0 - 0.06);
    constexpr double LatentRatio = 2.45e6 / 2.834e6;
    constexpr double LsOverRvK = 2.834e6 / 461.52;
    const double sub0C = double(evaporativeDemand(0.0f)) * SnowAlbedoFactor * LatentRatio;
    const double t = std::clamp(kelvin, 100.0, 273.15);
    return sub0C * core::approx::exp(LsOverRvK * (1.0 / 273.15 - 1.0 / t));
}

void routeGlacialCell(HydrologyContext& ctx, RiverWorkspace& ws, size_t i, int32_t below,
                      double dtYears, const SedimentLoad& incoming, tectonics::SurfaceExchange* transfers,
                      tectonics::SurfaceCut& entrained, SedimentLoad& outgoing, double& releasedWater) {
    const grid::IcoGrid& grid = ctx.grid;
    const size_t j = size_t(below);
    const int32_t edgeIdx = ws.flow.downstreamEdge[i];
    const double reach = edgeIdx >= 0 ? grid.edges[size_t(edgeIdx)].distance : grid.meanSpacing;
    const bool submerged = std::max(ctx.hydrology.freshwaterLevel[i], ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, i)) > double(ctx.topography.elevation[i]);
    const double base = std::max({double(ctx.topography.elevation[j]), ctx.hydrology.freshwaterLevel[j], ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, j)});
    const double drop = submerged ? 0.0 : std::max(0.0, double(ctx.topography.elevation[i]) - base);
    const double slope = drop / std::max(reach, 1.0);
    const double surfK = double(cellTemperatureK(ctx, i));
    const double localAccumMYr = !ctx.precipitation.empty()
        ? std::max(0.0, double(ctx.precipitation[i]) - snowSublimationMYr(surfK)) : 0.0;
    GlacialBasalState glac{};
    if (!submerged && drop > 0.0) {
        glac = evaluateGlacialBasalState(ctx, i, ws.iceFlux[i], slope, reach, surfK, localAccumMYr);
        entrained = entrainGlacialBed(ctx, i, drop, glac.slideSpeedMYr, dtYears, transfers);
        releasedWater += entrained.water;
        ocean::placeSurfaceWater(ctx.ocean, ctx.hydrology.freshwaterCellM3, ctx.hydrology.freshwaterVolume, i, entrained.water);
        ctx.eroded += entrained.volume;
    }
    // Accumulate glacial ice downslope until entering the warm ablation zone or standing water.
    if (cellTemperatureK(ctx, j) <= 273.15f
        && std::max(ctx.hydrology.freshwaterLevel[j], ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, j)) <= double(ctx.topography.elevation[j])) {
        ws.iceFlux[j] += ws.iceFlux[i];
    }
    // Subglacial debris advection vs basal meltout lodgement (Alley et al. 1997; Paterson 1994):
    // passage = exp(-reach * m_basal / (u_s * H_ice)).
    const double slidingFluxM2Yr = glac.slideSpeedMYr * glac.iceThicknessM;
    const double glacPass = (drop > 0.0 && slidingFluxM2Yr > 0.0)
        ? core::approx::exp(-std::min(50.0, std::max(reach, 1.0) * glac.basalMeltMYr / slidingFluxM2Yr))
        : 0.0;
    outgoing.felsic = glacPass * (incoming.felsic + entrained.felsic);
    outgoing.basalt = glacPass * (incoming.basalt + entrained.basalt);
    if (ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, i) <= ctx.topography.elevation[i] && ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, j) > ctx.topography.elevation[j]
        && (outgoing.felsic + outgoing.basalt) > 0.0) {
        if (ws.marineMouthLoad[j].felsic == 0.0 && ws.marineMouthLoad[j].basalt == 0.0)
            ws.activeMouths.push_back(uint32_t(j));
        ws.marineMouthLoad[j].felsic += outgoing.felsic;
        ws.marineMouthLoad[j].basalt += outgoing.basalt;
    } else {
        ws.load[j].felsic += outgoing.felsic;
        ws.load[j].basalt += outgoing.basalt;
    }
}

} // namespace derivean::hydrology::detail
