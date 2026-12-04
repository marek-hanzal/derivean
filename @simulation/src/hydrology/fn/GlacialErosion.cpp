#include "hydrology/fn/RiversInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "hydrology/fn/Evaporation.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "planet/type/Planet.hpp"
#include "ocean/fn/Marine.hpp"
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

float cellTemperatureK(const planet::Planet& planet, size_t cell) {
    return planet.climate.temperature.empty() ? 288.15f : planet.climate.temperature[cell];
}

GlacialBasalState evaluateGlacialBasalState(const planet::Planet& planet, size_t cell,
                                            double iceFluxM3Yr, double slope, double reach,
                                            double surfaceK, double netAccumMYr) {
    if (!(iceFluxM3Yr > 0.0) || !(slope > 0.0)) return {};
    constexpr double IceDensityKgM3 = 917.0;                // Paterson (1994)
    constexpr double IceBasalYieldStressPa = 100.0e3;       // Paterson (1994); Cuffey & Paterson (2010) §8.10.2
    constexpr double IceConductivityWmK = 2.1;              // Paterson (1994) Table 10.1
    constexpr double IceDiffusivityM2Yr = 1.09e-6 * astronomy::JulianYear; // Paterson (1994) Table 10.1
    constexpr double IceLatentHeatJkg = 3.34e5;             // Paterson (1994)
    constexpr double ClausiusClapeyronKPerPa = 7.42e-8;     // Paterson (1994) Ch. 10
    constexpr double IceTriplePointMinK = 251.165;          // Ice Ih-III-Liquid triple point (Wagner et al. 2011; Cuffey & Paterson 2010)
    constexpr double WeertmanSlidingCoeff = 1.0e-8;         // m/(yr Pa²), u_s = 100 m/yr at tau_b = 1 bar (Paterson 1994)
    constexpr double WarmIceActivationJMol = 115'000.0;     // Cuffey & Paterson (2010) Ch. 3 near PMP
    const double area = planet.grid->area[cell];
    const double cellWidthM = std::max(1.0, area / std::max(reach, 1.0));
    const double unitIceFluxM2Yr = iceFluxM3Yr / cellWidthM;
    const double rhoIceG = IceDensityKgM3 * physics::Gravity;
    // Paterson (1994) plastic basal-yield glacier profile bounds ice thickness H <= sqrt(2 tau_0 L / (rho g))
    // without inflating flat-bed slopes. Steady shallow-ice balance q_ice = H * u_s with Weertman sliding
    // u_s = c_s * (rho g H S)^2 gives u_{s,temp} = (c_s (rho g)^2)^(1/3) * (q_ice * S)^(2/3).
    const double hPlasticCapM = std::sqrt((2.0 * IceBasalYieldStressPa * std::max(reach, 1.0)) / rhoIceG);
    const double cbrtQs = core::approx::cbrt(unitIceFluxM2Yr * slope);
    double uTempMYr = core::approx::cbrt(WeertmanSlidingCoeff * rhoIceG * rhoIceG) * cbrtQs * cbrtQs;
    if (!(uTempMYr > 0.0)) return {};
    const double hIceM = std::min(unitIceFluxM2Yr / uTempMYr, hPlasticCapM);
    const double tauBPa = std::min(IceBasalYieldStressPa, rhoIceG * hIceM * slope);
    uTempMYr = std::min(uTempMYr, WeertmanSlidingCoeff * tauBPa * tauBPa);
    // Geothermal heat flux from local geotherm or Jaupart & Mareschal (2015) Table 1 fallback.
    double qGeoWm2 = 0.065;
    if (cell < planet.crust.geotherm.size() && planet.crust.geotherm[cell] > 0.0f) {
        qGeoWm2 = petrology::FelsicConductivity * double(planet.crust.geotherm[cell]);
    } else if (cell < planet.crust.basement.size() && planet.crust.basement[cell] == petrology::Basement::Craton) {
        qGeoWm2 = 0.045;
    }
    // Robin (1955) / Paterson (1994) Ch. 10 vertical snow-advection thermal boundary layer
    // thickness h_th = H / sqrt(1 + (2/pi) Pe) comparing basal temperature T_b to pressure-melting point.
    const double peclet = netAccumMYr > 0.0 ? (netAccumMYr * hIceM / IceDiffusivityM2Yr) : 0.0;
    const double hThermalM = hIceM / std::sqrt(1.0 + (2.0 / std::numbers::pi) * peclet);
    const double tPmpK = std::max(IceTriplePointMinK, 273.15 - ClausiusClapeyronKPerPa * rhoIceG * hIceM);
    const auto coldSlidingFactor = [&](double tBedK) {
        return tBedK < tPmpK
            ? core::approx::exp(std::clamp((WarmIceActivationJMol / physics::MolarGasConstant)
                                     * (1.0 / tPmpK - 1.0 / std::max(100.0, tBedK)), -30.0, 0.0))
            : 1.0;
    };
    const double tBasalGeoK = std::min(tPmpK, surfaceK + (qGeoWm2 * hThermalM) / IceConductivityWmK);
    const double tfGeo = coldSlidingFactor(tBasalGeoK);
    const double fricFluxWm2 = tauBPa * ((uTempMYr * tfGeo) / astronomy::JulianYear);
    const double tBasalK = std::min(tPmpK, surfaceK + ((qGeoWm2 + fricFluxWm2) * hThermalM) / IceConductivityWmK);
    const double thermalSlidingFactor = coldSlidingFactor(tBasalK);
    const double uSlideMYr = uTempMYr * thermalSlidingFactor;
    const double basalMeltMYr = ((qGeoWm2 + tauBPa * (uSlideMYr / astronomy::JulianYear)) / (IceDensityKgM3 * IceLatentHeatJkg)) * astronomy::JulianYear;
    return {uSlideMYr, hIceM, basalMeltMYr};
}

tectonics::SurfaceCut entrainGlacialBed(planet::Planet& planet, size_t cell, double drop,
                                  double slideSpeedMYr, double dtYears, tectonics::SurfaceExchange* exchange) {
    if (!(drop > 0.0) || !(slideSpeedMYr > 0.0) || !(dtYears > 0.0)) return {};
    // Hallet (1979) / Herman et al. (2015) / Koppes et al. (2015) sliding-velocity abrasion law
    // E_g = K_g * u_s^2 with K_g = 2.7e-7 yr/m (Herman et al. 2015 Science, l ≈ 2.02).
    constexpr double HermanGlacialAbrasionCoeff = 2.7e-7; // yr/m
    const double area = planet.grid->area[cell];
    const petrology::Basement basement = planet.crust.basement.empty() ? petrology::Basement::Oceanic : planet.crust.basement[cell];
    const double rockK = rockErodibilityRelative(basement);
    const double rockDensity = planet.crust.felsic[cell] > 0.0 ? petrology::FelsicDensity : petrology::BasaltDensity;
    const double fIso = std::max(0.05, 1.0 - rockDensity / petrology::AsthenosphereDensity);
    const double erosionRateMYr = HermanGlacialAbrasionCoeff * rockK * slideSpeedMYr * slideSpeedMYr;
    const double deltaZ = drop * -core::approx::expm1(-fIso * erosionRateMYr * dtYears / drop);
    const double removed = area * std::min(deltaZ / fIso, 2.0 * drop);
    if (!(removed > 0.0)) return {};
    const auto stocks = [&] {
        const double res = planet.crust.alteredCrust.empty() ? 0.0 : planet.crust.alteredCrust[cell].residue;
        return std::array{planet.crust.felsic[cell], planet.crust.basalt[cell] + res,
                          planet.crust.sediment[cell], planet.crust.basaltSediment[cell]};
    };
    const auto prior = exchange ? stocks() : std::array<double, 4>{};
    const auto coverCut = tectonics::cutCover(planet.crust, cell, removed);
    const auto rockCut = tectonics::cutBedrock(planet.crust, planet.grid->area, cell, std::max(0.0, removed - coverCut.volume));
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

void routeGlacialCell(planet::Planet& planet, RiverWorkspace& ws, size_t i, int32_t below,
                      double dtYears, const SedimentLoad& incoming, tectonics::SurfaceExchange* transfers,
                      tectonics::SurfaceCut& entrained, SedimentLoad& outgoing, double& releasedWater) {
    const grid::IcoGrid& grid = *planet.grid;
    const size_t j = size_t(below);
    const int32_t edgeIdx = ws.flow.downstreamEdge[i];
    const double reach = edgeIdx >= 0 ? grid.edges[size_t(edgeIdx)].distance : grid.meanSpacing;
    const bool submerged = std::max(planet.hydrology.freshwaterLevel[i], ocean::marineLevelAt(planet.ocean, planet.topography.elevation, i)) > double(planet.topography.elevation[i]);
    const double base = std::max({double(planet.topography.elevation[j]), planet.hydrology.freshwaterLevel[j], ocean::marineLevelAt(planet.ocean, planet.topography.elevation, j)});
    const double drop = submerged ? 0.0 : std::max(0.0, double(planet.topography.elevation[i]) - base);
    const double slope = drop / std::max(reach, 1.0);
    const double surfK = double(cellTemperatureK(planet, i));
    const double localAccumMYr = !planet.climate.precipitation.empty()
        ? std::max(0.0, double(planet.climate.precipitation[i]) - snowSublimationMYr(surfK)) : 0.0;
    GlacialBasalState glac{};
    if (!submerged && drop > 0.0) {
        glac = evaluateGlacialBasalState(planet, i, ws.iceFlux[i], slope, reach, surfK, localAccumMYr);
        entrained = entrainGlacialBed(planet, i, drop, glac.slideSpeedMYr, dtYears, transfers);
        releasedWater += entrained.water;
        ocean::placeSurfaceWater(planet.ocean, planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterVolume, i, entrained.water);
        planet.ledger.eroded += entrained.volume;
    }
    // Accumulate glacial ice downslope until entering the warm ablation zone or standing water.
    if (cellTemperatureK(planet, j) <= 273.15f
        && std::max(planet.hydrology.freshwaterLevel[j], ocean::marineLevelAt(planet.ocean, planet.topography.elevation, j)) <= double(planet.topography.elevation[j])) {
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
    if (ocean::marineLevelAt(planet.ocean, planet.topography.elevation, i) <= planet.topography.elevation[i] && ocean::marineLevelAt(planet.ocean, planet.topography.elevation, j) > planet.topography.elevation[j]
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
