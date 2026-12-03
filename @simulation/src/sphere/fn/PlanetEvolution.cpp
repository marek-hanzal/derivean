// Cohesive planetary thermal, ice-sheet and marine-salinity evolution step (315 lines).
#include "sphere/fn/PlanetEvolution.hpp"

#include "radiation/type/HeatContext.hpp"
#include "mantle/fn/CoreHeat.hpp"
#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "geometry/constant/Sphere.hpp"
#include "chronology/constant/Timeline.hpp"
#include "ocean/constant/Salinity.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "rheology/fn/LidConductance.hpp"
#include "carbon/fn/Carbon.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "ocean/fn/Ocean.hpp"
#include "sphere/fn/SphereSurfacePhase.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::sim {
namespace {

constexpr double ModernOceanVolumeM3 = 1.335e18; // Eakins & Sharman (2010) / ETOPO1 (cf. 1.332e18 in Charette & Smith 2010)
constexpr double TargetOceanSaltKg = ocean::MatureSalinity * ModernOceanVolumeM3; // ~4.67e19 kg dissolved ocean salts
constexpr double HaliteSaturationKgM3 = 350.0;   // NaCl brine saturation ceiling (~350 kg/m³)
constexpr double ReferenceFelsicM3 = 7.0e18;     // ~35 km x 40% continental crust
constexpr double ReferenceLandFraction = 0.292;  // Eakins & Sharman (2010) / ETOPO1 modern Earth subaerial land fraction
constexpr double IceDensityKgM3 = 917.0;         // kg/m³, glacier ice density (Cuffey & Paterson 2010)
constexpr double IceBasalYieldStressPa = 100.0e3; // Pa, plastic basal yield stress (Paterson 1994; Cuffey & Paterson 2010 §8.10.2)
constexpr double ModernGlobalPrecipMPerYr = 1.0;  // m/yr, Earth mean precipitation at 288 K (Trenberth et al. 2007; Held & Soden 2006)
constexpr double MarineSaltResidenceMyr = 150.0;  // Myr, marine NaCl weathering-evaporite residence time (Holland 1978; Hay et al. 2006)

double updateContinentalIceSheets(planet::Planet& planet, double dtMyr, bool localSurface) {
    if (!planet.grid || planet.topography.elevation.size() != size_t(planet.grid->cells)) return 0.0;
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const double totalLiquidAndIce = planet.ocean.surfaceWater + planet.ledger.iceSheetWater;
    if (totalLiquidAndIce <= 0.0) return 0.0;

    // Unified North (1975) / Flannery (1984) meridional profile (oceanTemperatureForInsolation),
    // Peixoto & Oort (1992) Table 12.1 mean surface RH (0.77), and exact moist/dry lapse rate
    // (Bolton 1980; Emanuel 1994), matching SphereClimate.cpp and PlanetCarbon.cpp.
    constexpr double MeanSurfaceRH = 0.77;
    const double tropopauseK = planetTropopauseKelvin(planet);
    const double polarRefK = ocean::oceanTemperatureForInsolation(0.0, planet.climate.surfaceKelvin);
    if (planet.ledger.iceSheetWater == 0.0 && tropopauseK >= radiation::WaterTripleKelvin
        && polarRefK >= radiation::WaterTripleKelvin) return 0.0;
    const bool hasOcean = planet.ocean.surfaceWater > 0.0 && planet.ocean.seaLevel != ocean::DryWaterLevel
                       && planet.ocean.oceanWet.size() == n;
    const double refElev = hasOcean ? planet.ocean.seaLevel : 0.0;
    const radiation::AirColumnGas airGas = radiation::airColumnGas({planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5});
    const double surfPa = std::max(1.0, planet.state.surfacePressurePa);
    const double surfK = std::max(150.0, planet.climate.surfaceKelvin);
    const double vaporKgM2 = hasOcean ? MeanSurfaceRH * radiation::airSaturationVaporKgM2(airGas, surfPa, surfK) : 0.0;
    const auto airThermo = radiation::airPointThermodynamics(airGas, surfPa, surfK, std::isfinite(vaporKgM2) ? vaporKgM2 : 0.0);
    const double lapseKPerM = hasOcean
        ? airThermo.pseudoadiabatKelvinPerM
        : airThermo.dryLapseKelvinPerM;

    double coldNorthAreaM2 = 0.0, coldSouthAreaM2 = 0.0, coldTempAreaSum = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (hasOcean && planet.ocean.oceanWet[i] != 0) continue;
        const double z = std::clamp(std::abs(grid.centre[i].z), 0.0, 1.0);
        const double cosLat = std::sqrt(std::max(0.0, 1.0 - z * z));
        const double elevAbove = std::max(0.0, double(planet.topography.elevation[i]) - refElev);
        const double refK = ocean::oceanTemperatureForInsolation(cosLat, planet.climate.surfaceKelvin);
        const double localT = radiation::airTemperatureAtHeight(refK, lapseKPerM, elevAbove, tropopauseK);
        if (localT < radiation::WaterTripleKelvin) {
            const double area = grid.area[i];
            if (grid.centre[i].z >= 0.0) coldNorthAreaM2 += area;
            else coldSouthAreaM2 += area;
            coldTempAreaSum += area * localT;
        }
    }

    // Paterson (1994) / Cuffey & Paterson (2010, §8.10.2, Eq. 8.80) perfectly plastic basal-yield
    // glacier profile: H_max = sqrt(2 * tau_0 * L / (rho_ice * g)) with circular-cap area-mean
    // thickness H_mean = (8 / 15) * H_max and half-width L = min(pi/2 * R_p, sqrt(A / pi)).
    constexpr double PlasticCoeff = (2.0 * IceBasalYieldStressPa) / (IceDensityKgM3 * physics::Gravity);
    constexpr double MaxHalfWidthM = 0.5 * std::numbers::pi * geometry::PlanetRadius;
    constexpr double IceToWater = IceDensityKgM3 / physics::LiquidEquivalentDensity;
    const auto capProfile = [&](double areaM2) -> std::pair<double, double> {
        if (!(areaM2 > 0.0)) return {0.0, 0.0};
        const double halfWidthM = std::min(MaxHalfWidthM, std::sqrt(areaM2 / std::numbers::pi));
        const double hMaxM = std::sqrt(PlasticCoeff * halfWidthM);
        const double hMeanM = (8.0 / 15.0) * hMaxM;
        return {hMaxM, areaM2 * hMeanM * IceToWater};
    };
    const auto [hMaxN, eqIceN] = capProfile(coldNorthAreaM2);
    const auto [hMaxS, eqIceS] = capProfile(coldSouthAreaM2);
    const double maxIceM3 = eqIceN + eqIceS;
    const double coldAreaM2 = coldNorthAreaM2 + coldSouthAreaM2;

    // Characteristic ice-sheet summit thickness for mass-balance relaxation (target or existing dome).
    double hScaleM = std::max(hMaxN, hMaxS);
    if (planet.ledger.iceSheetWater > 0.0) {
        const double existIceM3 = planet.ledger.iceSheetWater / IceToWater;
        const double lExistM = core::exact::pow(
            (15.0 * existIceM3) / (8.0 * std::numbers::pi * std::sqrt(PlasticCoeff)), 0.4);
        hScaleM = std::max(hScaleM, std::sqrt(PlasticCoeff * std::min(MaxHalfWidthM, lExistM)));
    }
    if (!(hScaleM > 0.0)) return 0.0;

    // Mass-balance relaxation timescale tau = H_max / rate (Cuffey & Paterson 2010; Held & Soden 2006):
    // growth uses Clausius-Clapeyron snowfall accumulation; ablation uses linearized radiative/sensible
    // melt flux 4 * sigma * T0^3 * (T - T0) / (rho_ice * L_f) above freezing.
    static const double refSatPa = radiation::saturatedWaterPressurePa(288.0);
    const double meanColdK = coldAreaM2 > 0.0 ? (coldTempAreaSum / coldAreaM2) : surfK;
    const double precipMYr = ModernGlobalPrecipMPerYr
        * std::clamp(radiation::saturatedWaterPressurePa(std::clamp(meanColdK, 150.0, 288.0)) / refSatPa, 1.0e-5, 1.0);
    double massBalanceMYr = precipMYr;
    if (maxIceM3 < planet.ledger.iceSheetWater && surfK > radiation::WaterTripleKelvin) {
        constexpr double RadSlopeWm2K = 4.0 * radiation::StefanBoltzmann * radiation::WaterTripleKelvin * radiation::WaterTripleKelvin * radiation::WaterTripleKelvin;
        const double meltMYr = (RadSlopeWm2K * (surfK - radiation::WaterTripleKelvin) * astronomy::JulianYear)
            / (IceDensityKgM3 * radiation::IceFusionJkg);
        massBalanceMYr = std::max(precipMYr, meltMYr);
    }
    const double tauMyr = (hScaleM / massBalanceMYr) / 1.0e6;
    const double relax = tauMyr > 0.0 ? -core::exact::expm1(-dtMyr / tauMyr) : 1.0;
    const double desiredDelta = (maxIceM3 - planet.ledger.iceSheetWater) * relax;
    const double marineAvail = std::max(0.0, planet.ocean.surfaceWater - planet.hydrology.freshwaterVolume);
    const double delta = desiredDelta > 0.0
        ? std::min(desiredDelta, marineAvail)
        : -std::min(-desiredDelta, planet.ledger.iceSheetWater);
    if (delta == 0.0) return 0.0;

    if (localSurface) {
        const double marineSum = std::accumulate(planet.ocean.marineCellM3.begin(), planet.ocean.marineCellM3.end(), 0.0);
        if (delta > 0.0 && marineSum > 0.0) {
            const double scale = std::max(0.0, 1.0 - delta / marineSum);
            double newSum = 0.0;
            for (double& cell : planet.ocean.marineCellM3) {
                cell *= scale;
                newSum += cell;
            }
            const double actual = marineSum - newSum;
            planet.ledger.iceSheetWater += actual;
            planet.ocean.surfaceWater = std::max(0.0, planet.ocean.surfaceWater - actual);
            return actual;
        } else if (delta < 0.0) {
            const double melt = -delta;
            if (marineSum > 0.0) {
                const double scale = 1.0 + melt / marineSum;
                double newSum = 0.0;
                for (double& cell : planet.ocean.marineCellM3) {
                    cell *= scale;
                    newSum += cell;
                }
                const double actual = std::min(planet.ledger.iceSheetWater, std::max(0.0, newSum - marineSum));
                planet.ledger.iceSheetWater -= actual;
                planet.ocean.surfaceWater += actual;
                return -actual;
            } else if (!planet.ocean.marineCellM3.empty()) {
                const double share = melt / double(planet.ocean.marineCellM3.size());
                double added = 0.0;
                for (double& cell : planet.ocean.marineCellM3) {
                    cell += share;
                    added += share;
                }
                const double actual = std::min(planet.ledger.iceSheetWater, added);
                planet.ledger.iceSheetWater -= actual;
                planet.ocean.surfaceWater += actual;
                return -actual;
            }
            planet.ledger.iceSheetWater -= melt;
            planet.ocean.surfaceWater += melt;
            return -melt;
        }
        return 0.0;
    }
    planet.ledger.iceSheetWater += delta;
    planet.ocean.surfaceWater -= delta;
    return delta;
}

} // namespace

void seedInitialPlanetaryState(planet::Planet& planet) {
    const uint64_t s = core::stream(planet.seed, 0x45564f4cULL); // "EVOL"
    planet.ocean.salinity = 0.0;
    planet.ledger.oceanSaltKg = 0.0;
    planet.ledger.iceSheetWater = 0.0;

    // Year Zero represents a freshly differentiated post-giant-impact (post-Theia)
    // Earth with a ~96–99% molten silicate mantle down to the core-mantle boundary
    // (Lebrun et al. 2013; CHILI Protocol v1.0, Lichtenberg et al. 2026).
    planet::PlanetaryState& st = planet.state;
    st.co2Bar = core::ranged(core::hash(s, 2), 10.0, 22.0); // initial atmospheric CO₂ before shallow magma-ocean outgassing (~35–47 bar post-solidification; Sleep & Zahnle 2001)
    st.mantlePotentialKelvin = core::ranged(core::hash(s, 1), 3900.0, 4100.0);
    st.coreKelvin = core::ranged(core::hash(s, 3), 5150.0, 5350.0); // post-Theia superheated liquid Fe-Ni core at CMB (Nimmo 2015)
    st.innerCoreRadiusM = mantle::innerCoreRadiusM(st.coreKelvin);
    st.magneticFieldMicroT = 0.0;
    st.cmbHeatFlux = 0.0;
    st.bondAlbedo = 0.10; // CHILI Protocol v1.0 molten magma ocean baseline before initializePlanetHeat
    st.magmaOceanClosed = false;
    st.oxygenBar = 0.0;
    st.lithosphereM = 0.0;
    st.felsicMaturity = 0.0;
    st.marineBio = 0.0;
    st.landFlora = 0.0;
    st.pelagicChalk = 0.0;
    carbon::seedCarbon(planet);
    initializePlanetHeat(planet);
}

tectonics::LidHeat stepPlanetaryState(planet::Planet& planet, double dtYears, core::Workers* workers) {
    if (dtYears <= 0.0) return {};
    const auto conductance = rheology::lidConductance(planet.grid.get(), planet.lid.solidLid, planet.state.lithosphereM, workers);
    tectonics::LidHeat heat;
    const bool localSurface = planet.grid && planet.ocean.marineCellM3.size() == size_t(planet.grid->cells)
                           && planet.hydrology.freshwaterCellM3.size() == size_t(planet.grid->cells);

    // Update felsic continental maturity from conserved continental felsic rock inventory.
    if (!planet.crust.felsic.empty()) {
        double felsicM3 = 0.0;
        for (double v : planet.crust.felsic) felsicM3 += v;
        if (planet.crust.sediment.size() == planet.crust.felsic.size())
            for (double v : planet.crust.sediment) felsicM3 += v;
        planet.state.felsicMaturity = std::clamp(felsicM3 / ReferenceFelsicM3, 0.0, 1.0);
    }

    // Backward-compatible seed of conserved dissolved salt mass when fixtures preset salinity directly.
    const double initialMarineM3 = std::max(0.0, planet.ocean.surfaceWater - planet.hydrology.freshwaterVolume);
    if (planet.ledger.oceanSaltKg <= 0.0 && planet.ocean.salinity > 0.0 && initialMarineM3 > 0.0)
        planet.ledger.oceanSaltKg = planet.ocean.salinity * initialMarineM3;

    // Fixed 1 Myr substep chunks plus a shorter remainder preserve exact prefix consistency across ages.
    // Precompute spatial heat context once outside the substep loop, refreshing if ocean wetness
    // or magma-ocean closure flips mid-step so multi-Myr steps stay prefix-consistent.
    radiation::HeatContext heatCtx = planetHeatContext(planet);
    bool prevClosed = planet.state.magmaOceanClosed;
    bool prevWet = planet.ocean.surfaceWater > 0.0;
    constexpr double MaxSubstepYears = 1.0 * chronology::Myr;
    double curTime = planet.time;
    double remaining = dtYears;

    while (remaining > 0.0) {
        const double dtYr = std::min(MaxSubstepYears, remaining);
        remaining -= dtYr;
        const double dtMyr = dtYr / chronology::Myr;
        const double dtSec = dtYr * astronomy::JulianYear;
        const double midTime = curTime + 0.5 * dtYr;
        if (planet.state.magmaOceanClosed != prevClosed || (planet.ocean.surfaceWater > 0.0) != prevWet) {
            heatCtx = planetHeatContext(planet);
            prevClosed = planet.state.magmaOceanClosed;
            prevWet = planet.ocean.surfaceWater > 0.0;
        }
        heatCtx.freezeK = std::clamp(273.15 - 0.054 * std::max(0.0, planet.ocean.salinity), 252.0, 273.15);
        const auto before = localSurface ? sphereSurfacePhaseBoundary(planet) : SurfacePhaseBoundary{};
        const auto flux = stepPlanetHeat(planet, midTime, dtSec, conductance, &heatCtx);
        if (localSurface && before.liquidM3 != planet.ocean.surfaceWater)
            exchangeSphereSurfacePhase(planet, before, workers);
        // Exchange glacial ice-sheet water conservatively with the liquid ocean; if Red Giant
        // remelting reopens the magma ocean, vaporize/melt any remaining continental ice immediately.
        if (planet.state.magmaOceanClosed) {
            updateContinentalIceSheets(planet, dtMyr, localSurface);
        } else if (planet.ledger.iceSheetWater > 0.0) {
            if (planet.climate.surfaceKelvin >= radiation::WaterCriticalKelvin) {
                // Above T_crit (L_v = 0), release stranded ice directly into supercritical steam
                // without creating transient liquid water on a >1800 K magma ocean.
                planet.ledger.iceSheetWater = 0.0;
            } else {
                const double melt = planet.ledger.iceSheetWater;
                if (localSurface && !planet.ocean.marineCellM3.empty()) {
                    const double marineSum = std::accumulate(planet.ocean.marineCellM3.begin(), planet.ocean.marineCellM3.end(), 0.0);
                    if (marineSum > 0.0) {
                        const double scale = 1.0 + melt / marineSum;
                        for (double& cell : planet.ocean.marineCellM3) cell *= scale;
                    } else {
                        const double share = melt / double(planet.ocean.marineCellM3.size());
                        for (double& cell : planet.ocean.marineCellM3) cell += share;
                    }
                }
                planet.ledger.iceSheetWater = 0.0;
                planet.ocean.surfaceWater += melt;
            }
        }
        heat.meanEnergy += flux.conductive * dtSec;
        heat.boundaryM = flux.mantleBoundaryM;

        // Conserved dissolved marine salt mass (Holland 1978; Knauth 2005; Hay et al. 2006):
        // continental weathering runoff + shelf evaporite cycling (~150 Myr marine NaCl residence time)
        // and seafloor hydrothermal leaching relax ocean salt toward the evaporite-buffered modern
        // inventory (35 g/kg), while evaporation concentrates salinity up to halite saturation (~350 kg/m³).
        const double marineM3 = std::max(0.0, planet.ocean.surfaceWater - planet.hydrology.freshwaterVolume);
        const double condFrac = planet.ledger.waterInventory > 0.0
            ? planet.ocean.surfaceWater / planet.ledger.waterInventory : 0.0;
        if (condFrac > 1e-4 && marineM3 > 0.0) {
            double landFrac = ReferenceLandFraction * std::clamp(planet.state.felsicMaturity, 0.0, 1.0);
            if (planet.grid && planet.ocean.oceanWet.size() == size_t(planet.grid->cells)) {
                double landA = 0.0, totalA = 0.0;
                const auto& g = *planet.grid;
                for (size_t i = 0; i < size_t(g.cells); ++i) {
                    totalA += g.area[i];
                    if (planet.ocean.oceanWet[i] == 0) landA += g.area[i];
                }
                if (totalA > 0.0) landFrac = std::clamp(landA / totalA, 0.0, 1.0);
            }
            // Held & Soden (2006) radiative-convective hydrological runoff scaling (~2.3%/K = (e_s/e_s0)^(1/3)).
            static const double refSatPa = radiation::saturatedWaterPressurePa(288.0);
            const double runoffScale = core::exact::cbrt(
                std::max(0.0, radiation::saturatedWaterPressurePa(std::clamp(planet.climate.surfaceKelvin, 180.0, 373.15)) / refSatPa));
            const double seafloorRatePerMyr = (1.0 - landFrac) / (ocean::SalinityTime / chronology::Myr);
            const double shelfRatePerMyr = (landFrac / ReferenceLandFraction) * runoffScale / MarineSaltResidenceMyr;
            const double saltDeficit = std::max(0.0, TargetOceanSaltKg - planet.ledger.oceanSaltKg);
            planet.ledger.oceanSaltKg += saltDeficit
                * -core::exact::expm1(-(seafloorRatePerMyr + shelfRatePerMyr) * condFrac * dtMyr);
        }
        planet.ocean.salinity = marineM3 > 0.0
            ? std::min(HaliteSaturationKgM3, planet.ledger.oceanSaltKg / marineM3)
            : 0.0;

        curTime += dtYr;
    }
    return heat;
}

} // namespace derivean::sim
