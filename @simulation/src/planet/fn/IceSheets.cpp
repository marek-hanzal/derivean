#include "planet/fn/PlanetEvolution.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Ocean.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "planet/type/Planet.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <utility>

namespace derivean::planet {
namespace {

constexpr double IceDensityKgM3 = 917.0;         // kg/m^3, glacier ice density (Cuffey & Paterson 2010)
constexpr double IceBasalYieldStressPa = 100.0e3; // Pa, plastic basal yield stress (Paterson 1994; Cuffey & Paterson 2010 §8.10.2)
constexpr double ModernGlobalPrecipMPerYr = 1.0;  // m/yr, Earth mean precipitation at 288 K (Trenberth et al. 2007; Held & Soden 2006)

} // namespace

double updateContinentalIceSheets(Planet& planet, double dtMyr, bool localSurface) {
    if (!planet.grid || planet.topography.elevation.size() != size_t(planet.grid->cells)) return 0.0;
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const double totalLiquidAndIce = planet.ocean.surfaceWater + planet.ledger.iceSheetWater;
    if (totalLiquidAndIce <= 0.0) return 0.0;

    // Unified North (1975) / Flannery (1984) meridional profile (oceanTemperatureForInsolation),
    // Peixoto & Oort (1992) Table 12.1 mean surface RH (0.77), and exact moist/dry lapse rate
    // (Bolton 1980; Emanuel 1994), matching ClimateTemperature.cpp and StepCarbon.cpp.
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

} // namespace derivean::planet
