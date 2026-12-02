#include "sphere/fn/PlanetEvolution.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "hydrology/constant/Water.hpp"
#include "sphere/fn/AirThermodynamics.hpp"
#include "sphere/fn/LidConductance.hpp"
#include "sphere/fn/PlanetCarbon.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereSurfacePhase.hpp"
#include "sphere/fn/WaterPhase.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::sim {
namespace {

constexpr double ModernOceanVolumeM3 = 1.335e18; // Eakins & Sharman (2010) / ETOPO1 (cf. 1.332e18 in Charette & Smith 2010)
constexpr double TargetOceanSaltKg = MatureSalinity * ModernOceanVolumeM3; // ~4.67e19 kg dissolved ocean salts
constexpr double HaliteSaturationKgM3 = 350.0;   // NaCl brine saturation ceiling (~350 kg/m³)
constexpr double ReferenceFelsicM3 = 7.0e18;     // ~35 km x 40% continental crust
constexpr double MaxIceSheetThicknessM = 2800.0; // representative continental ice-sheet thickness (Antarctica/Laurentide)

double updateContinentalIceSheets(SpherePlanet& planet, double dtMyr, bool localSurface) {
    if (!planet.grid || planet.elevation.size() != size_t(planet.grid->cells)) return 0.0;
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const double totalLiquidAndIce = planet.surfaceWater + planet.ledger.iceSheetWater;
    if (totalLiquidAndIce <= 0.0) return 0.0;

    const double tropopauseK = planetTropopauseKelvin(planet);
    const double span = std::fma(std::clamp((planet.surfaceKelvin - 288.0) / 80.0, 0.0, 1.0), -12.0, 32.0);
    if (planet.ledger.iceSheetWater == 0.0 && tropopauseK >= 273.15
        && planet.surfaceKelvin - (2.0 / 3.0) * span >= 273.15) return 0.0;
    const bool hasOcean = planet.surfaceWater > 0.0 && planet.seaLevel != DryWaterLevel
                       && planet.oceanWet.size() == n;
    const double refElev = hasOcean ? planet.seaLevel : 0.0;
    const AirColumnGas airGas = airColumnGas({planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5});
    const double surfPa = std::max(1.0, planet.state.surfacePressurePa);
    const double surfK = std::max(150.0, planet.surfaceKelvin);
    const double vaporKgM2 = hasOcean ? 0.65 * airSaturationVaporKgM2(airGas, surfPa, surfK) : 0.0;
    const auto airThermo = airPointThermodynamics(airGas, surfPa, surfK, std::isfinite(vaporKgM2) ? vaporKgM2 : 0.0);
    const double lapseKPerM = hasOcean
        ? std::fma(0.70, airThermo.pseudoadiabatKelvinPerM - airThermo.dryLapseKelvinPerM, airThermo.dryLapseKelvinPerM)
        : airThermo.dryLapseKelvinPerM;

    double coldLandAreaM2 = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (hasOcean && planet.oceanWet[i] != 0) continue;
        const double z = std::clamp(std::abs(grid.centre[i].z), 0.0, 1.0);
        const double cosLatSq = std::max(0.0, 1.0 - z * z);
        const double elevAbove = std::max(0.0, double(planet.elevation[i]) - refElev);
        const double refK = planet.surfaceKelvin + span * (cosLatSq - 2.0 / 3.0);
        const double localT = airTemperatureAtHeight(refK, lapseKPerM, elevAbove, tropopauseK);
        if (localT < 273.15) {
            const double freezeWeight = std::clamp((273.15 - localT) / 15.0, 0.0, 1.0);
            coldLandAreaM2 += grid.area[i] * freezeWeight;
        }
    }
    const double maxIceM3 = std::min(0.15 * totalLiquidAndIce, coldLandAreaM2 * MaxIceSheetThicknessM * 0.917);
    // Relaxation timescale ~0.05 Myr (50 kyr Milankovitch/glacial growth & deglaciation).
    const double relax = -exact::expm1(-dtMyr / 0.05);
    const double desiredDelta = (maxIceM3 - planet.ledger.iceSheetWater) * relax;
    const double marineAvail = std::max(0.0, planet.surfaceWater - planet.freshwaterVolume);
    const double delta = desiredDelta > 0.0
        ? std::min(desiredDelta, 0.5 * marineAvail)
        : -std::min(-desiredDelta, planet.ledger.iceSheetWater);
    if (delta == 0.0) return 0.0;

    if (localSurface) {
        const double marineSum = std::accumulate(planet.marineCellM3.begin(), planet.marineCellM3.end(), 0.0);
        if (delta > 0.0 && marineSum > 0.0) {
            const double scale = std::max(0.0, 1.0 - delta / marineSum);
            double newSum = 0.0;
            for (double& cell : planet.marineCellM3) {
                cell *= scale;
                newSum += cell;
            }
            const double actual = marineSum - newSum;
            planet.ledger.iceSheetWater += actual;
            planet.surfaceWater = std::max(0.0, planet.surfaceWater - actual);
            return actual;
        } else if (delta < 0.0) {
            const double melt = -delta;
            if (marineSum > 0.0) {
                const double scale = 1.0 + melt / marineSum;
                double newSum = 0.0;
                for (double& cell : planet.marineCellM3) {
                    cell *= scale;
                    newSum += cell;
                }
                const double actual = std::min(planet.ledger.iceSheetWater, std::max(0.0, newSum - marineSum));
                planet.ledger.iceSheetWater -= actual;
                planet.surfaceWater += actual;
                return -actual;
            } else if (!planet.marineCellM3.empty()) {
                const double share = melt / double(planet.marineCellM3.size());
                double added = 0.0;
                for (double& cell : planet.marineCellM3) {
                    cell += share;
                    added += share;
                }
                const double actual = std::min(planet.ledger.iceSheetWater, added);
                planet.ledger.iceSheetWater -= actual;
                planet.surfaceWater += actual;
                return -actual;
            }
            planet.ledger.iceSheetWater -= melt;
            planet.surfaceWater += melt;
            return -melt;
        }
        return 0.0;
    }
    planet.ledger.iceSheetWater += delta;
    planet.surfaceWater -= delta;
    return delta;
}

} // namespace

void seedInitialPlanetaryState(SpherePlanet& planet) {
    const uint64_t s = stream(planet.seed, 0x45564f4cULL); // "EVOL"
    planet.salinity = 0.0;
    planet.ledger.oceanSaltKg = 0.0;
    planet.ledger.iceSheetWater = 0.0;

    // Year Zero represents a freshly differentiated post-giant-impact (post-Theia)
    // Earth with a ~96–99% molten silicate mantle down to the core-mantle boundary
    // (Lebrun et al. 2013; CHILI Protocol v1.0, Lichtenberg et al. 2026).
    PlanetaryState& st = planet.state;
    st.co2Bar = ranged(hash(s, 2), 10.0, 22.0); // initial atmospheric CO₂ before shallow magma-ocean outgassing (~35–47 bar post-solidification; Sleep & Zahnle 2001)
    st.mantlePotentialKelvin = ranged(hash(s, 1), 3900.0, 4100.0);
    st.coreKelvin = ranged(hash(s, 3), 5150.0, 5350.0); // post-Theia superheated liquid Fe-Ni core at CMB (Nimmo 2015)
    st.innerCoreRadiusM = innerCoreRadiusForKelvin(st.coreKelvin);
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
    seedPlanetCarbon(planet);
    initializePlanetHeat(planet);
}

LidHeat stepPlanetaryState(SpherePlanet& planet, double dtYears, Workers* workers) {
    if (dtYears <= 0.0) return {};
    const auto conductance = lidConductance(planet, workers);
    LidHeat heat;
    const bool localSurface = planet.grid && planet.marineCellM3.size() == size_t(planet.grid->cells)
                           && planet.freshwaterCellM3.size() == size_t(planet.grid->cells);

    // Update felsic continental maturity from conserved continental felsic rock inventory.
    if (!planet.felsic.empty()) {
        double felsicM3 = 0.0;
        for (double v : planet.felsic) felsicM3 += v;
        if (planet.sediment.size() == planet.felsic.size())
            for (double v : planet.sediment) felsicM3 += v;
        planet.state.felsicMaturity = std::clamp(felsicM3 / ReferenceFelsicM3, 0.0, 1.0);
    }

    // Backward-compatible seed of conserved dissolved salt mass when fixtures preset salinity directly.
    const double initialMarineM3 = std::max(0.0, planet.surfaceWater - planet.freshwaterVolume);
    if (planet.ledger.oceanSaltKg <= 0.0 && planet.salinity > 0.0 && initialMarineM3 > 0.0)
        planet.ledger.oceanSaltKg = planet.salinity * initialMarineM3;

    // Fixed 1 Myr substep chunks plus a shorter remainder preserve exact prefix consistency across ages.
    // Precompute spatial heat context once outside the substep loop, refreshing if ocean wetness
    // or magma-ocean closure flips mid-step so multi-Myr steps stay prefix-consistent.
    PlanetHeatContext heatCtx = planetHeatContext(planet);
    bool prevClosed = planet.state.magmaOceanClosed;
    bool prevWet = planet.surfaceWater > 0.0;
    constexpr double MaxSubstepYears = 1.0 * Myr;
    double curTime = planet.time;
    double remaining = dtYears;

    while (remaining > 0.0) {
        const double dtYr = std::min(MaxSubstepYears, remaining);
        remaining -= dtYr;
        const double dtMyr = dtYr / Myr;
        const double dtSec = dtYr * JulianYear;
        const double midTime = curTime + 0.5 * dtYr;
        if (planet.state.magmaOceanClosed != prevClosed || (planet.surfaceWater > 0.0) != prevWet) {
            heatCtx = planetHeatContext(planet);
            prevClosed = planet.state.magmaOceanClosed;
            prevWet = planet.surfaceWater > 0.0;
        }
        heatCtx.freezeK = std::clamp(273.15 - 0.054 * std::max(0.0, planet.salinity), 252.0, 273.15);
        const auto before = localSurface ? sphereSurfacePhaseBoundary(planet) : SurfacePhaseBoundary{};
        const auto flux = stepPlanetHeat(planet, midTime, dtSec, conductance, &heatCtx);
        if (localSurface && before.liquidM3 != planet.surfaceWater)
            exchangeSphereSurfacePhase(planet, before, workers);
        // Exchange glacial ice-sheet water conservatively with the liquid ocean; if Red Giant
        // remelting reopens the magma ocean, vaporize/melt any remaining continental ice immediately.
        if (planet.state.magmaOceanClosed) {
            updateContinentalIceSheets(planet, dtMyr, localSurface);
        } else if (planet.ledger.iceSheetWater > 0.0) {
            if (planet.surfaceKelvin >= WaterCriticalKelvin) {
                // Above T_crit (L_v = 0), release stranded ice directly into supercritical steam
                // without creating transient liquid water on a >1800 K magma ocean.
                planet.ledger.iceSheetWater = 0.0;
            } else {
                const double melt = planet.ledger.iceSheetWater;
                if (localSurface && !planet.marineCellM3.empty()) {
                    const double marineSum = std::accumulate(planet.marineCellM3.begin(), planet.marineCellM3.end(), 0.0);
                    if (marineSum > 0.0) {
                        const double scale = 1.0 + melt / marineSum;
                        for (double& cell : planet.marineCellM3) cell *= scale;
                    } else {
                        const double share = melt / double(planet.marineCellM3.size());
                        for (double& cell : planet.marineCellM3) cell += share;
                    }
                }
                planet.ledger.iceSheetWater = 0.0;
                planet.surfaceWater += melt;
            }
        }
        heat.meanEnergy += flux.conductive * dtSec;
        heat.boundaryM = flux.mantleBoundaryM;

        // Conserved dissolved marine salt mass: weathering & hydrothermal leaching add salt
        // toward Earth's marine halogen/alkali inventory while evaporation concentrates salinity
        // proportionally (S = oceanSaltKg / marineVolume, capped at halite saturation ~350 kg/m³).
        const double marineM3 = std::max(0.0, planet.surfaceWater - planet.freshwaterVolume);
        const double condFrac = planet.ledger.waterInventory > 0.0
            ? planet.surfaceWater / planet.ledger.waterInventory : 0.0;
        if (condFrac > 1e-4 && marineM3 > 0.0) {
            const double landProxy = 0.14 + 0.86 * planet.state.felsicMaturity;
            const double tempFactor = exact::exp(std::clamp((planet.surfaceKelvin - 288.0) / 16.0, -3.0, 5.0));
            const double saltDeficit = std::max(0.0, TargetOceanSaltKg - planet.ledger.oceanSaltKg);
            planet.ledger.oceanSaltKg += saltDeficit
                * -exact::expm1(-0.00055 * landProxy * tempFactor * condFrac * dtMyr);
        }
        planet.salinity = marineM3 > 0.0
            ? std::min(HaliteSaturationKgM3, planet.ledger.oceanSaltKg / marineM3)
            : 0.0;

        curTime += dtYr;
    }
    return heat;
}

} // namespace derivean::sim
