#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/PlanetHeatInternal.hpp"
#include "planet/fn/StepPlanetHeat.hpp"

#include "astronomy/constant/DeepTime.hpp"
#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "chemistry/constant/MolarMass.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "radiation/fn/PlanetRadiation.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::planet {
namespace {

// Thermodynamically exact specific enthalpy of water phases referenced to liquid at TripleKelvin (273.16 K):
//   - Vapor / supercritical steam: h_vap(T) = L_v(273.16) + c_p_vap * (T - 273.16)
//   - Liquid (T >= TripleKelvin):  h_liq(T) = h_vap(T) - L_v(T)  -> exact L_v(T) jump & C^0 at T_crit (L_v = 0)!
//   - Sub-triple liquid (freezeK <= T < TripleKelvin): h_liq(T) = c_p_liq * (T - TripleKelvin) (Millero 1978).
//   - Freezing water (T < freezeK): smooth 2 K melt ramp [freezeK - 2, freezeK] between solid ice and liquid.
//   - Solid continental ice sheets (Feistel & Wagner 2006): h_ice(T) = -L_f + c_p_ice * (min(T, TripleKelvin) - TripleKelvin).
double vaporSpecificEnthalpyJkg(double kelvin) {
    static const double lvTriple = radiation::waterVaporisationHeat(TripleKelvin);
    return lvTriple + VaporHeatCapacity * (kelvin - TripleKelvin);
}

double condensedWaterSpecificEnthalpyJkg(double kelvin, double freezeK) {
    if (kelvin >= TripleKelvin) {
        return vaporSpecificEnthalpyJkg(kelvin) - radiation::waterVaporisationHeat(kelvin);
    }
    const double hLiq = 4184.0 * (kelvin - TripleKelvin);
    if (kelvin >= freezeK) return hLiq;
    const double meltW = heatSmooth01((kelvin - (freezeK - 2.0)) / 2.0);
    const double hIce = -radiation::IceFusionJkg + IceHeatCapacity * (kelvin - TripleKelvin);
    return std::lerp(hIce, hLiq, meltW);
}

double solidIceSpecificEnthalpyJkg(double kelvin) {
    const double tIce = std::min(kelvin, TripleKelvin);
    return -radiation::IceFusionJkg + IceHeatCapacity * (tIce - TripleKelvin);
}

} // namespace

SurfaceColumn surfaceColumn(const Planet& planet) {
    const radiation::DryGasColumn dry = dryGases(planet);
    const double dissolvedCarbonMass = planet.carbon.dissolvedMol * chemistry::CarbonDioxideMolarKg / HeatPlanetArea;
    const double bound = planet.ledger.boundWater * WaterToColumnMass;
    const double crustAndSlab = (planet.ledger.slabWater + planet.ledger.magmaticWater) * WaterToColumnMass;
    const double iceSheet = std::max(0.0, planet.ledger.iceSheetWater) * WaterToColumnMass;
    const double freshwater = std::max(0.0, planet.hydrology.freshwaterVolume) * WaterToColumnMass;
    const double escaped = planet.ledger.escapedWater * WaterToColumnMass;
    return {dry, planet.ledger.waterInventory * WaterToColumnMass - bound - crustAndSlab - iceSheet - escaped,
            dissolvedCarbonMass, bound + crustAndSlab, iceSheet, freshwater,
            std::max(0.0, planet.ocean.salinity), !planet.state.magmaOceanClosed};
}

// Total active surface + equilibrating-volatile enthalpy per m^2.
// Uses the actual atmospheric dry gas column (N2 + CO2 + O2 + dissolved ocean carbon) without
// carrying the unexchanged solid-mantle carbon stock at surface temperature. Separates saline
// ocean water (freezing at seawaterFreezeKelvin(salinity)), freshwater/interior condensed stocks
// (freezing at 273.15 K), and solid continental ice sheets (carrying -L_f latent enthalpy).
double atmosphereEnthalpy(const SurfaceColumn& column, radiation::DryGasColumn dry,
                          double vaporKgM2, double liquidKgM2,
                          double dissolvedAndTrappedKgM2, double surfaceKelvin) {
    const double dryTotalMass = std::max(0.0, radiation::gasPressures(dry, 0.0).totalPa / physics::Gravity + column.dissolvedCarbonKgM2);
    const double dryEnthalpy = DryHeatCapacity * dryTotalMass * surfaceKelvin;
    const double freshLiquidKgM2 = std::clamp(column.freshwaterKgM2, 0.0, std::max(0.0, liquidKgM2));
    const double marineLiquidKgM2 = std::max(0.0, liquidKgM2 - freshLiquidKgM2);
    const double interiorKgM2 = column.interiorCondensedKgM2 + std::max(0.0, dissolvedAndTrappedKgM2);
    const double seaFreezeK = radiation::seawaterFreezeKelvin(column.oceanSalinityKgM3);
    const double freshFreezeK = radiation::seawaterFreezeKelvin(0.0);
    const double waterEnthalpy = vaporKgM2 * vaporSpecificEnthalpyJkg(surfaceKelvin)
                               + marineLiquidKgM2 * condensedWaterSpecificEnthalpyJkg(surfaceKelvin, seaFreezeK)
                               + (freshLiquidKgM2 + interiorKgM2) * condensedWaterSpecificEnthalpyJkg(surfaceKelvin, freshFreezeK)
                               + column.iceSheetKgM2 * solidIceSpecificEnthalpyJkg(surfaceKelvin);
    return dryEnthalpy + waterEnthalpy;
}

double surfaceEnthalpyJm2(const Planet& planet) {
    const auto column = surfaceColumn(planet);
    const double dissolvedAndTrapped = (planet.ledger.dissolvedWater + planet.ledger.trappedWater) * WaterToColumnMass;
    return atmosphereEnthalpy(column, column.dry, vaporWaterVolume(planet) * WaterToColumnMass,
                              planet.ocean.surfaceWater * WaterToColumnMass, dissolvedAndTrapped,
                              planet.climate.surfaceKelvin);
}

SurfacePartition surfacePartitionAt(const SurfaceColumn& column, mantle::MantleWaterPartition mantle,
                                    carbon::MagmaCarbonPartition carbon, double kelvin) {
    const double capacity = column.magmaOceanOpen ? mantle::dissolvedWaterCapacity(mantle.meltKgM2) : 0.0;
    const double heldInMantle = mantle.trappedKgM2 + mantle.isolatedKgM2;
    const double rawAvailable = column.waterKgM2 - heldInMantle;
    const double available = rawAvailable > 1.0e-12 * heldInMantle ? rawAvailable : 0.0;
    if (carbon.mobileKgM2 <= 0.0)
        return {radiation::partitionWater(column.dry, kelvin, available, capacity), column.dry, 0.0};
    const auto phase = radiation::partitionMagmaVolatiles(column.dry.oxygenWeightPa, kelvin, available, capacity,
                                                          carbon.mobileKgM2, carbon.solubilityPerPa);
    return {phase.water, {phase.carbonGasKgM2 * physics::Gravity, column.dry.oxygenWeightPa},
            phase.carbonRockKgM2 * carbon.liquidShare};
}

void setSurface(Planet& planet, const SurfaceColumn& column, const rheology::LidConductance& lid,
                const radiation::HeatContext& ctx, const radiation::PlanetClouds& clouds,
                mantle::MantleWaterPartition mantleWater, carbon::MagmaCarbonPartition carbon, double kelvin,
                double incidentWm2, bool hasIceSheet, double mobileShare, double peakAnomaly) {
    const auto surface = surfacePartitionAt(column, mantleWater, carbon, kelvin);
    const auto& water = surface.water;
    // Linearize the flux balance at the solved boundary, including atmospheric horizontal
    // heat-transport conductance g_atm ~ P^(2/3) (Showman et al. 2013; Koll & Abbot 2016) so thick
    // steam plateaus never spike surfaceThermalResponse to 1.0 (+-200 K surface swings).
    const double mantleK = planet.state.mantlePotentialKelvin;
    const double conduction = interiorFlux(mantleK, kelvin - 1.0, lid, mobileShare)
                            - interiorFlux(mantleK, kelvin + 1.0, lid, mobileShare);
    const auto surfHi = surfacePartitionAt(column, mantleWater, carbon, kelvin + 1.0);
    const auto surfLo = surfacePartitionAt(column, mantleWater, carbon, kelvin - 1.0);
    const bool hasWaterHi = surfHi.water.vaporKgM2 > 0.0 || surfHi.water.liquidKgM2 > 0.0 || hasIceSheet;
    const bool hasWaterLo = surfLo.water.vaporKgM2 > 0.0 || surfLo.water.liquidKgM2 > 0.0 || hasIceSheet;
    const double rad =
        radiation::evaluatePlanetRadiation(ctx, clouds, surfHi.dry, surfHi.water.vaporKgM2, surfHi.water.liquidKgM2,
                                           kelvin + 1.0, incidentWm2, hasWaterHi).outgoingWm2
      - radiation::evaluatePlanetRadiation(ctx, clouds, surfLo.dry, surfLo.water.vaporKgM2, surfLo.water.liquidKgM2,
                                           kelvin - 1.0, incidentWm2, hasWaterLo).outgoingWm2;
    const auto gp = radiation::gasPressures(surface.dry, water.vaporKgM2);
    const double pTotalPa = std::max(0.0, gp.totalPa);
    // Horizontal atmospheric baroclinic eddy conductance (Stone 1972; Held 1999; Pierrehumbert 2010 §9.4;
    // Koll & Abbot 2016 Eqs. 7-11).
    double atmHorizontalConductance = 0.0;
    if (pTotalPa > 0.0) {
        constexpr double WaterMolarKg = 0.01801528;
        constexpr double SurfaceDragCd = 1.5e-3;        // Koll & Abbot (2016) Table 1
        constexpr double HeatEngineEfficiency = 0.01;   // Lorenz (1967); Koll & Abbot (2016) §2.2
        constexpr double BaroclinicEddyCoeff = 0.25;    // Stone (1972); Held (1999); Pierrehumbert (2010) §9.4
        constexpr double EarthOmegaRadS = 7.292115e-5;  // rad/s fallback if mantle.omega is unset
        const double totalMass = pTotalPa / physics::Gravity;
        const double vaporShare = totalMass > 0.0 ? std::clamp(water.vaporKgM2 / totalMass, 0.0, 1.0) : 0.0;
        const double cpAtm = std::lerp(DryHeatCapacity, VaporHeatCapacity, vaporShare);
        const double meanMolarKg = std::max(0.002, WaterMolarKg * gp.waterWeightToPartial);
        const double rGas = physics::MolarGasConstant / meanMolarKg;
        const double tAtm = std::max(100.0, kelvin);
        const double omega = planet.mantle.omega > 0.0 ? planet.mantle.omega : EarthOmegaRadS;
        const double fMidLat = std::numbers::sqrt2 * omega; // 2 * Omega * sin(45 deg)
        const double rossbyL = std::min(geometry::PlanetRadius, std::sqrt((rGas / cpAtm) * rGas * tAtm) / fMidLat);
        const double forcingWm2 = std::max(1.0, incidentWm2);
        const double windScale = core::approx::cbrt((HeatEngineEfficiency * forcingWm2 * rGas * tAtm) / SurfaceDragCd);
        atmHorizontalConductance = BaroclinicEddyCoeff * (cpAtm / (physics::Gravity * geometry::PlanetRadius * geometry::PlanetRadius))
            * rossbyL * windScale * core::approx::cbrt(pTotalPa * pTotalPa);
    }
    planet.state.surfaceThermalResponse = conduction > 0.0
        ? conduction / (conduction + std::max(0.0, rad) + 2.0 * atmHorizontalConductance)
        : 0.0;
    planet.climate.surfaceKelvin = kelvin;
    planet.state.equilibratingMeltKgM2 = mantleWater.meltKgM2;
    planet.ledger.dissolvedWater = (water.dissolvedKgM2 + mantleWater.isolatedKgM2) / WaterToColumnMass;
    planet.ledger.trappedWater = mantleWater.trappedKgM2 / WaterToColumnMass;
    planet.ocean.surfaceWater = water.liquidKgM2 / WaterToColumnMass;
    if (carbon.mobileKgM2 > 0.0)
        { auto cctx = planetCarbonContext(planet); carbon::commitMagmaCarbon(cctx, surface.dry.carbonWeightPa / physics::Gravity, surface.mantleCarbonKgM2); }

    // Reversible magma-ocean rheological lock-up unified at phi_c = 0.35 (Monteux et al. 2016):
    // closes once shallow melt drops below 0.35 and peak surface cools below the 0.35 melt boundary,
    // and reopens during Red Giant remelting (melt > 0.40 or surface >= liquidus).
    const double shallowMelt = mantle::shallowMeltFraction(mantleK);
    constexpr double StiffBoundaryK = petrology::PrimordialSolidusK + 0.35 * (petrology::PrimordialLiquidusK - petrology::PrimordialSolidusK);
    if (!planet.state.magmaOceanClosed) {
        planet.state.magmaOceanClosed = shallowMelt <= 0.35
            && kelvin + planet.state.surfaceThermalResponse * peakAnomaly <= StiffBoundaryK;
    } else if (shallowMelt > 0.40 || kelvin >= petrology::PrimordialLiquidusK) {
        planet.state.magmaOceanClosed = false;
    }
    if (planet.state.magmaOceanClosed) planet.carbon.equilibratingMol = 0.0;
}

// Hunten (1973) diffusion-limited + Watson et al. (1981) / Ribas et al. (2005) XUV/EUV H escape
// coupled with Gunell et al. (2018) magnetopause-shielded non-thermal solar-wind ion escape.
double applyAtmosphericEscapeAndScrubbing(Planet& planet, double midAge, double seconds,
                                          double skinKelvin, double outgoingFlux) {
    if (!(seconds > 0.0)) return outgoingFlux;
    const astronomy::DeepTime sky = astronomy::deepTimeAt(midAge);
    const double xuvAgeRatio = std::max(0.08e9, sky.sunAge) / astronomy::SunAgeToday;
    const double orbitRatio = astronomy::EarthOrbitAxis / std::max(astronomy::EarthOrbitAxis, sky.earthOrbitAxis);
    const double lumRatio = sky.luminosity / astronomy::SolarLuminosity;
    const double xuvScale = core::exact::pow(xuvAgeRatio, -1.23) * (orbitRatio * orbitRatio);
    const double euvScale = std::max(xuvScale, 3.0 * lumRatio * orbitRatio * orbitRatio);
    const double pSwRatio = std::clamp(xuvScale, 0.25, 25.0);
    const double dtYears = seconds / astronomy::JulianYear;
    const double baseDipole = planet.state.magneticFieldMicroT / std::max(0.18, 1.0 - 0.82 * planet.state.reversalFactor);
    const double qAd = 10.0e12 * (std::max(0.0, planet.state.coreKelvin) / 4000.0);
    const double supCrit = qAd > 0.0 ? (std::max(0.0, planet.state.cmbHeatFlux) * HeatPlanetArea / qAd) : 0.0;
    const double nonThermalExposure = meanNonThermalEscapeExposure(
        planet.seed, midAge - 0.5 * dtYears, midAge + 0.5 * dtYears, baseDipole, supCrit, pSwRatio);
    const auto adjustO2 = [&](double nextO2Bar) {
        const double e0 = surfaceEnthalpyJm2(planet);
        planet.state.oxygenBar = std::max(0.0, nextO2Bar);
        outgoingFlux += (e0 - surfaceEnthalpyJm2(planet)) / seconds;
    };
    const double vaporM3 = vaporWaterVolume(planet);
    if (vaporM3 > 0.0) {
        const double vaporKgM2 = vaporM3 * WaterToColumnMass;
        const auto pressures = radiation::gasPressures(dryGases(planet), vaporKgM2);
        const double totalPa = std::max(1.0, pressures.totalPa), surfMixing = pressures.vaporPa / totalPa;
        const double tropSatPa = radiation::saturatedWaterPressurePa(std::max(180.0, skinKelvin));
        const double coldTrapMixing = std::min(surfMixing, tropSatPa / totalPa);
        const double tropMixing = std::min(surfMixing, std::max(coldTrapMixing, surfMixing * heatSmooth01((surfMixing - 0.10) / 0.35)));
        const double diffLimitKgM2s = 3.0e-9 * tropMixing, xuvLimitKgM2s = 2.2e-11 * euvScale;
        const double thermalRate = (diffLimitKgM2s > 0.0 && xuvLimitKgM2s > 0.0)
            ? (diffLimitKgM2s * xuvLimitKgM2s) / (diffLimitKgM2s + xuvLimitKgM2s) : 0.0;
        const double surfHumid = std::min(1.0, surfMixing / 0.02);
        const double nonThermalRate = std::min(std::max(diffLimitKgM2s, 2.0e-12 * surfHumid),
            2.5e-13 * pSwRatio * nonThermalExposure * (0.15 + 0.85 * surfHumid));
        const double escapeRate = thermalRate + nonThermalRate;
        const double lostKgM2 = std::min(vaporKgM2, escapeRate * seconds);
        if (lostKgM2 > 0.0) {
            const double energyBefore = surfaceEnthalpyJm2(planet);
            planet.ledger.escapedWater += lostKgM2 / WaterToColumnMass;
            constexpr double O2PerH2OMass = 15.999 / 18.015;
            const double thermalShare = escapeRate > 0.0 ? (thermalRate / escapeRate) : 1.0;
            const double netO2KgM2 = lostKgM2 * O2PerH2OMass * (thermalShare + 0.25 * (1.0 - thermalShare)) * (planet.state.magmaOceanClosed ? 1.0 : 0.02);
            const double currentO2KgM2 = planet.state.oxygenBar * HeatBar / physics::Gravity;
            planet.state.oxygenBar = std::max(0.0, currentO2KgM2 + netO2KgM2) * physics::Gravity / HeatBar;
            outgoingFlux += (energyBefore - surfaceEnthalpyJm2(planet)) / seconds;
        }
    }
    if (planet.state.oxygenBar > 0.0) {
        const double o2KgM2 = planet.state.oxygenBar * HeatBar / physics::Gravity;
        const double pTot = std::max(1.0, radiation::gasPressures(dryGases(planet), vaporWaterVolume(planet) * WaterToColumnMass).totalPa);
        const double heavyLossKgM2 = std::min(o2KgM2, 3.0e-14 * pSwRatio * nonThermalExposure * std::clamp(planet.state.oxygenBar * HeatBar / pTot, 0.0, 1.0) * seconds);
        if (heavyLossKgM2 > 0.0) adjustO2((o2KgM2 - heavyLossKgM2) * physics::Gravity / HeatBar);
    }
    if (!planet.state.magmaOceanClosed && planet.state.oxygenBar > 0.0) {
        const double scrubFrac = -core::exact::expm1(-seconds / (1.0e5 * astronomy::JulianYear));
        adjustO2(planet.state.oxygenBar * (1.0 - scrubFrac));
    }
    if (planet.state.oxygenBar > 0.0 && planet.state.volcanicExtrusionKgM2s > 0.0) {
        const double volcFeOSinkKgM2 = 0.009 * planet.state.volcanicExtrusionKgM2s * seconds;
        const double currentO2KgM2 = planet.state.oxygenBar * HeatBar / physics::Gravity;
        adjustO2((currentO2KgM2 - volcFeOSinkKgM2) * physics::Gravity / HeatBar);
    }
    return outgoingFlux;
}

} // namespace derivean::planet
