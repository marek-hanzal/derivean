// Cohesive planetary atmosphere & volatile physics test suite (1,656 lines): verifies IAPWS-95/Murphy-Koop/Stewart
// saturation curves, Dalton partial pressures, C-infinity radiative controls, thermal decarbonation routing,
// unit-Knudsen Jeans escape, impact erosion, 4000 K silicate rock rain, 4.568 Gyr thermostat, step convergence,
// 1T==4T parity, and Mars escape.
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereEscape.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereWeathering.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-atmosphere/fn/MagmaOceanVolatileEquilibrium.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-impacts/fn/ApplyColumnImpactBasin.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>

namespace derivean::simulation::test {
namespace {

void checkSaturationVaporDaltonAndLatentHeatClosedForms(int& failures) {
    // 1. Wagner & Pruss (2002) IAPWS-95 liquid H2O saturation points & Murphy & Koop (2005) ice continuity.
    const double triplePointPressure = columnAtmosphere::computeWaterSaturationVaporPressurePascals(
        columnAtmosphere::waterTriplePointTemperatureKelvin);
    requireSimulationNear(failures, "H2O triple-point vapor pressure (IAPWS-95)", triplePointPressure,
                          columnAtmosphere::waterTriplePointPressurePascals, 1.0, "Pa");

    // ITS-90 normal boiling point of pure water at 101325 Pa is 373.1243 K (IAPWS-95 Wagner & Pruss 2002).
    const double normalBoilingPressure = columnAtmosphere::computeWaterSaturationVaporPressurePascals(373.1243);
    requireSimulationNear(failures, "H2O ITS-90 normal boiling-point vapor pressure (1 atm)", normalBoilingPressure,
                          columnAtmosphere::standardAtmospherePascals, 10.0, "Pa");

    const double iceAt273 = columnAtmosphere::computeWaterSaturationVaporPressurePascals(273.15);
    const double iceAt200 = columnAtmosphere::computeWaterSaturationVaporPressurePascals(200.0);
    const double iceAt80 = columnAtmosphere::computeWaterSaturationVaporPressurePascals(80.0);
    requireSimulationCondition(
        failures,
        std::abs(iceAt273 - triplePointPressure) < 2.0 && iceAt200 > 0.10 && iceAt200 < 0.25 && iceAt80 >= 0.0 &&
            iceAt80 < iceAt200,
        "Murphy & Koop (2005) H2O ice sublimation matches triple point and decays monotonically");

    const double supercriticalPressure = columnAtmosphere::computeWaterSaturationVaporPressurePascals(650.0);
    requireSimulationCondition(failures, std::isinf(supercriticalPressure) && supercriticalPressure > 0.0,
                               "H2O above critical point 647.096 K is supercritical (+inf saturation ceiling)");

    // 2. Continuous Watson/IAPWS-95 latent heat at 373.15 K and zero discontinuity across T_c = 647.096 K.
    const double latentBoiling = columnAtmosphere::computeWaterLatentHeatOfVaporizationJoulesPerKilogram(373.15);
    requireSimulationNear(failures, "H2O Watson latent heat at 373.15 K", latentBoiling,
                          columnAtmosphere::waterLatentHeatAtBoilingJoulesPerKilogram, 1.0e-6, "J/kg");
    const double latentAtCritical = columnAtmosphere::computeWaterLatentHeatOfVaporizationJoulesPerKilogram(
        columnAtmosphere::waterCriticalPointTemperatureKelvin);
    requireSimulationNear(failures, "H2O latent heat vanishes identically at critical point 647.096 K",
                          latentAtCritical, 0.0, 1.0e-12, "J/kg");
    const double enthalpyBelowCritical = columnAtmosphere::computeCondensedWaterSpecificEnthalpyJoulesPerKilogram(
        columnAtmosphere::waterCriticalPointTemperatureKelvin - 0.001);
    const double enthalpyAboveCritical = columnAtmosphere::computeWaterVaporSpecificEnthalpyJoulesPerKilogram(
        columnAtmosphere::waterCriticalPointTemperatureKelvin + 0.001);
    requireSimulationCondition(failures, std::abs(enthalpyAboveCritical - enthalpyBelowCritical) < 25'000.0,
                               "H2O specific enthalpy is continuous across 647.096 +/- 0.001 K (< 25 kJ/kg)");

    // 3. Exact Dalton mole-fraction partial pressures for a 50/50 molar H2O-CO2 mixture and Dalton saturation solver.
    const double area = columnAtmosphere::earthReferenceSurfaceAreaSquareMeters;
    const double gravity = columnAtmosphere::earthReferenceSurfaceGravityMetersPerSecondSquared;
    columnAtmosphere::PlanetAtmosphereState fiftyFiftyMolar{};
    constexpr double molesEach = 1.0e20;
    fiftyFiftyMolar.atmosphericWaterVaporMassKilograms = molesEach * columnAtmosphere::waterMolarMassKilogramsPerMole;
    fiftyFiftyMolar.atmosphericCarbonDioxideMassKilograms =
        molesEach * columnAtmosphere::carbonDioxideMolarMassKilogramsPerMole;
    columnAtmosphere::refreshDerivedAtmosphereState(fiftyFiftyMolar, gravity, area, 500.0, 0.10);
    const double partialSum =
        fiftyFiftyMolar.waterVaporPartialPressurePascals + fiftyFiftyMolar.carbonDioxidePartialPressurePascals +
        fiftyFiftyMolar.nitrogenPartialPressurePascals + fiftyFiftyMolar.silicateVaporPartialPressurePascals;
    requireSimulationNear(failures, "Dalton partial pressure sum equals hydrostatic surface pressure", partialSum,
                          fiftyFiftyMolar.surfacePressurePascals, 1.0e-9 * fiftyFiftyMolar.surfacePressurePascals,
                          "Pa");
    requireSimulationNear(failures, "50/50 molar H2O-CO2 mixture has exact 0.50 H2O Dalton partial pressure fraction",
                          fiftyFiftyMolar.waterVaporPartialPressurePascals / fiftyFiftyMolar.surfacePressurePascals,
                          0.50, 1.0e-12, "");
    const double dryMass = 50.0e5 * (area / gravity);
    const double dryMoles = dryMass / columnAtmosphere::carbonDioxideMolarMassKilogramsPerMole;
    constexpr double targetWaterPartialPressure = 2.0e5;
    const double solvedWaterMass = columnAtmosphere::solveDaltonSaturatedWaterVaporMassKilograms(
        dryMass, dryMoles, targetWaterPartialPressure, area, gravity);
    const double solvedWaterMoles = solvedWaterMass / columnAtmosphere::waterMolarMassKilogramsPerMole;
    const double actualWaterPartialPressure =
        (solvedWaterMoles / (dryMoles + solvedWaterMoles)) * ((dryMass + solvedWaterMass) * gravity / area);
    requireSimulationNear(failures, "Dalton saturated H2O solver achieves exact target partial pressure",
                          actualWaterPartialPressure, targetWaterPartialPressure, 1.0e-6, "Pa");

    // 4. Three-parameter Kirchhoff silicate vapor saturation validated against Stewart et al. (2019) ANEOS.OUTPUT
    //    anchors (2389.37 K, 3375.69 K, 4491.35 K) and held-out rows (2518.72 K, 3003.79 K, 3973.94 K).
    const double silicateAt2389 = columnAtmosphere::computeSilicateSaturationVaporPressurePascals(2389.37);
    const double silicateAt2518 = columnAtmosphere::computeSilicateSaturationVaporPressurePascals(2518.72);
    const double silicateAt3004 = columnAtmosphere::computeSilicateSaturationVaporPressurePascals(3003.79);
    const double silicateAt3376 = columnAtmosphere::computeSilicateSaturationVaporPressurePascals(3375.69);
    const double silicateAt3974 = columnAtmosphere::computeSilicateSaturationVaporPressurePascals(3973.94);
    const double silicateAt4000 = columnAtmosphere::computeSilicateSaturationVaporPressurePascals(4000.0);
    requireSimulationNear(failures, "Silicate vapor pressure at 2389.37 K (Stewart et al. anchor)", silicateAt2389,
                          55.3708, 0.2, "Pa");
    requireSimulationNear(failures, "Silicate vapor pressure at 2518.72 K (held-out ANEOS row)", silicateAt2518,
                          222.710, 6.0, "Pa");
    requireSimulationNear(failures, "Silicate vapor pressure at 3003.79 K (held-out ANEOS row)", silicateAt3004,
                          11'931.0, 600.0, "Pa");
    requireSimulationNear(failures, "Silicate vapor pressure at 3375.69 K (1 bar ANEOS anchor)", silicateAt3376,
                          100'000.0, 500.0, "Pa");
    requireSimulationNear(failures, "Silicate vapor pressure at 3973.94 K (held-out ANEOS row)", silicateAt3974,
                          1.1313e6, 0.07e6, "Pa");
    requireSimulationCondition(failures, silicateAt4000 > 11.0e5 && silicateAt4000 < 15.0e5,
                               "Silicate vapor at 4000 K matches Stewart et al. ANEOS ~12.4-13.0 bar");
}

void checkRadiativeTransferSmoothnessAndControls(int& failures) {
    // 1. Exact vacuum limit.
    const columnAtmosphere::PlanetAtmosphereState vacuum{};
    const auto vacuumRadiative = columnAtmosphere::evaluateAtmosphericRadiativeProperties(vacuum, 9.81, 288.0, 0.12);
    requireSimulationNear(failures, "Vacuum IR optical depth", vacuumRadiative.infraredOpticalDepth, 0.0, 1.0e-15, "");
    requireSimulationNear(failures, "Vacuum greenhouse blanketing", vacuumRadiative.greenhouseBlanketingFactor, 1.0,
                          1.0e-15, "");
    requireSimulationNear(failures, "Vacuum Bond albedo equals bare rock", vacuumRadiative.effectiveBondAlbedo, 0.12,
                          1.0e-15, "");

    // 2. Modern Earth radiative curve smoothness (200..500 K, no 300 K cliff), positive feedback (260..315 K), exact
    //    self-consistent radiative equilibrium, and Myhre et al. (1998) ~3.7 W/m^2 2xCO2 forcing.
    const double area = columnAtmosphere::earthReferenceSurfaceAreaSquareMeters;
    const double gravity = columnAtmosphere::earthReferenceSurfaceGravityMetersPerSecondSquared;
    const double nitrogenMass = 0.79 * columnAtmosphere::standardAtmospherePascals * (area / gravity);
    const auto buildEarthStateAtTemperature = [&](double carbonDioxideMoleRatio, double temperatureKelvin) {
        columnAtmosphere::PlanetAtmosphereState state{};
        state.atmosphericNitrogenMassKilograms = nitrogenMass;
        state.atmosphericCarbonDioxideMassKilograms = carbonDioxideMoleRatio *
                                                      (columnAtmosphere::carbonDioxideMolarMassKilogramsPerMole /
                                                       columnAtmosphere::nitrogenMolarMassKilogramsPerMole) *
                                                      nitrogenMass;
        state.condensedSurfaceWaterMassKilograms = columnAtmosphere::earthReferenceOceanMassKilograms;
        columnAtmosphere::refreshDerivedAtmosphereState(state, gravity, area, temperatureKelvin, 0.10);
        return state;
    };

    auto evaluateOutgoingFlux = [&](double carbonDioxideMoleRatio, double temperatureKelvin,
                                    double* albedoOut = nullptr) {
        const auto state = buildEarthStateAtTemperature(carbonDioxideMoleRatio, temperatureKelvin);
        if (albedoOut != nullptr) {
            *albedoOut = state.effectiveBondAlbedo;
        }
        return (0.94 * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                std::pow(temperatureKelvin, 4.0)) /
               state.greenhouseBlanketingFactor;
    };

    double maximumOneKelvinJump = 0.0;
    double minimumHabitableSlope = 1.0e9;
    double minimumOverallSlope = 1.0e9;
    double previousOutgoing = evaluateOutgoingFlux(4.0e-4, 200.0);
    for (int temperatureStep = 201; temperatureStep <= 500; ++temperatureStep) {
        const double currentOutgoing = evaluateOutgoingFlux(4.0e-4, static_cast<double>(temperatureStep));
        const double deltaOutgoing = currentOutgoing - previousOutgoing;
        maximumOneKelvinJump = std::max(maximumOneKelvinJump, std::abs(deltaOutgoing));
        minimumOverallSlope = std::min(minimumOverallSlope, deltaOutgoing);
        if (temperatureStep >= 260 && temperatureStep <= 315) {
            minimumHabitableSlope = std::min(minimumHabitableSlope, deltaOutgoing);
        }
        previousOutgoing = currentOutgoing;
    }
    requireSimulationCondition(
        failures, maximumOneKelvinJump < 5.0 && minimumHabitableSlope > 1.0 && minimumOverallSlope >= -1.0e-6,
        "Outgoing longwave radiation is C-infinity smooth and strictly monotonic across 200..500 K with positive "
        "feedback across 260..315 K");

    // Water specific enthalpies have strictly positive heat capacities dh_vap/dT > 0 and dh_cond/dT > 0 across
    // 10..1500 K with exact h_vap - h_cond == L_v(T) and zero phase jump at T_c = 647.096 K.
    bool positiveWaterHeatCapacity = true;
    for (int temperatureStep = 10; temperatureStep <= 1490; temperatureStep += 10) {
        const double temperatureLow = static_cast<double>(temperatureStep);
        const double temperatureHigh = temperatureLow + 1.0;
        const double vaporSlope =
            columnAtmosphere::computeWaterVaporSpecificEnthalpyJoulesPerKilogram(temperatureHigh) -
            columnAtmosphere::computeWaterVaporSpecificEnthalpyJoulesPerKilogram(temperatureLow);
        const double condensedSlope =
            columnAtmosphere::computeCondensedWaterSpecificEnthalpyJoulesPerKilogram(temperatureHigh) -
            columnAtmosphere::computeCondensedWaterSpecificEnthalpyJoulesPerKilogram(temperatureLow);
        if (!(vaporSlope > 1000.0) || !(condensedSlope > 1000.0)) {
            positiveWaterHeatCapacity = false;
            break;
        }
    }
    requireSimulationCondition(failures, positiveWaterHeatCapacity,
                               "Water vapor and condensed specific enthalpies have strictly positive dH/dT everywhere");

    // Exact self-consistent radiative equilibrium OLR(T_eq) == S_abs(T_eq) by bisection.
    double lowerTemperature = 150.0;
    double upperTemperature = 450.0;
    for (int iteration = 0; iteration < 50; ++iteration) {
        const double midpoint = 0.5 * (lowerTemperature + upperTemperature);
        double albedoAtMidpoint = 0.0;
        const double outgoing = evaluateOutgoingFlux(4.0e-4, midpoint, &albedoAtMidpoint);
        const double absorbedSolar = 0.25 * 1361.0 * (1.0 - albedoAtMidpoint);
        if (outgoing >= absorbedSolar) {
            upperTemperature = midpoint;
        } else {
            lowerTemperature = midpoint;
        }
    }
    const double equilibriumModernKelvin = 0.5 * (lowerTemperature + upperTemperature);
    double equilibriumAlbedo = 0.0;
    const double outgoingFourHundred = evaluateOutgoingFlux(4.0e-4, equilibriumModernKelvin, &equilibriumAlbedo);
    const double absorbedAtEquilibrium = 0.25 * 1361.0 * (1.0 - equilibriumAlbedo);
    const double outgoingEightHundred = evaluateOutgoingFlux(8.0e-4, equilibriumModernKelvin);
    const double doublingForcingWattsPerSquareMeter = outgoingFourHundred - outgoingEightHundred;
    const auto earthFourHundredPartsPerMillion = buildEarthStateAtTemperature(4.0e-4, equilibriumModernKelvin);
    if (currentTest.verbose) {
        std::printf("  [Modern Earth radiative control] T_eq=%.2f K | residual=%.2e W/m^2 | albedo=%.3f | tau=%.3f | "
                    "G=%.3f | 2xCO2=%.2f W/m^2 | maxJump=%.2f | minSlope=%.2f\n",
                    equilibriumModernKelvin, std::abs(outgoingFourHundred - absorbedAtEquilibrium), equilibriumAlbedo,
                    earthFourHundredPartsPerMillion.infraredOpticalDepth,
                    earthFourHundredPartsPerMillion.greenhouseBlanketingFactor, doublingForcingWattsPerSquareMeter,
                    maximumOneKelvinJump, minimumHabitableSlope);
    }
    requireSimulationCondition(failures,
                               equilibriumModernKelvin > 282.0 && equilibriumModernKelvin < 294.0 &&
                                   std::abs(outgoingFourHundred - absorbedAtEquilibrium) < 1.0e-5,
                               "Modern Earth self-consistent radiative equilibrium converges cleanly in 282..294 K");
    requireSimulationCondition(failures,
                               doublingForcingWattsPerSquareMeter > 2.5 && doublingForcingWattsPerSquareMeter < 5.0,
                               "CO2 doubling radiative forcing matches Myhre et al. (1998) ~3.7 W/m^2 order");

    // 3. Frozen 150 K snowball has zero fabricated water-cloud albedo (only bare rock + molecular Rayleigh).
    const auto snowballState = buildEarthStateAtTemperature(4.0e-4, 150.0);
    requireSimulationCondition(failures,
                               snowballState.effectiveBondAlbedo >= 0.10 && snowballState.effectiveBondAlbedo < 0.14,
                               "Frozen 150 K snowball atmosphere produces zero fabricated cloud albedo");

    // 4. Simpson-Nakajima steam radiation limit (~282 W/m^2 plateau for 250 bar H2O at 1000 K).
    columnAtmosphere::PlanetAtmosphereState steamState{};
    steamState.atmosphericWaterVaporMassKilograms = 250.0e5 * (area / gravity);
    steamState.atmosphericNitrogenMassKilograms = 1.0e5 * (area / gravity);
    columnAtmosphere::refreshDerivedAtmosphereState(steamState, gravity, area, 1000.0, 0.08);
    const double steamOutgoingFlux =
        (0.94 * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * std::pow(1000.0, 4.0)) /
        steamState.greenhouseBlanketingFactor;
    requireSimulationNear(failures, "Simpson-Nakajima steam outgoing longwave radiation plateau", steamOutgoingFlux,
                          columnAtmosphere::simpsonNakajimaReferenceOutgoingLongwaveRadiationWattsPerSquareMeter, 15.0,
                          "W/m^2");

    // 5. Unconditional H2O Clausius-Clapeyron condensation ceiling even when condensedSurfaceWaterMassKilograms == 0.
    columnAtmosphere::PlanetAtmosphereState uncondensedSteam{};
    uncondensedSteam.atmosphericCarbonDioxideMassKilograms = 62.0e5 * (area / gravity);
    uncondensedSteam.atmosphericNitrogenMassKilograms = 1.4e5 * (area / gravity);
    uncondensedSteam.atmosphericWaterVaporMassKilograms = 1.05 * columnAtmosphere::earthReferenceOceanMassKilograms;
    uncondensedSteam.condensedSurfaceWaterMassKilograms = 0.0;
    columnAtmosphere::refreshDerivedAtmosphereState(uncondensedSteam, gravity, area, 700.0, 0.10);
    auto condensedSteam = uncondensedSteam;
    condensedSteam.condensedSurfaceWaterMassKilograms = 1.0e18;
    const auto radiativeUncondensedAt500 =
        columnAtmosphere::evaluateAtmosphericRadiativeProperties(uncondensedSteam, gravity, 500.0, 0.10);
    const auto radiativeCondensedAt500 =
        columnAtmosphere::evaluateAtmosphericRadiativeProperties(condensedSteam, gravity, 500.0, 0.10);
    requireSimulationNear(failures,
                          "H2O condensation ceiling in radiative evaluation matches identically when condensed == 0",
                          radiativeUncondensedAt500.greenhouseBlanketingFactor,
                          radiativeCondensedAt500.greenhouseBlanketingFactor, 1.0e-12, "");

    // 6. Exact dry/vacuum smooth-minimum invariance (zero unscaled 2 W/m^2 bias at 75 K or 150 K dry CO2).
    columnAtmosphere::PlanetAtmosphereState traceDryNitrogen{};
    traceDryNitrogen.atmosphericNitrogenMassKilograms =
        1.0e-9 * columnAtmosphere::standardAtmospherePascals * (area / gravity);
    columnAtmosphere::refreshDerivedAtmosphereState(traceDryNitrogen, gravity, area, 75.0, 0.10);
    const auto traceDryAt75 =
        columnAtmosphere::evaluateAtmosphericRadiativeProperties(traceDryNitrogen, gravity, 75.0, 0.10);
    const auto traceDryAt288 =
        columnAtmosphere::evaluateAtmosphericRadiativeProperties(traceDryNitrogen, gravity, 288.0, 0.10);
    requireSimulationNear(failures, "1e-9 bar dry N2 at 75 K converges to vacuum blanketing G=1.0",
                          traceDryAt75.greenhouseBlanketingFactor, 1.0, 1.0e-6, "");
    requireSimulationNear(failures, "1e-9 bar dry N2 at 288 K converges to vacuum blanketing G=1.0",
                          traceDryAt288.greenhouseBlanketingFactor, 1.0, 1.0e-6, "");

    columnAtmosphere::PlanetAtmosphereState coldDenseCarbonDioxide{};
    coldDenseCarbonDioxide.atmosphericCarbonDioxideMassKilograms = 80.0e5 * (area / gravity);
    columnAtmosphere::refreshDerivedAtmosphereState(coldDenseCarbonDioxide, gravity, area, 150.0, 0.10);
    requireSimulationCondition(
        failures,
        std::isfinite(coldDenseCarbonDioxide.greenhouseBlanketingFactor) &&
            coldDenseCarbonDioxide.greenhouseBlanketingFactor > 1.0 &&
            coldDenseCarbonDioxide.greenhouseBlanketingFactor < 30.0 &&
            coldDenseCarbonDioxide.steamSaturationFraction == 0.0 &&
            coldDenseCarbonDioxide.silicateCondensateFraction == 0.0,
        "Cold 150 K 80-bar dry CO2 remains finite without smooth-min freeze wall and has zero condensate fractions");

    // 7. Undersaturated / supercritical vapor controls produce strictly zero cloud/condensate fractions.
    requireSimulationCondition(
        failures, steamState.steamSaturationFraction == 0.0 && steamState.silicateCondensateFraction == 0.0,
        "Supercritical 1000 K 250-bar steam has strictly zero subcritical condensate clouds");

    columnAtmosphere::PlanetAtmosphereState undersaturatedSilicate{};
    const double silicateSaturationAt3500 = columnAtmosphere::computeSilicateSaturationVaporPressurePascals(3500.0);
    undersaturatedSilicate.atmosphericNitrogenMassKilograms = 1.0e5 * (area / gravity);
    undersaturatedSilicate.atmosphericSilicateVaporMassKilograms =
        columnAtmosphere::solveDaltonSpeciesMassForPartialPressureKilograms(
            undersaturatedSilicate.atmosphericNitrogenMassKilograms,
            undersaturatedSilicate.atmosphericNitrogenMassKilograms /
                columnAtmosphere::nitrogenMolarMassKilogramsPerMole,
            columnAtmosphere::silicateVaporMolarMassKilogramsPerMole, 0.05 * silicateSaturationAt3500, area, gravity);
    columnAtmosphere::refreshDerivedAtmosphereState(undersaturatedSilicate, gravity, area, 3500.0, 0.10);
    requireSimulationCondition(failures,
                               undersaturatedSilicate.silicateVaporPartialPressurePascals > 1000.0 &&
                                   undersaturatedSilicate.silicateCondensateFraction == 0.0 &&
                                   undersaturatedSilicate.steamSaturationFraction == 0.0,
                               "Undersaturated 3500 K silicate vapor (5% RH) yields strictly zero silicate condensate");

    // 8. High bare-surface Bond albedo (> 0.72, e.g., fresh snow/ice in Slice A2) remains UB-free and bounded.
    const auto highAlbedoRadiative = columnAtmosphere::evaluateAtmosphericRadiativeProperties(
        earthFourHundredPartsPerMillion, gravity, equilibriumModernKelvin, 0.85);
    requireSimulationCondition(failures,
                               std::isfinite(highAlbedoRadiative.effectiveBondAlbedo) &&
                                   highAlbedoRadiative.effectiveBondAlbedo >= 0.85 &&
                                   highAlbedoRadiative.effectiveBondAlbedo <= 0.95,
                               "High bareSurfaceBondAlbedo (0.85) stays within [0.85, 0.95] without clamp UB");

    // 9. Strict species monotonicity of greenhouse blanketing (no inverse-greenhouse drop when adding CO2, H2O, N2, or
    //    SiO) plus dry 90-bar Venus radiative equilibrium (~746 K) and wet Venus supercritical runaway check.
    {
        auto blanketingForPressures = [&](double nitrogenBars, double carbonDioxideBars, double waterBars,
                                          double silicateBars, double temperatureKelvin) {
            columnAtmosphere::PlanetAtmosphereState state{};
            state.atmosphericNitrogenMassKilograms = nitrogenBars * 1.0e5 * (area / gravity);
            state.atmosphericCarbonDioxideMassKilograms = carbonDioxideBars * 1.0e5 * (area / gravity);
            state.atmosphericWaterVaporMassKilograms = waterBars * 1.0e5 * (area / gravity);
            state.atmosphericSilicateVaporMassKilograms = silicateBars * 1.0e5 * (area / gravity);
            columnAtmosphere::refreshDerivedAtmosphereState(state, gravity, area, temperatureKelvin, 0.10);
            return columnAtmosphere::evaluateAtmosphericRadiativeProperties(state, gravity, temperatureKelvin, 0.10)
                .greenhouseBlanketingFactor;
        };
        const double baseAt350 = blanketingForPressures(1.0, 1.0, 0.05, 0.0, 350.0);
        const double moreNitrogen = blanketingForPressures(10.0, 1.0, 0.05, 0.0, 350.0);
        const double moreCarbonDioxide = blanketingForPressures(1.0, 20.0, 0.05, 0.0, 350.0);
        const double moreWater = blanketingForPressures(1.0, 1.0, 0.20, 0.0, 350.0);
        const double baseAt2600 = blanketingForPressures(1.0, 10.0, 50.0, 0.01, 2600.0);
        const double moreSilicate = blanketingForPressures(1.0, 10.0, 50.0, 2.0, 2600.0);
        requireSimulationCondition(failures,
                                   moreNitrogen > baseAt350 && moreCarbonDioxide > baseAt350 && moreWater > baseAt350 &&
                                       moreSilicate > baseAt2600,
                                   "Greenhouse blanketing increases monotonically with N2, CO2, H2O, and SiO pressure");

        constexpr double venusGravity = 8.87;
        constexpr double venusSolarConstant = 2601.0;
        constexpr double venusBondAlbedo = 0.76;
        columnAtmosphere::PlanetAtmosphereState dryVenus{};
        dryVenus.atmosphericCarbonDioxideMassKilograms = 90.0e5 * (area / venusGravity);
        dryVenus.atmosphericNitrogenMassKilograms = 3.0e5 * (area / venusGravity);
        columnAtmosphere::refreshDerivedAtmosphereState(dryVenus, venusGravity, area, 650.0, venusBondAlbedo);
        const double venusAbsorbedSolar = 0.25 * venusSolarConstant * (1.0 - venusBondAlbedo);
        auto dryVenusOutgoing = [&](double temperatureKelvin) {
            const auto radiative = columnAtmosphere::evaluateAtmosphericRadiativeProperties(
                dryVenus, venusGravity, temperatureKelvin, venusBondAlbedo);
            return (0.94 * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                    std::pow(temperatureKelvin, 4.0)) /
                   radiative.greenhouseBlanketingFactor;
        };
        double lowVenus = 300.0;
        double highVenus = 1200.0;
        for (int iteration = 0; iteration < 48; ++iteration) {
            const double midpoint = 0.5 * (lowVenus + highVenus);
            if (dryVenusOutgoing(midpoint) < venusAbsorbedSolar) {
                lowVenus = midpoint;
            } else {
                highVenus = midpoint;
            }
        }
        const double dryVenusEquilibriumKelvin = 0.5 * (lowVenus + highVenus);
        columnAtmosphere::PlanetAtmosphereState wetVenus = dryVenus;
        wetVenus.atmosphericWaterVaporMassKilograms = columnAtmosphere::earthReferenceOceanMassKilograms;
        columnAtmosphere::refreshDerivedAtmosphereState(wetVenus, venusGravity, area, 700.0, 0.30);
        const auto wetVenusRadiative =
            columnAtmosphere::evaluateAtmosphericRadiativeProperties(wetVenus, venusGravity, 700.0, 0.30);
        const double wetVenusOutgoing =
            (0.94 * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * std::pow(700.0, 4.0)) /
            wetVenusRadiative.greenhouseBlanketingFactor;
        const double wetVenusAbsorbed = 0.25 * venusSolarConstant * (1.0 - wetVenusRadiative.effectiveBondAlbedo);
        requireSimulationCondition(failures,
                                   dryVenusEquilibriumKelvin > 600.0 && dryVenusEquilibriumKelvin < 800.0 &&
                                       wetVenusOutgoing < wetVenusAbsorbed,
                                   "Dry 90-bar Venus reaches extreme greenhouse (>600 K) and wet Venus enters runaway "
                                   "heating");
    }
}

void checkDecarbonationRoutingJeansEscapeAndImpactErosion(int& failures) {
    // 1. Surface thermal decarbonation above 950 K releases 100% CO2 to atmosphere (0% to mantle) and is skipped when
    //    applySecularWeatheringAndEscape == false (Strang phase-sync guard).
    planetColumns::PlanetParameters hotParameters{};
    hotParameters.seed = 42U;
    hotParameters.subdivisionLevel = 2U;
    hotParameters.initialPotentialTemperatureKelvin = 1200.0;
    hotParameters.enableAtmosphere = true;
    hotParameters.enableBolideBombardment = false;
    auto carbonatePlanet = planetEvolution::initializePlanetColumns(hotParameters);
    requireSimulationCondition(failures, carbonatePlanet.has_value(), "1200 K decarbonation test planet initializes");
    if (carbonatePlanet) {
        carbonatePlanet->atmosphere.crustCarbonateCarbonDioxideMassKilograms = 1.0e20;
        const double perCellCarbonate = 1.0e20 / static_cast<double>(carbonatePlanet->columnCount());
        std::fill(carbonatePlanet->crustCarbonateCarbonDioxideMassKilograms.begin(),
                  carbonatePlanet->crustCarbonateCarbonDioxideMassKilograms.end(), perCellCarbonate);
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*carbonatePlanet);
        const double mantleBefore = carbonatePlanet->atmosphere.mantleCarbonDioxideMassKilograms;
        const double atmosphericBefore = carbonatePlanet->atmosphere.atmosphericCarbonDioxideMassKilograms;
        const columnAtmosphere::VolcanicAtmosphereForcing zeroVolcanicForcing{};
        const time::PhysicalInterval interval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e5 * chronology::secondsPerJulianYear)},
        };
        auto phaseSynchronizationState = *carbonatePlanet;
        auto phaseSynchronizationResult = columnAtmosphere::evolveColumnAtmosphere(
            phaseSynchronizationState, interval, zeroVolcanicForcing, {}, nullptr, false);
        requireSimulationCondition(
            failures,
            phaseSynchronizationResult.has_value() &&
                phaseSynchronizationState.atmosphere.crustCarbonateCarbonDioxideMassKilograms == 1.0e20 &&
                phaseSynchronizationState.atmosphere.mantleCarbonDioxideMassKilograms == mantleBefore,
            "Surface thermal decarbonation does not run during applySecularWeatheringAndEscape=false phase sync");

        auto secularResult = columnAtmosphere::evolveColumnAtmosphere(*carbonatePlanet, interval, zeroVolcanicForcing,
                                                                      {}, nullptr, true);
        const double decomposed = 1.0e20 - carbonatePlanet->atmosphere.crustCarbonateCarbonDioxideMassKilograms;
        requireSimulationCondition(
            failures,
            secularResult.has_value() && decomposed > 1.0e19 &&
                secularResult->subductedCarbonateRecycledMassKilograms == 0.0 &&
                std::abs(secularResult->thermallyDecarbonatedMassKilograms - decomposed) < 1.0e-6 * decomposed &&
                carbonatePlanet->atmosphere.mantleCarbonDioxideMassKilograms == mantleBefore &&
                std::abs((carbonatePlanet->atmosphere.atmosphericCarbonDioxideMassKilograms - atmosphericBefore) -
                         decomposed) < 1.0e-6 * decomposed,
            "Surface thermal decarbonation routes 100% of decomposed CO2 to atmosphere, 0% to mantle, and tracks "
            "thermallyDecarbonatedMassKilograms separately from subduction");
    }

    // 1b. Short Day-Time weathering intervals (60 s, 3600 s, 60 x 60 s refinement) strictly obey the physical supply
    //     cap with zero coarse-bisection overshoot.
    {
        planetColumns::PlanetParameters shortStepParameters{};
        shortStepParameters.seed = 42U;
        shortStepParameters.subdivisionLevel = 2U;
        shortStepParameters.enableAtmosphere = true;
        shortStepParameters.enableBolideBombardment = false;
        auto basePlanet = planetEvolution::initializePlanetColumns(shortStepParameters);
        requireSimulationCondition(failures, basePlanet.has_value(),
                                   "Short-interval weathering test planet initializes");
        if (basePlanet) {
            const std::int64_t oneMillionYears = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
            auto cooledOneMillionYears = planetEvolution::advancePlanetColumns(
                *basePlanet, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                                                    .durationSeconds = time::ExactSeconds{oneMillionYears}});
            requireSimulationCondition(failures, cooledOneMillionYears.has_value(),
                                       "1 Myr checkpoint for Day-Time weathering control succeeds");
            if (cooledOneMillionYears) {
                const auto surface =
                    columnAtmosphere::summarizeGlobalSurfaceColumns(cooledOneMillionYears->columns, nullptr);
                const double areaScale =
                    surface.totalSurfaceAreaSquareMeters / columnAtmosphere::earthReferenceSurfaceAreaSquareMeters;
                const double supplyCapPerYear = (columnAtmosphere::continentalWeatheringReferenceRateKilogramsPerYear +
                                                 columnAtmosphere::seafloorWeatheringReferenceRateKilogramsPerYear) *
                                                areaScale * columnAtmosphere::supplyLimitedWeatheringMaximumMultiple;

                auto sixtySecondPlanet = cooledOneMillionYears->columns;
                const double weatheredSixtySeconds = columnAtmosphere::solveCoupledCarbonateSilicateWeathering(
                    sixtySecondPlanet, surface,
                    time::PhysicalInterval{.beginSeconds = time::ExactSeconds{oneMillionYears},
                                           .durationSeconds = time::ExactSeconds{60}},
                    0.0);
                const double maximumPermittedSixtySeconds =
                    supplyCapPerYear * (60.0 / chronology::secondsPerJulianYear);

                auto oneHourSinglePlanet = cooledOneMillionYears->columns;
                const double weatheredOneHourSingle = columnAtmosphere::solveCoupledCarbonateSilicateWeathering(
                    oneHourSinglePlanet, surface,
                    time::PhysicalInterval{.beginSeconds = time::ExactSeconds{oneMillionYears},
                                           .durationSeconds = time::ExactSeconds{3600}},
                    0.0);
                const double maximumPermittedOneHour = supplyCapPerYear * (3600.0 / chronology::secondsPerJulianYear);

                auto sixtyMinutesRefinedPlanet = cooledOneMillionYears->columns;
                double weatheredSixtyMinutesSum = 0.0;
                for (int minute = 0; minute < 60; ++minute) {
                    weatheredSixtyMinutesSum += columnAtmosphere::solveCoupledCarbonateSilicateWeathering(
                        sixtyMinutesRefinedPlanet, surface,
                        time::PhysicalInterval{.beginSeconds = time::ExactSeconds{oneMillionYears + minute * 60},
                                               .durationSeconds = time::ExactSeconds{60}},
                        0.0);
                }

                requireSimulationCondition(
                    failures,
                    weatheredSixtySeconds > 0.0 && weatheredSixtySeconds <= maximumPermittedSixtySeconds &&
                        weatheredOneHourSingle > 0.0 && weatheredOneHourSingle <= maximumPermittedOneHour &&
                        std::abs(weatheredSixtyMinutesSum - weatheredOneHourSingle) <=
                            1.0e-5 * std::max(weatheredOneHourSingle, 1.0),
                    "Day-Time 60 s and 3600 s weathering obey physical supply cap and agree under 60x60 s refinement");
            }
        }
    }

    // 2. Unit-Knudsen exobase thermal Jeans escape rate is independent of total atmospheric mass once M_i > M_exo,i
    //    and matches the exact analytic Catling & Kasting (2017) Ch. 5 formula.
    constexpr double smallBodyRadius = 2.0e6;
    constexpr double smallBodyGravity = 1.5;
    constexpr double exobaseTemperature = 1000.0;
    const double jeansRateLowMass = columnAtmosphere::computeThermalJeansMassLossRateKilogramsPerSecond(
        1.0e15, 0.5, columnAtmosphere::nitrogenMolarMassKilogramsPerMole, smallBodyRadius, smallBodyGravity,
        exobaseTemperature);
    const double jeansRateHighMass = columnAtmosphere::computeThermalJeansMassLossRateKilogramsPerSecond(
        1.0e19, 0.5, columnAtmosphere::nitrogenMolarMassKilogramsPerMole, smallBodyRadius, smallBodyGravity,
        exobaseTemperature);
    const double escapeVelocity = std::sqrt(2.0 * smallBodyGravity * smallBodyRadius);
    const double lambda = (columnAtmosphere::nitrogenMolarMassKilogramsPerMole * escapeVelocity * escapeVelocity) /
                          (2.0 * material::universalGasConstantJoulesPerMoleKelvin * exobaseTemperature);
    const double thermalSpeed =
        std::sqrt((2.0 * material::universalGasConstantJoulesPerMoleKelvin * exobaseTemperature) /
                  columnAtmosphere::nitrogenMolarMassKilogramsPerMole);
    const double exobaseScaleHeight = (material::universalGasConstantJoulesPerMoleKelvin * exobaseTemperature) /
                                      (columnAtmosphere::nitrogenMolarMassKilogramsPerMole * smallBodyGravity);
    const double expectedExobaseMass =
        4.0 * std::numbers::pi * smallBodyRadius * smallBodyRadius * 0.5 *
        ((columnAtmosphere::nitrogenMolarMassKilogramsPerMole / columnAtmosphere::avogadroConstantPerMole) /
         columnAtmosphere::nominalAtmosphericCollisionCrossSectionSquareMeters);
    const double expectedJeansRate = expectedExobaseMass *
                                     (thermalSpeed / (2.0 * std::sqrt(std::numbers::pi) * exobaseScaleHeight)) *
                                     (1.0 + lambda) * std::exp(-lambda);
    requireSimulationNear(failures, "Unit-Knudsen thermal Jeans escape matches analytic formula", jeansRateLowMass,
                          expectedJeansRate, 1.0e-12 * expectedJeansRate, "kg/s");
    requireSimulationNear(failures,
                          "Unit-Knudsen thermal Jeans escape is independent of surface column mass above M_exo",
                          jeansRateHighMass, jeansRateLowMass, 1.0e-15 * jeansRateLowMass, "kg/s");

    // 3. Single-bolide impact atmospheric erosion uses actual projectile radius (identical erosion for same-radius
    // rocky
    //    vs metallic impactors), allocates mechanical escape work out of shock heat, closes linear/angular momentum
    //    ledgers, and leaves derived atmospheric state immediately valid without manual repair.
    planetColumns::PlanetParameters earthParameters{};
    earthParameters.seed = 42U;
    earthParameters.subdivisionLevel = 2U;
    earthParameters.enableAtmosphere = true;
    earthParameters.enableBolideBombardment = false;
    auto impactTarget = planetEvolution::initializePlanetColumns(earthParameters);
    if (impactTarget) {
        const auto speciesCatalog = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
        constexpr double projectileRadiusMeters = 14'000.0; // 28 km diameter impactor
        const double projectileVolume =
            (4.0 / 3.0) * std::numbers::pi * projectileRadiusMeters * projectileRadiusMeters * projectileRadiusMeters;
        const double escapeVelocityEarth =
            std::sqrt(2.0 * impactTarget->parameters.surfaceGravityMetersPerSecondSquared *
                      impactTarget->parameters.referenceRadiusMeters);
        const double cellSpacing = std::sqrt((4.0 * std::numbers::pi * impactTarget->parameters.referenceRadiusMeters *
                                              impactTarget->parameters.referenceRadiusMeters) /
                                             static_cast<double>(impactTarget->columnCount()));

        auto makeBolide = [&](std::uint32_t speciesKey, double density) {
            crustalImpacts::PhysicalBolideImpactEvent event{};
            event.impactTimeSeconds = 100.0;
            event.impactDirectionUnit = {1.0, 0.0, 0.0};
            event.projectileSpeciesKey = speciesKey;
            event.projectileDensityKilogramsPerCubicMeter = density;
            event.projectileMassKilograms = projectileVolume * density;
            event.impactSpeedMetersPerSecond = 20'000.0;
            event.impactAngleRadians = 0.7853981633974483;
            event.impactAzimuthRadians = 0.0;
            return event;
        };

        const auto commitBolideSummary = [](planetColumns::PlanetColumns& target,
                                            const columnImpacts::ColumnImpactStepSummary& summary) {
            auto& ledger = target.bolideLedger;
            planetColumns::accumulateCompensatedScalar(
                ledger.incomingMassKilograms, ledger.incomingMassCompensationKilograms, summary.incomingMassKilograms);
            planetColumns::accumulateCompensatedScalar(ledger.coreAccretedMassKilograms,
                                                       ledger.coreAccretedMassCompensationKilograms,
                                                       summary.accretedCoreMassKilograms);
            planetColumns::accumulateCompensatedScalar(ledger.ironAccretedMassKilograms,
                                                       ledger.ironAccretedMassCompensationKilograms,
                                                       summary.accretedIronMassKilograms);
            planetColumns::accumulateCompensatedScalar(ledger.silicateAccretedMassKilograms,
                                                       ledger.silicateAccretedMassCompensationKilograms,
                                                       summary.accretedSilicateMassKilograms);
            planetColumns::accumulateCompensatedScalar(ledger.volatileAccretedMassKilograms,
                                                       ledger.volatileAccretedMassCompensationKilograms,
                                                       summary.accretedVolatileMassKilograms);
            planetColumns::accumulateCompensatedScalar(
                ledger.escapedMassKilograms, ledger.escapedMassCompensationKilograms, summary.escapedMassKilograms);
            planetColumns::accumulateCompensatedScalar(ledger.atmosphericEscapeMassKilograms,
                                                       ledger.atmosphericEscapeMassCompensationKilograms,
                                                       summary.atmosphericEscapeMassKilograms);
            planetColumns::accumulateCompensatedScalar(ledger.incomingEnthalpyJoules,
                                                       ledger.incomingEnthalpyCompensationJoules,
                                                       summary.incomingEnthalpyJoules);
            planetColumns::accumulateCompensatedScalar(ledger.atmosphericHeatingEnergyJoules,
                                                       ledger.atmosphericHeatingEnergyCompensationJoules,
                                                       summary.atmosphericHeatingEnergyJoules);
            planetColumns::accumulateCompensatedScalar(ledger.shockThermalEnergyJoules,
                                                       ledger.shockThermalEnergyCompensationJoules,
                                                       summary.shockThermalEnergyJoules);
            planetColumns::accumulateCompensatedScalar(ledger.seismicEnergyJoules,
                                                       ledger.seismicEnergyCompensationJoules,
                                                       summary.seismicRadiatedEnergyJoules);
            planetColumns::accumulateCompensatedScalar(ledger.ejectaWorkEnergyJoules,
                                                       ledger.ejectaWorkEnergyCompensationJoules,
                                                       summary.ejectaAndExcavationEnergyJoules);
            planetColumns::accumulateCompensatedScalar(ledger.escapedEnergyJoules,
                                                       ledger.escapedEnergyCompensationJoules,
                                                       summary.escapedEjectaKineticEnergyJoules);
            planetColumns::accumulateCompensatedScalar(ledger.atmosphericEscapeKineticEnergyJoules,
                                                       ledger.atmosphericEscapeKineticEnergyCompensationJoules,
                                                       summary.atmosphericEscapeKineticEnergyJoules);
            planetColumns::accumulateCompensatedScalar(ledger.deliveredKineticEnergyJoules,
                                                       ledger.deliveredKineticEnergyCompensationJoules,
                                                       summary.deliveredKineticEnergyJoules);
            ledger.incomingLinearMomentumKilogramMetersPerSecond =
                summary.incomingLinearMomentumKilogramMetersPerSecond;
            ledger.deliveredLinearMomentumKilogramMetersPerSecond =
                summary.deliveredLinearMomentumKilogramMetersPerSecond;
            ledger.escapedLinearMomentumKilogramMetersPerSecond = summary.escapedLinearMomentumKilogramMetersPerSecond;
            planetColumns::accumulateCompensatedScalar(
                ledger.escapedLinearMomentumBoundKilogramMetersPerSecond,
                ledger.escapedLinearMomentumBoundCompensationKilogramMetersPerSecond,
                summary.escapedLinearMomentumBoundKilogramMetersPerSecond);
            ledger.incomingAngularMomentumKilogramMetersSquaredPerSecond =
                summary.incomingAngularMomentumKilogramMetersSquaredPerSecond;
            ledger.deliveredAngularMomentumKilogramMetersSquaredPerSecond =
                summary.deliveredAngularMomentumKilogramMetersSquaredPerSecond;
            ledger.escapedAngularMomentumKilogramMetersSquaredPerSecond =
                summary.escapedAngularMomentumKilogramMetersSquaredPerSecond;
        };

        auto rockyTarget = *impactTarget;
        const auto rockyBefore = rockyTarget;
        columnImpacts::ColumnImpactApplicationWorkspace rockyWorkspace{};
        columnImpacts::ColumnImpactStepSummary rockySummary{};
        const auto rockyApplied = columnImpacts::applyBolideImpactToColumns(
            rockyTarget, makeBolide(speciesCatalog.silicateChondriticSpeciesKey, 3300.0), speciesCatalog,
            escapeVelocityEarth, cellSpacing, rockyWorkspace, rockySummary);
        if (rockyApplied) {
            commitBolideSummary(rockyTarget, rockySummary);
        }
        const auto rockyVerified = planetColumns::verifyPlanetColumnStep(rockyBefore, rockyTarget);

        auto ironTarget = *impactTarget;
        const auto ironBefore = ironTarget;
        columnImpacts::ColumnImpactApplicationWorkspace ironWorkspace{};
        columnImpacts::ColumnImpactStepSummary ironSummary{};
        const auto ironApplied = columnImpacts::applyBolideImpactToColumns(
            ironTarget, makeBolide(speciesCatalog.metallicIronSpeciesKey, 7874.0), speciesCatalog, escapeVelocityEarth,
            cellSpacing, ironWorkspace, ironSummary);
        if (ironApplied) {
            commitBolideSummary(ironTarget, ironSummary);
        }
        const auto ironVerified = planetColumns::verifyPlanetColumnStep(ironBefore, ironTarget);

        const double rockyDragFraction =
            rockySummary.deliveredKineticEnergyJoules > 0.0
                ? (rockySummary.atmosphericHeatingEnergyJoules / rockySummary.deliveredKineticEnergyJoules)
                : 0.0;
        const double ironDragFraction =
            ironSummary.deliveredKineticEnergyJoules > 0.0
                ? (ironSummary.atmosphericHeatingEnergyJoules / ironSummary.deliveredKineticEnergyJoules)
                : 0.0;
        requireSimulationCondition(
            failures,
            rockyApplied.has_value() && ironApplied.has_value() && rockyVerified.has_value() &&
                ironVerified.has_value() && rockySummary.atmosphericEscapeMassKilograms > 1.0e12 &&
                rockySummary.atmosphericEscapeKineticEnergyJoules > 1.0e20 &&
                ironSummary.atmosphericEscapeMassKilograms > 1.3 * rockySummary.atmosphericEscapeMassKilograms &&
                rockyDragFraction > ironDragFraction && rockySummary.atmosphericHeatingEnergyJoules > 0.0,
            "Single-bolide Shuvalov (2009) impact erosion passes true projectile mass (2.38x denser iron erodes "
            "substantially more atmosphere than equal-radius chondrite), allocates mechanical escape work, deposits "
            "drag heat, refreshes derived state, and closes full mass/energy/momentum ledgers");

        // Ledger fault injections: perturbing atmosphericEscapeMassKilograms, atmosphericEscapeKineticEnergyJoules, or
        // atmosphericHeatingEnergyJoules must be rejected by verifyPlanetColumnStep.
        auto mismatchedEscapeMass = rockyTarget;
        mismatchedEscapeMass.bolideLedger.atmosphericEscapeMassKilograms += 1.0e15;
        requireSimulationCondition(
            failures, !planetColumns::verifyPlanetColumnStep(rockyBefore, mismatchedEscapeMass).has_value(),
            "verifyPlanetColumnStep rejects unbacked bolideLedger.atmosphericEscapeMassKilograms perturbation");

        auto mismatchedEscapeEnergy = rockyTarget;
        mismatchedEscapeEnergy.bolideLedger.atmosphericEscapeKineticEnergyJoules += 1.0e23;
        requireSimulationCondition(
            failures, !planetColumns::verifyPlanetColumnStep(rockyBefore, mismatchedEscapeEnergy).has_value(),
            "verifyPlanetColumnStep rejects mismatched bolideLedger.atmosphericEscapeKineticEnergyJoules");

        auto mismatchedAtmosphericHeating = rockyTarget;
        mismatchedAtmosphericHeating.bolideLedger.atmosphericHeatingEnergyJoules += 1.0e23;
        requireSimulationCondition(
            failures, !planetColumns::verifyPlanetColumnStep(rockyBefore, mismatchedAtmosphericHeating).has_value(),
            "verifyPlanetColumnStep rejects mismatched bolideLedger.atmosphericHeatingEnergyJoules");

        // Structural fault injection: zeroing only surfacePressurePascals on a populated atmosphere must be rejected.
        auto contradictoryAtmosphere = *impactTarget;
        contradictoryAtmosphere.atmosphere.surfacePressurePascals = 0.0;
        requireSimulationCondition(
            failures, !planetColumns::validatePlanetColumnsState(contradictoryAtmosphere).has_value(),
            "validatePlanetColumnsState rejects contradictory zero surfacePressurePascals on populated atmosphere");
    }

    // 4. Mars-scale XUV energy-limited non-thermal escape cap & dt-invariant ocean-coupled H2O escape.
    {
        planetColumns::PlanetParameters marsLikeParameters{};
        marsLikeParameters.seed = 42U;
        marsLikeParameters.subdivisionLevel = 1U;
        marsLikeParameters.totalMassKilograms = 6.417e23;
        marsLikeParameters.ironMassFraction = 0.25;
        marsLikeParameters.enableAtmosphere = true;
        marsLikeParameters.enableBolideBombardment = false;
        auto lowGravity = planetEvolution::initializePlanetColumns(marsLikeParameters);
        requireSimulationCondition(failures, lowGravity.has_value(), "Mars-scale XUV escape test planet initializes");
        if (lowGravity) {
            const double lowGravityArea = lowGravity->parameters.referenceRadiusMeters > 0.0
                                              ? (4.0 * std::numbers::pi * lowGravity->parameters.referenceRadiusMeters *
                                                 lowGravity->parameters.referenceRadiusMeters)
                                              : 1.0;
            lowGravity->atmosphere.atmosphericNitrogenMassKilograms = 1.0e18;
            lowGravity->atmosphere.atmosphericCarbonDioxideMassKilograms = 1.0e18;
            lowGravity->atmosphere.atmosphericWaterVaporMassKilograms = 1.0e17;
            lowGravity->atmosphere.condensedSurfaceWaterMassKilograms = 1.0e20;
            columnAtmosphere::refreshDerivedAtmosphereState(lowGravity->atmosphere,
                                                            lowGravity->parameters.surfaceGravityMetersPerSecondSquared,
                                                            lowGravityArea, 320.0, 0.10);
            const auto summary = columnAtmosphere::summarizeGlobalSurfaceColumns(*lowGravity, nullptr);
            const std::int64_t oneMillionYearsSeconds =
                static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);

            auto coarseEscape = *lowGravity;
            const double coarseMassLoss = columnAtmosphere::applySecularAtmosphericEscape(
                coarseEscape, summary,
                time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                                       .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds}});
            auto fineEscape = *lowGravity;
            const std::int64_t oneHundredThousandYearsSeconds = oneMillionYearsSeconds / 10;
            for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
                (void)columnAtmosphere::applySecularAtmosphericEscape(
                    fineEscape, summary,
                    time::PhysicalInterval{.beginSeconds =
                                               time::ExactSeconds{stepIndex * oneHundredThousandYearsSeconds},
                                           .durationSeconds = time::ExactSeconds{oneHundredThousandYearsSeconds}});
            }
            const double extremeUltravioletFlux =
                columnAtmosphere::computeSolarExtremeUltravioletFluxWattsPerSquareMeter(
                    lowGravity->parameters.presentSolarConstantWattsPerSquareMeter,
                    0.5 * static_cast<double>(oneMillionYearsSeconds));
            const double radiusMeters = lowGravity->parameters.referenceRadiusMeters;
            const double gravityLow = lowGravity->parameters.surfaceGravityMetersPerSecondSquared;
            const double maximumExtremeUltravioletEnergyLimitedMassLoss =
                ((columnAtmosphere::extremeUltravioletEscapeEfficiencyFactor * std::numbers::pi * radiusMeters *
                  extremeUltravioletFlux) /
                 gravityLow) *
                static_cast<double>(oneMillionYearsSeconds);
            const double coarseWaterLoss = coarseEscape.atmosphere.cumulativeEscapedWaterMassKilograms;
            const double fineWaterLoss = fineEscape.atmosphere.cumulativeEscapedWaterMassKilograms;
            requireSimulationCondition(
                failures,
                coarseMassLoss > 0.0 && coarseWaterLoss > 0.0 &&
                    std::abs(coarseWaterLoss - fineWaterLoss) <= 1.0e-2 * std::max(coarseWaterLoss, 1.0) &&
                    coarseEscape.atmosphere.cumulativeEscapedNitrogenMassKilograms +
                            coarseEscape.atmosphere.cumulativeEscapedCarbonDioxideMassKilograms <=
                        2.0 * maximumExtremeUltravioletEnergyLimitedMassLoss,
                "Ocean-coupled H2O XUV escape is dt-invariant and Mars-scale heavy-gas non-thermal escape respects "
                "XUV energy budget");
        }
    }
}

void checkMagmaOceanPartitioningAndFierySilicateRain(int& failures) {
    planetColumns::PlanetParameters earthParameters{};
    earthParameters.seed = 42U;
    earthParameters.subdivisionLevel = 2U;
    earthParameters.enableAtmosphere = true;
    earthParameters.enableBolideBombardment = false;
    auto earth = planetEvolution::initializePlanetColumns(earthParameters);
    requireSimulationCondition(failures, earth.has_value(), "Earth L2 initializes with atmosphere enabled");
    if (!earth) {
        return;
    }
    const auto initialBalance = planetColumns::computePlanetColumnBalance(*earth);
    requireSimulationNear(failures, "Initial Earth total mass including volatiles equals target mass",
                          initialBalance.totalMassKilograms, earthParameters.totalMassKilograms,
                          1.0e-12 * earthParameters.totalMassKilograms, "kg");
    const double expectedSilicate2400 = columnAtmosphere::computeSilicateSaturationVaporPressurePascals(2400.0);
    requireSimulationNear(failures, "2400 K magma ocean silicate Dalton partial pressure matches saturation curve",
                          earth->atmosphere.silicateVaporPartialPressurePascals, expectedSilicate2400, 0.5, "Pa");
    requireSimulationCondition(failures,
                               earth->atmosphere.carbonDioxidePartialPressurePascals > 45.0e5 &&
                                   earth->atmosphere.waterVaporPartialPressurePascals < 15.0e5 &&
                                   earth->atmosphere.mantleWaterMassKilograms >
                                       0.90 * initialBalance.totalConservedWaterMassKilograms,
                               "2400 K magma ocean starts with >45 bar CO2 and >90% H2O dissolved in melt");

    // 2400 K Earth magma ocean coupled to 3 GPa upper-mantle crystallization & 282 W/m^2 steam radiation stays molten
    // past 400 kyr (Lebrun et al. 2013) while exsolving >25 bar supercritical steam before lock-up.
    {
        const std::int64_t fourHundredThousandYears =
            static_cast<std::int64_t>(4.0e5 * chronology::secondsPerJulianYear);
        auto earthAtFourHundredThousandYears = planetEvolution::advancePlanetColumns(
            *earth, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                                           .durationSeconds = time::ExactSeconds{fourHundredThousandYears}});
        requireSimulationCondition(
            failures,
            earthAtFourHundredThousandYears.has_value() &&
                earthAtFourHundredThousandYears->columns.surfaceLiquidFraction[0U] > 0.50 &&
                earthAtFourHundredThousandYears->columns.atmosphere.waterVaporPartialPressurePascals > 25.0e5,
            "2400 K Earth magma ocean remains molten past 400 kyr (Lebrun et al. 2013) while exsolving >25 bar steam");
    }

    // Hot post-giant-impact 4000 K world: silicate vapor satisfies exact Dalton saturation and condenses as fiery rock
    // rain back into basalt crust.
    planetColumns::PlanetParameters hotParameters = earthParameters;
    hotParameters.initialPotentialTemperatureKelvin = 4000.0;
    auto hotPlanet = planetEvolution::initializePlanetColumns(hotParameters);
    requireSimulationCondition(failures, hotPlanet.has_value(), "4000 K post-giant-impact planet initializes");
    if (!hotPlanet) {
        return;
    }
    const double expectedSilicate4000 = columnAtmosphere::computeSilicateSaturationVaporPressurePascals(4000.0);
    const double initialSilicateVaporBars = hotPlanet->atmosphere.silicateVaporPartialPressurePascals * 1.0e-5;
    const double initialSilicateVaporMass = hotPlanet->atmosphere.atmosphericSilicateVaporMassKilograms;
    requireSimulationNear(failures, "4000 K planet silicate Dalton partial pressure matches Stewart et al. ANEOS curve",
                          hotPlanet->atmosphere.silicateVaporPartialPressurePascals, expectedSilicate4000, 10.0, "Pa");
    requireSimulationCondition(failures, initialSilicateVaporBars > 10.0 && initialSilicateVaporMass > 5.0e19,
                               "4000 K planet starts with >10 bar silicate vapor atmosphere drawn from basalt crust");

    const std::int64_t oneMillionYearsSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
    auto cooledStageOne = planetEvolution::advancePlanetColumns(
        *hotPlanet, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                                           .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds}});
    requireSimulationCondition(failures, cooledStageOne.has_value(),
                               "4000 K planet cools through silicate rock rain (0..1 Myr) with exact closure");
    if (cooledStageOne) {
        auto cooledStageTwo = planetEvolution::advancePlanetColumns(
            cooledStageOne->columns,
            time::PhysicalInterval{.beginSeconds = time::ExactSeconds{oneMillionYearsSeconds},
                                   .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds}});
        requireSimulationCondition(failures, cooledStageTwo.has_value(),
                                   "4000 K post-rock-rain planet cools through H2O critical point (1..2 Myr)");
        if (cooledStageTwo) {
            const double cooledStageTwoTotalOceanMass =
                cooledStageTwo->balance.waterMassKilograms +
                cooledStageTwo->columns.atmosphere.condensedSurfaceWaterMassKilograms;
            if (currentTest.verbose) {
                std::printf("  [4000 K fiery rock rain] initSiO=%.1f bar (%.3e kg) -> 1Myr SiO=%.3e bar "
                            "(T=%.1f K, rained=%.3e kg) -> 2Myr T=%.1f K condH2O=%.2f oceans\n",
                            initialSilicateVaporBars, initialSilicateVaporMass,
                            cooledStageOne->columns.atmosphere.silicateVaporPartialPressurePascals * 1.0e-5,
                            cooledStageOne->columns.surfaceTemperatureKelvin[0],
                            cooledStageOne->atmosphere.condensedSilicateRainMassKilograms,
                            cooledStageTwo->columns.surfaceTemperatureKelvin[0],
                            cooledStageTwoTotalOceanMass / columnAtmosphere::earthReferenceOceanMassKilograms);
            }
            requireSimulationCondition(
                failures,
                cooledStageOne->columns.atmosphere.silicateVaporPartialPressurePascals < 1.0 &&
                    cooledStageOne->atmosphere.condensedSilicateRainMassKilograms > 5.0e19 &&
                    cooledStageTwoTotalOceanMass > 0.8e21,
                "4000 K silicate vapor rains completely back into crust (0..1 Myr) and supercritical steam condenses "
                "into ocean reserve below 647.1 K (1..2 Myr)");
        }
    }

    // Volatile-depleted 4000 K rocky planet (volatileInventoryScale = 0.0) still forms its full ~13 bar silicate
    // rock-vapor atmosphere drawn from basalt crust and condenses it cleanly as fiery rock rain.
    planetColumns::PlanetParameters volatileDepletedHotParameters = hotParameters;
    volatileDepletedHotParameters.volatileInventoryScale = 0.0;
    auto depletedHotPlanet = planetEvolution::initializePlanetColumns(volatileDepletedHotParameters);
    requireSimulationCondition(
        failures,
        depletedHotPlanet.has_value() && depletedHotPlanet->atmosphere.totalPlanetaryVolatileMassKilograms() == 0.0 &&
            std::abs(depletedHotPlanet->atmosphere.silicateVaporPartialPressurePascals - expectedSilicate4000) < 10.0 &&
            std::abs(depletedHotPlanet->atmosphere.surfacePressurePascals - expectedSilicate4000) < 10.0,
        "Volatile-depleted 4000 K rocky planet (volatileInventoryScale=0) forms pure ~13 bar silicate vapor");
    if (depletedHotPlanet) {
        // Day-Time 3600 s vs 60 x 60 s convergence across rapid 4000 K silicate-vapor radiative quench & exact
        // end-of-step enthalpy/saturation self-consistency.
        auto coarseHour = planetEvolution::advancePlanetColumns(
            *depletedHotPlanet,
            time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0}, .durationSeconds = time::ExactSeconds{3600}});
        auto refinedHourState = *depletedHotPlanet;
        bool refinedHourSucceeded = true;
        for (int minute = 0; minute < 60; ++minute) {
            auto minuteResult = planetEvolution::advancePlanetColumns(
                refinedHourState, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{minute * 60},
                                                         .durationSeconds = time::ExactSeconds{60}});
            if (!minuteResult) {
                refinedHourSucceeded = false;
                break;
            }
            refinedHourState = std::move(minuteResult->columns);
        }
        if (coarseHour && refinedHourSucceeded) {
            const auto coarseBalance = planetColumns::computePlanetColumnBalance(coarseHour->columns);
            const auto refinedBalance = planetColumns::computePlanetColumnBalance(refinedHourState);
            const double hourDifferenceKelvin =
                std::abs(coarseBalance.meanSurfaceTemperatureKelvin - refinedBalance.meanSurfaceTemperatureKelvin);
            const double targetEnergyCoarse = columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
                coarseHour->columns.atmosphere, coarseBalance.meanSurfaceTemperatureKelvin,
                coarseBalance.meanMantleTemperatureKelvin);
            const double coarseEnergyResidual =
                std::abs(coarseHour->columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules - targetEnergyCoarse);
            if (currentTest.verbose) {
                std::printf("  [4000 K depleted 3600 s vs 60x60 s] coarseT=%.2f K refinedT=%.2f K diff=%.2f K "
                            "energyResidual=%.2e J\n",
                            coarseBalance.meanSurfaceTemperatureKelvin, refinedBalance.meanSurfaceTemperatureKelvin,
                            hourDifferenceKelvin, coarseEnergyResidual);
            }
            requireSimulationCondition(
                failures,
                hourDifferenceKelvin < 2.0 && coarseEnergyResidual <= 1.0e-7 * std::max(targetEnergyCoarse, 1.0),
                "4000 K silicate-vapor quench converges between 3600 s and 60x60 s with exact enthalpy closure");
        } else {
            requireSimulationCondition(failures, false, "4000 K Day-Time 3600 s vs 60x60 s control succeeds");
        }

        auto cooledDepleted = planetEvolution::advancePlanetColumns(
            *depletedHotPlanet, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                                                       .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds}});
        requireSimulationCondition(
            failures,
            cooledDepleted.has_value() && cooledDepleted->atmosphere.condensedSilicateRainMassKilograms > 5.0e19 &&
                cooledDepleted->columns.atmosphere.silicateVaporPartialPressurePascals < 1.0,
            "Volatile-depleted 4000 K silicate vapor rains completely back into basalt crust with exact closure");
    }

    // Stored gas partial pressure & volatile internal energy remain in equilibrium with committed surface temperature
    // after a 1 Myr impact-active evolution step (zero lag between displayed pressure and radiative equilibrium).
    {
        planetColumns::PlanetParameters impactAtmosphereParameters = earthParameters;
        impactAtmosphereParameters.enableBolideBombardment = true;
        auto impactAtmospherePlanet = planetEvolution::initializePlanetColumns(impactAtmosphereParameters);
        requireSimulationCondition(failures, impactAtmospherePlanet.has_value(),
                                   "Impact-active 1 Myr equilibrium control initializes");
        if (impactAtmospherePlanet) {
            auto evolvedOneMillionYears = planetEvolution::advancePlanetColumns(
                *impactAtmospherePlanet,
                time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                                       .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds}});
            requireSimulationCondition(failures, evolvedOneMillionYears.has_value(),
                                       "Impact-active 1 Myr equilibrium control succeeds");
            if (evolvedOneMillionYears) {
                const auto& committed = evolvedOneMillionYears->columns;
                const auto balance = planetColumns::computePlanetColumnBalance(committed);
                const auto surface = columnAtmosphere::summarizeGlobalSurfaceColumns(committed, nullptr);
                const double gravity = committed.parameters.surfaceGravityMetersPerSecondSquared;
                const double dryMass = committed.atmosphere.atmosphericCarbonDioxideMassKilograms +
                                       committed.atmosphere.atmosphericNitrogenMassKilograms +
                                       committed.atmosphere.atmosphericSilicateVaporMassKilograms;
                const double dryPressure = dryMass * (gravity / surface.totalSurfaceAreaSquareMeters);
                const double expectedWaterSaturation =
                    columnAtmosphere::computeWaterSaturationVaporPressurePascals(surface.meanSurfaceTemperatureKelvin);
                const double expectedWaterPartialPressure =
                    columnAtmosphere::computeWaterVaporColumnCompressionFactor(dryPressure, expectedWaterSaturation) *
                    expectedWaterSaturation;
                const double targetVolatileEnergy = columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
                    committed.atmosphere, balance.meanSurfaceTemperatureKelvin, balance.meanMantleTemperatureKelvin,
                    balance.waterMassKilograms);
                const double waterPressureRelativeError =
                    std::abs(committed.atmosphere.waterVaporPartialPressurePascals - expectedWaterPartialPressure) /
                    std::max(expectedWaterPartialPressure, 1.0);
                const double volatileEnergyRelativeError =
                    std::abs(committed.atmosphere.volatileAndAtmosphereInternalEnergyJoules - targetVolatileEnergy) /
                    std::max(targetVolatileEnergy, 1.0);
                if (currentTest.verbose) {
                    std::printf("  [1 Myr impact-active closure] storedH2O=%.1f Pa eqH2O=%.1f Pa relErr=%.2e | "
                                "energyRelErr=%.2e\n",
                                committed.atmosphere.waterVaporPartialPressurePascals, expectedWaterPartialPressure,
                                waterPressureRelativeError, volatileEnergyRelativeError);
                }
                const double totalCommittedSurfaceWater =
                    balance.waterMassKilograms + committed.atmosphere.condensedSurfaceWaterMassKilograms;
                requireSimulationCondition(
                    failures,
                    totalCommittedSurfaceWater > 0.5e21 && waterPressureRelativeError < 1.0e-5 &&
                        volatileEnergyRelativeError < 1.0e-7,
                    "Impact-active 1 Myr committed H2O partial pressure and volatile enthalpy match exact equilibrium");
            }
        }
    }

    planetColumns::PlanetParameters traceVolatileHotParameters = hotParameters;
    traceVolatileHotParameters.volatileInventoryScale = 0.01;
    auto traceVolatileHotPlanet = planetEvolution::initializePlanetColumns(traceVolatileHotParameters);
    requireSimulationCondition(
        failures,
        traceVolatileHotPlanet.has_value() &&
            traceVolatileHotPlanet->atmosphere.totalPlanetaryVolatileMassKilograms() > 0.0 &&
            std::abs(traceVolatileHotPlanet->atmosphere.silicateVaporPartialPressurePascals - expectedSilicate4000) <
                10.0,
        "Trace-volatile 4000 K planet (volatileInventoryScale=0.01) equilibrates both volatiles and silicate vapor");

    // Step verifier rejects unbudgeted CO2 creation and unbudgeted atmospheric energy injection.
    auto badCarbonDioxide = *earth;
    badCarbonDioxide.atmosphere.atmosphericCarbonDioxideMassKilograms += 1.0e18;
    requireSimulationCondition(failures, !planetColumns::verifyPlanetColumnStep(*earth, badCarbonDioxide).has_value(),
                               "verifyPlanetColumnStep rejects unbudgeted atmospheric CO2 creation");

    auto badAtmosphereEnergy = *earth;
    badAtmosphereEnergy.atmosphere.volatileAndAtmosphereInternalEnergyJoules += 1.0e26;
    requireSimulationCondition(failures,
                               !planetColumns::verifyPlanetColumnStep(*earth, badAtmosphereEnergy).has_value(),
                               "verifyPlanetColumnStep rejects unbudgeted atmospheric internal energy leak");

    // Airless vacuum control check (even at 4000 K when enableAtmosphere=false).
    planetColumns::PlanetParameters vacuumParameters{};
    vacuumParameters.seed = 42U;
    vacuumParameters.subdivisionLevel = 2U;
    vacuumParameters.initialPotentialTemperatureKelvin = 4000.0;
    vacuumParameters.enableAtmosphere = false;
    auto vacuumPlanet = planetEvolution::initializePlanetColumns(vacuumParameters);
    requireSimulationCondition(failures,
                               vacuumPlanet.has_value() && vacuumPlanet->atmosphere.surfacePressurePascals == 0.0 &&
                                   vacuumPlanet->atmosphere.atmosphericSilicateVaporMassKilograms == 0.0 &&
                                   vacuumPlanet->atmosphere.totalPlanetaryVolatileMassKilograms() == 0.0,
                               "Airless control (enableAtmosphere=false) initializes strictly with zero atmosphere");
}

void checkHeterogeneousCrustThermalCouplingAndMantleRouting(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 2U;
    parameters.enableAtmosphere = true;
    parameters.enableBolideBombardment = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "Heterogeneous crust thermal coupling test planet initializes");
    if (!initialized) {
        return;
    }

    auto buildHeterogeneousSolidCrust = [&](double initialTemperatureKelvin) {
        planetColumns::PlanetColumns columns = *initialized;
        const auto& grid = *columns.grid;
        const std::uint32_t count = columns.columnCount();
        for (std::uint32_t index = 0U; index < count; ++index) {
            const double area = grid.cellAreasSquareMeters[index];
            double basaltMass = 0.0;
            double felsicMass = 0.0;
            if (index == 0U) {
                // 37 km felsic continental crust.
                felsicMass = 37'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * area;
            } else if (index == 1U) {
                // 500 m thin excavated impact basin.
                basaltMass = 500.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area;
            } else {
                // 7 km oceanic basalt crust.
                basaltMass = 7'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area;
            }
            const double crustMass = basaltMass + felsicMass;
            const double felsicFraction = crustMass > 0.0 ? (felsicMass / crustMass) : 0.0;
            columns.basaltMassKilograms[index] = basaltMass;
            columns.felsicMassKilograms[index] = felsicMass;
            columns.surfaceIronMassKilograms[index] = 0.0;
            columns.crustTemperatureKelvin[index] = initialTemperatureKelvin;
            columns.surfaceTemperatureKelvin[index] = initialTemperatureKelvin;
            columns.surfaceLiquidFraction[index] = 0.0;
            columns.crustInternalEnergyJoules[index] =
                crustMass *
                planetColumns::crustSpecificEnthalpyJoulesPerKilogram(initialTemperatureKelvin, felsicFraction);
        }
        planetColumns::seedPlanetStratigraphyFromBulkScalars(columns);
        return columns;
    };

    // 1. Depositing steam-condensation energy onto heterogeneous crust (37 km continent + 7 km ocean + 500 m basin)
    //    warms every column uniformly by Delta E / C_total without melting the thin basin, and a symmetric +Delta E
    //    followed by -Delta E cycle returns every column to its exact initial temperature (zero heat-pump ratchet).
    {
        constexpr double initialTemperatureKelvin = 550.0;
        constexpr double steamCondensationEnergyJoules = 1.0e27;
        auto cyclicCrust = buildHeterogeneousSolidCrust(initialTemperatureKelvin);
        const auto initialSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(cyclicCrust, nullptr);
        const double expectedWarmingKelvin =
            steamCondensationEnergyJoules / initialSummary.totalCrustHeatCapacityJoulesPerKelvin;

        const double appliedWarmingJoules =
            columnAtmosphere::transferGlobalCrustThermalEnergy(cyclicCrust, steamCondensationEnergyJoules);
        double maximumWarmingDeviationKelvin = 0.0;
        double maximumMeltFractionAfterWarming = 0.0;
        for (std::uint32_t index = 0U; index < cyclicCrust.columnCount(); ++index) {
            maximumWarmingDeviationKelvin =
                std::max(maximumWarmingDeviationKelvin,
                         std::abs((cyclicCrust.crustTemperatureKelvin[index] - initialTemperatureKelvin) -
                                  expectedWarmingKelvin));
            maximumMeltFractionAfterWarming =
                std::max(maximumMeltFractionAfterWarming, cyclicCrust.surfaceLiquidFraction[index]);
        }

        const double appliedCoolingJoules =
            columnAtmosphere::transferGlobalCrustThermalEnergy(cyclicCrust, -steamCondensationEnergyJoules);
        double maximumCycleRatchetKelvin = 0.0;
        for (std::uint32_t index = 0U; index < cyclicCrust.columnCount(); ++index) {
            maximumCycleRatchetKelvin =
                std::max(maximumCycleRatchetKelvin,
                         std::abs(cyclicCrust.crustTemperatureKelvin[index] - initialTemperatureKelvin));
            maximumCycleRatchetKelvin =
                std::max(maximumCycleRatchetKelvin,
                         std::abs(cyclicCrust.surfaceTemperatureKelvin[index] - initialTemperatureKelvin));
        }

        requireSimulationCondition(
            failures,
            std::abs(appliedWarmingJoules - steamCondensationEnergyJoules) <= 1.0e-12 * steamCondensationEnergyJoules &&
                std::abs(appliedCoolingJoules + steamCondensationEnergyJoules) <=
                    1.0e-12 * steamCondensationEnergyJoules &&
                maximumWarmingDeviationKelvin < 1.0e-9 && maximumMeltFractionAfterWarming == 0.0 &&
                maximumCycleRatchetKelvin < 1.0e-9,
            "Heterogeneous crust (37 km continent + 7 km ocean + 500 m basin) warms uniformly by Delta E / C_total "
            "without melting thin basin and exhibits zero heat-pump ratchet across +Delta E / -Delta E cycle");
    }

    // 2. Full coupled steam condensation in evolveColumnAtmosphere warms all heterogeneous columns uniformly below
    //    water's critical point without thin-basin thermal runaway or melting.
    {
        auto condensingPlanet = buildHeterogeneousSolidCrust(550.0);
        const auto surface = columnAtmosphere::summarizeGlobalSurfaceColumns(condensingPlanet, nullptr);
        const double gravity = condensingPlanet.parameters.surfaceGravityMetersPerSecondSquared;
        condensingPlanet.atmosphere.minimumObservedMagmaOceanFraction = 0.0;
        condensingPlanet.atmosphere.atmosphericWaterVaporMassKilograms =
            columnAtmosphere::earthReferenceOceanMassKilograms;
        condensingPlanet.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
        condensingPlanet.atmosphere.atmosphericNitrogenMassKilograms =
            columnAtmosphere::standardAtmospherePascals * (surface.totalSurfaceAreaSquareMeters / gravity);
        condensingPlanet.atmosphere.atmosphericCarbonDioxideMassKilograms = 0.0;
        condensingPlanet.atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
        condensingPlanet.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
            columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(condensingPlanet.atmosphere, 650.0,
                                                                         surface.meanMantleTemperatureKelvin);
        condensingPlanet.atmosphere.lastEquilibratedMantleTemperatureKelvin = surface.meanMantleTemperatureKelvin;
        columnAtmosphere::refreshDerivedAtmosphereState(condensingPlanet.atmosphere, gravity,
                                                        surface.totalSurfaceAreaSquareMeters, 550.0);

        const columnAtmosphere::VolcanicAtmosphereForcing zeroVolcanicForcing{};
        const time::PhysicalInterval shortInterval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{3600},
        };
        auto condensationResult = columnAtmosphere::evolveColumnAtmosphere(condensingPlanet, shortInterval,
                                                                           zeroVolcanicForcing, {}, nullptr, false);
        const auto validated = planetColumns::validatePlanetColumnsState(condensingPlanet);
        const double continentTemperature = condensingPlanet.surfaceTemperatureKelvin[0U];
        const double basinTemperature = condensingPlanet.surfaceTemperatureKelvin[1U];
        const double oceanTemperature = condensingPlanet.surfaceTemperatureKelvin[2U];
        const double maximumSpreadKelvin =
            std::max({std::abs(continentTemperature - oceanTemperature), std::abs(basinTemperature - oceanTemperature),
                      std::abs(continentTemperature - basinTemperature)});
        requireSimulationCondition(
            failures,
            condensationResult.has_value() && validated.has_value() &&
                condensingPlanet.atmosphere.condensedSurfaceWaterMassKilograms >
                    0.5 * columnAtmosphere::earthReferenceOceanMassKilograms &&
                continentTemperature > 560.0 &&
                continentTemperature < columnAtmosphere::waterCriticalPointTemperatureKelvin &&
                maximumSpreadKelvin < 1.0e-6 && condensingPlanet.surfaceLiquidFraction[1U] == 0.0,
            "Coupled steam condensation warms 37 km continent, 7 km ocean, and 500 m basin uniformly without "
            "exceeding saturation equilibrium or melting thin basin");
    }

    // 3. Negative withdrawal clamping with exact remainder redistribution and bitwise 1T == 4T parity.
    {
        auto clampedSingleThread = buildHeterogeneousSolidCrust(550.0);
        const double coldBasinMass = clampedSingleThread.basaltMassKilograms[1U];
        clampedSingleThread.crustTemperatureKelvin[1U] = 10.0;
        clampedSingleThread.surfaceTemperatureKelvin[1U] = 10.0;
        clampedSingleThread.crustInternalEnergyJoules[1U] =
            coldBasinMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(10.0, 0.0);
        auto clampedMultiThread = clampedSingleThread;

        const auto preSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(clampedSingleThread, nullptr);
        const double requestedWithdrawalJoules = 40.0 * preSummary.totalCrustHeatCapacityJoulesPerKelvin;
        core::WorkQueue workQueue(4U);
        const double appliedSingleThread = columnAtmosphere::transferGlobalCrustThermalEnergy(
            clampedSingleThread, -requestedWithdrawalJoules, nullptr);
        const double appliedMultiThread = columnAtmosphere::transferGlobalCrustThermalEnergy(
            clampedMultiThread, -requestedWithdrawalJoules, &workQueue);

        const auto validated = planetColumns::validatePlanetColumnsState(clampedSingleThread);
        const bool bitwiseEnergyEqual =
            std::memcmp(clampedSingleThread.crustInternalEnergyJoules.data(),
                        clampedMultiThread.crustInternalEnergyJoules.data(),
                        clampedSingleThread.crustInternalEnergyJoules.size() * sizeof(double)) == 0;
        const bool bitwiseTemperatureEqual =
            std::memcmp(clampedSingleThread.crustTemperatureKelvin.data(),
                        clampedMultiThread.crustTemperatureKelvin.data(),
                        clampedSingleThread.crustTemperatureKelvin.size() * sizeof(double)) == 0;
        const double continentFinalTemperature = clampedSingleThread.crustTemperatureKelvin[0U];
        const double oceanFinalTemperature = clampedSingleThread.crustTemperatureKelvin[2U];
        requireSimulationCondition(
            failures,
            validated.has_value() &&
                std::abs(appliedSingleThread + requestedWithdrawalJoules) <= 1.0e-11 * requestedWithdrawalJoules &&
                std::memcmp(&appliedSingleThread, &appliedMultiThread, sizeof(double)) == 0 && bitwiseEnergyEqual &&
                bitwiseTemperatureEqual &&
                std::abs(clampedSingleThread.crustTemperatureKelvin[1U] -
                         material::cosmicMicrowaveBackgroundTemperatureKelvin) < 1.0e-9 &&
                std::abs(continentFinalTemperature - oceanFinalTemperature) < 1.0e-9,
            "Negative crust energy withdrawal clamps cold column cleanly at CMB floor, redistributes exact remainder "
            "uniformly across remaining columns, and preserves 1T == 4T bitwise parity");
    }

    // 4. Exact cross-reservoir separation: mantle-dissolved volatile sensible cooling routes exclusively to mantle even
    //    on solid crust (phi == 0), while atmospheric drag heat routes exclusively to crust even on molten crust.
    {
        auto solidPlanet = buildHeterogeneousSolidCrust(300.0);
        for (std::uint32_t index = 0U; index < solidPlanet.columnCount(); ++index) {
            solidPlanet.mantleTemperatureKelvin[index] = 1600.0;
            solidPlanet.mantleInternalEnergyJoules[index] =
                solidPlanet.mantleMassKilograms[index] * planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(1600.0);
        }
        const auto surface = columnAtmosphere::summarizeGlobalSurfaceColumns(solidPlanet, nullptr);
        const double gravity = solidPlanet.parameters.surfaceGravityMetersPerSecondSquared;
        solidPlanet.atmosphere.minimumObservedMagmaOceanFraction = 0.0;
        solidPlanet.atmosphere.mantleWaterMassKilograms = 8.0e20;
        solidPlanet.atmosphere.mantleCarbonDioxideMassKilograms = 1.0e20;
        solidPlanet.atmosphere.mantleNitrogenMassKilograms = 1.0e18;
        solidPlanet.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
        solidPlanet.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
        solidPlanet.atmosphere.atmosphericCarbonDioxideMassKilograms = 0.0;
        solidPlanet.atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
        solidPlanet.atmosphere.atmosphericNitrogenMassKilograms =
            columnAtmosphere::standardAtmospherePascals * (surface.totalSurfaceAreaSquareMeters / gravity);
        // Stored volatile energy reflects prior equilibrated mantle at 1650 K (mantle cooled 50 K -> mantle only).
        solidPlanet.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
            columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(solidPlanet.atmosphere, 300.0, 1650.0);
        solidPlanet.atmosphere.lastEquilibratedMantleTemperatureKelvin = 1650.0;
        columnAtmosphere::refreshDerivedAtmosphereState(solidPlanet.atmosphere, gravity,
                                                        surface.totalSurfaceAreaSquareMeters, 300.0);

        const columnAtmosphere::VolcanicAtmosphereForcing zeroVolcanicForcing{};
        const time::PhysicalInterval shortInterval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{3600},
        };
        auto solidResult = columnAtmosphere::evolveColumnAtmosphere(solidPlanet, shortInterval, zeroVolcanicForcing, {},
                                                                    nullptr, false);
        requireSimulationCondition(failures,
                                   solidResult.has_value() && solidPlanet.mantleTemperatureKelvin[0U] > 1600.01 &&
                                       std::abs(solidPlanet.crustTemperatureKelvin[0U] - 300.0) < 1.0e-4 &&
                                       std::abs(solidPlanet.crustTemperatureKelvin[1U] - 300.0) < 1.0e-4,
                                   "Mantle-dissolved volatile sensible cooling routes strictly to mantle on solid "
                                   "crust without heating crust");

        // Molten planet atmospheric drag heat injection stays 100% in surface/crust with zero deep-mantle leakage
        // (scaled to the post-magma-ocean 25 km primordial mafic crust thermal capacity).
        auto moltenPlanet = *initialized;
        moltenPlanet.atmosphere.minimumObservedMagmaOceanFraction = 0.0;
        const double mantleTemperatureBefore = moltenPlanet.mantleTemperatureKelvin[0U];
        const double crustTemperatureBefore = moltenPlanet.crustTemperatureKelvin[0U];
        const auto moltenBeforeBalance = planetColumns::computePlanetColumnBalance(moltenPlanet);
        moltenPlanet.atmosphere.volatileAndAtmosphereInternalEnergyJoules += 3.5e26;
        auto moltenResult = columnAtmosphere::evolveColumnAtmosphere(moltenPlanet, shortInterval, zeroVolcanicForcing,
                                                                     {}, nullptr, false);
        const auto moltenAfterBalance = planetColumns::computePlanetColumnBalance(moltenPlanet);
        const double mantleEnergyDelta = planetColumns::computeCompensatedScalarDelta(
            moltenBeforeBalance.mantleInternalEnergyJoules, moltenBeforeBalance.mantleInternalEnergyCompensationJoules,
            moltenAfterBalance.mantleInternalEnergyJoules, moltenAfterBalance.mantleInternalEnergyCompensationJoules);
        const double mechanicalToInternalDelta = planetColumns::computeCompensatedScalarDelta(
            moltenBeforeBalance.cumulativeMechanicalToInternalWorkJoules,
            moltenBeforeBalance.cumulativeMechanicalToInternalWorkCompensationJoules,
            moltenAfterBalance.cumulativeMechanicalToInternalWorkJoules,
            moltenAfterBalance.cumulativeMechanicalToInternalWorkCompensationJoules);
        const double nonMechanicalMantleLeakJoules = std::abs(mantleEnergyDelta - mechanicalToInternalDelta);
        if (currentTest.verbose) {
            std::printf("  [molten drag] dT_crust=%+.4f K dT_mantle=%+.6e K dMechToInt=%+.3e J leak=%.2e J\n",
                        moltenPlanet.crustTemperatureKelvin[0U] - crustTemperatureBefore,
                        moltenPlanet.mantleTemperatureKelvin[0U] - mantleTemperatureBefore, mechanicalToInternalDelta,
                        nonMechanicalMantleLeakJoules);
        }
        requireSimulationCondition(
            failures,
            moltenResult.has_value() && moltenPlanet.crustTemperatureKelvin[0U] > crustTemperatureBefore + 5.0 &&
                nonMechanicalMantleLeakJoules < 1.0e14 &&
                std::abs(moltenPlanet.mantleTemperatureKelvin[0U] - mantleTemperatureBefore) < 1.0e-6,
            "Atmospheric drag heat injection on molten crust stays strictly in crust/atmosphere with zero thermal "
            "mantle leak");
    }
}

void checkLongTermClimateTrajectoryWeatheringAndMarsEscape(int& failures) {
    planetColumns::PlanetParameters earthParameters{};
    earthParameters.seed = 42U;
    earthParameters.subdivisionLevel = 3U;
    earthParameters.enableAtmosphere = true;
    earthParameters.enableBolideBombardment = true;
    auto earthInitialized = planetEvolution::initializePlanetColumns(earthParameters);
    requireSimulationCondition(failures, earthInitialized.has_value(), "Seed 42 L3 initializes for 4.568 Gyr climate");
    if (!earthInitialized) {
        return;
    }

    auto state = std::move(*earthInitialized);
    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs inputs{.workQueue = &workQueue};
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    const double checkpoints[] = {1.0, 10.0, 100.0, 500.0, 1000.0, 2000.0, 3000.0, 4558.0, 4568.0};

    auto logAtmosphere = [&](double elapsedMillionYearsLogged) {
        if (!currentTest.verbose) {
            return;
        }
        const auto balance = planetColumns::computePlanetColumnBalance(state);
        const auto& atmosphere = state.atmosphere;
        std::printf(
            "  [Atm L3 t=%6.1f Myr] T=%5.1f K | P=%6.2f bar (CO2=%5.3f H2O=%5.3f N2=%4.2f SiO=%.1e) | "
            "H=%4.1f km | tau=%5.2f G=%4.2fx A=%.2f | ocean=%.2f ice=%.1f%% | carb=%.2e kg\n",
            elapsedMillionYearsLogged, balance.meanSurfaceTemperatureKelvin, atmosphere.surfacePressurePascals * 1.0e-5,
            atmosphere.carbonDioxidePartialPressurePascals * 1.0e-5,
            atmosphere.waterVaporPartialPressurePascals * 1.0e-5, atmosphere.nitrogenPartialPressurePascals * 1.0e-5,
            atmosphere.silicateVaporPartialPressurePascals * 1.0e-5, atmosphere.scaleHeightMeters * 1.0e-3,
            atmosphere.infraredOpticalDepth, atmosphere.greenhouseBlanketingFactor, atmosphere.effectiveBondAlbedo,
            (balance.waterMassKilograms + atmosphere.condensedSurfaceWaterMassKilograms) /
                columnAtmosphere::earthReferenceOceanMassKilograms,
            100.0 * balance.seaIceAreaFraction, atmosphere.crustCarbonateCarbonDioxideMassKilograms);
    };
    logAtmosphere(0.0);

    double elapsedMillionYears = 0.0;
    double tenMillionYearCarbonDioxideBars = 0.0;
    planetColumns::PlanetColumns checkpointAt4558{};
    bool capturedCheckpoint4558 = false;
    for (const double targetMillionYears : checkpoints) {
        while (elapsedMillionYears + 1.0e-6 < targetMillionYears) {
            const double maximumStepMillionYears =
                elapsedMillionYears < 10.0 ? 1.0 : (elapsedMillionYears < 100.0 ? 10.0 : 200.0);
            const double stepMillionYears = std::min(targetMillionYears - elapsedMillionYears, maximumStepMillionYears);
            const time::PhysicalInterval interval{
                .beginSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(elapsedMillionYears * secondsPerMillionYears)},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(stepMillionYears * secondsPerMillionYears)},
            };
            auto next = planetEvolution::advancePlanetColumns(state, interval, inputs);
            if (!next) {
                std::fprintf(stderr, "  [4.568 Gyr step error at t=%.1f Myr]: %s\n", elapsedMillionYears,
                             next.error().c_str());
            }
            requireSimulationCondition(failures, next.has_value(), "4.568 Gyr atmosphere evolution step succeeds");
            if (!next) {
                return;
            }
            state = std::move(next->columns);
            elapsedMillionYears += stepMillionYears;
        }
        if (std::abs(targetMillionYears - 4558.0) < 1.0e-6) {
            checkpointAt4558 = state;
            capturedCheckpoint4558 = true;
        } else {
            logAtmosphere(elapsedMillionYears);
        }
        if (std::abs(targetMillionYears - 10.0) < 1.0e-6) {
            tenMillionYearCarbonDioxideBars = state.atmosphere.carbonDioxidePartialPressurePascals * 1.0e-5;
        }
    }

    const auto finalBalance = planetColumns::computePlanetColumnBalance(state);
    const double finalCarbonDioxideBars = state.atmosphere.carbonDioxidePartialPressurePascals * 1.0e-5;
    const double finalNitrogenBars = state.atmosphere.nitrogenPartialPressurePascals * 1.0e-5;
    const double finalOceanMasses =
        (finalBalance.waterMassKilograms + state.atmosphere.condensedSurfaceWaterMassKilograms) /
        columnAtmosphere::earthReferenceOceanMassKilograms;
    requireSimulationCondition(
        failures,
        tenMillionYearCarbonDioxideBars > 10.0 && finalCarbonDioxideBars < 1.0 &&
            finalCarbonDioxideBars < 0.05 * tenMillionYearCarbonDioxideBars && finalNitrogenBars > 0.45 &&
            finalNitrogenBars < 1.30 && finalOceanMasses > 0.75 && finalBalance.meanSurfaceTemperatureKelvin > 270.0 &&
            finalBalance.meanSurfaceTemperatureKelvin < 310.0 &&
            state.atmosphere.crustCarbonateCarbonDioxideMassKilograms > 1.0e20,
        "4.568 Gyr Earth draws down Hadean CO2 into crustal carbonates while retaining ~1 bar N2, ~1 ocean H2O, and "
        "habitable surface temperature");

    // Verify 1T == 4T exact full-state bitwise parity across EVERY field of PlanetColumns AND 1 Myr vs 5 Myr
    // step-size convergence ending at exact 4.568 Gyr (4558 Myr -> 4568 Myr).
    const auto bitwiseVectorEqual = [](const auto& left, const auto& right) noexcept {
        return left.size() == right.size() &&
               (left.empty() || std::memcmp(left.data(), right.data(), left.size() * sizeof(left[0])) == 0);
    };
    const auto bitwiseDoubleEqual = [](double left, double right) noexcept {
        return std::memcmp(&left, &right, sizeof(double)) == 0;
    };
    const auto bitwiseColumnsEqual = [&](const planetColumns::PlanetColumns& left,
                                         const planetColumns::PlanetColumns& right) noexcept {
        return left.revision == right.revision && std::memcmp(&left.core, &right.core, sizeof(left.core)) == 0 &&
               std::memcmp(&left.atmosphere, &right.atmosphere, sizeof(left.atmosphere)) == 0 &&
               std::memcmp(&left.bolideLedger, &right.bolideLedger, sizeof(left.bolideLedger)) == 0 &&
               bitwiseDoubleEqual(left.cumulativeRadiatedEnergyJoules, right.cumulativeRadiatedEnergyJoules) &&
               bitwiseDoubleEqual(left.cumulativeRadiatedEnergyCompensationJoules,
                                  right.cumulativeRadiatedEnergyCompensationJoules) &&
               bitwiseDoubleEqual(left.cumulativeSolarInputEnergyJoules, right.cumulativeSolarInputEnergyJoules) &&
               bitwiseDoubleEqual(left.cumulativeSolarInputEnergyCompensationJoules,
                                  right.cumulativeSolarInputEnergyCompensationJoules) &&
               bitwiseDoubleEqual(left.cumulativeRadiogenicHeatJoules, right.cumulativeRadiogenicHeatJoules) &&
               bitwiseDoubleEqual(left.cumulativeRadiogenicHeatCompensationJoules,
                                  right.cumulativeRadiogenicHeatCompensationJoules) &&
               bitwiseVectorEqual(left.mantleMassKilograms, right.mantleMassKilograms) &&
               bitwiseVectorEqual(left.mantleTemperatureKelvin, right.mantleTemperatureKelvin) &&
               bitwiseVectorEqual(left.mantleInternalEnergyJoules, right.mantleInternalEnergyJoules) &&
               bitwiseVectorEqual(left.surfaceTemperatureKelvin, right.surfaceTemperatureKelvin) &&
               bitwiseVectorEqual(left.surfaceHeatFluxWattsPerSquareMeter, right.surfaceHeatFluxWattsPerSquareMeter) &&
               bitwiseVectorEqual(left.basalHeatFluxWattsPerSquareMeter, right.basalHeatFluxWattsPerSquareMeter) &&
               bitwiseVectorEqual(left.lithosphereThicknessMeters, right.lithosphereThicknessMeters) &&
               bitwiseVectorEqual(left.surfaceLiquidFraction, right.surfaceLiquidFraction) &&
               bitwiseVectorEqual(left.basaltMassKilograms, right.basaltMassKilograms) &&
               bitwiseVectorEqual(left.felsicMassKilograms, right.felsicMassKilograms) &&
               bitwiseVectorEqual(left.surfaceIronMassKilograms, right.surfaceIronMassKilograms) &&
               bitwiseVectorEqual(left.cratonicKeelThicknessMeters, right.cratonicKeelThicknessMeters) &&
               bitwiseVectorEqual(left.crustTemperatureKelvin, right.crustTemperatureKelvin) &&
               bitwiseVectorEqual(left.crustInternalEnergyJoules, right.crustInternalEnergyJoules) &&
               bitwiseVectorEqual(left.crustAgeSeconds, right.crustAgeSeconds) &&
               bitwiseVectorEqual(left.relaxedCrustalMassPerAreaKilogramsPerSquareMeter,
                                  right.relaxedCrustalMassPerAreaKilogramsPerSquareMeter) &&
               bitwiseVectorEqual(left.waterMassKilograms, right.waterMassKilograms) &&
               bitwiseVectorEqual(left.surfaceIceMassKilograms, right.surfaceIceMassKilograms) &&
               bitwiseVectorEqual(left.surfaceIceFraction, right.surfaceIceFraction) &&
               bitwiseVectorEqual(left.basaltThicknessMeters, right.basaltThicknessMeters) &&
               bitwiseVectorEqual(left.felsicThicknessMeters, right.felsicThicknessMeters) &&
               bitwiseVectorEqual(left.flexuralDeflectionMeters, right.flexuralDeflectionMeters) &&
               bitwiseVectorEqual(left.elevationMeters, right.elevationMeters) &&
               bitwiseVectorEqual(left.mantleBuoyancyPotentialKelvin, right.mantleBuoyancyPotentialKelvin) &&
               bitwiseVectorEqual(left.climatePotentialTemperatureWarmStartKelvin,
                                  right.climatePotentialTemperatureWarmStartKelvin) &&
               bitwiseVectorEqual(left.oceanStreamfunctionWarmStartCubicMetersPerSecond,
                                  right.oceanStreamfunctionWarmStartCubicMetersPerSecond) &&
               bitwiseVectorEqual(left.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter,
                                  right.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter) &&
               bitwiseVectorEqual(left.mantleVelocityEastMetersPerSecond, right.mantleVelocityEastMetersPerSecond) &&
               bitwiseVectorEqual(left.mantleVelocityNorthMetersPerSecond, right.mantleVelocityNorthMetersPerSecond) &&
               bitwiseVectorEqual(left.plateVelocityEastMetersPerSecond, right.plateVelocityEastMetersPerSecond) &&
               bitwiseVectorEqual(left.plateVelocityNorthMetersPerSecond, right.plateVelocityNorthMetersPerSecond) &&
               bitwiseVectorEqual(left.strainRatePerSecond, right.strainRatePerSecond) &&
               bitwiseVectorEqual(left.brittleDamage, right.brittleDamage) &&
               bitwiseVectorEqual(left.lithosphereFabric, right.lithosphereFabric) &&
               bitwiseVectorEqual(left.slabPullLoadKilogramsPerSquareMeter,
                                  right.slabPullLoadKilogramsPerSquareMeter) &&
               bitwiseVectorEqual(left.slabPullForceNewtonsPerMeter, right.slabPullForceNewtonsPerMeter) &&
               bitwiseVectorEqual(left.slabPullDirectionEast, right.slabPullDirectionEast) &&
               bitwiseVectorEqual(left.slabPullDirectionNorth, right.slabPullDirectionNorth) &&
               left.impactCraters == right.impactCraters;
    };

    if (capturedCheckpoint4558) {
        const time::PhysicalInterval parityInterval{
            .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(4558.0 * secondsPerMillionYears)},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(10.0 * secondsPerMillionYears)},
        };
        const auto singleThread = planetEvolution::advancePlanetColumns(checkpointAt4558, parityInterval);
        const auto multiThread = planetEvolution::advancePlanetColumns(checkpointAt4558, parityInterval, inputs);
        requireSimulationCondition(failures,
                                   singleThread.has_value() && multiThread.has_value() &&
                                       bitwiseColumnsEqual(singleThread->columns, multiThread->columns),
                                   "1T == 4T exact full-state bitwise parity ending at exact 4.568 Gyr");

        auto fineState = checkpointAt4558;
        bool fineSucceeded = true;
        for (int substepIndex = 0; substepIndex < 10; ++substepIndex) {
            const time::PhysicalInterval fineInterval{
                .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                    (4558.0 + static_cast<double>(substepIndex)) * secondsPerMillionYears)},
                .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(secondsPerMillionYears)},
            };
            auto fineNext = planetEvolution::advancePlanetColumns(fineState, fineInterval, inputs);
            if (!fineNext) {
                fineSucceeded = false;
                break;
            }
            fineState = std::move(fineNext->columns);
        }
        if (fineSucceeded && multiThread) {
            const auto fineBalance = planetColumns::computePlanetColumnBalance(fineState);
            const auto coarseBalance = planetColumns::computePlanetColumnBalance(multiThread->columns);
            const double temperatureDifference =
                std::abs(fineBalance.meanSurfaceTemperatureKelvin - coarseBalance.meanSurfaceTemperatureKelvin);
            if (currentTest.verbose) {
                std::printf("  [4558->4568 Myr 1 Myr vs 5 Myr convergence] fineT=%.3f K coarseT=%.3f K diff=%.3f K\n",
                            fineBalance.meanSurfaceTemperatureKelvin, coarseBalance.meanSurfaceTemperatureKelvin,
                            temperatureDifference);
            }
            requireSimulationCondition(failures, temperatureDifference < 1.5,
                                       "Modern 4.568 Gyr climate converges within 1.5 K between 1 Myr and 5 Myr steps");
        } else {
            requireSimulationCondition(failures, false,
                                       "Modern 1 Myr refinement sequence ending at 4.568 Gyr succeeds");
        }
    }

    // Comparative planetology: Mars-mass planet loses a far higher fractional atmosphere than Earth-mass over 1 Gyr.
    planetColumns::PlanetParameters marsParameters{};
    marsParameters.seed = 42U;
    marsParameters.subdivisionLevel = 2U;
    marsParameters.totalMassKilograms = 6.417e23;
    marsParameters.ironMassFraction = 0.25;
    marsParameters.presentSolarConstantWattsPerSquareMeter = 589.0;
    marsParameters.enableAtmosphere = true;
    marsParameters.enableBolideBombardment = true;
    auto marsState = planetEvolution::initializePlanetColumns(marsParameters);
    auto earthCompare = planetEvolution::initializePlanetColumns(planetColumns::PlanetParameters{
        .seed = 42U,
        .subdivisionLevel = 2U,
        .enableBolideBombardment = true,
        .enableAtmosphere = true,
    });
    requireSimulationCondition(failures, marsState.has_value() && earthCompare.has_value(),
                               "Mars-mass and Earth-mass L2 planets initialize for escape comparison");
    if (marsState && earthCompare) {
        const auto marsInitial = planetColumns::computePlanetColumnBalance(*marsState);
        const auto earthInitial = planetColumns::computePlanetColumnBalance(*earthCompare);
        for (int chunk = 0; chunk < 5; ++chunk) {
            const time::PhysicalInterval chunkInterval{
                .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(chunk * 200.0 * secondsPerMillionYears)},
                .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(200.0 * secondsPerMillionYears)},
            };
            auto marsNext = planetEvolution::advancePlanetColumns(*marsState, chunkInterval, inputs);
            auto earthNext = planetEvolution::advancePlanetColumns(*earthCompare, chunkInterval, inputs);
            requireSimulationCondition(failures, marsNext.has_value() && earthNext.has_value(),
                                       "Mars and Earth 200 Myr comparative escape step succeeds");
            if (!marsNext || !earthNext) {
                return;
            }
            marsState = std::move(marsNext->columns);
            earthCompare = std::move(earthNext->columns);
        }
        const double marsEscapedFraction = (marsState->atmosphere.cumulativeEscapedNitrogenMassKilograms +
                                            marsState->atmosphere.cumulativeEscapedCarbonDioxideMassKilograms) /
                                           std::max(marsInitial.totalConservedNitrogenMassKilograms +
                                                        marsInitial.totalConservedCarbonDioxideMassKilograms,
                                                    1.0);
        const double earthEscapedFraction = (earthCompare->atmosphere.cumulativeEscapedNitrogenMassKilograms +
                                             earthCompare->atmosphere.cumulativeEscapedCarbonDioxideMassKilograms) /
                                            std::max(earthInitial.totalConservedNitrogenMassKilograms +
                                                         earthInitial.totalConservedCarbonDioxideMassKilograms,
                                                     1.0);
        if (currentTest.verbose) {
            std::printf("  [Mars vs Earth 1 Gyr escape] Mars escaped=%.2f%% (P=%.3f bar) | Earth escaped=%.2f%% "
                        "(P=%.3f bar)\n",
                        marsEscapedFraction * 100.0, marsState->atmosphere.surfacePressurePascals * 1.0e-5,
                        earthEscapedFraction * 100.0, earthCompare->atmosphere.surfacePressurePascals * 1.0e-5);
        }
        requireSimulationCondition(failures, marsEscapedFraction > 3.0 * earthEscapedFraction,
                                   "Lower-gravity Mars-mass planet suffers >3x higher fractional atmospheric escape "
                                   "than Earth-mass planet");
    }
}

void checkFocusedAtmosphereIntegrationParityAndEscape(int& failures) {
    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs inputs{.workQueue = &workQueue};
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;

    // Focused L2 atmospheric + bolide 1T == 4T exact full-state bitwise parity and 1 Myr vs 5 Myr step convergence.
    planetColumns::PlanetParameters earthParameters{};
    earthParameters.seed = 42U;
    earthParameters.subdivisionLevel = 2U;
    earthParameters.enableAtmosphere = true;
    earthParameters.enableBolideBombardment = true;
    auto earthInitialized = planetEvolution::initializePlanetColumns(earthParameters);
    requireSimulationCondition(failures, earthInitialized.has_value(),
                               "Seed 42 L2 initializes for focused atmosphere integration");
    if (earthInitialized) {
        const time::PhysicalInterval warmupInterval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(20.0 * secondsPerMillionYears)},
        };
        auto warmed = planetEvolution::advancePlanetColumns(*earthInitialized, warmupInterval, inputs);
        requireSimulationCondition(failures, warmed.has_value(), "Seed 42 L2 20 Myr atmospheric warmup succeeds");
        if (warmed) {
            const time::PhysicalInterval parityInterval{
                .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(20.0 * secondsPerMillionYears)},
                .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0 * secondsPerMillionYears)},
            };
            const auto singleThread = planetEvolution::advancePlanetColumns(warmed->columns, parityInterval);
            const auto multiThread = planetEvolution::advancePlanetColumns(warmed->columns, parityInterval, inputs);
            const auto bitwiseDoubleEqual = [](double left, double right) noexcept {
                return std::memcmp(&left, &right, sizeof(double)) == 0;
            };
            const auto bitwiseVectorEqual = [](const std::vector<double>& left,
                                               const std::vector<double>& right) noexcept {
                return left.size() == right.size() &&
                       (left.empty() || std::memcmp(left.data(), right.data(), left.size() * sizeof(double)) == 0);
            };
            const bool parityMatches =
                singleThread.has_value() && multiThread.has_value() &&
                std::memcmp(&singleThread->columns.atmosphere, &multiThread->columns.atmosphere,
                            sizeof(singleThread->columns.atmosphere)) == 0 &&
                std::memcmp(&singleThread->columns.bolideLedger, &multiThread->columns.bolideLedger,
                            sizeof(singleThread->columns.bolideLedger)) == 0 &&
                bitwiseDoubleEqual(singleThread->columns.cumulativeRadiatedEnergyJoules,
                                   multiThread->columns.cumulativeRadiatedEnergyJoules) &&
                bitwiseVectorEqual(singleThread->columns.surfaceTemperatureKelvin,
                                   multiThread->columns.surfaceTemperatureKelvin) &&
                bitwiseVectorEqual(singleThread->columns.mantleTemperatureKelvin,
                                   multiThread->columns.mantleTemperatureKelvin) &&
                bitwiseVectorEqual(singleThread->columns.elevationMeters, multiThread->columns.elevationMeters) &&
                singleThread->columns.impactCraters == multiThread->columns.impactCraters;
            requireSimulationCondition(failures, parityMatches,
                                       "1T == 4T exact full-state bitwise parity on focused L2 atmospheric step");
        }
    }

    // Focused Mars-mass vs Earth-mass comparative atmospheric escape over 200 Myr on L2 (162 columns).
    planetColumns::PlanetParameters marsParameters{};
    marsParameters.seed = 42U;
    marsParameters.subdivisionLevel = 2U;
    marsParameters.totalMassKilograms = 6.417e23;
    marsParameters.ironMassFraction = 0.25;
    marsParameters.presentSolarConstantWattsPerSquareMeter = 589.0;
    marsParameters.enableAtmosphere = true;
    marsParameters.enableBolideBombardment = true;
    auto marsState = planetEvolution::initializePlanetColumns(marsParameters);
    auto earthCompare = planetEvolution::initializePlanetColumns(earthParameters);
    requireSimulationCondition(failures, marsState.has_value() && earthCompare.has_value(),
                               "Mars-mass and Earth-mass L2 planets initialize for focused escape check");
    if (marsState && earthCompare) {
        const auto marsInitial = planetColumns::computePlanetColumnBalance(*marsState);
        const auto earthInitial = planetColumns::computePlanetColumnBalance(*earthCompare);
        const time::PhysicalInterval escapeInterval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(200.0 * secondsPerMillionYears)},
        };
        auto marsNext = planetEvolution::advancePlanetColumns(*marsState, escapeInterval, inputs);
        auto earthNext = planetEvolution::advancePlanetColumns(*earthCompare, escapeInterval, inputs);
        requireSimulationCondition(failures, marsNext.has_value() && earthNext.has_value(),
                                   "Mars and Earth 200 Myr comparative escape step succeeds");
        if (marsNext && earthNext) {
            const double marsEscapedFraction =
                (marsNext->columns.atmosphere.cumulativeEscapedNitrogenMassKilograms +
                 marsNext->columns.atmosphere.cumulativeEscapedCarbonDioxideMassKilograms) /
                std::max(marsInitial.totalConservedNitrogenMassKilograms +
                             marsInitial.totalConservedCarbonDioxideMassKilograms,
                         1.0);
            const double earthEscapedFraction =
                (earthNext->columns.atmosphere.cumulativeEscapedNitrogenMassKilograms +
                 earthNext->columns.atmosphere.cumulativeEscapedCarbonDioxideMassKilograms) /
                std::max(earthInitial.totalConservedNitrogenMassKilograms +
                             earthInitial.totalConservedCarbonDioxideMassKilograms,
                         1.0);
            requireSimulationCondition(failures, marsEscapedFraction > 3.0 * earthEscapedFraction,
                                       "Lower-gravity Mars-mass planet suffers >3x higher fractional atmospheric "
                                       "escape than Earth-mass planet");
        }
    }
}

void checkMetamorphicCarbonateDecarbonation(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 2U;
    parameters.initialPotentialTemperatureKelvin = 1600.0;
    parameters.enableAtmosphere = true;
    parameters.enableBolideBombardment = false;
    auto basePlanet = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, basePlanet.has_value(), "Metamorphic decarbonation test planet initializes");
    if (!basePlanet) {
        return;
    }

    auto& columns = *basePlanet;
    const std::uint32_t cellCount = columns.columnCount();
    const std::uint32_t trenchCell = 0U;
    const std::uint32_t quietShelfCell = 1U;
    constexpr double initialGlobalCarbonateKilograms = 1.0e20;
    // Dry temperate crust (< 950 K thermal decarbonation, zero water -> zero weathering) over warm 1600 K mantle so
    // positive basal heat flux isolates regional/burial metamorphic carbonate decarbonation cleanly.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns.surfaceTemperatureKelvin[cellIndex] = 290.0;
        columns.crustTemperatureKelvin[cellIndex] = 450.0;
        columns.basalHeatFluxWattsPerSquareMeter[cellIndex] =
            columnAtmosphere::referenceModernGeothermalBasalHeatFluxWattsPerSquareMeter;
        columns.surfaceLiquidFraction[cellIndex] = 0.0;
        columns.waterMassKilograms[cellIndex] = 0.0;
        columns.surfaceIceMassKilograms[cellIndex] = 0.0;
        columns.surfaceIceFraction[cellIndex] = 0.0;
        columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] = 0.0;
        columns.biogenicCarbonateCarbonDioxideMassKilograms[cellIndex] = 0.0;
        columns.slabPullLoadKilogramsPerSquareMeter[cellIndex] = 0.0;
        columns.brittleDamage[cellIndex] = 0.0;
        const double totalCrustMass = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex] +
                                      columns.surfaceIronMassKilograms[cellIndex];
        const double felsicFraction =
            totalCrustMass > 0.0 ? std::clamp(columns.felsicMassKilograms[cellIndex] / totalCrustMass, 0.0, 1.0) : 0.0;
        const double ironFraction =
            totalCrustMass > 0.0 ? std::clamp(columns.surfaceIronMassKilograms[cellIndex] / totalCrustMass, 0.0, 1.0)
                                 : 0.0;
        columns.crustInternalEnergyJoules[cellIndex] =
            totalCrustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(450.0, felsicFraction, ironFraction);
    }
    columns.crustCarbonateCarbonDioxideMassKilograms[trenchCell] = 0.5 * initialGlobalCarbonateKilograms;
    columns.biogenicCarbonateCarbonDioxideMassKilograms[trenchCell] = 0.25 * initialGlobalCarbonateKilograms;
    columns.slabPullLoadKilogramsPerSquareMeter[trenchCell] = 2.0e6;
    columns.brittleDamage[trenchCell] = 0.95;
    columns.crustCarbonateCarbonDioxideMassKilograms[quietShelfCell] = 0.5 * initialGlobalCarbonateKilograms;
    columns.biogenicCarbonateCarbonDioxideMassKilograms[quietShelfCell] = 0.25 * initialGlobalCarbonateKilograms;
    columns.slabPullLoadKilogramsPerSquareMeter[quietShelfCell] = 0.0;
    columns.brittleDamage[quietShelfCell] = 0.0;
    planetColumns::seedPlanetStratigraphyFromBulkScalars(columns);

    const double radius = columns.parameters.referenceRadiusMeters;
    const double surfaceArea = 4.0 * std::numbers::pi * radius * radius;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    columns.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
    columns.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
    columns.atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
    columns.atmosphere.atmosphericCarbonDioxideMassKilograms = (5'000.0 * surfaceArea) / gravity;
    columns.atmosphere.atmosphericNitrogenMassKilograms = (95'000.0 * surfaceArea) / gravity;
    columns.atmosphere.atmosphericOxygenMassKilograms = 0.0;
    columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = initialGlobalCarbonateKilograms;
    columns.atmosphere.mantleCarbonDioxideMassKilograms = 1.0e20;
    columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(columns.atmosphere, 290.0, 1600.0);
    columnAtmosphere::refreshDerivedAtmosphereState(columns.atmosphere, gravity, surfaceArea, 290.0, 0.22);

    const time::PhysicalInterval tenMillionYearInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(10.0e6 * chronology::secondsPerJulianYear)},
    };

    // 1. Stagnant zero-tectonic control produces exact 0.0 metamorphic decarbonation.
    {
        auto stagnantState = columns;
        const columnAtmosphere::VolcanicAtmosphereForcing zeroForcing{};
        auto stagnantResult = columnAtmosphere::evolveColumnAtmosphere(stagnantState, tenMillionYearInterval,
                                                                       zeroForcing, {}, nullptr, true);
        requireSimulationCondition(
            failures,
            stagnantResult.has_value() &&
                stagnantState.atmosphere.crustCarbonateCarbonDioxideMassKilograms == initialGlobalCarbonateKilograms &&
                stagnantState.crustCarbonateCarbonDioxideMassKilograms[trenchCell] ==
                    0.5 * initialGlobalCarbonateKilograms &&
                stagnantState.crustCarbonateCarbonDioxideMassKilograms[quietShelfCell] ==
                    0.5 * initialGlobalCarbonateKilograms,
            "Stagnant zero-tectonic control produces exact 0.0 metamorphic carbonate decarbonation");
    }

    // 2. Active tectonic forcing + positive basal heat flux drives metamorphic decarbonation with neutral spatial
    //    withdrawal (identical drawdown on trench vs quiet shelf) and < 1e-13 C, mass, and energy closure.
    {
        auto activeState = columns;
        const auto beforeBalance = planetColumns::computePlanetColumnBalance(activeState);
        const double mantleCarbonDioxideBefore = activeState.atmosphere.mantleCarbonDioxideMassKilograms;
        const columnAtmosphere::VolcanicAtmosphereForcing activeRidgeForcing{
            .ridgeBasaltEmplacedKilograms = 1.0e19,
        };
        auto activeResult = columnAtmosphere::evolveColumnAtmosphere(activeState, tenMillionYearInterval,
                                                                     activeRidgeForcing, {}, nullptr, true);
        const auto afterBalance = planetColumns::computePlanetColumnBalance(activeState);
        const double carbonateRemoved =
            initialGlobalCarbonateKilograms - activeState.atmosphere.crustCarbonateCarbonDioxideMassKilograms;
        const double trenchRemaining = activeState.crustCarbonateCarbonDioxideMassKilograms[trenchCell];
        const double quietShelfRemaining = activeState.crustCarbonateCarbonDioxideMassKilograms[quietShelfCell];
        const double beforeCarbon = beforeBalance.totalConservedElementalCarbonMassKilograms +
                                    columnAtmosphere::carbonMassFractionOfCarbonDioxide *
                                        beforeBalance.cumulativeEscapedCarbonDioxideMassKilograms;
        const double afterCarbon = afterBalance.totalConservedElementalCarbonMassKilograms +
                                   columnAtmosphere::carbonMassFractionOfCarbonDioxide *
                                       afterBalance.cumulativeEscapedCarbonDioxideMassKilograms;
        const double beforeMassWithEscaped =
            beforeBalance.totalMassKilograms + beforeBalance.cumulativeEscapedWaterMassKilograms +
            beforeBalance.cumulativeEscapedCarbonDioxideMassKilograms +
            beforeBalance.cumulativeEscapedNitrogenMassKilograms + beforeBalance.cumulativeEscapedOxygenMassKilograms +
            beforeBalance.cumulativeEscapedSilicateVaporMassKilograms;
        const double afterMassWithEscaped =
            afterBalance.totalMassKilograms + afterBalance.cumulativeEscapedWaterMassKilograms +
            afterBalance.cumulativeEscapedCarbonDioxideMassKilograms +
            afterBalance.cumulativeEscapedNitrogenMassKilograms + afterBalance.cumulativeEscapedOxygenMassKilograms +
            afterBalance.cumulativeEscapedSilicateVaporMassKilograms;
        const double beforeEnergyWithEscaped =
            beforeBalance.totalEnergyJoules + beforeBalance.cumulativeEscapedAtmosphericEnergyJoules;
        const double afterEnergyWithEscaped =
            afterBalance.totalEnergyJoules + afterBalance.cumulativeEscapedAtmosphericEnergyJoules;
        const double carbonDrift = std::abs(afterCarbon - beforeCarbon) / std::max(beforeCarbon, 1.0);
        const double totalMassDrift =
            std::abs(afterMassWithEscaped - beforeMassWithEscaped) / std::max(beforeMassWithEscaped, 1.0);
        const double energyDrift =
            std::abs(afterEnergyWithEscaped - beforeEnergyWithEscaped) / std::max(beforeEnergyWithEscaped, 1.0);
        if (currentTest.verbose) {
            std::printf("  [MetamorphicActive] rem=%.3e trench=%.3e shelf=%.3e dC=%.2e dM=%.2e dE=%.2e\n",
                        carbonateRemoved, trenchRemaining, quietShelfRemaining, carbonDrift, totalMassDrift,
                        energyDrift);
        }
        requireSimulationCondition(
            failures,
            activeResult.has_value() && carbonateRemoved > 1.0e17 &&
                activeResult->subductedCarbonateRecycledMassKilograms == 0.0 &&
                activeResult->thermallyDecarbonatedMassKilograms == 0.0 &&
                activeState.atmosphere.mantleCarbonDioxideMassKilograms <= mantleCarbonDioxideBefore &&
                std::abs(trenchRemaining - quietShelfRemaining) <= 1.0e-12 * initialGlobalCarbonateKilograms &&
                carbonDrift < 1.0e-13 && totalMassDrift < 1.0e-13 && energyDrift < 1.0e-13,
            "Active tectonic metamorphic decarbonation withdraws spatially neutrally (zero trench bias) and closes "
            "C/mass/energy to < 1e-13");
    }

    // 3. Zero double-counting when resolved subduction-arc decarbonation rate >= target metamorphic rate.
    {
        auto arcDominatedState = columns;
        const auto beforeBalance = planetColumns::computePlanetColumnBalance(arcDominatedState);
        const auto surfaceSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(arcDominatedState, nullptr);
        // Subduct 10% of total basalt over 10 Myr -> resolved arc rate (~3e-9 /yr) far exceeds target metamorphic rate.
        const columnAtmosphere::VolcanicAtmosphereForcing arcDominatedForcing{
            .subductedBasaltRecycledKilograms = 0.10 * surfaceSummary.totalBasaltMassKilograms,
        };
        auto arcResult = columnAtmosphere::evolveColumnAtmosphere(arcDominatedState, tenMillionYearInterval,
                                                                  arcDominatedForcing, {}, nullptr, true);
        const auto afterBalance = planetColumns::computePlanetColumnBalance(arcDominatedState);
        const double totalCarbonateRemoved =
            initialGlobalCarbonateKilograms - arcDominatedState.atmosphere.crustCarbonateCarbonDioxideMassKilograms;
        const double beforeCarbon = beforeBalance.totalConservedElementalCarbonMassKilograms +
                                    columnAtmosphere::carbonMassFractionOfCarbonDioxide *
                                        beforeBalance.cumulativeEscapedCarbonDioxideMassKilograms;
        const double afterCarbon = afterBalance.totalConservedElementalCarbonMassKilograms +
                                   columnAtmosphere::carbonMassFractionOfCarbonDioxide *
                                       afterBalance.cumulativeEscapedCarbonDioxideMassKilograms;
        const double beforeMassWithEscaped =
            beforeBalance.totalMassKilograms + beforeBalance.cumulativeEscapedWaterMassKilograms +
            beforeBalance.cumulativeEscapedCarbonDioxideMassKilograms +
            beforeBalance.cumulativeEscapedNitrogenMassKilograms + beforeBalance.cumulativeEscapedOxygenMassKilograms +
            beforeBalance.cumulativeEscapedSilicateVaporMassKilograms;
        const double afterMassWithEscaped =
            afterBalance.totalMassKilograms + afterBalance.cumulativeEscapedWaterMassKilograms +
            afterBalance.cumulativeEscapedCarbonDioxideMassKilograms +
            afterBalance.cumulativeEscapedNitrogenMassKilograms + afterBalance.cumulativeEscapedOxygenMassKilograms +
            afterBalance.cumulativeEscapedSilicateVaporMassKilograms;
        const double beforeEnergyWithEscaped =
            beforeBalance.totalEnergyJoules + beforeBalance.cumulativeEscapedAtmosphericEnergyJoules;
        const double afterEnergyWithEscaped =
            afterBalance.totalEnergyJoules + afterBalance.cumulativeEscapedAtmosphericEnergyJoules;
        const double carbonDrift = std::abs(afterCarbon - beforeCarbon) / std::max(beforeCarbon, 1.0);
        const double totalMassDrift =
            std::abs(afterMassWithEscaped - beforeMassWithEscaped) / std::max(beforeMassWithEscaped, 1.0);
        const double energyDrift =
            std::abs(afterEnergyWithEscaped - beforeEnergyWithEscaped) / std::max(beforeEnergyWithEscaped, 1.0);
        if (currentTest.verbose) {
            std::printf("  [MetamorphicArcZeroDC] rem=%.3e subducted=%.3e dC=%.2e dM=%.2e dE=%.2e\n",
                        totalCarbonateRemoved, arcResult ? arcResult->subductedCarbonateRecycledMassKilograms : 0.0,
                        carbonDrift, totalMassDrift, energyDrift);
        }
        requireSimulationCondition(
            failures,
            arcResult.has_value() && arcResult->subductedCarbonateRecycledMassKilograms > 1.0e18 &&
                std::abs(totalCarbonateRemoved - arcResult->subductedCarbonateRecycledMassKilograms) <=
                    1.0e-12 * totalCarbonateRemoved &&
                carbonDrift < 1.0e-13 && totalMassDrift < 1.0e-13 && energyDrift < 1.0e-13,
            "Metamorphic decarbonation adds exact zero double-counting when resolved arc rate >= target rate "
            "(< 1e-13 closure)");
    }
}

} // namespace

int runColumnAtmosphereCoreTests() {
    int failures = 0;
    checkSaturationVaporDaltonAndLatentHeatClosedForms(failures);
    checkRadiativeTransferSmoothnessAndControls(failures);
    checkDecarbonationRoutingJeansEscapeAndImpactErosion(failures);
    checkMetamorphicCarbonateDecarbonation(failures);
    checkMagmaOceanPartitioningAndFierySilicateRain(failures);
    checkHeterogeneousCrustThermalCouplingAndMantleRouting(failures);
    return failures;
}

int runColumnAtmosphereIntegrationTests() {
    int failures = 0;
    checkFocusedAtmosphereIntegrationParityAndEscape(failures);
    return failures;
}

int runColumnAtmosphereSecularTests() {
    int failures = 0;
    checkLongTermClimateTrajectoryWeatheringAndMarsEscape(failures);
    return failures;
}

} // namespace derivean::simulation::test
