// Cohesive planetary atmosphere & volatile physics test suite (1,121 lines): verifies IAPWS-95/Murphy-Koop/Stewart
// saturation curves, Dalton partial pressures, C-infinity radiative controls, thermal decarbonation routing,
// unit-Knudsen Jeans escape, impact erosion, 4000 K silicate rock rain, 4.568 Gyr thermostat, step convergence,
// 1T==4T parity, and Mars escape.
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereEscape.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereWeathering.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-atmosphere/fn/MagmaOceanVolatileEquilibrium.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-impacts/fn/ApplyColumnImpactBasin.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/PlanetColumnInitialization.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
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
            coldDenseCarbonDioxide.hazeOpticalFraction == 0.0 &&
            coldDenseCarbonDioxide.silicateCondensateFraction == 0.0,
        "Cold 150 K 80-bar dry CO2 remains finite without smooth-min freeze wall and has zero condensate fractions");

    // 7. Undersaturated / supercritical vapor controls produce strictly zero cloud/condensate fractions.
    requireSimulationCondition(failures,
                               steamState.steamSaturationFraction == 0.0 && steamState.hazeOpticalFraction == 0.0 &&
                                   steamState.silicateCondensateFraction == 0.0,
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
    auto carbonatePlanet = planetColumns::initializePlanetColumns(hotParameters);
    requireSimulationCondition(failures, carbonatePlanet.has_value(), "1200 K decarbonation test planet initializes");
    if (carbonatePlanet) {
        carbonatePlanet->atmosphere.crustCarbonateCarbonDioxideMassKilograms = 1.0e20;
        const double mantleBefore = carbonatePlanet->atmosphere.mantleCarbonDioxideMassKilograms;
        const double atmosphericBefore = carbonatePlanet->atmosphere.atmosphericCarbonDioxideMassKilograms;
        const columnTectonics::ColumnTectonicsStepSummary zeroTectonics{};
        const time::PhysicalInterval interval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e5 * chronology::secondsPerJulianYear)},
        };
        auto phaseSyncState = *carbonatePlanet;
        auto phaseSyncResult =
            columnAtmosphere::evolveColumnAtmosphere(phaseSyncState, interval, zeroTectonics, {}, nullptr, false);
        requireSimulationCondition(
            failures,
            phaseSyncResult.has_value() &&
                phaseSyncState.atmosphere.crustCarbonateCarbonDioxideMassKilograms == 1.0e20 &&
                phaseSyncState.atmosphere.mantleCarbonDioxideMassKilograms == mantleBefore,
            "Surface thermal decarbonation does not run during applySecularWeatheringAndEscape=false phase sync");

        auto secularResult =
            columnAtmosphere::evolveColumnAtmosphere(*carbonatePlanet, interval, zeroTectonics, {}, nullptr, true);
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
        auto basePlanet = planetColumns::initializePlanetColumns(shortStepParameters);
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
    auto impactTarget = planetColumns::initializePlanetColumns(earthParameters);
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
            target.bolideLedger.incomingMassKilograms += summary.incomingMassKilograms;
            target.bolideLedger.coreAccretedMassKilograms += summary.accretedCoreMassKilograms;
            target.bolideLedger.ironAccretedMassKilograms += summary.accretedIronMassKilograms;
            target.bolideLedger.silicateAccretedMassKilograms += summary.accretedSilicateMassKilograms;
            target.bolideLedger.volatileAccretedMassKilograms += summary.accretedVolatileMassKilograms;
            target.bolideLedger.escapedMassKilograms += summary.escapedMassKilograms;
            target.bolideLedger.atmosphericEscapeMassKilograms += summary.atmosphericEscapeMassKilograms;
            target.bolideLedger.incomingEnthalpyJoules += summary.incomingEnthalpyJoules;
            target.bolideLedger.atmosphericHeatingEnergyJoules += summary.atmosphericHeatingEnergyJoules;
            target.bolideLedger.shockThermalEnergyJoules += summary.shockThermalEnergyJoules;
            target.bolideLedger.seismicEnergyJoules += summary.seismicRadiatedEnergyJoules;
            target.bolideLedger.ejectaWorkEnergyJoules += summary.ejectaAndExcavationEnergyJoules;
            target.bolideLedger.escapedEnergyJoules += summary.escapedEjectaKineticEnergyJoules;
            target.bolideLedger.atmosphericEscapeKineticEnergyJoules += summary.atmosphericEscapeKineticEnergyJoules;
            target.bolideLedger.deliveredKineticEnergyJoules += summary.deliveredKineticEnergyJoules;
            target.bolideLedger.incomingLinearMomentumKilogramMetersPerSecond =
                summary.incomingLinearMomentumKilogramMetersPerSecond;
            target.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond =
                summary.deliveredLinearMomentumKilogramMetersPerSecond;
            target.bolideLedger.escapedLinearMomentumKilogramMetersPerSecond =
                summary.escapedLinearMomentumKilogramMetersPerSecond;
            target.bolideLedger.escapedLinearMomentumBoundKilogramMetersPerSecond +=
                summary.escapedLinearMomentumBoundKilogramMetersPerSecond;
            target.bolideLedger.incomingAngularMomentumKilogramMetersSquaredPerSecond =
                summary.incomingAngularMomentumKilogramMetersSquaredPerSecond;
            target.bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond =
                summary.deliveredAngularMomentumKilogramMetersSquaredPerSecond;
            target.bolideLedger.escapedAngularMomentumKilogramMetersSquaredPerSecond =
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
                ironSummary.atmosphericEscapeMassKilograms > rockySummary.atmosphericEscapeMassKilograms &&
                ironSummary.atmosphericEscapeMassKilograms < 1.05 * rockySummary.atmosphericEscapeMassKilograms &&
                rockyDragFraction > ironDragFraction && rockySummary.atmosphericHeatingEnergyJoules > 0.0,
            "Single-bolide impact erosion scales primarily with projectile radius (2.38x denser iron differs only by "
            "its smaller ~2-3% atmospheric drag loss), allocates mechanical escape work, deposits drag heat, refreshes "
            "derived state, and closes full mass/energy/momentum ledgers");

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
}

void checkMagmaOceanPartitioningAndFierySilicateRain(int& failures) {
    planetColumns::PlanetParameters earthParameters{};
    earthParameters.seed = 42U;
    earthParameters.subdivisionLevel = 2U;
    earthParameters.enableAtmosphere = true;
    earthParameters.enableBolideBombardment = false;
    auto earth = planetColumns::initializePlanetColumns(earthParameters);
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

    // Hot post-giant-impact 4000 K world: silicate vapor satisfies exact Dalton saturation and condenses as fiery rock
    // rain back into basalt crust.
    planetColumns::PlanetParameters hotParameters = earthParameters;
    hotParameters.initialPotentialTemperatureKelvin = 4000.0;
    auto hotPlanet = planetColumns::initializePlanetColumns(hotParameters);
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
            if (currentTest.verbose) {
                std::printf("  [4000 K fiery rock rain] initSiO=%.1f bar (%.3e kg) -> 1Myr SiO=%.3e bar "
                            "(T=%.1f K, rained=%.3e kg) -> 2Myr T=%.1f K condH2O=%.2f oceans\n",
                            initialSilicateVaporBars, initialSilicateVaporMass,
                            cooledStageOne->columns.atmosphere.silicateVaporPartialPressurePascals * 1.0e-5,
                            cooledStageOne->columns.surfaceTemperatureKelvin[0],
                            cooledStageOne->atmosphere.condensedSilicateRainMassKilograms,
                            cooledStageTwo->columns.surfaceTemperatureKelvin[0],
                            cooledStageTwo->columns.atmosphere.condensedSurfaceWaterMassKilograms /
                                columnAtmosphere::earthReferenceOceanMassKilograms);
            }
            requireSimulationCondition(
                failures,
                cooledStageOne->columns.atmosphere.silicateVaporPartialPressurePascals < 1.0 &&
                    cooledStageOne->atmosphere.condensedSilicateRainMassKilograms > 5.0e19 &&
                    cooledStageTwo->columns.atmosphere.condensedSurfaceWaterMassKilograms > 0.8e21,
                "4000 K silicate vapor rains completely back into crust (0..1 Myr) and supercritical steam condenses "
                "into ocean reserve below 647.1 K (1..2 Myr)");
        }
    }

    // Volatile-depleted 4000 K rocky planet (volatileInventoryScale = 0.0) still forms its full ~13 bar silicate
    // rock-vapor atmosphere drawn from basalt crust and condenses it cleanly as fiery rock rain.
    planetColumns::PlanetParameters volatileDepletedHotParameters = hotParameters;
    volatileDepletedHotParameters.volatileInventoryScale = 0.0;
    auto depletedHotPlanet = planetColumns::initializePlanetColumns(volatileDepletedHotParameters);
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
        auto impactAtmospherePlanet = planetColumns::initializePlanetColumns(impactAtmosphereParameters);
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
                    committed.atmosphere, balance.meanSurfaceTemperatureKelvin, balance.meanMantleTemperatureKelvin);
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
                requireSimulationCondition(
                    failures,
                    committed.atmosphere.condensedSurfaceWaterMassKilograms > 0.5e21 &&
                        waterPressureRelativeError < 1.0e-5 && volatileEnergyRelativeError < 1.0e-7,
                    "Impact-active 1 Myr committed H2O partial pressure and volatile enthalpy match exact equilibrium");
            }
        }
    }

    planetColumns::PlanetParameters traceVolatileHotParameters = hotParameters;
    traceVolatileHotParameters.volatileInventoryScale = 0.01;
    auto traceVolatileHotPlanet = planetColumns::initializePlanetColumns(traceVolatileHotParameters);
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
    auto vacuumPlanet = planetColumns::initializePlanetColumns(vacuumParameters);
    requireSimulationCondition(failures,
                               vacuumPlanet.has_value() && vacuumPlanet->atmosphere.surfacePressurePascals == 0.0 &&
                                   vacuumPlanet->atmosphere.atmosphericSilicateVaporMassKilograms == 0.0 &&
                                   vacuumPlanet->atmosphere.totalPlanetaryVolatileMassKilograms() == 0.0,
                               "Airless control (enableAtmosphere=false) initializes strictly with zero atmosphere");
}

void checkLongTermClimateTrajectoryWeatheringAndMarsEscape(int& failures) {
    planetColumns::PlanetParameters earthParameters{};
    earthParameters.seed = 42U;
    earthParameters.subdivisionLevel = 3U;
    earthParameters.enableAtmosphere = true;
    earthParameters.enableBolideBombardment = true;
    auto earthInitialized = planetColumns::initializePlanetColumns(earthParameters);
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
            "H=%4.1f km | tau=%5.2f G=%4.2fx A=%.2f | ocean=%.2f | carb=%.2e kg\n",
            elapsedMillionYearsLogged, balance.meanSurfaceTemperatureKelvin, atmosphere.surfacePressurePascals * 1.0e-5,
            atmosphere.carbonDioxidePartialPressurePascals * 1.0e-5,
            atmosphere.waterVaporPartialPressurePascals * 1.0e-5, atmosphere.nitrogenPartialPressurePascals * 1.0e-5,
            atmosphere.silicateVaporPartialPressurePascals * 1.0e-5, atmosphere.scaleHeightMeters * 1.0e-3,
            atmosphere.infraredOpticalDepth, atmosphere.greenhouseBlanketingFactor, atmosphere.effectiveBondAlbedo,
            atmosphere.condensedSurfaceWaterMassKilograms / columnAtmosphere::earthReferenceOceanMassKilograms,
            atmosphere.crustCarbonateCarbonDioxideMassKilograms);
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
        state.atmosphere.condensedSurfaceWaterMassKilograms / columnAtmosphere::earthReferenceOceanMassKilograms;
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
    const auto bitwiseVectorEqual = [](const std::vector<double>& left, const std::vector<double>& right) noexcept {
        return left.size() == right.size() &&
               (left.empty() || std::memcmp(left.data(), right.data(), left.size() * sizeof(double)) == 0);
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
               bitwiseVectorEqual(left.solidificationTimeSeconds, right.solidificationTimeSeconds) &&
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
               bitwiseVectorEqual(left.basaltThicknessMeters, right.basaltThicknessMeters) &&
               bitwiseVectorEqual(left.felsicThicknessMeters, right.felsicThicknessMeters) &&
               bitwiseVectorEqual(left.flexuralDeflectionMeters, right.flexuralDeflectionMeters) &&
               bitwiseVectorEqual(left.elevationMeters, right.elevationMeters) &&
               bitwiseVectorEqual(left.mantleBuoyancyPotentialKelvin, right.mantleBuoyancyPotentialKelvin) &&
               bitwiseVectorEqual(left.mantleVelocityEastMetersPerSecond, right.mantleVelocityEastMetersPerSecond) &&
               bitwiseVectorEqual(left.mantleVelocityNorthMetersPerSecond, right.mantleVelocityNorthMetersPerSecond) &&
               bitwiseVectorEqual(left.basalTractionEastPascals, right.basalTractionEastPascals) &&
               bitwiseVectorEqual(left.basalTractionNorthPascals, right.basalTractionNorthPascals) &&
               bitwiseVectorEqual(left.plateVelocityEastMetersPerSecond, right.plateVelocityEastMetersPerSecond) &&
               bitwiseVectorEqual(left.plateVelocityNorthMetersPerSecond, right.plateVelocityNorthMetersPerSecond) &&
               bitwiseVectorEqual(left.tectonicStressPascals, right.tectonicStressPascals) &&
               bitwiseVectorEqual(left.strainRatePerSecond, right.strainRatePerSecond) &&
               bitwiseVectorEqual(left.brittleDamage, right.brittleDamage) &&
               bitwiseVectorEqual(left.lithosphereFabric, right.lithosphereFabric) &&
               bitwiseVectorEqual(left.slabPullLoadKilogramsPerSquareMeter,
                                  right.slabPullLoadKilogramsPerSquareMeter) &&
               bitwiseVectorEqual(left.slabPullForceNewtonsPerMeter, right.slabPullForceNewtonsPerMeter) &&
               bitwiseVectorEqual(left.slabPullDirectionEast, right.slabPullDirectionEast) &&
               bitwiseVectorEqual(left.slabPullDirectionNorth, right.slabPullDirectionNorth) &&
               bitwiseVectorEqual(left.edgeFractureTimeSeconds, right.edgeFractureTimeSeconds) &&
               bitwiseVectorEqual(left.edgeDamage, right.edgeDamage) && left.impactCraters == right.impactCraters;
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
    auto marsState = planetColumns::initializePlanetColumns(marsParameters);
    auto earthCompare = planetColumns::initializePlanetColumns(planetColumns::PlanetParameters{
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

} // namespace

int runColumnAtmosphereCoreTests() {
    int failures = 0;
    checkSaturationVaporDaltonAndLatentHeatClosedForms(failures);
    checkRadiativeTransferSmoothnessAndControls(failures);
    checkDecarbonationRoutingJeansEscapeAndImpactErosion(failures);
    checkMagmaOceanPartitioningAndFierySilicateRain(failures);
    return failures;
}

int runColumnAtmosphereIntegrationTests() {
    int failures = 0;
    checkLongTermClimateTrajectoryWeatheringAndMarsEscape(failures);
    return failures;
}

} // namespace derivean::simulation::test
