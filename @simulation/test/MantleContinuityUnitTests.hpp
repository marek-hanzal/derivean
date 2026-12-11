#pragma once

#include "SimulationTestSupport.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleVerticalMixing.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::test {

inline void verifyMantleContinuityUnitFixtures(int& failureCount) {
    using namespace secularThermal;
    constexpr double secondsPerYear = chronology::secondsPerJulianYear;
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, planetReferenceRadiusMeters);
    const double totalColumnMass = mantleTotalMassKilograms / grid->totalSurfaceAreaSquareMeters;
    const double upperMass = upperMantleMassFraction * totalColumnMass;
    const double lowerMass = lowerMantleMassFraction * totalColumnMass;

    // 1. Vertical magma-ocean HPE & thermal mixing: Solomatov (2000) / Lebrun et al. (2013 Sec. 2.2 Eq. 5) Ra^(1/3)
    //    buoyancy scaling gated by Patankar (1980) harmonic-mean interface melt fraction 2*phi_u*phi_l/(phi_u+phi_l)
    //    removes the dT = 0+ HPE jump, keeps liquid turbulence strictly zero for solid and sub-percolation states
    //    (phi_u <= 3/17, T_u <= 1,980.5 K above phi_l = 1), applies exact secant c_p_eff, and conserves < 1e-13.
    const SecularThermalConfiguration defaultConfiguration{};
    const auto measureVerticalMixingFraction = [&](double baseTemperatureKelvin, double temperatureJumpKelvin,
                                                   double stepSeconds, double* conservationErrorOut = nullptr) {
        const std::array<double, 1> singleUpperMass{upperMass};
        std::array<double, 1> upperEnthalpy{
            computeMantleColumnEnthalpyJoulesPerSquareMeter(baseTemperatureKelvin, upperMass)};
        std::array<double, 1> lowerEnthalpy{
            computeMantleColumnEnthalpyJoulesPerSquareMeter(baseTemperatureKelvin + temperatureJumpKelvin, lowerMass)};
        std::array<double, 1> upperTemperature{baseTemperatureKelvin};
        std::array<double, 1> lowerTemperature{baseTemperatureKelvin + temperatureJumpKelvin};
        std::array<double, 1> upperRadiogenic{0.5 * upperMass};
        std::array<double, 1> lowerRadiogenic{1.5 * lowerMass};
        const std::array<double, 1> viscosity{computeMantleDynamicViscosityPascalSeconds(baseTemperatureKelvin)};
        const double initialTotalEnthalpy = upperEnthalpy[0U] + lowerEnthalpy[0U];
        const double initialTotalRadiogenic = upperRadiogenic[0U] + lowerRadiogenic[0U];
        const double equilibriumRadiogenicTransfer = (upperMass / (upperMass + lowerMass)) * lowerRadiogenic[0U] -
                                                     (lowerMass / (upperMass + lowerMass)) * upperRadiogenic[0U];
        const bool succeeded = applyConservativeMantleVerticalMixing(
            1U, defaultConfiguration, stepSeconds, singleUpperMass, lowerMass, viscosity, upperEnthalpy, lowerEnthalpy,
            upperTemperature, lowerTemperature, upperRadiogenic, lowerRadiogenic);
        if (conservationErrorOut != nullptr) {
            const double enthalpyError =
                std::abs((upperEnthalpy[0U] + lowerEnthalpy[0U]) - initialTotalEnthalpy) / initialTotalEnthalpy;
            const double radiogenicError =
                std::abs((upperRadiogenic[0U] + lowerRadiogenic[0U]) - initialTotalRadiogenic) / initialTotalRadiogenic;
            *conservationErrorOut = std::max(enthalpyError, radiogenicError);
        }
        return succeeded ? ((upperRadiogenic[0U] - 0.5 * upperMass) / equilibriumRadiogenicTransfer) : -1.0;
    };

    bool verticalRadiogenicContinuityValid = true;
    for (const double baseTemperature : {2'038.0, 2'059.0, 2'120.0}) {
        for (const double stepSeconds : {1.0e3 * secondsPerYear, 1.0e6 * secondsPerYear}) {
            double picokelvinError = 0.0;
            double hundredKelvinError = 0.0;
            const double negativeFraction = measureVerticalMixingFraction(baseTemperature, -1.0e-6, stepSeconds);
            const double zeroFraction = measureVerticalMixingFraction(baseTemperature, 0.0, stepSeconds);
            const double picokelvinFraction =
                measureVerticalMixingFraction(baseTemperature, 1.0e-12, stepSeconds, &picokelvinError);
            const double microkelvinFraction = measureVerticalMixingFraction(baseTemperature, 1.0e-6, stepSeconds);
            const double oneKelvinFraction = measureVerticalMixingFraction(baseTemperature, 1.0, stepSeconds);
            const double hundredKelvinFraction =
                measureVerticalMixingFraction(baseTemperature, 100.0, stepSeconds, &hundredKelvinError);
            if (negativeFraction != 0.0 || zeroFraction != 0.0 || !(picokelvinFraction > 0.0) ||
                picokelvinFraction >= 0.02 || !(picokelvinFraction < microkelvinFraction) ||
                !(microkelvinFraction < oneKelvinFraction) || !(oneKelvinFraction < hundredKelvinFraction) ||
                picokelvinError > 1.0e-13 || hundredKelvinError > 1.0e-13) {
                verticalRadiogenicContinuityValid = false;
            }
        }
    }

    const auto measureImpliedConductance = [&](double baseTemperatureKelvin, double temperatureJumpKelvin,
                                               double probeStepSeconds = 1.0e10) {
        const std::array<double, 1> singleUpperMass{upperMass};
        std::array<double, 1> upperEnthalpy{
            computeMantleColumnEnthalpyJoulesPerSquareMeter(baseTemperatureKelvin, upperMass)};
        std::array<double, 1> lowerEnthalpy{
            computeMantleColumnEnthalpyJoulesPerSquareMeter(baseTemperatureKelvin + temperatureJumpKelvin, lowerMass)};
        std::array<double, 1> upperTemperature{baseTemperatureKelvin};
        std::array<double, 1> lowerTemperature{baseTemperatureKelvin + temperatureJumpKelvin};
        const std::array<double, 1> viscosity{computeMantleDynamicViscosityPascalSeconds(baseTemperatureKelvin)};
        const double startUpper = upperEnthalpy[0U];
        const bool succeeded = applyConservativeMantleVerticalMixing(
            1U, defaultConfiguration, probeStepSeconds, singleUpperMass, lowerMass, viscosity, upperEnthalpy,
            lowerEnthalpy, upperTemperature, lowerTemperature);
        const double endJump = lowerTemperature[0U] - upperTemperature[0U];
        return (succeeded && endJump > 0.0) ? ((upperEnthalpy[0U] - startUpper) / (probeStepSeconds * endJump)) : 0.0;
    };
    const double conductanceOneKelvin = measureImpliedConductance(2'500.0, 1.0);
    const double conductanceEightKelvin = measureImpliedConductance(2'500.0, 8.0);
    const double cubeRootConductanceRatio =
        conductanceOneKelvin > 0.0 ? (conductanceEightKelvin / conductanceOneKelvin) : 0.0;

    // Patankar harmonic-mean interface melt gating & exact secant c_p_eff on both sides of rheological lockup:
    // (a) Mush-over-mush (2,120/2,121 K) vs liquid (2,500/2,501 K),
    // (b) Mush-over-liquid (2,060/2,440 K, phi_u = 0.352, phi_l = 1.0 -> phi_interface = 0.521) with exact secant,
    // (c) One-sided harmonic-interface onset sweep above a 100% liquid basal magma ocean (T_l = 2,440 K): solid
    //     (1,800 K, phi_u = 0.0), sub-percolation (1,950 K, phi_u = 0.1205 -> phi_interface = 0.215), immediately
    //     below onset (1,980 K, phi_u = 0.1754 < 3/17 -> phi_interface = 0.298 < 0.30 -> zero liquid turbulence),
    //     immediately above onset (1,985 K, phi_u = 0.1853 > 3/17 -> smooth C1 onset), and mid-mush (2,020 K), while
    //     1,800/2,440 K solid Rayleigh-Benard still obeys exact secant c_p_eff = 2,187.5 J/(kg*K) to < 1e-10.
    const double mushEffectiveSpecificHeat =
        0.5 * (computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(2'120.0, upperMass) / upperMass +
               computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(2'121.0, lowerMass) / lowerMass);
    const double mushProbeStepSeconds = 1.0e3 * secondsPerYear;
    const double mushMixingFraction = measureVerticalMixingFraction(2'120.0, 1.0, mushProbeStepSeconds);
    const double liquidMixingFraction = measureVerticalMixingFraction(2'500.0, 1.0, mushProbeStepSeconds);
    const double mushImpliedRate = mushMixingFraction / (1.0 - mushMixingFraction);
    const double liquidImpliedRate = liquidMixingFraction / (1.0 - liquidMixingFraction);
    const double mushUpperMeltFraction = computeMantleMeltFraction(2'120.0);
    const double mushLowerMeltFraction = computeMantleMeltFraction(2'121.0);
    const double mushInterfaceMeltFraction =
        (2.0 * mushUpperMeltFraction * mushLowerMeltFraction) / (mushUpperMeltFraction + mushLowerMeltFraction);
    const double mushWeight = computeMagmaOceanCouplingWeight(mushInterfaceMeltFraction);
    const double inverseReducedMass = (1.0 / upperMass) + (1.0 / lowerMass);
    const double expectedMushRate = ((mushWeight * magmaOceanVerticalMixingCoefficientWattsPerSquareMeterKelvin *
                                      std::cbrt(1.0 / magmaOceanVerticalMixingReferenceTemperatureDifferenceKelvin)) /
                                     mushEffectiveSpecificHeat) *
                                    mushProbeStepSeconds * inverseReducedMass;
    const double expectedLiquidRate = ((magmaOceanVerticalMixingCoefficientWattsPerSquareMeterKelvin *
                                        std::cbrt(1.0 / magmaOceanVerticalMixingReferenceTemperatureDifferenceKelvin)) /
                                       mantleSpecificHeatCapacityJoulesPerKilogramKelvin) *
                                      mushProbeStepSeconds * inverseReducedMass;

    const double conductiveVerticalConductance =
        mantleThermalConductivityWattsPerMeterKelvin / (0.5 * mantleTotalThicknessMeters);
    const double solidOverLiquidConductance = measureImpliedConductance(1'800.0, 640.0, 1.0e13);
    const double subPercolationConductance = measureImpliedConductance(1'950.0, 490.0, 1.0e13);
    const double belowOnsetConductance = measureImpliedConductance(1'980.0, 460.0, 1.0e13);
    const double aboveOnsetConductance = measureImpliedConductance(1'985.0, 455.0, 1.0e10);
    const double midMushConductance = measureImpliedConductance(2'020.0, 420.0, 1.0e10);
    const double solidOverLiquidStepSeconds = 1.0e6 * secondsPerYear;
    const std::array<double, 1> solidSingleUpperMass{upperMass};
    const double solidStartUpperEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(1'800.0, upperMass);
    std::array<double, 1> solidUpperEnthalpy{solidStartUpperEnthalpy};
    std::array<double, 1> solidLowerEnthalpy{computeMantleColumnEnthalpyJoulesPerSquareMeter(2'440.0, lowerMass)};
    std::array<double, 1> solidUpperTemperature{1'800.0};
    std::array<double, 1> solidLowerTemperature{2'440.0};
    std::array<double, 1> solidUpperRadiogenic{0.5 * upperMass};
    std::array<double, 1> solidLowerRadiogenic{1.5 * lowerMass};
    const std::array<double, 1> solidViscosity{computeMantleDynamicViscosityPascalSeconds(1'800.0)};
    const bool solidOverLiquidSucceeded = applyConservativeMantleVerticalMixing(
        1U, defaultConfiguration, solidOverLiquidStepSeconds, solidSingleUpperMass, lowerMass, solidViscosity,
        solidUpperEnthalpy, solidLowerEnthalpy, solidUpperTemperature, solidLowerTemperature, solidUpperRadiogenic,
        solidLowerRadiogenic);
    const double solidConvectiveHeat = (solidUpperEnthalpy[0U] - solidStartUpperEnthalpy) -
                                       conductiveVerticalConductance * solidOverLiquidStepSeconds *
                                           (solidLowerTemperature[0U] - solidUpperTemperature[0U]);
    const double solidReconstructedMass =
        (solidUpperRadiogenic[0U] - 0.5 * upperMass) /
        ((solidLowerRadiogenic[0U] / lowerMass) - (solidUpperRadiogenic[0U] / upperMass));
    const double solidReconstructedHeat =
        solidReconstructedMass * ((solidLowerEnthalpy[0U] / lowerMass) - (solidUpperEnthalpy[0U] / upperMass));
    const double expectedSolidOverLiquidConvectiveConductance =
        std::max(0.0, solidOverLiquidConductance - conductiveVerticalConductance);
    const bool mushAndLockupInterfaceValid =
        mushEffectiveSpecificHeat > 2.0 * mantleSpecificHeatCapacityJoulesPerKilogramKelvin &&
        std::abs(mushImpliedRate - expectedMushRate) < 1.0e-2 * expectedMushRate &&
        std::abs(liquidImpliedRate - expectedLiquidRate) < 1.0e-2 * expectedLiquidRate &&
        mushImpliedRate < 0.45 * liquidImpliedRate && solidOverLiquidConductance < 1.0e-2 &&
        subPercolationConductance < 1.0e-2 && belowOnsetConductance < 1.0e-2 && aboveOnsetConductance > 1.0e-2 &&
        aboveOnsetConductance < 0.5 && midMushConductance > aboveOnsetConductance &&
        expectedSolidOverLiquidConvectiveConductance > 1.0e-4 && solidOverLiquidSucceeded &&
        solidConvectiveHeat > 0.0 &&
        std::abs(solidReconstructedHeat - solidConvectiveHeat) < 1.0e-10 * solidConvectiveHeat;
    requireSimulationCondition(
        failureCount,
        verticalRadiogenicContinuityValid && std::abs(cubeRootConductanceRatio - 2.0) < 1.0e-3 &&
            mushAndLockupInterfaceValid,
        "Magma-ocean vertical mixing scales as Solomatov Ra^(1/3), gates on Patankar harmonic interface melt across "
        "lockup, applies exact secant c_p_eff, eliminates dT=0+ HPE jump, and conserves <1e-13");

    // 2. Arrhenius viscosity stays unclamped across [1,161.4 K, 2,091.4 K] (including rheological lockup 2,079.76 K ->
    //    1.101e19 Pa*s > 1e19 Pa*s) and clamps strictly outside that window at [1e19, 1e25] Pa*s.
    const auto analyticArrhenius = [](double temperatureKelvin) {
        return mantleReferenceDynamicViscosityPascalSeconds *
               std::exp(mantleActivationTemperatureKelvin *
                        (1.0 / temperatureKelvin - 1.0 / solidMantleReferencePotentialTemperatureKelvin));
    };
    bool arrheniusWindowUnclamped = true;
    for (const double probeTemperature : {1'250.0, 1'450.0, 1'600.0, 1'820.0, 2'000.0, 2'079.76}) {
        const double actual = computeMantleDynamicViscosityPascalSeconds(probeTemperature);
        const double expected = analyticArrhenius(probeTemperature);
        if (std::abs(actual - expected) > 1.0e-12 * expected ||
            actual <= mantleMinimumConvectiveViscosityPascalSeconds ||
            actual >= mantleMaximumConvectiveViscosityPascalSeconds) {
            arrheniusWindowUnclamped = false;
        }
    }
    const bool viscosityClampsAtPhysicalLimits =
        arrheniusWindowUnclamped &&
        computeMantleDynamicViscosityPascalSeconds(3'600.0) == mantleMinimumConvectiveViscosityPascalSeconds &&
        computeMantleDynamicViscosityPascalSeconds(900.0) == mantleMaximumConvectiveViscosityPascalSeconds;
    requireSimulationCondition(
        failureCount, viscosityClampsAtPhysicalLimits,
        "Arrhenius viscosity remains unclamped across [1,250 K, 2,079.76 K] through lockup and clamps at [1e19, 1e25] "
        "Pa*s");

    // 3. Thermal lithosphere thickness continuity across dT -> 0+ and 8.33/8.34 K at g = 9.81 and g = 0.
    bool lithosphereContinuityValid = true;
    for (const double mantleTemperature : {1'600.0, 2'060.0}) {
        const double meltFraction = computeMantleMeltFraction(mantleTemperature);
        for (const double gravity : {gravity::standardGravityMetersPerSecondSquared, 0.0}) {
            const double zeroThickness =
                computeThermalLithosphereThicknessMeters(mantleTemperature, mantleTemperature, 0.0, gravity);
            const double belowFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(
                mantleTemperature, mantleTemperature - 8.33, meltFraction, gravity);
            const double aboveFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(
                mantleTemperature, mantleTemperature - 8.34, meltFraction, gravity);
            const double belowThickness = computeThermalLithosphereThicknessMeters(
                mantleTemperature, mantleTemperature - 8.33, belowFlux, gravity);
            const double aboveThickness = computeThermalLithosphereThicknessMeters(
                mantleTemperature, mantleTemperature - 8.34, aboveFlux, gravity);
            const double tinyFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(
                mantleTemperature, mantleTemperature - 1.0e-6, meltFraction, gravity);
            const double tinyThickness = computeThermalLithosphereThicknessMeters(
                mantleTemperature, mantleTemperature - 1.0e-6, tinyFlux, gravity);
            if (!(zeroThickness > 0.0) || std::abs(aboveThickness - belowThickness) > 50.0 ||
                std::abs(tinyThickness - zeroThickness) > 0.05 * zeroThickness) {
                lithosphereContinuityValid = false;
            }
        }
    }
    requireSimulationCondition(
        failureCount, lithosphereContinuityValid,
        "Thermal lithosphere thickness is continuous across dT -> 0+ and 8.33 K at g=9.81 and g=0");
}

} // namespace derivean::simulation::test
