#include "column-thermal/fn/ColumnThermalSolverInternal.hpp"

#include "column-thermal/constant/ColumnThermalConstants.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "column-thermal/fn/FastErrorFunction.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnThermal::detail {

double computeTurbulentMagmaConvectiveBasePrefactor(double thermalConductivityWattsPerMeterKelvin,
                                                    double densityKilogramsPerCubicMeter,
                                                    double specificHeatCapacityJoulesPerKilogramKelvin,
                                                    double thermalExpansionCoefficientPerKelvin,
                                                    double surfaceGravityMetersPerSecondSquared) noexcept {
    const double conductivity = std::max(thermalConductivityWattsPerMeterKelvin, 0.1);
    const double density = std::max(densityKilogramsPerCubicMeter, 100.0);
    const double specificHeat = std::max(specificHeatCapacityJoulesPerKilogramKelvin, 100.0);
    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.05);
    const double thermalDiffusivity = conductivity / (density * specificHeat);
    const double baseRayleighFactorPerKelvin =
        (density * gravity * std::max(thermalExpansionCoefficientPerKelvin, 1.0e-6)) /
        std::max(thermalDiffusivity * liquidSilicateViscosityPrefactorPascalSeconds, 1.0e-30);
    return turbulentMagmaConvectionNusseltPrefactor * conductivity * std::cbrt(baseRayleighFactorPerKelvin);
}

void ensureTurbulentConvectiveBasePrefactors(const ImplicitTwoNodeParameters& parameters,
                                             PreparedImplicitTwoNodeContext& contextInOut) noexcept {
    if (contextInOut.hasTurbulentPrefactors) {
        return;
    }
    if (parameters.precomputedBasaltTurbulentBasePrefactor > 0.0 && parameters.felsicMassFraction == 0.0 &&
        parameters.ironMassFraction == 0.0) {
        contextInOut.crustTurbulentConvectiveBasePrefactor = parameters.precomputedBasaltTurbulentBasePrefactor;
    } else {
        contextInOut.crustTurbulentConvectiveBasePrefactor = computeTurbulentMagmaConvectiveBasePrefactor(
            parameters.crustConductivityWattsPerMeterKelvin,
            planetColumns::referenceBasaltDensityKilogramsPerCubicMeter,
            contextInOut.crustPhase.specificHeatJoulesPerKilogramKelvin,
            planetColumns::mantleThermalExpansionCoefficientPerKelvin, parameters.surfaceGravityMetersPerSecondSquared);
    }
    if (parameters.precomputedMantleTurbulentBasePrefactor > 0.0) {
        contextInOut.mantleTurbulentConvectiveBasePrefactor = parameters.precomputedMantleTurbulentBasePrefactor;
    } else {
        const auto& mantlePhase = planetColumns::upperMantlePhaseProperties();
        contextInOut.mantleTurbulentConvectiveBasePrefactor = computeTurbulentMagmaConvectiveBasePrefactor(
            planetColumns::mantleThermalConductivityWattsPerMeterKelvin,
            planetColumns::referenceMantleDensityKilogramsPerCubicMeter,
            mantlePhase.specificHeatJoulesPerKilogramKelvin, planetColumns::mantleThermalExpansionCoefficientPerKelvin,
            parameters.surfaceGravityMetersPerSecondSquared);
    }
    contextInOut.hasTurbulentPrefactors = true;
}

PreparedImplicitTwoNodeContext prepareImplicitTwoNodeContext(const ImplicitTwoNodeParameters& parameters,
                                                             bool prepareTurbulentPrefactors) noexcept {
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    constexpr double cosmicBackgroundFourthPower =
        cosmicMicrowaveBackgroundTemperatureKelvin * cosmicMicrowaveBackgroundTemperatureKelvin *
        cosmicMicrowaveBackgroundTemperatureKelvin * cosmicMicrowaveBackgroundTemperatureKelvin;
    const auto& mantlePhase = planetColumns::upperMantlePhaseProperties();
    const double mantleMass = parameters.mantleMassKilograms;
    const double mantleLatentSpan =
        std::max(mantlePhase.liquidusTemperatureKelvin - mantlePhase.solidusTemperatureKelvin, 1.0);
    const auto crustPhase =
        planetColumns::computeCrustPhaseProperties(parameters.felsicMassFraction, parameters.ironMassFraction);
    const double crustLatentSpan =
        std::max(crustPhase.liquidusTemperatureKelvin - crustPhase.solidusTemperatureKelvin, 1.0);
    const double effectiveEmissivity =
        parameters.effectiveRadiativeEmissivity > 0.0 ? parameters.effectiveRadiativeEmissivity : parameters.emissivity;

    // Exact layered series thermal resistance (upper half-crust R_upper, lower half-crust R_lower + mantle lid k_m),
    // reducing identically to crystalline h_half / k_c when porous sedimentary cover is absent.
    const double crustHalfDepth =
        std::max(1.0, 0.5 * std::min(parameters.crustThicknessMeters, parameters.lithosphereThicknessMeters));
    const double lowerCrustLidDepth = std::max(
        0.0, std::min(parameters.crustThicknessMeters, parameters.lithosphereThicknessMeters) - crustHalfDepth);
    const double subCrustMantleLidDepth =
        std::max(0.0, parameters.lithosphereThicknessMeters - parameters.crustThicknessMeters);
    const double lidCrustFraction =
        parameters.crustThicknessMeters > 0.0
            ? std::clamp(parameters.lithosphereThicknessMeters / parameters.crustThicknessMeters, 0.0, 1.0)
            : 0.0;
    const bool useLayeredThermalResistance = parameters.crustalThermalResistanceSquareMeterKelvinPerWatt > 0.0 &&
                                             parameters.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt > 0.0;
    const double solidSurfaceResistance =
        useLayeredThermalResistance
            ? std::max(1.0 / std::max(parameters.crustConductivityWattsPerMeterKelvin, 0.1),
                       parameters.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt * lidCrustFraction)
            : (crustHalfDepth / parameters.crustConductivityWattsPerMeterKelvin);
    const double lowerCrustResistance =
        useLayeredThermalResistance
            ? std::max(0.0, (parameters.crustalThermalResistanceSquareMeterKelvinPerWatt -
                             parameters.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt) *
                                lidCrustFraction)
            : (lowerCrustLidDepth / parameters.crustConductivityWattsPerMeterKelvin);
    const double solidMantleCrustResistance = std::max(
        solidSurfaceResistance,
        lowerCrustResistance + (subCrustMantleLidDepth / planetColumns::mantleThermalConductivityWattsPerMeterKelvin));

    double lowerMantleAdiabatMultiplier = parameters.precomputedLowerMantleAdiabatMultiplier;
    if (!(lowerMantleAdiabatMultiplier > 0.0)) {
        const double adiabatExponent = std::clamp(planetColumns::mantleAdiabatCompressionReductionFactor *
                                                      planetColumns::mantleThermalExpansionCoefficientPerKelvin *
                                                      std::max(parameters.surfaceGravityMetersPerSecondSquared, 0.0) *
                                                      std::max(parameters.mantleDepthMeters, 0.0) /
                                                      planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin,
                                                  0.0, 2.5);
        lowerMantleAdiabatMultiplier = std::exp(adiabatExponent);
    }

    PreparedImplicitTwoNodeContext context{
        .crustPhase = crustPhase,
        .crustMeltingSpecificHeatJoulesPerKilogramKelvin =
            crustPhase.specificHeatJoulesPerKilogramKelvin + crustPhase.latentHeatJoulesPerKilogram / crustLatentSpan,
        .mantleSolidCapacityJoulesPerKelvin = mantleMass * mantlePhase.specificHeatJoulesPerKilogramKelvin,
        .mantleMeltingCapacityJoulesPerKelvin =
            mantleMass * (mantlePhase.specificHeatJoulesPerKilogramKelvin +
                          mantlePhase.latentHeatJoulesPerKilogram / mantleLatentSpan),
        .mantleLatentEnergyTotalJoules = mantleMass * mantlePhase.latentHeatJoulesPerKilogram,
        .effectiveEmissivity = effectiveEmissivity,
        .spaceFluxWattsPerSquareMeter = effectiveEmissivity * stefanBoltzmann * cosmicBackgroundFourthPower,
        .solidSurfaceConductanceWattsPerSquareMeterKelvin = 1.0 / solidSurfaceResistance,
        .solidMantleCrustConductanceWattsPerSquareMeterKelvin = 1.0 / solidMantleCrustResistance,
        .lowerMantleAdiabatMultiplier = lowerMantleAdiabatMultiplier,
        .coreConductanceWattsPerKelvin = (planetColumns::mantleThermalConductivityWattsPerMeterKelvin /
                                          std::max(parameters.coreBoundaryLayerThicknessMeters, 1.0)) *
                                         parameters.coreBoundaryAreaSquareMeters,
    };
    if (prepareTurbulentPrefactors) {
        ensureTurbulentConvectiveBasePrefactors(parameters, context);
    }
    return context;
}

ImplicitTwoNodeResult solveMidpointPolishedThermalSubstep(
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double startCrustMobility,
    double startMantleMobility, double startMantleLiquidFraction, double startCrustTemperatureKelvin,
    double startMantleTemperatureKelvin, const ImplicitTwoNodeResult& trialResult, double trialEndCrustMobility,
    const ImplicitTwoNodeParameters& parameters, PreparedImplicitTwoNodeContext& contextInOut) noexcept {
    const double resolvedStartMantleMobility = (startCrustMobility > minimumTurbulentMagmaConvectionMobility)
                                                   ? startMantleMobility
                                                   : evaluateFastColumnSmoothMeltMobility(startMantleLiquidFraction);
    const double endMantleMobility = evaluateFastColumnSmoothMeltMobility(trialResult.endMantleLiquidFraction);
    if (std::abs(trialEndCrustMobility - startCrustMobility) <= 1.0e-5 &&
        std::abs(endMantleMobility - resolvedStartMantleMobility) <= 1.0e-5 &&
        std::abs(trialResult.crustTemperatureKelvin - startCrustTemperatureKelvin) <= 0.5 &&
        std::abs(trialResult.mantleTemperatureKelvin - startMantleTemperatureKelvin) <= 0.5) {
        ImplicitTwoNodeResult accepted = trialResult;
        accepted.endMeltMobility = trialEndCrustMobility;
        accepted.endMantleMobility = endMantleMobility;
        return accepted;
    }

    const double midpointCrustMobility = 0.5 * (startCrustMobility + trialEndCrustMobility);
    const double midpointMantleMobility = 0.5 * (resolvedStartMantleMobility + endMantleMobility);
    const double midpointCrustTemperatureKelvin =
        0.5 * (startCrustTemperatureKelvin + trialResult.crustTemperatureKelvin);
    const double midpointMantleTemperatureKelvin =
        0.5 * (startMantleTemperatureKelvin + trialResult.mantleTemperatureKelvin);
    ImplicitTwoNodeParameters polishParameters = parameters;
    polishParameters.initialSkinTemperatureGuessKelvin = trialResult.skinTemperatureKelvin;
    ImplicitTwoNodeResult polished = solveImplicitTwoNodeFixedMobilityPrepared(
        initialMantleEnergyJoules, initialCrustEnergyJoules, startMantleTemperatureKelvin, startCrustTemperatureKelvin,
        midpointCrustMobility, midpointMantleMobility, midpointCrustTemperatureKelvin, midpointMantleTemperatureKelvin,
        trialResult.crustTemperatureKelvin, polishParameters, contextInOut);
    polished.endMeltMobility = evaluateFastColumnSmoothMeltMobility(polished.liquidFraction);
    polished.endMantleMobility = evaluateFastColumnSmoothMeltMobility(polished.endMantleLiquidFraction);
    return polished;
}

} // namespace derivean::simulation::columnThermal::detail
