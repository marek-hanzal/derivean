#include "column-thermal/fn/ColumnThermalSolverInternal.hpp"

#include "column-thermal/constant/ColumnThermalConstants.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnThermal::detail {

ImplicitTwoNodeResult solveImplicitTwoNodeFixedMobility(double initialMantleEnergyJoules,
                                                        double initialCrustEnergyJoules, double crustMeltMobility,
                                                        double mantleMeltMobility,
                                                        double referenceCrustTemperatureKelvin,
                                                        double referenceMantleTemperatureKelvin,
                                                        const ImplicitTwoNodeParameters& parameters) noexcept {
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    const double area = parameters.areaSquareMeters;
    const double duration = parameters.durationSeconds;
    const double mantleMass = parameters.mantleMassKilograms;
    const auto& mantlePhase = planetColumns::upperMantlePhaseProperties();
    const double mantleSolidCapacity = mantleMass * mantlePhase.specificHeatJoulesPerKilogramKelvin;
    const double mantleLatentSpan =
        std::max(mantlePhase.liquidusTemperatureKelvin - mantlePhase.solidusTemperatureKelvin, 1.0);
    const double mantleMeltingCapacity = mantleMass * (mantlePhase.specificHeatJoulesPerKilogramKelvin +
                                                       mantlePhase.latentHeatJoulesPerKilogram / mantleLatentSpan);

    const double crustMass = parameters.crustMassKilograms;
    const auto phase =
        planetColumns::computeCrustPhaseProperties(parameters.felsicMassFraction, parameters.ironMassFraction);
    const double latentSpan = std::max(phase.liquidusTemperatureKelvin - phase.solidusTemperatureKelvin, 1.0);
    const double meltingSpecificHeat =
        phase.specificHeatJoulesPerKilogramKelvin + phase.latentHeatJoulesPerKilogram / latentSpan;

    constexpr double cosmicBackgroundFourthPower =
        cosmicMicrowaveBackgroundTemperatureKelvin * cosmicMicrowaveBackgroundTemperatureKelvin *
        cosmicMicrowaveBackgroundTemperatureKelvin * cosmicMicrowaveBackgroundTemperatureKelvin;
    const double effectiveEmissivity =
        parameters.effectiveRadiativeEmissivity > 0.0 ? parameters.effectiveRadiativeEmissivity : parameters.emissivity;
    const double spaceFlux = effectiveEmissivity * stefanBoltzmann * cosmicBackgroundFourthPower;
    const double totalDownwellingFlux =
        parameters.absorbedSolarFluxWattsPerSquareMeter + parameters.lateralHeatFluxWattsPerSquareMeter + spaceFlux;
    const double solarEnergyJoules = parameters.absorbedSolarFluxWattsPerSquareMeter * area * duration;
    const double lateralHeatEnergyJoules = parameters.lateralHeatFluxWattsPerSquareMeter * area * duration;

    const CoupledColumnConductances conductances = evaluateCoupledColumnThermalConductances(
        parameters, crustMeltMobility, mantleMeltMobility, referenceCrustTemperatureKelvin,
        referenceMantleTemperatureKelvin, phase.specificHeatJoulesPerKilogramKelvin,
        mantlePhase.specificHeatJoulesPerKilogramKelvin, effectiveEmissivity, std::max(0.0, totalDownwellingFlux));
    const double surfaceConductance = conductances.surfaceConductanceWattsPerSquareMeterKelvin;
    const double mantleCrustConductancePerArea = conductances.mantleCrustConductanceWattsPerSquareMeterKelvin;

    // Planet-scaled lower-mantle adiabat multiplier: T_lower_mantle = exp(adiabatExponent) * T_m.
    const double adiabatExponent = std::clamp(planetColumns::mantleAdiabatCompressionReductionFactor *
                                                  planetColumns::mantleThermalExpansionCoefficientPerKelvin *
                                                  std::max(parameters.surfaceGravityMetersPerSecondSquared, 0.0) *
                                                  std::max(parameters.mantleDepthMeters, 0.0) /
                                                  planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin,
                                              0.0, 2.5);
    const double lowerMantleAdiabatMultiplier = std::exp(adiabatExponent);

    const double coreConductanceTime = (planetColumns::mantleThermalConductivityWattsPerMeterKelvin /
                                        std::max(parameters.coreBoundaryLayerThicknessMeters, 1.0)) *
                                       parameters.coreBoundaryAreaSquareMeters * duration;
    const double mantleCrustConductanceTime = mantleCrustConductancePerArea * area * duration;

    // Exact closed-form 3-segment piecewise-linear elimination of T_m(T_c) from Backward-Euler mantle energy balance
    // including 3 GPa peridotite fusion latent heat:
    //   E_m(T_m) + (G_cmb * dt * adiabatMultiplier + G_mc * dt) * T_m =
    //     E_m0 + Q_rad,m + G_cmb * dt * T_core + G_mc * dt * T_c.
    const double mantleLinearCoupling = coreConductanceTime * lowerMantleAdiabatMultiplier + mantleCrustConductanceTime;
    const double mantleSolidDenominator = std::max(mantleSolidCapacity + mantleLinearCoupling, 1.0);
    const double mantleMeltingDenominator = std::max(mantleMeltingCapacity + mantleLinearCoupling, 1.0);
    const double mantleLatentEnergyTotal = mantleMass * mantlePhase.latentHeatJoulesPerKilogram;
    const double mantleSolidusRightHandThreshold = mantleSolidDenominator * mantlePhase.solidusTemperatureKelvin;
    const double mantleLiquidusRightHandThreshold =
        mantleSolidDenominator * mantlePhase.liquidusTemperatureKelvin + mantleLatentEnergyTotal;
    const double mantleRightHandBase = initialMantleEnergyJoules + parameters.mantleRadiogenicEnergyJoules +
                                       coreConductanceTime * parameters.coreTemperatureKelvin;

    auto evaluateResidualAndDerivative = [&](double trialCrustTemperature, double& skinTemperatureOutput,
                                             double& emittedEnergyOutput, double& mantleTemperatureOutput,
                                             double& derivativeOutput) noexcept -> double {
        const double trialCrustEnergy =
            crustMass * planetColumns::crustSpecificEnthalpyWithProperties(trialCrustTemperature, phase);
        const double crustCapacityAtTemperature =
            crustMass * ((trialCrustTemperature > phase.solidusTemperatureKelvin &&
                          trialCrustTemperature < phase.liquidusTemperatureKelvin)
                             ? meltingSpecificHeat
                             : phase.specificHeatJoulesPerKilogramKelvin);

        skinTemperatureOutput = solveSurfaceSkinTemperatureKelvin(trialCrustTemperature, surfaceConductance,
                                                                  totalDownwellingFlux, effectiveEmissivity);
        const double skinThirdPower = skinTemperatureOutput * skinTemperatureOutput * skinTemperatureOutput;
        const double skinFourthPower = skinThirdPower * skinTemperatureOutput;
        const double netRadiationFlux =
            effectiveEmissivity * stefanBoltzmann * (skinFourthPower - cosmicBackgroundFourthPower);
        emittedEnergyOutput = netRadiationFlux * area * duration;

        const double linearizedRadiation = 4.0 * effectiveEmissivity * stefanBoltzmann * skinThirdPower;
        const double emittedDerivative =
            (area * duration) *
            ((linearizedRadiation * surfaceConductance) / std::max(linearizedRadiation + surfaceConductance, 1.0e-30));

        const double mantleRightHandSide = mantleRightHandBase + mantleCrustConductanceTime * trialCrustTemperature;
        double mantleTemperatureSlope = 0.0;
        if (mantleRightHandSide <= mantleSolidusRightHandThreshold) {
            mantleTemperatureOutput = mantleRightHandSide / mantleSolidDenominator;
            mantleTemperatureSlope = mantleCrustConductanceTime / mantleSolidDenominator;
        } else if (mantleRightHandSide >= mantleLiquidusRightHandThreshold) {
            mantleTemperatureOutput = (mantleRightHandSide - mantleLatentEnergyTotal) / mantleSolidDenominator;
            mantleTemperatureSlope = mantleCrustConductanceTime / mantleSolidDenominator;
        } else {
            mantleTemperatureOutput =
                mantlePhase.solidusTemperatureKelvin +
                (mantleRightHandSide - mantleSolidusRightHandThreshold) / mantleMeltingDenominator;
            mantleTemperatureSlope = mantleCrustConductanceTime / mantleMeltingDenominator;
        }
        const double mantleToCrustEnergy =
            mantleCrustConductanceTime * (mantleTemperatureOutput - trialCrustTemperature);
        const double mantleToCrustDerivative = -mantleCrustConductanceTime * (1.0 - mantleTemperatureSlope);

        derivativeOutput = crustCapacityAtTemperature + emittedDerivative - mantleToCrustDerivative;
        return (trialCrustEnergy - initialCrustEnergyJoules) - parameters.crustRadiogenicEnergyJoules -
               solarEnergyJoules - lateralHeatEnergyJoules + emittedEnergyOutput - mantleToCrustEnergy;
    };

    const double initialMantleTemperature =
        mantleMass > 0.0
            ? planetColumns::invertMantleSpecificEnthalpy(initialMantleEnergyJoules / mantleMass).temperatureKelvin
            : referenceMantleTemperatureKelvin;
    const double initialCrustTemperature =
        crustMass > 0.0
            ? planetColumns::invertCrustSpecificEnthalpyWithProperties(initialCrustEnergyJoules / crustMass, phase)
                  .temperatureKelvin
            : initialMantleTemperature;

    double lowTemperature = cosmicMicrowaveBackgroundTemperatureKelvin;
    double highTemperature =
        std::max({initialCrustTemperature, initialMantleTemperature, parameters.coreTemperatureKelvin, 3000.0}) + 500.0;
    double skinTemperature = initialCrustTemperature;
    double emittedEnergy = 0.0;
    double mantleTemperature = initialMantleTemperature;
    double derivative = 1.0;

    double crustTemperature = std::clamp(initialCrustTemperature, lowTemperature, highTemperature);
    const double energyScale = std::max({initialCrustEnergyJoules, initialMantleEnergyJoules * 1.0e-4, 1.0});
    bool evaluatedAtCurrentTemperature = false;
    bool highBoundVerified = false;
    for (int iteration = 0; iteration < 48; ++iteration) {
        const double residual = evaluateResidualAndDerivative(crustTemperature, skinTemperature, emittedEnergy,
                                                              mantleTemperature, derivative);
        evaluatedAtCurrentTemperature = true;
        if (residual < 0.0) {
            lowTemperature = crustTemperature;
            if (!highBoundVerified) {
                double boundSkinTemperature = 0.0;
                double boundEmittedEnergy = 0.0;
                double boundMantleTemperature = 0.0;
                double boundDerivative = 1.0;
                while (evaluateResidualAndDerivative(highTemperature, boundSkinTemperature, boundEmittedEnergy,
                                                     boundMantleTemperature, boundDerivative) < 0.0 &&
                       highTemperature < 1.0e5) {
                    highTemperature *= 2.0;
                }
                highBoundVerified = true;
            }
        } else {
            highTemperature = crustTemperature;
            highBoundVerified = true;
        }
        if (std::abs(residual) <= 1.0e-15 * energyScale ||
            (highTemperature - lowTemperature) <= 1.0e-14 * std::max(1.0, crustTemperature)) {
            break;
        }
        double candidate = crustTemperature;
        if (derivative > 0.0) {
            const double step = residual / derivative;
            if (std::abs(step) <= 1.0e-14 * std::max(1.0, crustTemperature)) {
                break;
            }
            candidate = crustTemperature - step;
        }
        if (!(candidate > lowTemperature && candidate < highTemperature)) {
            candidate = 0.5 * (lowTemperature + highTemperature);
        }
        crustTemperature = candidate;
        evaluatedAtCurrentTemperature = false;
    }

    if (!evaluatedAtCurrentTemperature) {
        (void)evaluateResidualAndDerivative(crustTemperature, skinTemperature, emittedEnergy, mantleTemperature,
                                            derivative);
    }
    const double coreHeatExtracted =
        coreConductanceTime * (parameters.coreTemperatureKelvin - lowerMantleAdiabatMultiplier * mantleTemperature);
    // Compute finalCrustEnergy directly from the converged implicit root to prevent catastrophic cancellation between
    // O(1e29 J) radiative/conductive fluxes when a stretched ridge column has very thin crust mass, then close
    // mantleToCrustEnergy algebraically from the exact crust balance so total energy is conserved to machine precision.
    const double finalCrustEnergy =
        crustMass > 0.0 ? crustMass * planetColumns::crustSpecificEnthalpyWithProperties(crustTemperature, phase) : 0.0;
    const double mantleToCrustEnergy = (finalCrustEnergy - initialCrustEnergyJoules) -
                                       parameters.crustRadiogenicEnergyJoules - solarEnergyJoules -
                                       lateralHeatEnergyJoules + emittedEnergy;
    const double netMantleEnergyDelta =
        parameters.mantleRadiogenicEnergyJoules + coreHeatExtracted - mantleToCrustEnergy;
    const double finalMantleEnergy = initialMantleEnergyJoules + netMantleEnergyDelta;
    const auto finalCrustState =
        crustMass > 0.0 ? planetColumns::invertCrustSpecificEnthalpyWithProperties(finalCrustEnergy / crustMass, phase)
                        : planetColumns::CrustThermalState{crustTemperature, 0.0};
    const auto finalMantleState = mantleMass > 0.0
                                      ? planetColumns::invertMantleSpecificEnthalpy(finalMantleEnergy / mantleMass)
                                      : planetColumns::MantleThermalState{mantleTemperature, 0.0};

    return ImplicitTwoNodeResult{
        .mantleEnergyJoules = finalMantleEnergy,
        .mantleTemperatureKelvin = finalMantleState.temperatureKelvin,
        .crustEnergyJoules = finalCrustEnergy,
        .crustTemperatureKelvin = finalCrustState.temperatureKelvin,
        .liquidFraction = finalCrustState.liquidFraction,
        .skinTemperatureKelvin = skinTemperature,
        .radiatedEnergyJoules = emittedEnergy,
        .solarEnergyJoules = solarEnergyJoules,
        .lateralHeatEnergyJoules = lateralHeatEnergyJoules,
        .coreHeatExtractedJoules = coreHeatExtracted,
        .mantleToCrustEnergyJoules = mantleToCrustEnergy,
        .endMantleLiquidFraction = finalMantleState.liquidFraction,
    };
}

} // namespace derivean::simulation::columnThermal::detail
