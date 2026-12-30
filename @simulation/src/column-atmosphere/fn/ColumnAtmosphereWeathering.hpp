// Cohesive coupled carbonate-silicate weathering thermostat ODE solver (333 lines): backward-Euler Walker-Hays-Kasting
// (1981) / Sleep & Zahnle (2001) / Foley (2015) / Krissansen-Totton et al. (2018) drawdown using safeguarded Illinois
// root-finding for both radiative-equilibrium temperature and CO2 mass balance.
#pragma once

#include "astronomy/solar/fn/EvaluateGoughSolarConstant.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/EquilibrateAtmosphericVaporPhases.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnAtmosphere {
namespace detail {

// Safeguarded Illinois (modified regula falsi) solver on a bracket [lowerBound, upperBound] with lowerResidual < 0 <=
// upperResidual, converging superlinearly while strictly preserving the monotonic bracket invariant.
template <typename EvaluateResidual>
[[nodiscard]] inline double solveMonotonicBracketIllinois(double lowerBound, double upperBound, double lowerResidual,
                                                          double upperResidual, double bracketTolerance,
                                                          double residualTolerance, int maximumIterations,
                                                          EvaluateResidual&& evaluateResidual) noexcept {
    double scaledLowerResidual = lowerResidual;
    double scaledUpperResidual = upperResidual;
    int lastUpdatedSide = 0;
    for (int iteration = 0; iteration < maximumIterations; ++iteration) {
        const double span = upperBound - lowerBound;
        if (span <= bracketTolerance) {
            break;
        }
        double candidate = 0.5 * (lowerBound + upperBound);
        const double residualSpan = scaledUpperResidual - scaledLowerResidual;
        if (residualSpan > 0.0 && (iteration % 5) != 4) {
            const double secantPoint = lowerBound - scaledLowerResidual * (span / residualSpan);
            const double margin = 1.0e-9 * span;
            if (secantPoint > lowerBound + margin && secantPoint < upperBound - margin) {
                candidate = secantPoint;
            }
        }
        const double residual = evaluateResidual(candidate);
        if (std::abs(residual) <= residualTolerance) {
            return candidate;
        }
        if (residual >= 0.0) {
            upperBound = candidate;
            scaledUpperResidual = residual;
            if (lastUpdatedSide == 1) {
                scaledLowerResidual *= 0.5;
            }
            lastUpdatedSide = 1;
        } else {
            lowerBound = candidate;
            scaledLowerResidual = residual;
            if (lastUpdatedSide == -1) {
                scaledUpperResidual *= 0.5;
            }
            lastUpdatedSide = -1;
        }
    }
    return 0.5 * (lowerBound + upperBound);
}

} // namespace detail

inline double solveCoupledCarbonateSilicateWeathering(planetColumns::PlanetColumns& columns,
                                                      const GlobalColumnSurfaceSummary& surface,
                                                      const time::PhysicalInterval& interval,
                                                      double volcanicAndArcCarbonDioxideSupplyKilograms) noexcept {
    auto& atmosphere = columns.atmosphere;
    const double durationSeconds = interval.durationSeconds.toDouble();
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double surfaceArea = surface.totalSurfaceAreaSquareMeters;
    const double areaScale = surfaceArea / earthReferenceSurfaceAreaSquareMeters;
    const double totalCondensedWater = std::max(0.0, atmosphere.condensedSurfaceWaterMassKilograms) +
                                       std::max(0.0, surface.totalSpatialSurfaceWaterMassKilograms);
    const double waterAvailability = math::evaluateSmoothStep(
        0.0, std::max(1.0, 0.02 * earthReferenceOceanMassKilograms * areaScale), totalCondensedWater);
    const double initialMass = std::max(0.0, atmosphere.atmosphericCarbonDioxideMassKilograms);
    const double totalSupply = std::max(0.0, volcanicAndArcCarbonDioxideSupplyKilograms);

    if (!(waterAvailability > 0.0) || !(initialMass + totalSupply > 0.0)) {
        atmosphere.atmosphericCarbonDioxideMassKilograms = initialMass + totalSupply;
        return 0.0;
    }

    const double durationYears = durationSeconds / chronology::secondsPerJulianYear;
    const std::uint32_t weatheringSubsteps =
        std::clamp(static_cast<std::uint32_t>(std::ceil(durationYears / 5.0e5)), 1U, 32U);
    const double substepYears = durationYears / static_cast<double>(weatheringSubsteps);
    const double substepDurationSeconds = durationSeconds / static_cast<double>(weatheringSubsteps);
    const double intervalBeginSeconds = interval.beginSeconds.toDouble();
    const double totalSurfaceWater = atmosphere.atmosphericWaterVaporMassKilograms + totalCondensedWater;
    const double supplyCapRate =
        (continentalWeatheringReferenceRateKilogramsPerYear + seafloorWeatheringReferenceRateKilogramsPerYear) *
        areaScale * supplyLimitedWeatheringMaximumMultiple;

    PlanetAtmosphereState trialAtmosphere = atmosphere;

    const auto evaluateNetOutgoingFluxWattsPerSquareMeter = [&](double candidateTemperatureKelvin,
                                                                double solarConstantWattsPerSquareMeter,
                                                                const GasColumnInventory& dryGasInventory) noexcept {
        const double waterSaturation = computeWaterSaturationVaporPressurePascals(candidateTemperatureKelvin);
        const double maximumVaporMass =
            computeDaltonSaturatedWaterVaporLimitKilograms(dryGasInventory, waterSaturation, surfaceArea, gravity);
        const double trialVaporMass = std::min(totalSurfaceWater, maximumVaporMass);
        trialAtmosphere.atmosphericWaterVaporMassKilograms = trialVaporMass;
        trialAtmosphere.condensedSurfaceWaterMassKilograms = std::max(0.0, totalSurfaceWater - trialVaporMass);
        refreshDerivedAtmosphereState(trialAtmosphere, gravity, surfaceArea, candidateTemperatureKelvin,
                                      surface.meanBareBondAlbedo);
        const double absorbedSolar =
            0.25 * solarConstantWattsPerSquareMeter * (1.0 - trialAtmosphere.effectiveBondAlbedo);
        const double surfaceInfraredTransmission =
            std::exp(-std::min(std::max(trialAtmosphere.infraredOpticalDepth, 0.0), 80.0));
        const double effectiveEmissivity =
            surface.meanSurfaceThermalEmissivity * surfaceInfraredTransmission +
            atmosphericPhotosphereReferenceEmissivity * (1.0 - surfaceInfraredTransmission);
        const double outgoingLongwave =
            (effectiveEmissivity * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
             candidateTemperatureKelvin * candidateTemperatureKelvin * candidateTemperatureKelvin *
             candidateTemperatureKelvin) /
            std::max(trialAtmosphere.greenhouseBlanketingFactor, 1.0);
        const double geothermalFlux = std::max(0.0, surface.meanBasalHeatFluxWattsPerSquareMeter);
        return outgoingLongwave - (absorbedSolar + geothermalFlux);
    };

    double warmEquilibriumTemperatureKelvin =
        std::clamp(surface.meanSurfaceTemperatureKelvin, 150.0, waterCriticalPointTemperatureKelvin);
    bool hasSubstepWarmBracket = false;

    const auto evaluateWeatheringRateKilogramsPerYear = [&](double trialCarbonDioxideMassKilograms,
                                                            double midpointSeconds) noexcept {
        if (!(trialCarbonDioxideMassKilograms > 0.0)) {
            return 0.0;
        }
        const double solarConstant = astronomy::evaluateGoughSolarConstantAtElapsedSeconds(
            columns.parameters.presentSolarConstantWattsPerSquareMeter, midpointSeconds);
        trialAtmosphere.atmosphericCarbonDioxideMassKilograms = trialCarbonDioxideMassKilograms;
        const GasColumnInventory dryGasInventory = computeDryGasColumnInventory(
            trialAtmosphere.atmosphericCarbonDioxideMassKilograms, trialAtmosphere.atmosphericNitrogenMassKilograms,
            trialAtmosphere.atmosphericSilicateVaporMassKilograms, trialAtmosphere.atmosphericOxygenMassKilograms);

        constexpr int coarseSegmentCount = 16;
        constexpr double minimumEquilibriumTemperatureKelvin = 150.0;
        const double maximumEquilibriumTemperatureKelvin = waterCriticalPointTemperatureKelvin;
        const double coarseStepKelvin = (maximumEquilibriumTemperatureKelvin - minimumEquilibriumTemperatureKelvin) /
                                        static_cast<double>(coarseSegmentCount);
        double lowerTemperature = minimumEquilibriumTemperatureKelvin;
        double upperTemperature = maximumEquilibriumTemperatureKelvin;
        double lowerResidual = 0.0;
        double upperResidual = 0.0;
        double equilibriumTemperature = maximumEquilibriumTemperatureKelvin;
        bool foundBracket = false;

        if (hasSubstepWarmBracket) {
            const double warmLow =
                std::max(minimumEquilibriumTemperatureKelvin, warmEquilibriumTemperatureKelvin - 6.0);
            const double warmHigh =
                std::min(maximumEquilibriumTemperatureKelvin, warmEquilibriumTemperatureKelvin + 2.0);
            if (warmHigh > warmLow) {
                const double warmLowResidual =
                    evaluateNetOutgoingFluxWattsPerSquareMeter(warmLow, solarConstant, dryGasInventory);
                const double warmHighResidual =
                    evaluateNetOutgoingFluxWattsPerSquareMeter(warmHigh, solarConstant, dryGasInventory);
                if (warmLowResidual < 0.0 && warmHighResidual >= 0.0) {
                    lowerTemperature = warmLow;
                    upperTemperature = warmHigh;
                    lowerResidual = warmLowResidual;
                    upperResidual = warmHighResidual;
                    foundBracket = true;
                }
            }
        }

        if (!foundBracket) {
            const double lowerBoundaryResidual = evaluateNetOutgoingFluxWattsPerSquareMeter(
                minimumEquilibriumTemperatureKelvin, solarConstant, dryGasInventory);
            if (lowerBoundaryResidual >= 0.0) {
                equilibriumTemperature = minimumEquilibriumTemperatureKelvin;
                warmEquilibriumTemperatureKelvin = equilibriumTemperature;
                hasSubstepWarmBracket = true;
            } else {
                double previousTemperature = minimumEquilibriumTemperatureKelvin;
                double previousResidual = lowerBoundaryResidual;
                for (int segment = 1; segment <= coarseSegmentCount; ++segment) {
                    const double sampleTemperature =
                        (segment == coarseSegmentCount)
                            ? maximumEquilibriumTemperatureKelvin
                            : (minimumEquilibriumTemperatureKelvin + static_cast<double>(segment) * coarseStepKelvin);
                    const double sampleResidual =
                        evaluateNetOutgoingFluxWattsPerSquareMeter(sampleTemperature, solarConstant, dryGasInventory);
                    if (sampleResidual >= 0.0) {
                        lowerTemperature = previousTemperature;
                        upperTemperature = sampleTemperature;
                        lowerResidual = previousResidual;
                        upperResidual = sampleResidual;
                        foundBracket = true;
                        break;
                    }
                    previousTemperature = sampleTemperature;
                    previousResidual = sampleResidual;
                }
                if (!foundBracket) {
                    equilibriumTemperature = maximumEquilibriumTemperatureKelvin;
                    warmEquilibriumTemperatureKelvin = equilibriumTemperature;
                }
            }
        }

        if (foundBracket) {
            equilibriumTemperature =
                detail::solveMonotonicBracketIllinois(lowerTemperature, upperTemperature, lowerResidual, upperResidual,
                                                      1.0e-6, 1.0e-12, 32, [&](double candidateTemperature) noexcept {
                                                          return evaluateNetOutgoingFluxWattsPerSquareMeter(
                                                              candidateTemperature, solarConstant, dryGasInventory);
                                                      });
            warmEquilibriumTemperatureKelvin = equilibriumTemperature;
            hasSubstepWarmBracket = true;
            static_cast<void>(
                evaluateNetOutgoingFluxWattsPerSquareMeter(equilibriumTemperature, solarConstant, dryGasInventory));
        }

        const double supercriticalCutoff =
            1.0 - math::evaluateSmoothStep(600.0, waterCriticalPointTemperatureKelvin, equilibriumTemperature);
        const double continentalLiquidGate =
            waterAvailability *
            math::evaluateSmoothStep(continentalWeatheringFreezingLowerKelvin, continentalWeatheringFreezingUpperKelvin,
                                     equilibriumTemperature) *
            supercriticalCutoff;
        const double seafloorLiquidGate =
            waterAvailability *
            math::evaluateSmoothStep(seafloorWeatheringFreezingLowerKelvin, seafloorWeatheringFreezingUpperKelvin,
                                     equilibriumTemperature) *
            supercriticalCutoff;
        if (!(continentalLiquidGate > 0.0 || seafloorLiquidGate > 0.0)) {
            return 0.0;
        }

        const double currentPartialPressure = trialAtmosphere.carbonDioxidePartialPressurePascals;
        const double pressureRatio =
            std::max(currentPartialPressure / weatheringReferenceCarbonDioxidePressurePascals, 1.0e-6);

        const double continentalThermalFactor =
            std::exp(std::clamp((equilibriumTemperature - weatheringReferenceTemperatureKelvin) /
                                    continentalWeatheringTemperatureScaleKelvin,
                                -8.0, 8.0));
        const double continentalRate =
            continentalLiquidGate * continentalWeatheringReferenceRateKilogramsPerYear * areaScale *
            (surface.continentalAreaFraction / continentalWeatheringReferenceLandFraction) *
            surface.continentalBioticWeatheringMultiplier *
            std::pow(pressureRatio, continentalWeatheringPressureExponent) * continentalThermalFactor;

        const double seafloorThermalFactor = std::exp(std::clamp(
            (equilibriumTemperature - weatheringReferenceTemperatureKelvin) / seafloorWeatheringTemperatureScaleKelvin,
            -8.0, 8.0));
        const double seafloorReferenceOceanFraction = std::max(1.0 - continentalWeatheringReferenceLandFraction, 0.05);
        const double seafloorRate = seafloorLiquidGate * seafloorWeatheringReferenceRateKilogramsPerYear * areaScale *
                                    ((1.0 - surface.continentalAreaFraction) / seafloorReferenceOceanFraction) *
                                    std::pow(pressureRatio, seafloorWeatheringPressureExponent) * seafloorThermalFactor;

        const double rawTotalRate = continentalRate + seafloorRate;
        return rawTotalRate > 0.0 ? (rawTotalRate * supplyCapRate) / (rawTotalRate + supplyCapRate) : 0.0;
    };

    double currentMass = initialMass;
    double suppliedSoFar = 0.0;
    double totalWeathered = 0.0;
    const double nominalSubstepSupply = totalSupply / static_cast<double>(weatheringSubsteps);

    for (std::uint32_t substep = 0U; substep < weatheringSubsteps; ++substep) {
        const double substepSupply =
            (substep + 1U == weatheringSubsteps) ? std::max(0.0, totalSupply - suppliedSoFar) : nominalSubstepSupply;
        suppliedSoFar += substepSupply;
        const double upperMass = currentMass + substepSupply;
        if (!(upperMass > 0.0)) {
            currentMass = 0.0;
            continue;
        }
        const double midpointSeconds =
            intervalBeginSeconds + (static_cast<double>(substep) + 0.5) * substepDurationSeconds;
        hasSubstepWarmBracket = false;
        const double upperRate = evaluateWeatheringRateKilogramsPerYear(upperMass, midpointSeconds);
        const double maximumPermittedWithdrawal = std::min(upperMass, std::max(0.0, supplyCapRate * substepYears));
        double drawnMass = 0.0;
        const double explicitWithdrawal = upperRate * substepYears;
        if (explicitWithdrawal > 0.0 && maximumPermittedWithdrawal > 0.0) {
            double lowerDrawn = 0.0;
            double lowerResidual = -explicitWithdrawal;
            double upperDrawn = std::min(explicitWithdrawal, maximumPermittedWithdrawal);
            const double drawnTolerance = 1.0e-12 * std::max(maximumPermittedWithdrawal, 1.0);
            const double rateAtInitialUpper =
                evaluateWeatheringRateKilogramsPerYear(std::max(0.0, upperMass - upperDrawn), midpointSeconds);
            double upperResidual = upperDrawn - rateAtInitialUpper * substepYears;
            if (upperResidual < 0.0 && upperDrawn < maximumPermittedWithdrawal) {
                lowerDrawn = upperDrawn;
                lowerResidual = upperResidual;
                upperDrawn = maximumPermittedWithdrawal;
                const double rateAtCap =
                    evaluateWeatheringRateKilogramsPerYear(std::max(0.0, upperMass - upperDrawn), midpointSeconds);
                upperResidual = upperDrawn - rateAtCap * substepYears;
            }
            if (upperResidual <= 0.0) {
                drawnMass = upperDrawn;
            } else {
                const double solved = detail::solveMonotonicBracketIllinois(
                    lowerDrawn, upperDrawn, lowerResidual, upperResidual, drawnTolerance, drawnTolerance, 48,
                    [&](double candidateDrawn) noexcept {
                        const double trialRemainingMass = std::max(0.0, upperMass - candidateDrawn);
                        return candidateDrawn -
                               evaluateWeatheringRateKilogramsPerYear(trialRemainingMass, midpointSeconds) *
                                   substepYears;
                    });
                drawnMass = std::clamp(solved, 0.0, maximumPermittedWithdrawal);
            }
        }
        currentMass = std::max(0.0, upperMass - drawnMass);
        totalWeathered += drawnMass;
        atmosphere.crustCarbonateCarbonDioxideMassKilograms += drawnMass;
    }

    atmosphere.atmosphericCarbonDioxideMassKilograms = currentMass;
    return totalWeathered;
}

} // namespace derivean::simulation::columnAtmosphere
