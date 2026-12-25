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

// Solves the coupled carbonate-silicate weathering thermostat ODE dM_CO2/dt = S_volcanic - W(M_CO2, T_eq(M_CO2)) via
// unconditionally stable, strictly mass-conserving backward-Euler bisection across the step interval (Walker, Hays &
// Kasting 1981; Sleep & Zahnle 2001; Foley 2015; Krissansen-Totton et al. 2018). Uses bracketed bisection for
// radiative-equilibrium temperature so T_eq(M_CO2) and W(M_CO2) are strictly monotonic and converge to < 1e-6 K.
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

        // Scan a 16-segment coarse grid across [150, 647.096] K to isolate the lowest physical radiative-equilibrium
        // root bracket (robust against any residual critical-point or cloud non-monotonicity), then refine via
        // bracketed bisection to < 1e-6 K.
        constexpr int coarseSegmentCount = 16;
        constexpr double minimumEquilibriumTemperatureKelvin = 150.0;
        const double maximumEquilibriumTemperatureKelvin = waterCriticalPointTemperatureKelvin;
        const double coarseStepKelvin = (maximumEquilibriumTemperatureKelvin - minimumEquilibriumTemperatureKelvin) /
                                        static_cast<double>(coarseSegmentCount);
        double lowerTemperature = minimumEquilibriumTemperatureKelvin;
        double upperTemperature = maximumEquilibriumTemperatureKelvin;
        const double lowerBoundaryResidual = evaluateNetOutgoingFluxWattsPerSquareMeter(
            minimumEquilibriumTemperatureKelvin, solarConstant, dryGasInventory);
        double equilibriumTemperature = maximumEquilibriumTemperatureKelvin;
        if (lowerBoundaryResidual >= 0.0) {
            equilibriumTemperature = minimumEquilibriumTemperatureKelvin;
        } else {
            double previousTemperature = minimumEquilibriumTemperatureKelvin;
            bool foundBracket = false;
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
                    foundBracket = true;
                    break;
                }
                previousTemperature = sampleTemperature;
            }
            if (foundBracket) {
                for (int iteration = 0; iteration < 32; ++iteration) {
                    const double midpointTemperature = 0.5 * (lowerTemperature + upperTemperature);
                    const double residual =
                        evaluateNetOutgoingFluxWattsPerSquareMeter(midpointTemperature, solarConstant, dryGasInventory);
                    if (residual >= 0.0) {
                        upperTemperature = midpointTemperature;
                    } else {
                        lowerTemperature = midpointTemperature;
                    }
                    if ((upperTemperature - lowerTemperature) < 1.0e-6) {
                        break;
                    }
                }
                equilibriumTemperature = 0.5 * (lowerTemperature + upperTemperature);
                static_cast<void>(
                    evaluateNetOutgoingFluxWattsPerSquareMeter(equilibriumTemperature, solarConstant, dryGasInventory));
            } else {
                equilibriumTemperature = maximumEquilibriumTemperatureKelvin;
            }
        }

        const double supercriticalCutoff =
            1.0 - math::evaluateSmoothStep(600.0, waterCriticalPointTemperatureKelvin, equilibriumTemperature);
        // Continental runoff requires unfrozen liquid watersheds (273.15..283.15 K; Walker, Hays & Kasting 1981);
        // submarine basalt weathering requires ice-free air-sea CO2 exchange above polar seawater's (~33 psu) freezing
        // point (271.35..281.35 K; Millero 1978; Sleep & Zahnle 2001; Foley 2015) so Archean climates avoid Snowball.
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

        // Exact Dalton partial pressure of CO2 at equilibriumTemperature.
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
        const double upperRate = evaluateWeatheringRateKilogramsPerYear(upperMass, midpointSeconds);
        // Solve backward-Euler withdrawal directly in [0, min(upperMass, supplyCapRate * substepYears)] so short
        // Day-Time intervals (seconds to hours) resolve weathering accurately to < 1e-12 without ever exceeding the
        // physical supply cap.
        const double maximumPermittedWithdrawal = std::min(upperMass, std::max(0.0, supplyCapRate * substepYears));
        double drawnMass = 0.0;
        if (upperRate * substepYears > 0.0 && maximumPermittedWithdrawal > 0.0) {
            double lowerDrawn = 0.0;
            double upperDrawn = maximumPermittedWithdrawal;
            const double drawnTolerance = 1.0e-12 * std::max(maximumPermittedWithdrawal, 1.0);
            for (int bisection = 0; bisection < 48; ++bisection) {
                const double midpointDrawn = 0.5 * (lowerDrawn + upperDrawn);
                const double trialRemainingMass = std::max(0.0, upperMass - midpointDrawn);
                const double rateAtTrial = evaluateWeatheringRateKilogramsPerYear(trialRemainingMass, midpointSeconds);
                const double residual = midpointDrawn - rateAtTrial * substepYears;
                if (residual >= 0.0) {
                    upperDrawn = midpointDrawn;
                } else {
                    lowerDrawn = midpointDrawn;
                }
                if ((upperDrawn - lowerDrawn) <= drawnTolerance) {
                    break;
                }
            }
            drawnMass = std::clamp(0.5 * (lowerDrawn + upperDrawn), 0.0, maximumPermittedWithdrawal);
        }
        currentMass = std::max(0.0, upperMass - drawnMass);
        totalWeathered += drawnMass;
        atmosphere.crustCarbonateCarbonDioxideMassKilograms += drawnMass;
    }

    atmosphere.atmosphericCarbonDioxideMassKilograms = currentMass;
    return totalWeathered;
}

} // namespace derivean::simulation::columnAtmosphere
