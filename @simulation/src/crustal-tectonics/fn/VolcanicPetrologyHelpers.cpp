#include "crustal-tectonics/fn/VolcanicPetrologyHelpers.hpp"

#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalTectonics {

void depositExtractedMeltWithDifferentiation(world::MaterialFields& fields,
                                             std::span<const thermodynamics::ComponentLaw> laws,
                                             std::uint32_t sourceCell, std::uint32_t surfaceCell,
                                             std::uint32_t sourceComponent, double deltaMeltMass,
                                             double sourcePressurePascals,
                                             std::map<std::uint32_t, double>& depositedMassBySpeciesOut) {
    if (!(deltaMeltMass > 0.0)) {
        return;
    }
    const auto* sourceEquation = thermodynamics::findMaterialEquationOfState(laws, sourceComponent);
    const thermodynamics::MaterialEquationOfState* productEquation = nullptr;
    double differentiationFraction = 0.0;
    if (sourceEquation != nullptr && sourceEquation->partialMeltProductComponent != 0U &&
        sourceEquation->partialMeltDifferentiationFraction > 0.0 &&
        sourcePressurePascals >= sourceEquation->minimumDifferentiationPressurePascals &&
        sourcePressurePascals <= sourceEquation->maximumDifferentiationPressurePascals) {
        const auto* candidate =
            thermodynamics::findMaterialEquationOfState(laws, sourceEquation->partialMeltProductComponent);
        if (candidate != nullptr && candidate->conservedChemicalFamily == sourceEquation->conservedChemicalFamily) {
            productEquation = candidate;
            differentiationFraction = std::clamp(sourceEquation->partialMeltDifferentiationFraction, 0.0, 1.0);
        }
    }

    if (!matter::adjustCellComponentMass(fields, sourceCell, sourceComponent, -deltaMeltMass)) {
        return;
    }
    const double productMass = productEquation != nullptr ? (differentiationFraction * deltaMeltMass) : 0.0;
    const double parentResidualMass = deltaMeltMass - productMass;
    if (parentResidualMass > 0.0) {
        matter::adjustCellComponentMass(fields, surfaceCell, sourceComponent, parentResidualMass);
        depositedMassBySpeciesOut[sourceComponent] += parentResidualMass;
    }
    if (productMass > 0.0 && productEquation != nullptr) {
        matter::adjustCellComponentMass(fields, surfaceCell, productEquation->component, productMass);
        depositedMassBySpeciesOut[productEquation->component] += productMass;
    }
}

void populateSurfaceFluidSourceRecord(crustalSurface::SurfaceFluidSourceRecord& record, std::uint32_t mantleColumnIndex,
                                      const std::map<std::uint32_t, double>& depositedMassBySpecies,
                                      std::span<const thermodynamics::ComponentLaw> laws,
                                      double emergingFluidVolumeCubicMeters, double netRadialVolumeDeltaCubicMeters,
                                      double basalReturnFraction, double sourceFluidTemperatureKelvin,
                                      double remainingCoolingDurationSeconds) noexcept {
    record.mantleColumnIndex = mantleColumnIndex;
    record.emergingFluidVolumeCubicMeters = emergingFluidVolumeCubicMeters;
    record.netRadialVolumeDeltaCubicMeters = netRadialVolumeDeltaCubicMeters;
    record.basalReturnFraction = basalReturnFraction;
    record.sourceFluidTemperatureKelvin = sourceFluidTemperatureKelvin;
    record.remainingCoolingDurationSeconds = remainingCoolingDurationSeconds;

    double refractoryMassSum = 0.0;
    double dominantRefractoryMass = 0.0;
    double weightedLogViscosity = 0.0;
    double weightedSolidus = 0.0;
    double weightedLiquidus = 0.0;
    double weightedDensity = 0.0;
    double weightedSpecificHeat = 0.0;
    double weightedLatentHeat = 0.0;
    double weightedEmissivity = 0.0;

    for (const auto& [componentKey, massKilograms] : depositedMassBySpecies) {
        const auto* equation = thermodynamics::findMaterialEquationOfState(laws, componentKey);
        if (equation == nullptr || !(massKilograms > 0.0)) {
            continue;
        }
        if (equation->volatileCondensationTemperatureKelvin > 0.0 &&
            equation->volcanicExsolutionPartitionFactor > 0.0) {
            const double volatileVolume =
                massKilograms / std::max(equation->referenceDensityKilogramsPerCubicMeter, 1.0);
            if (volatileVolume > record.exsolvedVolatileVolumeCubicMeters) {
                record.condensableVolatileComponent = componentKey;
                record.exsolvedVolatileVolumeCubicMeters = volatileVolume;
                record.volatileCondensationTemperatureKelvin = equation->volatileCondensationTemperatureKelvin;
            }
            continue;
        }
        refractoryMassSum += massKilograms;
        if (massKilograms > dominantRefractoryMass) {
            dominantRefractoryMass = massKilograms;
            record.dominantFluidComponent = componentKey;
        }
        const double liquidViscosity = std::max(equation->liquidViscosityPascalSeconds, 1.0e-3);
        weightedLogViscosity += massKilograms * std::log(liquidViscosity);
        weightedSolidus += massKilograms * thermodynamics::solidusTemperatureKelvin(*equation, 0.0);
        weightedLiquidus += massKilograms * thermodynamics::liquidusTemperatureKelvin(*equation, 0.0);
        weightedDensity += massKilograms * equation->referenceDensityKilogramsPerCubicMeter;
        weightedSpecificHeat += massKilograms * equation->specificHeatCapacityJoulesPerKilogramKelvin;
        weightedLatentHeat += massKilograms * equation->latentHeatOfFusionJoulesPerKilogram;
        weightedEmissivity += massKilograms * equation->surfaceThermalEmissivity;
    }

    if (refractoryMassSum > 0.0) {
        record.liquidViscosityPascalSeconds = std::exp(weightedLogViscosity / refractoryMassSum);
        record.solidusTemperatureKelvin = weightedSolidus / refractoryMassSum;
        record.liquidusTemperatureKelvin = weightedLiquidus / refractoryMassSum;
        record.fluidDensityKilogramsPerCubicMeter = weightedDensity / refractoryMassSum;
        record.specificHeatCapacityJoulesPerKilogramKelvin = weightedSpecificHeat / refractoryMassSum;
        record.latentHeatOfFusionJoulesPerKilogram = weightedLatentHeat / refractoryMassSum;
        record.thermalEmissivity = weightedEmissivity / refractoryMassSum;
    }
}

} // namespace derivean::simulation::crustalTectonics
