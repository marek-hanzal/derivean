#include "crustal-tectonics/fn/VolcanicPetrologyHelpers.hpp"

#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <array>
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
    record.remainingCoolingDurationSeconds = std::max(remainingCoolingDurationSeconds, 0.0);
    record.dominantFluidComponent = 0U;
    record.refractorySpeciesCount = 0U;
    record.refractorySpecies = {};

    struct RefractorySpeciesVolumeEntry {
        std::uint8_t speciesKey = 0U;
        double volumeCubicMeters = 0.0;
    };

    std::array<RefractorySpeciesVolumeEntry, 32> refractoryEntries{};
    std::uint32_t refractoryEntryCount = 0U;

    double refractoryMassSum = 0.0;
    double refractoryVolumeSum = 0.0;
    double weightedLogViscosity = 0.0;
    double weightedSolidus = 0.0;
    double weightedLiquidus = 0.0;
    double weightedSpecificHeat = 0.0;
    double weightedLatentHeat = 0.0;
    double weightedEmissivity = 0.0;

    for (const auto& [componentKey, massKilograms] : depositedMassBySpecies) {
        const auto* equation = thermodynamics::findMaterialEquationOfState(laws, componentKey);
        if (equation == nullptr || !(massKilograms > 0.0)) {
            continue;
        }
        const double referenceDensity = std::max(equation->referenceDensityKilogramsPerCubicMeter, 1.0);
        if (equation->volatileCondensationTemperatureKelvin > 0.0 &&
            equation->volcanicExsolutionPartitionFactor > 0.0) {
            const double volatileVolume = massKilograms / referenceDensity;
            if (volatileVolume > record.exsolvedVolatileVolumeCubicMeters) {
                record.condensableVolatileComponent = componentKey;
                record.exsolvedVolatileVolumeCubicMeters = volatileVolume;
                record.volatileCondensationTemperatureKelvin = equation->volatileCondensationTemperatureKelvin;
            }
            continue;
        }
        const double speciesVolume = massKilograms / referenceDensity;
        refractoryMassSum += massKilograms;
        refractoryVolumeSum += speciesVolume;
        const std::uint8_t boundedKey = static_cast<std::uint8_t>(std::min<std::uint32_t>(componentKey, 255U));
        if (boundedKey != 0U && speciesVolume > 0.0 && refractoryEntryCount < refractoryEntries.size()) {
            refractoryEntries[refractoryEntryCount++] = RefractorySpeciesVolumeEntry{
                .speciesKey = boundedKey,
                .volumeCubicMeters = speciesVolume,
            };
        }
        const double liquidViscosity = std::max(equation->liquidViscosityPascalSeconds, 1.0e-3);
        weightedLogViscosity += massKilograms * std::log(liquidViscosity);
        weightedSolidus += massKilograms * thermodynamics::solidusTemperatureKelvin(*equation, 0.0);
        weightedLiquidus += massKilograms * thermodynamics::liquidusTemperatureKelvin(*equation, 0.0);
        weightedSpecificHeat += massKilograms * equation->specificHeatCapacityJoulesPerKilogramKelvin;
        weightedLatentHeat += massKilograms * equation->latentHeatOfFusionJoulesPerKilogram;
        weightedEmissivity += massKilograms * equation->surfaceThermalEmissivity;
    }

    if (refractoryMassSum > 0.0 && refractoryVolumeSum > 0.0) {
        record.liquidViscosityPascalSeconds = std::exp(weightedLogViscosity / refractoryMassSum);
        record.solidusTemperatureKelvin = weightedSolidus / refractoryMassSum;
        record.liquidusTemperatureKelvin = weightedLiquidus / refractoryMassSum;
        record.fluidDensityKilogramsPerCubicMeter = refractoryMassSum / refractoryVolumeSum;
        record.specificHeatCapacityJoulesPerKilogramKelvin = weightedSpecificHeat / refractoryMassSum;
        record.latentHeatOfFusionJoulesPerKilogram = weightedLatentHeat / refractoryMassSum;
        record.thermalEmissivity = weightedEmissivity / refractoryMassSum;

        // Sort descending by volume (tie-break ascending speciesKey) to pick dominant display key and keep
        // up to maximumSurfaceFluidSpeciesCount species without truncating any active planetary species.
        std::sort(refractoryEntries.begin(), refractoryEntries.begin() + refractoryEntryCount,
                  [](const RefractorySpeciesVolumeEntry& left, const RefractorySpeciesVolumeEntry& right) noexcept {
                      if (left.volumeCubicMeters != right.volumeCubicMeters) {
                          return left.volumeCubicMeters > right.volumeCubicMeters;
                      }
                      return left.speciesKey < right.speciesKey;
                  });
        const std::uint32_t keptCount =
            std::min<std::uint32_t>(refractoryEntryCount, crustalSurface::maximumSurfaceFluidSpeciesCount);
        record.dominantFluidComponent = keptCount > 0U ? refractoryEntries[0].speciesKey : 0U;

        double keptVolumeSum = 0.0;
        for (std::uint32_t index = 0U; index < keptCount; ++index) {
            keptVolumeSum += refractoryEntries[index].volumeCubicMeters;
        }
        if (keptVolumeSum > 0.0) {
            // Canonicalize stored species array in ascending speciesKey order for strict permutation invariance.
            std::sort(refractoryEntries.begin(), refractoryEntries.begin() + keptCount,
                      [](const RefractorySpeciesVolumeEntry& left, const RefractorySpeciesVolumeEntry& right) noexcept {
                          return left.speciesKey < right.speciesKey;
                      });
            record.refractorySpeciesCount = keptCount;
            for (std::uint32_t index = 0U; index < keptCount; ++index) {
                record.refractorySpecies[index] = crustalSurface::SurfaceFluidSpeciesComponent{
                    .speciesKey = refractoryEntries[index].speciesKey,
                    .volumeFraction = refractoryEntries[index].volumeCubicMeters / keptVolumeSum,
                };
            }
        }
    }
}

} // namespace derivean::simulation::crustalTectonics
