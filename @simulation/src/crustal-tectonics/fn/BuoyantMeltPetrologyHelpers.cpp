// Cohesive buoyant-melt differentiation and surface-fluid record helpers (285 lines): conservative dense-species
// melt extraction with eclogite/garnet restite return to K-2 (Rapp & Watson 1995), separation of cold-reference 2D
// refractory rock volume from 3D hot/volatile extraction volume, and canonical SurfaceFluidSourceRecord population.
#include "crustal-tectonics/fn/BuoyantMeltPetrologyHelpers.hpp"

#include "crustal-surface/fn/EvaluateDifferentiationEligibility.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::crustalTectonics {
namespace {

struct RefractorySpeciesVolumeEntry {
    std::uint8_t speciesKey = 0U;
    double volumeCubicMeters = 0.0;
};

struct SurfaceFluidRecordAccumulator {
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
    double totalVolatileVolumeCubicMeters = 0.0;
    double weightedVolatileCondensationTemperature = 0.0;
    double dominantVolatileVolumeCubicMeters = 0.0;
};

[[nodiscard]] bool isRefractorySurfaceRockSpecies(const thermodynamics::MaterialEquationOfState& equation) noexcept {
    if (equation.conservedChemicalFamily == thermodynamics::hydrousChemicalFamily) {
        return false;
    }
    if (equation.volatileCondensationTemperatureKelvin > 0.0 && equation.volcanicExsolutionPartitionFactor > 0.0) {
        return false;
    }
    return true;
}

void initializeSurfaceFluidSourceRecordHeader(crustalSurface::SurfaceFluidSourceRecord& record,
                                              std::uint32_t mantleColumnIndex,
                                              double extractedThreeDimensionalVolumeCubicMeters,
                                              double netRadialVolumeDeltaCubicMeters, double basalReturnFraction,
                                              double sourceFluidTemperatureKelvin,
                                              double remainingCoolingDurationSeconds,
                                              crustalSurface::SurfaceFluidSourceTimingMode timingMode) noexcept {
    record.mantleColumnIndex = mantleColumnIndex;
    // Populated strictly from cold-reference refractory rock volume in finalizeSurfaceFluidSourceRecord so 3D thermal
    // expansion, melting expansion, and exsolved volatiles never inflate 2D refractory rock mass.
    record.emergingFluidVolumeCubicMeters = 0.0;
    record.extractedThreeDimensionalVolumeCubicMeters = std::max(extractedThreeDimensionalVolumeCubicMeters, 0.0);
    record.netRadialVolumeDeltaCubicMeters = netRadialVolumeDeltaCubicMeters;
    record.basalReturnFraction = basalReturnFraction;
    record.sourceFluidTemperatureKelvin = sourceFluidTemperatureKelvin;
    record.remainingCoolingDurationSeconds = std::max(remainingCoolingDurationSeconds, 0.0);
    record.timingMode = timingMode;
    record.dominantFluidComponent = 0U;
    record.condensableVolatileComponent = 0U;
    record.exsolvedVolatileVolumeCubicMeters = 0.0;
    record.volatileCondensationTemperatureKelvin = 0.0;
    record.refractorySpeciesCount = 0U;
    record.refractorySpecies = {};
}

void accumulateSpeciesIntoRecord(SurfaceFluidRecordAccumulator& accumulator,
                                 crustalSurface::SurfaceFluidSourceRecord& record, std::uint32_t componentKey,
                                 const thermodynamics::MaterialEquationOfState& equation, double referenceDensity,
                                 double logLiquidViscosity, double solidusZeroKelvin, double liquidusZeroKelvin,
                                 double massKilograms) noexcept {
    if (equation.conservedChemicalFamily == thermodynamics::hydrousChemicalFamily) {
        return;
    }
    if (equation.volatileCondensationTemperatureKelvin > 0.0 && equation.volcanicExsolutionPartitionFactor > 0.0) {
        const double volatileVolume = massKilograms / referenceDensity;
        if (volatileVolume > 0.0) {
            accumulator.totalVolatileVolumeCubicMeters += volatileVolume;
            accumulator.weightedVolatileCondensationTemperature +=
                volatileVolume * equation.volatileCondensationTemperatureKelvin;
            if (volatileVolume > accumulator.dominantVolatileVolumeCubicMeters) {
                accumulator.dominantVolatileVolumeCubicMeters = volatileVolume;
                record.condensableVolatileComponent = componentKey;
            }
        }
        return;
    }
    const double speciesVolume = massKilograms / referenceDensity;
    accumulator.refractoryMassSum += massKilograms;
    accumulator.refractoryVolumeSum += speciesVolume;
    const std::uint8_t boundedKey = static_cast<std::uint8_t>(std::min<std::uint32_t>(componentKey, 255U));
    if (boundedKey != 0U && speciesVolume > 0.0 &&
        accumulator.refractoryEntryCount < accumulator.refractoryEntries.size()) {
        accumulator.refractoryEntries[accumulator.refractoryEntryCount++] = RefractorySpeciesVolumeEntry{
            .speciesKey = boundedKey,
            .volumeCubicMeters = speciesVolume,
        };
    }
    accumulator.weightedLogViscosity += massKilograms * logLiquidViscosity;
    accumulator.weightedSolidus += massKilograms * solidusZeroKelvin;
    accumulator.weightedLiquidus += massKilograms * liquidusZeroKelvin;
    accumulator.weightedSpecificHeat += massKilograms * equation.specificHeatCapacityJoulesPerKilogramKelvin;
    accumulator.weightedLatentHeat += massKilograms * equation.latentHeatOfFusionJoulesPerKilogram;
    accumulator.weightedEmissivity += massKilograms * equation.surfaceThermalEmissivity;
}

void finalizeSurfaceFluidSourceRecord(SurfaceFluidRecordAccumulator& accumulator,
                                      crustalSurface::SurfaceFluidSourceRecord& record) noexcept {
    if (accumulator.totalVolatileVolumeCubicMeters > 0.0) {
        record.exsolvedVolatileVolumeCubicMeters = accumulator.totalVolatileVolumeCubicMeters;
        record.volatileCondensationTemperatureKelvin =
            accumulator.weightedVolatileCondensationTemperature / accumulator.totalVolatileVolumeCubicMeters;
    }
    if (!(accumulator.refractoryMassSum > 0.0) || !(accumulator.refractoryVolumeSum > 0.0)) {
        return;
    }
    record.liquidViscosityPascalSeconds = std::exp(accumulator.weightedLogViscosity / accumulator.refractoryMassSum);
    record.solidusTemperatureKelvin = accumulator.weightedSolidus / accumulator.refractoryMassSum;
    record.liquidusTemperatureKelvin = accumulator.weightedLiquidus / accumulator.refractoryMassSum;
    record.fluidDensityKilogramsPerCubicMeter = accumulator.refractoryMassSum / accumulator.refractoryVolumeSum;
    record.specificHeatCapacityJoulesPerKilogramKelvin =
        accumulator.weightedSpecificHeat / accumulator.refractoryMassSum;
    record.latentHeatOfFusionJoulesPerKilogram = accumulator.weightedLatentHeat / accumulator.refractoryMassSum;
    record.thermalEmissivity = accumulator.weightedEmissivity / accumulator.refractoryMassSum;

    // Sort descending by volume (tie-break ascending speciesKey) to pick dominant display key and keep
    // up to maximumSurfaceFluidSpeciesCount species without truncating any active planetary species.
    std::sort(accumulator.refractoryEntries.begin(),
              accumulator.refractoryEntries.begin() + accumulator.refractoryEntryCount,
              [](const RefractorySpeciesVolumeEntry& left, const RefractorySpeciesVolumeEntry& right) noexcept {
                  if (left.volumeCubicMeters != right.volumeCubicMeters) {
                      return left.volumeCubicMeters > right.volumeCubicMeters;
                  }
                  return left.speciesKey < right.speciesKey;
              });
    const std::uint32_t keptCount =
        std::min<std::uint32_t>(accumulator.refractoryEntryCount, crustalSurface::maximumSurfaceFluidSpeciesCount);
    record.dominantFluidComponent = keptCount > 0U ? accumulator.refractoryEntries[0].speciesKey : 0U;

    double keptVolumeSum = 0.0;
    for (std::uint32_t index = 0U; index < keptCount; ++index) {
        keptVolumeSum += accumulator.refractoryEntries[index].volumeCubicMeters;
    }
    if (keptVolumeSum > 0.0) {
        // Canonicalize stored species array in ascending speciesKey order for strict permutation invariance.
        std::sort(accumulator.refractoryEntries.begin(), accumulator.refractoryEntries.begin() + keptCount,
                  [](const RefractorySpeciesVolumeEntry& left, const RefractorySpeciesVolumeEntry& right) noexcept {
                      return left.speciesKey < right.speciesKey;
                  });
        record.emergingFluidVolumeCubicMeters = keptVolumeSum;
        record.refractorySpeciesCount = keptCount;
        for (std::uint32_t index = 0U; index < keptCount; ++index) {
            record.refractorySpecies[index] = crustalSurface::SurfaceFluidSpeciesComponent{
                .speciesKey = accumulator.refractoryEntries[index].speciesKey,
                .volumeFraction = accumulator.refractoryEntries[index].volumeCubicMeters / keptVolumeSum,
            };
        }
    }
}

} // namespace

ExtractedMeltDepositOutcome depositDenseExtractedMeltWithDifferentiation(
    const BuoyantMeltSpeciesCatalog& catalog, std::span<double> sourceSpeciesMasses,
    std::span<double> surfaceSpeciesMasses, std::uint32_t speciesSlot, double deltaMeltMass,
    double sourcePressurePascals, std::span<double> depositedMassBySpeciesOut) noexcept {
    ExtractedMeltDepositOutcome outcome{};
    if (!(deltaMeltMass > 0.0) || !std::isfinite(deltaMeltMass) || speciesSlot >= catalog.entries.size()) {
        return outcome;
    }
    const double nextSourceMass = sourceSpeciesMasses[speciesSlot] - deltaMeltMass;
    if (!std::isfinite(nextSourceMass) || nextSourceMass < 0.0) {
        return outcome;
    }
    sourceSpeciesMasses[speciesSlot] = nextSourceMass;

    const auto& entry = catalog.entries[speciesSlot];
    const auto eligibility = entry.equation != nullptr ? crustalSurface::evaluatePartialMeltDifferentiationEligibility(
                                                             *entry.equation, entry.differentiationRestiteEquation,
                                                             sourcePressurePascals, 0.0, false, false)
                                                       : crustalSurface::PartialMeltDifferentiationEligibility{};
    const bool differentiates = entry.differentiationProductSlot != invalidBuoyantMeltSpeciesSlot &&
                                eligibility.eligible && entry.differentiationFraction > 0.0;
    const bool returnsDenseRestite = differentiates && eligibility.hasDenseRestite &&
                                     entry.differentiationRestiteSlot != invalidBuoyantMeltSpeciesSlot;
    const double productMass = differentiates ? (entry.differentiationFraction * deltaMeltMass) : 0.0;
    const double residualMass = deltaMeltMass - productMass;

    if (returnsDenseRestite) {
        if (residualMass > 0.0) {
            sourceSpeciesMasses[entry.differentiationRestiteSlot] += residualMass;
            outcome.returnedRestiteMassKilograms = residualMass;
        }
        if (productMass > 0.0) {
            const auto& productEntry = catalog.entries[entry.differentiationProductSlot];
            surfaceSpeciesMasses[entry.differentiationProductSlot] += productMass;
            depositedMassBySpeciesOut[entry.differentiationProductSlot] += productMass;
            outcome.ascendedMassKilograms = productMass;
            if (productEntry.equation != nullptr && isRefractorySurfaceRockSpecies(*productEntry.equation)) {
                outcome.ascendedRefractoryVolumeCubicMeters =
                    productMass / productEntry.referenceDensityKilogramsPerCubicMeter;
            }
        }
        return outcome;
    }

    if (residualMass > 0.0) {
        surfaceSpeciesMasses[speciesSlot] += residualMass;
        depositedMassBySpeciesOut[speciesSlot] += residualMass;
        outcome.ascendedMassKilograms += residualMass;
        if (entry.equation != nullptr && isRefractorySurfaceRockSpecies(*entry.equation)) {
            outcome.ascendedRefractoryVolumeCubicMeters += residualMass / entry.referenceDensityKilogramsPerCubicMeter;
        }
    }
    if (productMass > 0.0 && differentiates) {
        const auto& productEntry = catalog.entries[entry.differentiationProductSlot];
        surfaceSpeciesMasses[entry.differentiationProductSlot] += productMass;
        depositedMassBySpeciesOut[entry.differentiationProductSlot] += productMass;
        outcome.ascendedMassKilograms += productMass;
        if (productEntry.equation != nullptr && isRefractorySurfaceRockSpecies(*productEntry.equation)) {
            outcome.ascendedRefractoryVolumeCubicMeters +=
                productMass / productEntry.referenceDensityKilogramsPerCubicMeter;
        }
    }
    return outcome;
}

void populateSurfaceFluidSourceRecordFromDense(
    crustalSurface::SurfaceFluidSourceRecord& record, std::uint32_t mantleColumnIndex,
    const BuoyantMeltSpeciesCatalog& catalog, std::span<const double> depositedMassBySpecies,
    double extractedThreeDimensionalVolumeCubicMeters, double netRadialVolumeDeltaCubicMeters,
    double basalReturnFraction, double sourceFluidTemperatureKelvin, double remainingCoolingDurationSeconds,
    crustalSurface::SurfaceFluidSourceTimingMode timingMode) noexcept {
    initializeSurfaceFluidSourceRecordHeader(record, mantleColumnIndex, extractedThreeDimensionalVolumeCubicMeters,
                                             netRadialVolumeDeltaCubicMeters, basalReturnFraction,
                                             sourceFluidTemperatureKelvin, remainingCoolingDurationSeconds, timingMode);
    SurfaceFluidRecordAccumulator accumulator{};
    const std::size_t speciesCount = std::min(catalog.entries.size(), depositedMassBySpecies.size());
    for (std::size_t slot = 0U; slot < speciesCount; ++slot) {
        const double massKilograms = depositedMassBySpecies[slot];
        const auto& entry = catalog.entries[slot];
        if (entry.equation == nullptr || !(massKilograms > 0.0)) {
            continue;
        }
        accumulateSpeciesIntoRecord(accumulator, record, entry.componentKey, *entry.equation,
                                    entry.referenceDensityKilogramsPerCubicMeter, entry.logLiquidViscosity,
                                    entry.solidusAtZeroPressureKelvin, entry.liquidusAtZeroPressureKelvin,
                                    massKilograms);
    }
    finalizeSurfaceFluidSourceRecord(accumulator, record);
}

void populateSurfaceFluidSourceRecord(crustalSurface::SurfaceFluidSourceRecord& record, std::uint32_t mantleColumnIndex,
                                      const std::map<std::uint32_t, double>& depositedMassBySpecies,
                                      std::span<const thermodynamics::ComponentLaw> laws,
                                      double extractedThreeDimensionalVolumeCubicMeters,
                                      double netRadialVolumeDeltaCubicMeters, double basalReturnFraction,
                                      double sourceFluidTemperatureKelvin, double remainingCoolingDurationSeconds,
                                      crustalSurface::SurfaceFluidSourceTimingMode timingMode) noexcept {
    initializeSurfaceFluidSourceRecordHeader(record, mantleColumnIndex, extractedThreeDimensionalVolumeCubicMeters,
                                             netRadialVolumeDeltaCubicMeters, basalReturnFraction,
                                             sourceFluidTemperatureKelvin, remainingCoolingDurationSeconds, timingMode);
    SurfaceFluidRecordAccumulator accumulator{};
    for (const auto& [componentKey, massKilograms] : depositedMassBySpecies) {
        const auto* equation = thermodynamics::findMaterialEquationOfState(laws, componentKey);
        if (equation == nullptr || !(massKilograms > 0.0)) {
            continue;
        }
        const double referenceDensity = std::max(equation->referenceDensityKilogramsPerCubicMeter, 1.0);
        const double logLiquidViscosity = std::log(std::max(equation->liquidViscosityPascalSeconds, 1.0e-3));
        const auto [solidusZero, liquidusZero] = thermodynamics::solidusAndLiquidusTemperaturesKelvin(*equation, 0.0);
        accumulateSpeciesIntoRecord(accumulator, record, componentKey, *equation, referenceDensity, logLiquidViscosity,
                                    solidusZero, liquidusZero, massKilograms);
    }
    finalizeSurfaceFluidSourceRecord(accumulator, record);
}

} // namespace derivean::simulation::crustalTectonics
