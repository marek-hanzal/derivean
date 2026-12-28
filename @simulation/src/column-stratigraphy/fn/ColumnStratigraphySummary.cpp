#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphySummaryInternal.hpp"

#include <algorithm>
#include <array>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

ColumnStratigraphyDerivedSummary evaluateColumnStratigraphyDerivedSummary(const ColumnStratigraphyState& state,
                                                                          std::size_t columnIndex,
                                                                          double referenceTemperatureKelvin) noexcept {
    ColumnStratigraphyDerivedSummary summary{};
    if (columnIndex >= state.activeUnitCount.size()) {
        return summary;
    }
    const std::uint32_t allocatedLayerCount =
        std::min(maximumStratigraphicUnitsPerColumn, static_cast<std::uint32_t>(state.layers.size()));
    const std::uint32_t activeCount =
        std::min(static_cast<std::uint32_t>(state.activeUnitCount[columnIndex]), allocatedLayerCount);
    if (activeCount == 0U) {
        return summary;
    }
    if (activeCount == 1U) {
        const auto layerZero = detail::buildLayerReadPointers(state.layers[0U]);
        if (detail::tryEvaluateSingleUnitPureCrystallineSummary(layerZero, columnIndex, summary)) {
            return summary;
        }
        return detail::evaluateMultiUnitDerivedSummaryFromLayerPointers(&layerZero, 1U, columnIndex,
                                                                        referenceTemperatureKelvin);
    }
    std::array<detail::StratigraphicLayerReadPointers, maximumStratigraphicUnitsPerColumn> layerPointers{};
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        layerPointers[unitIndex] = detail::buildLayerReadPointers(state.layers[unitIndex]);
    }
    return detail::evaluateMultiUnitDerivedSummaryFromLayerPointers(layerPointers.data(), activeCount, columnIndex,
                                                                    referenceTemperatureKelvin);
}

void writeExposedSurfaceSummaryForColumn(ColumnStratigraphyState& state, std::size_t columnIndex,
                                         const ColumnStratigraphyDerivedSummary& summary) noexcept {
    if (columnIndex >= state.exposedSurface.exposedThicknessMeters.size()) {
        return;
    }
    auto& exposed = state.exposedSurface;
    exposed.exposedThicknessMeters[columnIndex] = summary.exposedThicknessMeters;
    exposed.exposedCrystallineMaficFraction[columnIndex] = summary.exposedCrystallineMaficFraction;
    exposed.exposedCrystallineFelsicFraction[columnIndex] = summary.exposedCrystallineFelsicFraction;
    exposed.exposedCoarseClasticFraction[columnIndex] = summary.exposedCoarseClasticFraction;
    exposed.exposedFineClasticFraction[columnIndex] = summary.exposedFineClasticFraction;
    exposed.exposedCarbonateFraction[columnIndex] = summary.exposedCarbonateFraction;
    exposed.exposedEvaporiteFraction[columnIndex] = summary.exposedEvaporiteFraction;
    exposed.exposedPorosityFraction[columnIndex] = summary.exposedPorosityFraction;
    exposed.exposedCementationFraction[columnIndex] = summary.exposedCementationFraction;
    exposed.exposedBrittleDamageFraction[columnIndex] = summary.exposedBrittleDamageFraction;
}

void evaluateAndWriteColumnStratigraphyDerivedForColumn(
    ColumnStratigraphyState& state, std::size_t columnIndex,
    const ColumnStratigraphyDerivedOutputBuffers& outputs) noexcept {
    if (columnIndex >= state.activeUnitCount.size() || outputs.cellAreasSquareMeters == nullptr) {
        return;
    }
    const double referenceTemperatureKelvin =
        outputs.crustTemperaturesKelvin != nullptr ? outputs.crustTemperaturesKelvin[columnIndex] : 300.0;
    const auto summary = evaluateColumnStratigraphyDerivedSummary(state, columnIndex, referenceTemperatureKelvin);
    const double cellArea = std::max(outputs.cellAreasSquareMeters[columnIndex], 1.0);
    const double basaltMass = summary.maficMassPerAreaKilogramsPerSquareMeter * cellArea;
    const double felsicMass = summary.felsicMassPerAreaKilogramsPerSquareMeter * cellArea;
    const double totalSilicate = basaltMass + felsicMass;
    const double coarseMass =
        std::min(summary.coarseClasticMassPerAreaKilogramsPerSquareMeter * cellArea, totalSilicate);
    const double fineMass = std::min(summary.fineClasticMassPerAreaKilogramsPerSquareMeter * cellArea,
                                     std::max(0.0, totalSilicate - coarseMass));
    const double carbonateMass = summary.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * cellArea;
    outputs.basaltMassKilograms[columnIndex] = basaltMass;
    outputs.felsicMassKilograms[columnIndex] = felsicMass;
    outputs.coarseSiliciclasticMassKilograms[columnIndex] = coarseMass;
    outputs.fineSiliciclasticMassKilograms[columnIndex] = fineMass;
    outputs.crustCarbonateCarbonDioxideMassKilograms[columnIndex] = carbonateMass;
    outputs.evaporiteThicknessMeters[columnIndex] =
        std::clamp(summary.evaporiteReferenceThicknessMeters, 0.0, outputs.maximumEvaporiteThicknessMeters);
    outputs.surfaceIronMassKilograms[columnIndex] = summary.surfaceIronMassPerAreaKilogramsPerSquareMeter * cellArea;
    outputs.crustalPoreFluidMassKilograms[columnIndex] = summary.poreFluidMassPerAreaKilogramsPerSquareMeter * cellArea;
    outputs.sedimentLithificationFraction[columnIndex] = summary.sedimentLithificationFraction;
    outputs.basaltThicknessMeters[columnIndex] = summary.basaltReferenceThicknessMeters;
    outputs.felsicThicknessMeters[columnIndex] = summary.felsicReferenceThicknessMeters;
    outputs.crustalTotalThicknessMeters[columnIndex] = summary.totalThicknessMeters;
    outputs.crustalTotalMassPerAreaKilogramsPerSquareMeter[columnIndex] =
        summary.totalMassPerAreaKilogramsPerSquareMeter;
    outputs.crustalAiryElevationMeters[columnIndex] =
        summary.totalThicknessMeters -
        (summary.totalMassPerAreaKilogramsPerSquareMeter / outputs.referenceMantleDensityKilogramsPerCubicMeter);
    outputs.crustalHydrostaticMomentKilogramsPerMeter[columnIndex] = summary.hydrostaticMomentKilogramsPerMeter;
    outputs.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex] =
        summary.thermalResistanceSquareMeterKelvinPerWatt;
    outputs.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt[columnIndex] =
        summary.upperHalfThermalResistanceSquareMeterKelvinPerWatt;
    if (outputs.soilRegolithMassKilograms != nullptr) {
        const double maximumSoil = std::max(0.0, totalSilicate - (coarseMass + fineMass));
        if (outputs.soilRegolithMassKilograms[columnIndex] > maximumSoil) {
            outputs.soilRegolithMassKilograms[columnIndex] = maximumSoil;
        }
    }
    if (outputs.biogenicCarbonateCarbonDioxideMassKilograms != nullptr &&
        outputs.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] > carbonateMass) {
        outputs.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] = carbonateMass;
    }
    writeExposedSurfaceSummaryForColumn(state, columnIndex, summary);
}

} // namespace derivean::simulation::columnStratigraphy
