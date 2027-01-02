#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphySummaryInternal.hpp"

#include <algorithm>
#include <array>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {
namespace {

template <bool EvaluateExposedSurface>
[[nodiscard]] ColumnStratigraphyDerivedSummary evaluateSingleColumnSummaryDirect(
    const ColumnStratigraphyState& state, std::size_t columnIndex, double referenceTemperatureKelvin) noexcept {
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
    }
    return detail::evaluateMultiUnitDerivedSummaryFromLayers<EvaluateExposedSurface>(
        state.layers.data(), activeCount, columnIndex, referenceTemperatureKelvin);
}

void writeDerivedSummaryOutputsForColumn(ColumnStratigraphyState& state, std::size_t columnIndex,
                                         const ColumnStratigraphyDerivedSummary& summary,
                                         const ColumnStratigraphyDerivedOutputBuffers& outputs,
                                         bool updateExposedSurface) noexcept {
    const double cellArea = std::max(outputs.cellAreasSquareMeters[columnIndex], 1.0);
    const double maficSilicateMass = summary.maficMassPerAreaKilogramsPerSquareMeter * cellArea;
    const double felsicMass = summary.felsicMassPerAreaKilogramsPerSquareMeter * cellArea;
    const double totalSilicate = maficSilicateMass + felsicMass;
    const double coarseMass =
        std::min(summary.coarseClasticMassPerAreaKilogramsPerSquareMeter * cellArea, totalSilicate);
    const double fineMass = std::min(summary.fineClasticMassPerAreaKilogramsPerSquareMeter * cellArea,
                                     std::max(0.0, totalSilicate - coarseMass));
    const double carbonateMass = summary.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * cellArea;
    outputs.maficSilicateMassKilograms[columnIndex] = maficSilicateMass;
    outputs.felsicMassKilograms[columnIndex] = felsicMass;
    outputs.coarseSiliciclasticMassKilograms[columnIndex] = coarseMass;
    outputs.fineSiliciclasticMassKilograms[columnIndex] = fineMass;
    outputs.crustCarbonateCarbonDioxideMassKilograms[columnIndex] = carbonateMass;
    outputs.evaporiteThicknessMeters[columnIndex] = std::max(0.0, summary.evaporiteReferenceThicknessMeters);
    outputs.surfaceIronMassKilograms[columnIndex] = summary.surfaceIronMassPerAreaKilogramsPerSquareMeter * cellArea;
    outputs.crustalPoreFluidMassKilograms[columnIndex] = summary.poreFluidMassPerAreaKilogramsPerSquareMeter * cellArea;
    outputs.sedimentLithificationFraction[columnIndex] = summary.sedimentLithificationFraction;
    outputs.maficSilicateThicknessMeters[columnIndex] = summary.maficSilicateReferenceThicknessMeters;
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
    writeEvaporiteAndSoluteTotalsForColumn(state, columnIndex, summary);
    if (updateExposedSurface) {
        writeExposedSurfaceSummaryForColumn(state, columnIndex, summary);
    }
}

} // namespace

ColumnStratigraphyDerivedSummary evaluateColumnStratigraphyDerivedSummary(const ColumnStratigraphyState& state,
                                                                          std::size_t columnIndex,
                                                                          double referenceTemperatureKelvin) noexcept {
    return evaluateSingleColumnSummaryDirect<true>(state, columnIndex, referenceTemperatureKelvin);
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
    exposed.exposedCementationFraction[columnIndex] = summary.exposedCementationFraction;
}

void writeEvaporiteAndSoluteTotalsForColumn(ColumnStratigraphyState& state, std::size_t columnIndex,
                                            const ColumnStratigraphyDerivedSummary& summary) noexcept {
    auto& totals = state.evaporiteAndSoluteTotals;
    if (columnIndex >= totals.evaporiteMassPerAreaKilogramsPerSquareMeter.size()) {
        return;
    }
    totals.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
        summary.evaporiteMassPerAreaKilogramsPerSquareMeter;
    totals.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
        summary.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
    totals.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
        summary.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
    totals.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
        summary.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
}

void evaluateAndWriteColumnStratigraphyDerivedForColumn(
    ColumnStratigraphyState& state, std::size_t columnIndex,
    const ColumnStratigraphyDerivedOutputBuffers& outputs) noexcept {
    if (columnIndex >= state.activeUnitCount.size() || outputs.cellAreasSquareMeters == nullptr) {
        return;
    }
    const double referenceTemperatureKelvin =
        outputs.crustTemperaturesKelvin != nullptr ? outputs.crustTemperaturesKelvin[columnIndex] : 300.0;
    const bool updateExposedSurface = !state.deferExposedSurfaceRefresh;
    const auto summary = updateExposedSurface
                             ? evaluateSingleColumnSummaryDirect<true>(state, columnIndex, referenceTemperatureKelvin)
                             : evaluateSingleColumnSummaryDirect<false>(state, columnIndex, referenceTemperatureKelvin);
    writeDerivedSummaryOutputsForColumn(state, columnIndex, summary, outputs, updateExposedSurface);
}

void refreshColumnStratigraphyExposedSurfaceRange(ColumnStratigraphyState& state, std::size_t beginIndex,
                                                  std::size_t endIndex) noexcept {
    const std::size_t columnLimit =
        std::min({endIndex, state.activeUnitCount.size(), state.exposedSurface.exposedThicknessMeters.size()});
    if (beginIndex >= columnLimit) {
        return;
    }
    const std::uint32_t allocatedLayerCount =
        std::min(maximumStratigraphicUnitsPerColumn, static_cast<std::uint32_t>(state.layers.size()));
    std::array<detail::StratigraphicLayerReadPointers, maximumStratigraphicUnitsPerColumn> layerPointers{};
    for (std::uint32_t unitIndex = 0U; unitIndex < allocatedLayerCount; ++unitIndex) {
        layerPointers[unitIndex] = detail::buildLayerReadPointers(state.layers[unitIndex]);
    }
    const std::uint8_t* activeUnitCount = state.activeUnitCount.data();
    auto& exposed = state.exposedSurface;

    for (std::size_t columnIndex = beginIndex; columnIndex < columnLimit; ++columnIndex) {
        const std::uint32_t activeCount =
            std::min(static_cast<std::uint32_t>(activeUnitCount[columnIndex]), allocatedLayerCount);
        if (activeCount == 0U) {
            detail::writeNormalizedExposedSurfaceToState(exposed, columnIndex,
                                                         detail::NormalizedExposedSurfaceSample{});
            continue;
        }
        const auto& topLayer = layerPointers[activeCount - 1U];
        const float topRawPorosity = topLayer.porosityFraction[columnIndex];
        const double topCoarseRaw = topLayer.coarseClasticMassPerArea[columnIndex];
        const double topFineRaw = topLayer.fineClasticMassPerArea[columnIndex];
        const double topCarbonateRaw = topLayer.carbonateCarbonDioxideMassPerArea[columnIndex];
        const double topEvaporiteRaw = topLayer.evaporiteMassPerArea[columnIndex];
        const double topPoreFluidRaw = topLayer.poreFluidMassPerArea[columnIndex];
        const bool topPureCrystalline = !(topRawPorosity > 0.0F) && !(topCoarseRaw > 0.0) && !(topFineRaw > 0.0) &&
                                        !(topCarbonateRaw > 0.0) && !(topEvaporiteRaw > 0.0) &&
                                        !(topPoreFluidRaw > 0.0);
        if (topPureCrystalline) {
            const double mafic = std::max(0.0, topLayer.maficMassPerArea[columnIndex]);
            const double felsic = std::max(0.0, topLayer.felsicMassPerArea[columnIndex]);
            const double iron = std::max(0.0, topLayer.surfaceIronMassPerArea[columnIndex]);
            const double thickness = mafic * detail::inverseMaficDensity + felsic * detail::inverseFelsicDensity +
                                     iron * detail::inverseIronDensity;
            if (activeCount == 1U || thickness >= detail::surfaceExposureMaskThicknessMeters) {
                const double totalMass = mafic + felsic + iron;
                exposed.exposedThicknessMeters[columnIndex] = static_cast<float>(thickness);
                if (thickness > 0.0 && totalMass > 0.0) {
                    const double inverseMass = 1.0 / totalMass;
                    exposed.exposedCrystallineMaficFraction[columnIndex] =
                        static_cast<float>(std::clamp(mafic * inverseMass, 0.0, 1.0));
                    exposed.exposedCrystallineFelsicFraction[columnIndex] =
                        static_cast<float>(std::clamp(felsic * inverseMass, 0.0, 1.0));
                } else {
                    exposed.exposedCrystallineMaficFraction[columnIndex] = 0.0F;
                    exposed.exposedCrystallineFelsicFraction[columnIndex] = 0.0F;
                }
                exposed.exposedCoarseClasticFraction[columnIndex] = 0.0F;
                exposed.exposedFineClasticFraction[columnIndex] = 0.0F;
                exposed.exposedCarbonateFraction[columnIndex] = 0.0F;
                exposed.exposedEvaporiteFraction[columnIndex] = 0.0F;
                exposed.exposedCementationFraction[columnIndex] =
                    thickness > 0.0 ? std::clamp(topLayer.cementationFraction[columnIndex], 0.0F, 1.0F) : 0.0F;
                continue;
            }
        }
        detail::ExposedSurfaceMaskAccumulator mask{};
        float topUnitThickness = 0.0F;
        for (std::uint32_t reverseOffset = 0U; reverseOffset < activeCount; ++reverseOffset) {
            const std::uint32_t unitIndex = (activeCount - 1U) - reverseOffset;
            const auto& layer = layerPointers[unitIndex];
            const double mafic = std::max(0.0, layer.maficMassPerArea[columnIndex]);
            const double felsic = std::max(0.0, layer.felsicMassPerArea[columnIndex]);
            const double silicate = mafic + felsic;
            const double coarse = std::min(std::max(0.0, layer.coarseClasticMassPerArea[columnIndex]), silicate);
            const double fine =
                std::min(std::max(0.0, layer.fineClasticMassPerArea[columnIndex]), std::max(0.0, silicate - coarse));
            const double carbonateCarbonDioxide = std::max(0.0, layer.carbonateCarbonDioxideMassPerArea[columnIndex]);
            const double carbonateRock = carbonateCarbonDioxide * stoichiometricCarbonateMassPerCarbonDioxideMass;
            const double evaporite = std::max(0.0, layer.evaporiteMassPerArea[columnIndex]);
            const double iron = std::max(0.0, layer.surfaceIronMassPerArea[columnIndex]);
            const double poreFluid = std::max(0.0, layer.poreFluidMassPerArea[columnIndex]);
            const float rawPorosity = layer.porosityFraction[columnIndex];
            const double porosity = std::clamp(static_cast<double>(rawPorosity), 0.0,
                                               static_cast<double>(maximumStratigraphicPorosityFraction));
            const double thickness = detail::evaluateHorizonBulkThicknessFromConstituents(
                mafic, felsic, coarse, fine, carbonateCarbonDioxide, carbonateRock, evaporite, iron, poreFluid,
                porosity);
            if (reverseOffset == 0U) {
                topUnitThickness = static_cast<float>(thickness);
            }
            mask.accumulateHorizon(thickness, mafic, felsic, coarse, fine, carbonateRock, evaporite, iron,
                                   static_cast<double>(rawPorosity),
                                   static_cast<double>(layer.cementationFraction[columnIndex]),
                                   static_cast<double>(layer.brittleDamageFraction[columnIndex]));
            if (!(mask.remainingMaskDepth > 0.0)) {
                break;
            }
        }
        detail::writeNormalizedExposedSurfaceToState(exposed, columnIndex, mask.finalizeSample(topUnitThickness, 0.0F));
    }
}

} // namespace derivean::simulation::columnStratigraphy
