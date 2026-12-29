#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphyDerivedTileStorage.hpp"
#include "column-stratigraphy/fn/ExposedSurfaceMaskAccumulator.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy::detail {

template <bool EvaluateExposedSurface>
[[nodiscard]] inline ColumnStratigraphyDerivedSummary evaluateMultiUnitDerivedSummaryFromLayers(
    const StratigraphicHorizonLayer* layers, std::uint32_t activeCount, std::size_t columnIndex,
    double referenceTemperatureKelvin) noexcept {
    ColumnStratigraphyDerivedSummary summary{};
    std::array<double, maximumStratigraphicUnitsPerColumn> unitThicknessMeters;
    std::array<double, maximumStratigraphicUnitsPerColumn> unitTotalMassPerArea;
    std::array<double, maximumStratigraphicUnitsPerColumn> unitThermalResistance;
    const double temperatureExcessKelvin = std::max(0.0, referenceTemperatureKelvin - 300.0);
    const double sedimentaryAttenuation =
        1.0 / (1.0 + sedimentaryThermalConductivityTemperatureCoefficientPerKelvin * temperatureExcessKelvin);

    double totalSedimentMass = 0.0;
    double weightedCementationMass = 0.0;
    double topMafic = 0.0;
    double topFelsic = 0.0;
    double topCoarse = 0.0;
    double topFine = 0.0;
    double topCarbonateRock = 0.0;
    double topEvaporite = 0.0;
    double topIron = 0.0;
    double topPorosity = 0.0;
    double topCementation = 0.0;
    double topDamage = 0.0;

    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        const auto& layer = layers[unitIndex];
        const double mafic = std::max(0.0, layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex]);
        const double felsic = std::max(0.0, layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex]);
        const double silicate = mafic + felsic;
        const double coarse =
            std::min(std::max(0.0, layer.coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex]), silicate);
        const double fine = std::min(std::max(0.0, layer.fineClasticMassPerAreaKilogramsPerSquareMeter[columnIndex]),
                                     std::max(0.0, silicate - coarse));
        const double carbonateCarbonDioxide =
            std::max(0.0, layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[columnIndex]);
        const double evaporite = std::max(0.0, layer.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex]);
        const double iron = std::max(0.0, layer.surfaceIronMassPerAreaKilogramsPerSquareMeter[columnIndex]);
        const double poreFluid = std::max(0.0, layer.poreFluidMassPerAreaKilogramsPerSquareMeter[columnIndex]);
        const double dissolvedCarbonate =
            std::max(0.0, layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex]);
        const double dissolvedSilica =
            std::max(0.0, layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex]);
        const double dissolvedHalite =
            std::max(0.0, layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex]);
        const double dissolvedSolute = dissolvedCarbonate + dissolvedSilica + dissolvedHalite;
        const float rawPorosity = layer.porosityFraction[columnIndex];
        const double porosity = std::clamp(static_cast<double>(rawPorosity), 0.0,
                                           static_cast<double>(maximumStratigraphicPorosityFraction));

        summary.maficMassPerAreaKilogramsPerSquareMeter += mafic;
        summary.felsicMassPerAreaKilogramsPerSquareMeter += felsic;
        summary.coarseClasticMassPerAreaKilogramsPerSquareMeter += coarse;
        summary.fineClasticMassPerAreaKilogramsPerSquareMeter += fine;
        summary.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter += carbonateCarbonDioxide;
        summary.evaporiteMassPerAreaKilogramsPerSquareMeter += evaporite;
        summary.surfaceIronMassPerAreaKilogramsPerSquareMeter += iron;
        summary.poreFluidMassPerAreaKilogramsPerSquareMeter += poreFluid;
        summary.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter += dissolvedCarbonate;
        summary.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter += dissolvedSilica;
        summary.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter += dissolvedHalite;

        const double carbonateRock = carbonateCarbonDioxide * stoichiometricCarbonateMassPerCarbonDioxideMass;
        const double solidMass = silicate + carbonateRock + evaporite + iron;
        const double totalMass = solidMass + poreFluid + dissolvedSolute;
        double bulkThickness = 0.0;
        double thermalResistance = 0.0;
        if (totalMass > 0.0) {
            evaluateHorizonThicknessAndResistanceFromConstituents(
                mafic, felsic, silicate, coarse, fine, carbonateCarbonDioxide, carbonateRock, evaporite, iron,
                poreFluid, solidMass, porosity, sedimentaryAttenuation, bulkThickness, thermalResistance);
        }

        unitThicknessMeters[unitIndex] = bulkThickness;
        unitTotalMassPerArea[unitIndex] = totalMass;
        unitThermalResistance[unitIndex] = thermalResistance;
        summary.totalThicknessMeters += bulkThickness;
        summary.totalMassPerAreaKilogramsPerSquareMeter += totalMass;
        summary.thermalResistanceSquareMeterKelvinPerWatt += thermalResistance;

        const double unitSedimentMass = coarse + fine + carbonateRock + evaporite;
        const double cementationValue = static_cast<double>(layer.cementationFraction[columnIndex]);
        if (unitSedimentMass > 0.0) {
            totalSedimentMass += unitSedimentMass;
            weightedCementationMass += unitSedimentMass * std::clamp(cementationValue, 0.0, 1.0);
        }
        if constexpr (EvaluateExposedSurface) {
            if (unitIndex + 1U == activeCount) {
                topMafic = mafic;
                topFelsic = felsic;
                topCoarse = coarse;
                topFine = fine;
                topCarbonateRock = carbonateRock;
                topEvaporite = evaporite;
                topIron = iron;
                topPorosity = static_cast<double>(rawPorosity);
                topCementation = cementationValue;
                topDamage = static_cast<double>(layer.brittleDamageFraction[columnIndex]);
            }
        }
    }

    summary.sedimentLithificationFraction =
        totalSedimentMass > 0.0 ? std::clamp(weightedCementationMass / totalSedimentMass, 0.0, 1.0) : 0.0;
    summary.maficSilicateReferenceThicknessMeters =
        summary.maficMassPerAreaKilogramsPerSquareMeter * inverseMaficDensity;
    summary.felsicReferenceThicknessMeters = summary.felsicMassPerAreaKilogramsPerSquareMeter * inverseFelsicDensity;
    summary.evaporiteReferenceThicknessMeters =
        summary.evaporiteMassPerAreaKilogramsPerSquareMeter * inverseEvaporiteDensity;

    const double halfThicknessTarget = 0.5 * summary.totalThicknessMeters;
    double overburdenAbove = 0.0;
    double depthFromSurface = 0.0;
    double upperHalfResistance = 0.0;
    ExposedSurfaceMaskAccumulator mask{};

    for (std::uint32_t reverseOffset = 0U; reverseOffset < activeCount; ++reverseOffset) {
        const std::uint32_t unitIndex = (activeCount - 1U) - reverseOffset;
        const double thickness = unitThicknessMeters[unitIndex];
        const double mass = unitTotalMassPerArea[unitIndex];
        const double resistance = unitThermalResistance[unitIndex];

        summary.hydrostaticMomentKilogramsPerMeter += thickness * (overburdenAbove + 0.5 * mass);
        overburdenAbove += mass;

        if (thickness > 0.0 && depthFromSurface < halfThicknessTarget) {
            const double halfFraction = std::clamp((halfThicknessTarget - depthFromSurface) / thickness, 0.0, 1.0);
            upperHalfResistance += resistance * halfFraction;
        }
        depthFromSurface += thickness;

        if constexpr (EvaluateExposedSurface) {
            if (reverseOffset == 0U) {
                mask.accumulateHorizon(thickness, topMafic, topFelsic, topCoarse, topFine, topCarbonateRock,
                                       topEvaporite, topIron, topPorosity, topCementation, topDamage);
            } else if (thickness > 0.0 && mask.remainingMaskDepth > 0.0) {
                const auto& layer = layers[unitIndex];
                const double mafic = std::max(0.0, layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex]);
                const double felsic =
                    std::max(0.0, layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex]);
                const double silicate = mafic + felsic;
                const double coarseValue = std::min(
                    std::max(0.0, layer.coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex]), silicate);
                const double fineValue =
                    std::min(std::max(0.0, layer.fineClasticMassPerAreaKilogramsPerSquareMeter[columnIndex]),
                             std::max(0.0, silicate - coarseValue));
                const double carbonateRock =
                    std::max(0.0, layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[columnIndex]) *
                    stoichiometricCarbonateMassPerCarbonDioxideMass;
                mask.accumulateHorizon(thickness, mafic, felsic, coarseValue, fineValue, carbonateRock,
                                       std::max(0.0, layer.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex]),
                                       std::max(0.0, layer.surfaceIronMassPerAreaKilogramsPerSquareMeter[columnIndex]),
                                       static_cast<double>(layer.porosityFraction[columnIndex]),
                                       static_cast<double>(layer.cementationFraction[columnIndex]),
                                       static_cast<double>(layer.brittleDamageFraction[columnIndex]));
            }
        }
    }

    summary.upperHalfThermalResistanceSquareMeterKelvinPerWatt = upperHalfResistance;
    if constexpr (EvaluateExposedSurface) {
        writeNormalizedExposedSurfaceToSummary(
            summary, mask.finalizeSample(static_cast<float>(unitThicknessMeters[activeCount - 1U]), 1.0F));
    }
    return summary;
}

} // namespace derivean::simulation::columnStratigraphy::detail
