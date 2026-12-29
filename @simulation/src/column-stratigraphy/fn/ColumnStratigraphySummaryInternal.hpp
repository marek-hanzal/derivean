#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphyDerivedTileStorage.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy::detail {

[[nodiscard]] inline ColumnStratigraphyDerivedSummary evaluateMultiUnitDerivedSummaryFromLayerPointers(
    const StratigraphicLayerReadPointers* layers, std::uint32_t activeCount, std::size_t columnIndex,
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
        const double mafic = std::max(0.0, layer.maficMassPerArea[columnIndex]);
        const double felsic = std::max(0.0, layer.felsicMassPerArea[columnIndex]);
        const double silicate = mafic + felsic;
        const double coarse = std::min(std::max(0.0, layer.coarseClasticMassPerArea[columnIndex]), silicate);
        const double fine =
            std::min(std::max(0.0, layer.fineClasticMassPerArea[columnIndex]), std::max(0.0, silicate - coarse));
        const double carbonateCarbonDioxide = std::max(0.0, layer.carbonateCarbonDioxideMassPerArea[columnIndex]);
        const double evaporite = std::max(0.0, layer.evaporiteMassPerArea[columnIndex]);
        const double iron = std::max(0.0, layer.surfaceIronMassPerArea[columnIndex]);
        const double poreFluid = std::max(0.0, layer.poreFluidMassPerArea[columnIndex]);
        const double dissolvedCarbonate = std::max(0.0, layer.dissolvedCarbonateSoluteMassPerArea[columnIndex]);
        const double dissolvedSilica = std::max(0.0, layer.dissolvedSilicaAndIronSoluteMassPerArea[columnIndex]);
        const double dissolvedHalite = std::max(0.0, layer.dissolvedHaliteSaltsSoluteMassPerArea[columnIndex]);
        const double dissolvedSolute = dissolvedCarbonate + dissolvedSilica + dissolvedHalite;
        const double porosity = std::clamp(static_cast<double>(layer.porosityFraction[columnIndex]), 0.0,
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
        if (unitIndex + 1U == activeCount) {
            topMafic = mafic;
            topFelsic = felsic;
            topCoarse = coarse;
            topFine = fine;
            topCarbonateRock = carbonateRock;
            topEvaporite = evaporite;
            topIron = iron;
            topPorosity = static_cast<double>(layer.porosityFraction[columnIndex]);
            topCementation = cementationValue;
            topDamage = static_cast<double>(layer.brittleDamageFraction[columnIndex]);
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

        if (reverseOffset == 0U) {
            mask.accumulateHorizon(thickness, topMafic, topFelsic, topCoarse, topFine, topCarbonateRock, topEvaporite,
                                   topIron, topPorosity, topCementation, topDamage);
        } else {
            mask.accumulateHorizonFromLayer(layers[unitIndex], columnIndex, thickness);
        }
    }

    summary.upperHalfThermalResistanceSquareMeterKelvinPerWatt = upperHalfResistance;
    summary.exposedThicknessMeters = static_cast<float>(unitThicknessMeters[activeCount - 1U]);
    if (mask.totalMass > 0.0) {
        const double inverseMaskMass = 1.0 / mask.totalMass;
        summary.exposedCrystallineMaficFraction =
            static_cast<float>(std::clamp(mask.crystallineMafic * inverseMaskMass, 0.0, 1.0));
        summary.exposedCrystallineFelsicFraction =
            static_cast<float>(std::clamp(mask.crystallineFelsic * inverseMaskMass, 0.0, 1.0));
        summary.exposedCoarseClasticFraction = static_cast<float>(std::clamp(mask.coarse * inverseMaskMass, 0.0, 1.0));
        summary.exposedFineClasticFraction = static_cast<float>(std::clamp(mask.fine * inverseMaskMass, 0.0, 1.0));
        summary.exposedCarbonateFraction = static_cast<float>(std::clamp(mask.carbonate * inverseMaskMass, 0.0, 1.0));
        summary.exposedEvaporiteFraction = static_cast<float>(std::clamp(mask.evaporite * inverseMaskMass, 0.0, 1.0));
    }
    if (mask.accumulatedThickness > 0.0) {
        const double inverseMaskThickness = 1.0 / mask.accumulatedThickness;
        summary.exposedPorosityFraction =
            static_cast<float>(std::clamp(mask.weightedPorosity * inverseMaskThickness, 0.0, 1.0));
        summary.exposedCementationFraction =
            static_cast<float>(std::clamp(mask.weightedCementation * inverseMaskThickness, 0.0, 1.0));
        summary.exposedBrittleDamageFraction =
            static_cast<float>(std::clamp(mask.weightedDamage * inverseMaskThickness, 0.0, 1.0));
    }
    return summary;
}

} // namespace derivean::simulation::columnStratigraphy::detail
