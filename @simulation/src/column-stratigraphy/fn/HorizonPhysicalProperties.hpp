#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/HorizonConstituentBreakdown.hpp"
#include "column-stratigraphy/schema/HorizonPhysicalProperties.hpp"
#include "column-stratigraphy/schema/StratigraphicHorizonUnit.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnStratigraphy {

struct HorizonMassAndThicknessSummary {
    double solidBulkMassPerAreaKilogramsPerSquareMeter = 0.0;
    double totalBulkMassPerAreaKilogramsPerSquareMeter = 0.0;
    double solidGrainVolumePerAreaMeters = 0.0;
    double bulkThicknessMeters = 0.0;
    HorizonDominantLithology dominantLithology = HorizonDominantLithology::Empty;
};

// Fast mass, grain volume, and compacted bulk thickness evaluation without thermal conductivity transcendentals.
[[nodiscard]] inline HorizonMassAndThicknessSummary evaluateHorizonMassAndThickness(
    const StratigraphicHorizonUnit& unit) noexcept {
    const auto breakdown = decomposeStratigraphicHorizonConstituents(unit);
    HorizonMassAndThicknessSummary summary{};
    summary.dominantLithology = breakdown.dominantLithology;
    summary.solidBulkMassPerAreaKilogramsPerSquareMeter = breakdown.totalSolidMassPerArea;
    summary.totalBulkMassPerAreaKilogramsPerSquareMeter =
        breakdown.totalSolidMassPerArea + breakdown.poreFluidMassPerArea + breakdown.dissolvedSoluteMassPerArea;
    if (!(summary.totalBulkMassPerAreaKilogramsPerSquareMeter > 0.0)) {
        return summary;
    }
    constexpr double inverseMaficDensity = 1.0 / maficGrainDensityKilogramsPerCubicMeter;
    constexpr double inverseFelsicDensity = 1.0 / felsicGrainDensityKilogramsPerCubicMeter;
    constexpr double inverseCarbonateDensity = 1.0 / carbonateGrainDensityKilogramsPerCubicMeter;
    constexpr double inverseEvaporiteDensity = 1.0 / evaporiteGrainDensityKilogramsPerCubicMeter;
    constexpr double inverseIronDensity = 1.0 / surfaceIronGrainDensityKilogramsPerCubicMeter;
    constexpr double inversePoreFluidDensity = 1.0 / poreFluidReferenceDensityKilogramsPerCubicMeter;
    const double solidVolume = breakdown.maficMassPerArea * inverseMaficDensity +
                               breakdown.felsicMassPerArea * inverseFelsicDensity +
                               breakdown.carbonateRockMassPerArea * inverseCarbonateDensity +
                               breakdown.evaporiteMassPerArea * inverseEvaporiteDensity +
                               breakdown.surfaceIronMassPerArea * inverseIronDensity;
    summary.solidGrainVolumePerAreaMeters = solidVolume;
    const double porosity = std::clamp(static_cast<double>(unit.porosityFraction), 0.0,
                                       static_cast<double>(maximumStratigraphicPorosityFraction));
    const double baseBulkThickness = solidVolume > 0.0 ? (solidVolume / std::max(1.0 - porosity, 0.05)) : 0.0;
    const double poreCapacity =
        std::max(0.0, baseBulkThickness - solidVolume) * poreFluidReferenceDensityKilogramsPerCubicMeter;
    const double excessFluidVolume =
        std::max(0.0, breakdown.poreFluidMassPerArea - poreCapacity) * inversePoreFluidDensity;
    summary.bulkThicknessMeters = baseBulkThickness + excessFluidVolume;
    return summary;
}

// Evaluates exact constituent-volume solid thickness, compacted bulk density rho_u(phi_u, S_f,u), pore fluid capacity,
// saturation, and Woodside-Messmer / Clauser-Huenges effective thermal conductivity k_u(phi_u, S_f,u, T_u) and series
// resistance h_u / k_u. Reduces identically to EOS crystalline density & conductivity when porosity == 0 and sediment
// masses == 0.
[[nodiscard]] inline HorizonPhysicalProperties evaluateHorizonPhysicalProperties(
    const StratigraphicHorizonUnit& unit, double referenceTemperatureKelvin = 300.0) noexcept {
    const auto breakdown = decomposeStratigraphicHorizonConstituents(unit);
    HorizonPhysicalProperties properties{};
    properties.dominantLithology = breakdown.dominantLithology;
    properties.solidBulkMassPerAreaKilogramsPerSquareMeter = breakdown.totalSolidMassPerArea;
    properties.totalBulkMassPerAreaKilogramsPerSquareMeter =
        breakdown.totalSolidMassPerArea + breakdown.poreFluidMassPerArea + breakdown.dissolvedSoluteMassPerArea;
    if (!(properties.totalBulkMassPerAreaKilogramsPerSquareMeter > 0.0)) {
        return properties;
    }

    constexpr double inverseMaficDensity = 1.0 / maficGrainDensityKilogramsPerCubicMeter;
    constexpr double inverseFelsicDensity = 1.0 / felsicGrainDensityKilogramsPerCubicMeter;
    constexpr double inverseCarbonateDensity = 1.0 / carbonateGrainDensityKilogramsPerCubicMeter;
    constexpr double inverseEvaporiteDensity = 1.0 / evaporiteGrainDensityKilogramsPerCubicMeter;
    constexpr double inverseIronDensity = 1.0 / surfaceIronGrainDensityKilogramsPerCubicMeter;
    constexpr double inversePoreFluidDensity = 1.0 / poreFluidReferenceDensityKilogramsPerCubicMeter;
    const double silicateVolume =
        breakdown.maficMassPerArea * inverseMaficDensity + breakdown.felsicMassPerArea * inverseFelsicDensity;
    const double crystallineMaficVolume = breakdown.crystallineMaficMassPerArea * inverseMaficDensity;
    const double crystallineFelsicVolume = breakdown.crystallineFelsicMassPerArea * inverseFelsicDensity;
    const double clasticSolidVolume =
        std::max(0.0, silicateVolume - (crystallineMaficVolume + crystallineFelsicVolume));
    const double clasticMass = breakdown.coarseClasticMassPerArea + breakdown.fineClasticMassPerArea;
    const double coarseVolume =
        clasticMass > 0.0 ? (clasticSolidVolume * (breakdown.coarseClasticMassPerArea / clasticMass)) : 0.0;
    const double fineVolume =
        clasticMass > 0.0 ? (clasticSolidVolume * (breakdown.fineClasticMassPerArea / clasticMass)) : 0.0;
    const double carbonateVolume = breakdown.carbonateRockMassPerArea * inverseCarbonateDensity;
    const double evaporiteVolume = breakdown.evaporiteMassPerArea * inverseEvaporiteDensity;
    const double ironVolume = breakdown.surfaceIronMassPerArea * inverseIronDensity;
    const double solidVolume = silicateVolume + carbonateVolume + evaporiteVolume + ironVolume;
    properties.solidGrainVolumePerAreaMeters = solidVolume;

    const double porosity = std::clamp(static_cast<double>(unit.porosityFraction), 0.0,
                                       static_cast<double>(maximumStratigraphicPorosityFraction));
    const double baseBulkThickness = solidVolume > 0.0 ? (solidVolume / std::max(1.0 - porosity, 0.05)) : 0.0;
    const double poreVolume = std::max(0.0, baseBulkThickness - solidVolume);
    properties.poreFluidCapacityPerAreaKilogramsPerSquareMeter =
        poreVolume * poreFluidReferenceDensityKilogramsPerCubicMeter;
    properties.poreFluidSaturationFraction =
        properties.poreFluidCapacityPerAreaKilogramsPerSquareMeter > 0.0
            ? std::clamp(breakdown.poreFluidMassPerArea / properties.poreFluidCapacityPerAreaKilogramsPerSquareMeter,
                         0.0, 1.0)
            : (breakdown.poreFluidMassPerArea > 0.0 ? 1.0 : 0.0);
    const double excessFluidVolume =
        std::max(0.0, breakdown.poreFluidMassPerArea - properties.poreFluidCapacityPerAreaKilogramsPerSquareMeter) *
        inversePoreFluidDensity;
    properties.bulkThicknessMeters = baseBulkThickness + excessFluidVolume;
    properties.compactedBulkDensityKilogramsPerCubicMeter =
        properties.bulkThicknessMeters > 0.0
            ? (properties.totalBulkMassPerAreaKilogramsPerSquareMeter / properties.bulkThicknessMeters)
            : maficGrainDensityKilogramsPerCubicMeter;

    const bool pureCrystalline = isPureCrystallineSilicateOrIronUnit(unit) && !(porosity > 0.0);
    double effectiveConductivity = maficMatrixThermalConductivityWattsPerMeterKelvin;
    if (pureCrystalline && (breakdown.silicateMassPerArea + breakdown.surfaceIronMassPerArea) > 0.0) {
        const double totalMass = breakdown.silicateMassPerArea + breakdown.surfaceIronMassPerArea;
        effectiveConductivity =
            (breakdown.maficMassPerArea * maficMatrixThermalConductivityWattsPerMeterKelvin +
             breakdown.felsicMassPerArea * felsicMatrixThermalConductivityWattsPerMeterKelvin +
             breakdown.surfaceIronMassPerArea * surfaceIronMatrixThermalConductivityWattsPerMeterKelvin) /
            totalMass;
    } else if (solidVolume > 0.0) {
        const double matrixConductivity =
            std::max((crystallineMaficVolume * maficMatrixThermalConductivityWattsPerMeterKelvin +
                      crystallineFelsicVolume * felsicMatrixThermalConductivityWattsPerMeterKelvin +
                      coarseVolume * coarseClasticMatrixThermalConductivityWattsPerMeterKelvin +
                      fineVolume * fineClasticMatrixThermalConductivityWattsPerMeterKelvin +
                      carbonateVolume * carbonateMatrixThermalConductivityWattsPerMeterKelvin +
                      evaporiteVolume * evaporiteMatrixThermalConductivityWattsPerMeterKelvin +
                      ironVolume * surfaceIronMatrixThermalConductivityWattsPerMeterKelvin) /
                         solidVolume,
                     0.1);
        const double poreConductivity = std::max(dryPoreThermalConductivityWattsPerMeterKelvin +
                                                     properties.poreFluidSaturationFraction *
                                                         (liquidWaterPoreThermalConductivityWattsPerMeterKelvin -
                                                          dryPoreThermalConductivityWattsPerMeterKelvin),
                                                 0.01);
        const double porousConductivity =
            porosity > 0.0 ? (matrixConductivity * std::exp(porosity * std::log(poreConductivity / matrixConductivity)))
                           : matrixConductivity;
        const double sedimentaryVolumeFraction =
            std::clamp((clasticSolidVolume + carbonateVolume + evaporiteVolume) / solidVolume, 0.0, 1.0);
        const double temperatureExcessKelvin = std::max(0.0, referenceTemperatureKelvin - 300.0);
        const double sedimentaryAttenuation =
            1.0 / (1.0 + sedimentaryThermalConductivityTemperatureCoefficientPerKelvin * temperatureExcessKelvin);
        const double temperatureAttenuation =
            (1.0 - sedimentaryVolumeFraction) + sedimentaryVolumeFraction * sedimentaryAttenuation;
        effectiveConductivity =
            std::max(minimumHorizonThermalConductivityWattsPerMeterKelvin, porousConductivity * temperatureAttenuation);
    }
    properties.effectiveThermalConductivityWattsPerMeterKelvin = effectiveConductivity;
    properties.thermalResistanceSquareMeterKelvinPerWatt =
        properties.bulkThicknessMeters / std::max(effectiveConductivity, 1.0e-3);
    return properties;
}

[[nodiscard]] inline double computeHorizonTotalSolidMassPerAreaKilogramsPerSquareMeter(
    const StratigraphicHorizonUnit& unit) noexcept {
    return std::max(0.0, unit.maficSilicateMassPerAreaKilogramsPerSquareMeter) +
           std::max(0.0, unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter) +
           std::max(0.0, unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter) *
               stoichiometricCarbonateMassPerCarbonDioxideMass +
           std::max(0.0, unit.evaporiteMassPerAreaKilogramsPerSquareMeter) +
           std::max(0.0, unit.surfaceIronMassPerAreaKilogramsPerSquareMeter);
}

[[nodiscard]] inline double computeUnitSedimentMassPerAreaKilogramsPerSquareMeter(
    const StratigraphicHorizonUnit& unit) noexcept {
    return std::max(0.0, unit.coarseClasticMassPerAreaKilogramsPerSquareMeter) +
           std::max(0.0, unit.fineClasticMassPerAreaKilogramsPerSquareMeter) +
           std::max(0.0, unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter) *
               stoichiometricCarbonateMassPerCarbonDioxideMass +
           std::max(0.0, unit.evaporiteMassPerAreaKilogramsPerSquareMeter);
}

} // namespace derivean::simulation::columnStratigraphy
