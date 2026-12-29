#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline double readDirectColumnDoubleOrDefault(std::span<const double> values, std::uint32_t columnIndex,
                                                            double fallbackValue) noexcept {
    if (columnIndex >= values.size()) {
        return fallbackValue;
    }
    return sanitizeFiniteDouble(values[columnIndex], fallbackValue);
}

struct CornerLithologyFractions {
    double basaltFraction = 0.0;
    double felsicFraction = 0.0;
    double carbonateFraction = 0.0;
    double biogenicCarbonateFraction = 0.0;
};

[[nodiscard]] inline CornerLithologyFractions readDirectColumnLithologyFractions(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
    double inverseCellArea) noexcept {
    const double basaltMass =
        sanitizeNonNegativeDouble(readDirectColumnDoubleOrDefault(columns.basaltMassKilograms, columnIndex, 0.0));
    const double felsicMass =
        sanitizeNonNegativeDouble(readDirectColumnDoubleOrDefault(columns.felsicMassKilograms, columnIndex, 0.0));
    const double carbonateMass = simulation::planetColumns::computeStoichiometricCarbonateMassKilograms(
        sanitizeNonNegativeDouble(readDirectColumnDoubleOrDefault(columns.crustCarbonateCarbonDioxideMassKilograms,
                                                                  columnIndex, 0.0)));
    const double biogenicCarbonateMass = simulation::planetColumns::computeStoichiometricCarbonateMassKilograms(
        sanitizeNonNegativeDouble(readDirectColumnDoubleOrDefault(columns.biogenicCarbonateCarbonDioxideMassKilograms,
                                                                  columnIndex, 0.0)));
    const double biogenicShareOfCarbonate =
        carbonateMass > 1.0e-12 ? std::clamp(biogenicCarbonateMass / carbonateMass, 0.0, 1.0) : 0.0;

    const auto& exposedSurface = columns.stratigraphy.exposedSurface;
    if (columnIndex < exposedSurface.exposedCrystallineMaficFraction.size() &&
        columnIndex < exposedSurface.exposedCrystallineFelsicFraction.size() &&
        columnIndex < exposedSurface.exposedCarbonateFraction.size()) {
        const double exposedMafic =
            sanitizeClampedUnitDouble(static_cast<double>(exposedSurface.exposedCrystallineMaficFraction[columnIndex]));
        const double exposedFelsic = sanitizeClampedUnitDouble(
            static_cast<double>(exposedSurface.exposedCrystallineFelsicFraction[columnIndex]));
        const double exposedCarbonate =
            sanitizeClampedUnitDouble(static_cast<double>(exposedSurface.exposedCarbonateFraction[columnIndex]));
        const double exposedSum = exposedMafic + exposedFelsic + exposedCarbonate;
        if (exposedSum > 1.0e-6) {
            const double carbonateShare = exposedCarbonate / exposedSum;
            return CornerLithologyFractions{
                .basaltFraction = exposedMafic / exposedSum,
                .felsicFraction = exposedFelsic / exposedSum,
                .carbonateFraction = carbonateShare,
                .biogenicCarbonateFraction = carbonateShare * biogenicShareOfCarbonate,
            };
        }
    }

    const double silicateTotal = basaltMass + felsicMass;
    const double silicateBasaltShare = silicateTotal > 1.0e-12 ? std::clamp(basaltMass / silicateTotal, 0.0, 1.0) : 0.0;
    const double silicateFelsicShare = silicateTotal > 1.0e-12 ? std::clamp(felsicMass / silicateTotal, 0.0, 1.0) : 0.0;
    const double carbonateThicknessMeters =
        (carbonateMass * inverseCellArea) / simulation::planetColumns::carbonateRockDensityKilogramsPerCubicMeter;
    const double carbonateExposure = evaluateHermiteSmoothStep(0.0, exposedCarbonateDominanceThicknessMeters,
                                                               sanitizeNonNegativeDouble(carbonateThicknessMeters));
    const double residualSilicateExposure = 1.0 - carbonateExposure;
    return CornerLithologyFractions{
        .basaltFraction = silicateBasaltShare * residualSilicateExposure,
        .felsicFraction = silicateFelsicShare * residualSilicateExposure,
        .carbonateFraction = carbonateExposure,
        .biogenicCarbonateFraction = carbonateExposure * biogenicShareOfCarbonate,
    };
}

inline void populateInterpolatedDirectColumnScalars(const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                    const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                                    const std::array<double, 3U>& barycentricWeights,
                                                    WorldArchetypeContext& contextInOut) noexcept {
    const auto& sourceColumns = planetary.processFields.sourceColumns;
    if (sourceColumns && sourceColumns->grid && sourceColumns->columnCount() == planetary.grid->totalCellCount) {
        const auto& columns = *sourceColumns;
        const auto& cellAreas = columns.grid->cellAreasSquareMeters;
        double lithosphereSum = 0.0;
        double crustalThicknessSum = 0.0;
        double soilThicknessSum = 0.0;
        double poreMoistureSum = 0.0;
        double snowMassSum = 0.0;
        double basaltSum = 0.0;
        double felsicSum = 0.0;
        double carbonateSum = 0.0;
        double biogenicCarbonateSum = 0.0;
        double strainRateSum = 0.0;
        double heatFluxSum = 0.0;

        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const std::uint32_t cellIndex = vertexCellIndices[corner];
            const double weight = barycentricWeights[corner];
            if (!(weight > 0.0)) {
                continue;
            }
            const double cellArea =
                cellIndex < cellAreas.size() ? sanitizeNonNegativeDouble(cellAreas[cellIndex]) : 0.0;
            const double inverseCellArea = cellArea > 0.0 ? (1.0 / cellArea) : 0.0;

            lithosphereSum +=
                weight * sanitizeNonNegativeDouble(readDirectColumnDoubleOrDefault(
                             columns.lithosphereThicknessMeters, cellIndex,
                             simulation::planetColumns::minimumLithosphereThicknessMeters));
            crustalThicknessSum +=
                weight * sanitizeNonNegativeDouble(
                             readDirectColumnDoubleOrDefault(columns.crustalTotalThicknessMeters, cellIndex, 0.0));
            const double soilMass = sanitizeNonNegativeDouble(
                readDirectColumnDoubleOrDefault(columns.soilRegolithMassKilograms, cellIndex, 0.0));
            soilThicknessSum +=
                weight * ((soilMass * inverseCellArea) /
                          simulation::planetColumns::soilRegolithDensityKilogramsPerCubicMeter);
            const double poreFluidPerSquareMeter =
                sanitizeNonNegativeDouble(
                    readDirectColumnDoubleOrDefault(columns.crustalPoreFluidMassKilograms, cellIndex, 0.0)) *
                inverseCellArea;
            const double cornerPoreMoisture =
                poreFluidPerSquareMeter > 0.0
                    ? std::clamp(poreFluidPerSquareMeter /
                                     (poreFluidPerSquareMeter + referencePoreFluidSaturationMassPerSquareMeter),
                                 0.0, 1.0)
                    : 0.0;
            poreMoistureSum += weight * cornerPoreMoisture;

            const double cornerWaterDepthMeters =
                (sanitizeNonNegativeDouble(readDirectColumnDoubleOrDefault(columns.waterMassKilograms, cellIndex, 0.0)) *
                 inverseCellArea) /
                simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            if (cornerWaterDepthMeters < liquidWaterMinimumDepthMeters) {
                const double surfaceIceMass = sanitizeNonNegativeDouble(
                    readDirectColumnDoubleOrDefault(columns.surfaceIceMassKilograms, cellIndex, 0.0));
                snowMassSum += weight * (surfaceIceMass * inverseCellArea);
            }

            const CornerLithologyFractions lithology =
                readDirectColumnLithologyFractions(columns, cellIndex, inverseCellArea);
            basaltSum += weight * lithology.basaltFraction;
            felsicSum += weight * lithology.felsicFraction;
            carbonateSum += weight * lithology.carbonateFraction;
            biogenicCarbonateSum += weight * lithology.biogenicCarbonateFraction;

            strainRateSum +=
                weight * std::abs(readDirectColumnDoubleOrDefault(columns.strainRatePerSecond, cellIndex, 0.0));
            heatFluxSum += weight * sanitizeNonNegativeDouble(readDirectColumnDoubleOrDefault(
                                        columns.surfaceHeatFluxWattsPerSquareMeter, cellIndex, 0.0));
        }

        contextInOut.lithosphereThicknessMeters = lithosphereSum;
        contextInOut.crustalTotalThicknessMeters = crustalThicknessSum;
        contextInOut.soilThicknessMeters = soilThicknessSum;
        contextInOut.poreMoistureFraction = std::clamp(poreMoistureSum, 0.0, 1.0);
        contextInOut.snowMassKilogramsPerSquareMeter = std::max(0.0, snowMassSum);
        contextInOut.basaltFraction = std::clamp(basaltSum, 0.0, 1.0);
        contextInOut.felsicFraction = std::clamp(felsicSum, 0.0, 1.0);
        contextInOut.carbonateFraction = std::clamp(carbonateSum, 0.0, 1.0);
        contextInOut.biogenicCarbonateFraction = std::clamp(biogenicCarbonateSum, 0.0, 1.0);
        contextInOut.strainRatePerSecond = std::max(0.0, strainRateSum);
        contextInOut.liveThermalFluxWattsPerSquareMeter = std::max(0.0, heatFluxSum);
        return;
    }

    if (planetary.processFields.valid && planetary.processFields.columnCount() == planetary.grid->totalCellCount) {
        const surfaceExplorer::SurfaceProcessPointSample processSample =
            surfaceExplorer::interpolateSurfaceProcessPoint(planetary.processFields, planetary.cellPlasticDamages,
                                                            vertexCellIndices, barycentricWeights, false);
        contextInOut.crustalTotalThicknessMeters =
            sanitizeNonNegativeDouble(static_cast<double>(processSample.crustalThicknessMeters));
        contextInOut.soilThicknessMeters =
            sanitizeNonNegativeDouble(static_cast<double>(processSample.soilThicknessMeters));
        contextInOut.strainRatePerSecond =
            std::max(sanitizeNonNegativeDouble(static_cast<double>(processSample.deviatoricShearRatePerSecond)),
                     std::abs(sanitizeFiniteDouble(static_cast<double>(processSample.signedConvergencePerSecond))));
        const double carbonateExposure = evaluateHermiteSmoothStep(
            0.0, exposedCarbonateDominanceThicknessMeters,
            sanitizeNonNegativeDouble(static_cast<double>(processSample.carbonateThicknessMeters)));
        const double biogenicShare =
            processSample.carbonateThicknessMeters > 1.0e-6f
                ? std::clamp(static_cast<double>(processSample.biogenicCarbonateThicknessMeters) /
                                 static_cast<double>(processSample.carbonateThicknessMeters),
                             0.0, 1.0)
                : 0.0;
        const double felsicShare = sanitizeClampedUnitDouble(static_cast<double>(processSample.felsicSilicateFraction));
        const double residualSilicate = 1.0 - carbonateExposure;
        contextInOut.basaltFraction = (1.0 - felsicShare) * residualSilicate;
        contextInOut.felsicFraction = felsicShare * residualSilicate;
        contextInOut.carbonateFraction = carbonateExposure;
        contextInOut.biogenicCarbonateFraction = carbonateExposure * biogenicShare;
    }
}

} // namespace derivean::engine::terrainArchetypes::detail
