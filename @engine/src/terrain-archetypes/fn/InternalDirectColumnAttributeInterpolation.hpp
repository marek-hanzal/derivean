#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalColumnProvenanceHelpers.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

inline void populateInterpolatedDirectColumnScalars(const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                    const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                                    const std::array<double, 3U>& barycentricWeights,
                                                    WorldArchetypeContext& contextInOut) noexcept {
    const auto& sourceColumns = planetary.processFields.sourceColumns;
    const bool hasSourceColumns =
        sourceColumns && sourceColumns->grid && sourceColumns->columnCount() == planetary.grid->totalCellCount;
    core::Vector3Double fabricStrikeFallback =
        computeTectonicStrikeWorldUnitFromFabric(contextInOut.unitDirection, 0.0);

    if (hasSourceColumns) {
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
        double coarseSiliciclasticSum = 0.0;
        double fineSiliciclasticSum = 0.0;
        double carbonateThicknessSum = 0.0;
        double evaporiteThicknessSum = 0.0;
        double lithificationSum = 0.0;
        double glacialErosionSum = 0.0;
        double vegetationCarbonSum = 0.0;
        double volcanicEdificeSum = 0.0;
        double strainRateSum = 0.0;
        double signedConvergenceSum = 0.0;
        double fabricSum = 0.0;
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

            lithosphereSum += weight * sanitizeNonNegativeDouble(readColumnScalarOrDefault(
                                           columns.lithosphereThicknessMeters, cellIndex,
                                           simulation::planetColumns::minimumLithosphereThicknessMeters));
            crustalThicknessSum += weight * sanitizeNonNegativeDouble(readColumnScalarOrDefault(
                                                columns.crustalTotalThicknessMeters, cellIndex, 0.0));
            const double soilMass =
                sanitizeNonNegativeDouble(readColumnScalarOrDefault(columns.soilRegolithMassKilograms, cellIndex, 0.0));
            soilThicknessSum += weight * ((soilMass * inverseCellArea) /
                                          simulation::planetColumns::soilRegolithDensityKilogramsPerCubicMeter);
            const double poreFluidPerSquareMeter = sanitizeNonNegativeDouble(readColumnScalarOrDefault(
                                                       columns.crustalPoreFluidMassKilograms, cellIndex, 0.0)) *
                                                   inverseCellArea;
            const double cornerPoreMoisture =
                poreFluidPerSquareMeter > 0.0
                    ? std::clamp(poreFluidPerSquareMeter /
                                     (poreFluidPerSquareMeter + referencePoreFluidSaturationMassPerSquareMeter),
                                 0.0, 1.0)
                    : 0.0;
            poreMoistureSum += weight * cornerPoreMoisture;

            const double cornerWaterDepthMeters =
                (sanitizeNonNegativeDouble(readColumnScalarOrDefault(columns.waterMassKilograms, cellIndex, 0.0)) *
                 inverseCellArea) /
                simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            if (cornerWaterDepthMeters < liquidWaterMinimumDepthMeters) {
                const double surfaceIceMass = sanitizeNonNegativeDouble(
                    readColumnScalarOrDefault(columns.surfaceIceMassKilograms, cellIndex, 0.0));
                snowMassSum += weight * (surfaceIceMass * inverseCellArea);
            }

            const ColumnLithologyProvenance provenance =
                readColumnLithologyProvenance(columns, cellIndex, inverseCellArea);
            basaltSum += weight * provenance.basaltFraction;
            felsicSum += weight * provenance.felsicFraction;
            carbonateSum += weight * provenance.carbonateFraction;
            biogenicCarbonateSum += weight * provenance.biogenicCarbonateFraction;
            coarseSiliciclasticSum += weight * provenance.coarseSiliciclasticThicknessMeters;
            fineSiliciclasticSum += weight * provenance.fineSiliciclasticThicknessMeters;
            carbonateThicknessSum += weight * provenance.carbonateThicknessMeters;
            evaporiteThicknessSum += weight * provenance.evaporiteThicknessMeters;
            lithificationSum += weight * provenance.sedimentLithificationFraction;
            glacialErosionSum += weight * provenance.glacialErosionDepthMeters;
            vegetationCarbonSum += weight * provenance.vegetationCarbonKilogramsPerSquareMeter;
            volcanicEdificeSum += weight * provenance.volcanicEdificeThicknessMeters;

            strainRateSum += weight * std::abs(readColumnScalarOrDefault(columns.strainRatePerSecond, cellIndex, 0.0));
            signedConvergenceSum +=
                weight * computeColumnSignedConvergencePerSecond(columns, cellIndex, contextInOut.planetRadiusMeters);
            fabricSum += weight * readColumnScalarOrDefault(columns.lithosphereFabric, cellIndex, 0.0);
            heatFluxSum += weight * sanitizeNonNegativeDouble(readColumnScalarOrDefault(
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
        contextInOut.coarseSiliciclasticThicknessMeters = std::max(0.0, coarseSiliciclasticSum);
        contextInOut.fineSiliciclasticThicknessMeters = std::max(0.0, fineSiliciclasticSum);
        contextInOut.carbonateThicknessMeters = std::max(0.0, carbonateThicknessSum);
        contextInOut.evaporiteThicknessMeters = std::max(0.0, evaporiteThicknessSum);
        contextInOut.sedimentLithificationFraction = std::clamp(lithificationSum, 0.0, 1.0);
        contextInOut.glacialErosionDepthMeters = std::max(0.0, glacialErosionSum);
        contextInOut.vegetationCarbonKilogramsPerSquareMeter = std::max(0.0, vegetationCarbonSum);
        contextInOut.volcanicEdificeThicknessMeters = std::max(0.0, volcanicEdificeSum);
        contextInOut.strainRatePerSecond = std::max(0.0, strainRateSum);
        contextInOut.signedConvergencePerSecond = sanitizeFiniteDouble(signedConvergenceSum, 0.0);
        contextInOut.liveThermalFluxWattsPerSquareMeter = std::max(0.0, heatFluxSum);
        fabricStrikeFallback = computeTectonicStrikeWorldUnitFromFabric(contextInOut.unitDirection, fabricSum);
        contextInOut.tectonicStrikeWorldUnit = fabricStrikeFallback;
    }

    if (planetary.processFields.valid && planetary.processFields.columnCount() == planetary.grid->totalCellCount) {
        const glm::dvec3 targetDirectionUnit{contextInOut.unitDirection.coordinateX,
                                             contextInOut.unitDirection.coordinateY,
                                             contextInOut.unitDirection.coordinateZ};
        const surfaceExplorer::SurfaceProcessPointSample processSample =
            surfaceExplorer::interpolateSurfaceProcessPoint(planetary.processFields, planetary.cellPlasticDamages,
                                                            vertexCellIndices, barycentricWeights, true,
                                                            planetary.grid->cellDirections, &targetDirectionUnit);

        contextInOut.budykoAridityIndex =
            std::clamp(sanitizeFiniteDouble(static_cast<double>(processSample.budykoAridityIndex), 1.0), 0.0, 100.0);
        contextInOut.runoffDischargeCubicMetersPerSecond =
            sanitizeNonNegativeDouble(static_cast<double>(processSample.runoffDischargeCubicMetersPerSecond));
        contextInOut.signedConvergencePerSecond = sanitizeFiniteDouble(
            static_cast<double>(processSample.signedConvergencePerSecond), contextInOut.signedConvergencePerSecond);
        contextInOut.tectonicStrikeWorldUnit = computeTectonicStrikeWorldUnitFromEastNorth(
            contextInOut.unitDirection, static_cast<double>(processSample.principalStrikeEast),
            static_cast<double>(processSample.principalStrikeNorth), fabricStrikeFallback);

        if (!hasSourceColumns) {
            contextInOut.crustalTotalThicknessMeters =
                sanitizeNonNegativeDouble(static_cast<double>(processSample.crustalThicknessMeters));
            contextInOut.soilThicknessMeters =
                sanitizeNonNegativeDouble(static_cast<double>(processSample.soilThicknessMeters));
            contextInOut.strainRatePerSecond =
                std::max(sanitizeNonNegativeDouble(static_cast<double>(processSample.deviatoricShearRatePerSecond)),
                         std::abs(contextInOut.signedConvergencePerSecond));
            contextInOut.coarseSiliciclasticThicknessMeters =
                sanitizeNonNegativeDouble(static_cast<double>(processSample.coarseSiliciclasticThicknessMeters));
            contextInOut.fineSiliciclasticThicknessMeters =
                sanitizeNonNegativeDouble(static_cast<double>(processSample.fineSiliciclasticThicknessMeters));
            contextInOut.carbonateThicknessMeters =
                sanitizeNonNegativeDouble(static_cast<double>(processSample.carbonateThicknessMeters));
            contextInOut.evaporiteThicknessMeters =
                sanitizeNonNegativeDouble(static_cast<double>(processSample.evaporiteThicknessMeters));
            contextInOut.sedimentLithificationFraction =
                sanitizeClampedUnitDouble(static_cast<double>(processSample.sedimentLithificationFraction));
            contextInOut.glacialErosionDepthMeters =
                sanitizeNonNegativeDouble(static_cast<double>(processSample.glacialErosionDepthMeters));
            contextInOut.vegetationCarbonKilogramsPerSquareMeter =
                sanitizeNonNegativeDouble(static_cast<double>(processSample.vegetationBiomassKilogramsPerSquareMeter));
            contextInOut.volcanicEdificeThicknessMeters =
                sanitizeNonNegativeDouble(static_cast<double>(processSample.maficVolcanicEdificeThicknessMeters)) +
                sanitizeNonNegativeDouble(static_cast<double>(processSample.felsicVolcanicEdificeThicknessMeters));

            const double carbonateExposure = evaluateHermiteSmoothStep(0.0, exposedCarbonateDominanceThicknessMeters,
                                                                       contextInOut.carbonateThicknessMeters);
            const double biogenicShare =
                processSample.carbonateThicknessMeters > 1.0e-6f
                    ? std::clamp(static_cast<double>(processSample.biogenicCarbonateThicknessMeters) /
                                     static_cast<double>(processSample.carbonateThicknessMeters),
                                 0.0, 1.0)
                    : 0.0;
            const double felsicShare =
                sanitizeClampedUnitDouble(static_cast<double>(processSample.felsicSilicateFraction));
            const double residualSilicate = 1.0 - carbonateExposure;
            contextInOut.basaltFraction = (1.0 - felsicShare) * residualSilicate;
            contextInOut.felsicFraction = felsicShare * residualSilicate;
            contextInOut.carbonateFraction = carbonateExposure;
            contextInOut.biogenicCarbonateFraction = carbonateExposure * biogenicShare;
        }
    } else if (!hasSourceColumns) {
        contextInOut.tectonicStrikeWorldUnit = fabricStrikeFallback;
    }
}

} // namespace derivean::engine::terrainArchetypes::detail
