#include "surface-relief/fn/SampleStratifiedContinuumColumnInput.hpp"

#include "brittle-discontinuity/fn/EvaluateBrittleDiscontinuityField.hpp"
#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratigraphic-subgrid/fn/ConvertStratigraphicSubgridToMesoscale.hpp"
#include "stratigraphic-subgrid/fn/EvaluateContinuousStratigraphicCell.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceExplorer {
namespace {

using namespace derivean::engine::stratifiedContinuum;

[[nodiscard]] bool hasUsableAuthoritativeStratigraphy(const PlanetarySurfaceRelief& planetary) noexcept {
    return planetary.grid && planetary.processFields.valid && planetary.processFields.sourceColumns &&
           planetary.processFields.regionalLandscapeCache &&
           planetary.processFields.regionalLandscapeCache->isValid() &&
           planetary.processFields.sourceColumns->stratigraphy.columnCount == planetary.grid->totalCellCount &&
           !planetary.processFields.sourceColumns->stratigraphy.layers.empty();
}

void unpackDisaggregatedHorizonsIntoInput(const stratigraphicSubgrid::StratigraphicSubgridCell& subgridCell,
                                          double macroElevationMeters,
                                          const brittleDiscontinuity::StructuralFieldEvaluation& structural,
                                          const StratifiedContinuumMaterialCatalog& catalog,
                                          StratifiedCompilationColumnInput& columnInputInOut) noexcept {
    columnInputInOut.structuralVerticalOffsetMeters =
        structural.verticalShearOffsetMeters + structural.foldField.stratigraphicVerticalWarpMeters;
    columnInputInOut.structuralCrushedZoneDamageAddition = std::max(0.0, structural.crushedZoneDamageAddition);
    columnInputInOut.structuralContactCementationBoost =
        std::max(0.0, structural.intrusionBody.contactCementationBoost);

    const std::uint32_t boundedCount = std::min<std::uint32_t>(
        subgridCell.activeHorizonCount, static_cast<std::uint32_t>(maximumCompilationStratigraphicHorizons));
    std::array<double, maximumCompilationStratigraphicHorizons> layerThicknesses{};
    std::uint32_t emittedCount = 0U;
    double totalStackThicknessMeters = 0.0;

    for (std::uint32_t unitIndex = 0U; unitIndex < boundedCount; ++unitIndex) {
        const auto& source = subgridCell.horizons[unitIndex];
        const double totalMafic = std::max(0.0, source.maficSilicateMassPerAreaKilogramsPerSquareMeter);
        const double totalFelsic = std::max(0.0, source.felsicSilicateMassPerAreaKilogramsPerSquareMeter);
        const double totalSilicate = totalMafic + totalFelsic;
        const double coarseClastic =
            std::min(std::max(0.0, source.coarseClasticMassPerAreaKilogramsPerSquareMeter), totalSilicate);
        const double fineClastic = std::min(std::max(0.0, source.fineClasticMassPerAreaKilogramsPerSquareMeter),
                                            std::max(0.0, totalSilicate - coarseClastic));
        const double crystallineShare =
            totalSilicate > 0.0 ? (std::max(0.0, totalSilicate - (coarseClastic + fineClastic)) / totalSilicate) : 0.0;
        const double ironMass = std::max(0.0, source.surfaceIronMassPerAreaKilogramsPerSquareMeter);
        const std::array<double, solidConstituentEndMemberCount> constituentMasses{
            totalMafic * crystallineShare,
            totalFelsic * crystallineShare,
            coarseClastic,
            fineClastic,
            std::max(0.0, source.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter) *
                mesoscaleIncision::carbonateMineralMassPerCarbonDioxideMass,
            std::max(0.0, source.evaporiteMassPerAreaKilogramsPerSquareMeter),
            ironMass,
        };
        double totalSolidMass = 0.0;
        double solidVolumeDepthMeters = 0.0;
        for (std::size_t index = 0U; index < solidConstituentEndMemberCount; ++index) {
            totalSolidMass += constituentMasses[index];
            solidVolumeDepthMeters +=
                constituentMasses[index] /
                std::max(catalog.solidMaterialRows[index].solidGrainDensityKilogramsPerCubicMeter, 1.0);
        }
        if (!(totalSolidMass > minimumSolidMassKilogramsPerSquareMeter) || !(solidVolumeDepthMeters > 1.0e-12)) {
            continue;
        }
        std::uint32_t dominantRow = 0U;
        const SolidMatrixPropertyRow blendedRow = evaluateEffectiveSolidMatrixRowForFractions(
            normalizeConstituentMassFractions(constituentMasses, 0U, dominantRow), dominantRow, catalog);
        const double clampedPorosity =
            std::clamp(static_cast<double>(source.porosityFraction),
                       std::max(blendedRow.minimumPorosityFraction, minimumPhysicalPorosityFraction),
                       maximumPhysicalPorosityFraction);
        const double thicknessMeters = solidVolumeDepthMeters / std::max(1.0 - clampedPorosity, 1.0e-3);
        if (!(thicknessMeters > minimumSpanThicknessMeters)) {
            continue;
        }

        const double fluidMass = std::max(0.0, source.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter);
        const double silicatePlusIron = totalSilicate + ironMass;
        const double ironSplit = silicatePlusIron > 0.0 ? std::clamp(ironMass / silicatePlusIron, 0.0, 1.0) : 0.0;
        const double silicaIronSolute =
            fluidMass *
            std::clamp(static_cast<double>(source.poreFluid.dissolvedSilicaAndIronSoluteFraction), 0.0, 1.0);
        const std::array<double, maximumReactiveSoluteSpeciesCount> soluteMasses{
            fluidMass * std::clamp(static_cast<double>(source.poreFluid.dissolvedCarbonateSoluteFraction), 0.0, 1.0),
            silicaIronSolute * (1.0 - ironSplit),
            silicaIronSolute * ironSplit,
            fluidMass * std::clamp(static_cast<double>(source.poreFluid.dissolvedHaliteSaltsSoluteFraction), 0.0, 1.0),
        };

        columnInputInOut.horizons[emittedCount] = StratifiedCompilationHorizonLayer{
            .constituentSolidMassKilogramsPerSquareMeter = constituentMasses,
            .poreFluidMassKilogramsPerSquareMeter = fluidMass,
            .dissolvedSoluteMassKilogramsPerSquareMeter = soluteMasses,
            .porosityFraction = clampedPorosity,
            .cementationFraction = std::clamp(static_cast<double>(source.cementationFraction) +
                                                  columnInputInOut.structuralContactCementationBoost,
                                              0.0, 1.0),
            .brittleDamageFraction = std::clamp(static_cast<double>(source.brittleDamageFraction) +
                                                    columnInputInOut.structuralCrushedZoneDamageAddition,
                                                0.0, 1.0),
            .fabricCoherenceFraction = std::clamp(static_cast<double>(source.fabricCoherenceFraction), 0.0, 1.0),
            .temperatureKelvin = std::max(static_cast<double>(source.temperatureKelvin), minimumTemperatureKelvin),
        };
        layerThicknesses[emittedCount++] = thicknessMeters;
        totalStackThicknessMeters += thicknessMeters;
    }

    const double deformedStackTopMeters = std::max(
        macroElevationMeters + columnInputInOut.structuralVerticalOffsetMeters,
        columnInputInOut.surfaceElevationMeters - std::max(0.0, columnInputInOut.regolithCoverThicknessMeters));
    double runningElevationMeters = deformedStackTopMeters - totalStackThicknessMeters;
    for (std::uint32_t layerIndex = 0U; layerIndex < emittedCount; ++layerIndex) {
        columnInputInOut.horizons[layerIndex].bottomElevationMeters = runningElevationMeters;
        runningElevationMeters += layerThicknesses[layerIndex];
        columnInputInOut.horizons[layerIndex].topElevationMeters = runningElevationMeters;
    }
    columnInputInOut.horizonCount = emittedCount;
    columnInputInOut.hasAuthoritativeHorizonStack = emittedCount > 0U;
}

} // namespace

void populateAuthoritativeColumnHorizonStack(const PlanetarySurfaceRelief& planetary,
                                             const StratifiedTileAuthoritativeSamplingContext* context,
                                             const glm::dvec3& unitDirection, double sampledElevationMeters,
                                             double planetRadiusMeters,
                                             const StratifiedContinuumMaterialCatalog& catalog,
                                             std::uint32_t& triangleHintInOut,
                                             StratifiedCompilationColumnInput& columnInputInOut) noexcept {
    if (!hasUsableAuthoritativeStratigraphy(planetary)) {
        return;
    }
    const auto& columns = *planetary.processFields.sourceColumns;
    const auto& regionalCache = *planetary.processFields.regionalLandscapeCache;
    const auto located = locatePlanetaryDelaunayTriangleWithHint(planetary, unitDirection, triangleHintInOut, false);
    const std::uint64_t effectiveSeed = planetary.planetSeed != 0U ? planetary.planetSeed : columns.parameters.seed;

    double macroElevationMeters = 0.0;
    std::array<std::shared_ptr<const stratigraphicSubgrid::ParentColumnNormalizationScaleTable>, 3U> ownedTables{};
    std::array<const stratigraphicSubgrid::ParentColumnNormalizationScaleTable*, 3U> tablePointers{};
    std::array<const stratigraphicSubgrid::PreparedParentColumnDisaggregationBases*, 3U> basisPointers{};
    bool allBasesCached = (context != nullptr && context->hasAuthoritativeStratigraphy);

    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = located.vertexCellIndices[corner];
        macroElevationMeters += located.barycentricWeights[corner] * columns.elevationMeters[cellIndex];
        if (allBasesCached) {
            const auto iterator = std::ranges::find_if(context->parentColumns, [cellIndex](const auto& entry) noexcept {
                return entry.cellIndex == cellIndex;
            });
            if (iterator != context->parentColumns.end() && iterator->table) {
                tablePointers[corner] = iterator->table.get();
                basisPointers[corner] = &iterator->preparedBases;
                continue;
            }
            allBasesCached = false;
        }
        ownedTables[corner] = regionalCache.acquireColumnNormalizationScaleTable(cellIndex);
        tablePointers[corner] = ownedTables[corner].get();
    }

    const glm::dvec3 lagrangianDirection = stratigraphicSubgrid::computeContinuousLagrangianDirection(
        columns, located.vertexCellIndices, located.barycentricWeights, unitDirection);
    const stratigraphicSubgrid::StratigraphicSubgridCell subgridCell =
        allBasesCached
            ? stratigraphicSubgrid::evaluateContinuousStratigraphicSubgridCellWithBases(
                  columns, tablePointers, basisPointers, located.vertexCellIndices, located.barycentricWeights,
                  unitDirection, lagrangianDirection, macroElevationMeters, planetRadiusMeters, effectiveSeed)
            : stratigraphicSubgrid::evaluateContinuousStratigraphicSubgridCell(
                  columns, tablePointers, located.vertexCellIndices, located.barycentricWeights, unitDirection,
                  lagrangianDirection, macroElevationMeters, planetRadiusMeters, effectiveSeed);

    const brittleDiscontinuity::TectonicStrainRegimeInput regime =
        stratigraphicSubgrid::buildContinuousTectonicStrainRegimeFromPlanetColumns(
            columns, &planetary.processFields.deformation, located.vertexCellIndices, located.barycentricWeights,
            unitDirection, sampledElevationMeters, 0.0, effectiveSeed);
    const brittleDiscontinuity::StructuralFieldEvaluation structural =
        (context != nullptr && context->hasAuthoritativeStratigraphy)
            ? brittleDiscontinuity::evaluateBrittleDiscontinuityFieldWithCaches(regime, &context->macroShearShellCache,
                                                                                &context->mesoShearShellCache, nullptr,
                                                                                &context->intrusionShellCache)
            : brittleDiscontinuity::evaluateBrittleDiscontinuityField(regime);

    unpackDisaggregatedHorizonsIntoInput(subgridCell, macroElevationMeters, structural, catalog, columnInputInOut);
}

} // namespace derivean::engine::surfaceExplorer
