#include "regional-landscape/fn/SolveMesoscaleStratifiedTile.hpp"

#include "brittle-discontinuity/fn/EvaluateBrittleDiscontinuityField.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "mesoscale-incision/fn/SolveMesoscaleIncisionTile.hpp"
#include "mesoscale-incision/schema/DifferentialIncisionTile.hpp"
#include "mesoscale-incision/schema/MesoscaleIncisionParameters.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/InternalMesoscaleRegionalBridge.hpp"
#include "regional-landscape/fn/InternalMesoscaleTileAssembly.hpp"
#include "regional-landscape/fn/MesoscaleTileBlendSet.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "stratigraphic-subgrid/fn/BuildStratigraphicInventorySubgrid.hpp"
#include "stratigraphic-subgrid/fn/ConvertStratigraphicSubgridToMesoscale.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::regionalLandscape {

MesoscaleStratifiedTileData solveMesoscaleStratifiedTile(const RegionalLandscapeTileKey& tileKey,
                                                         const MesoscaleTileSolveInputs& solveInputs) {
    MesoscaleStratifiedTileData result{};
    result.gridSide = mesoscaleTileGridSide;
    result.coreOffset = mesoscaleTileApronCells;
    result.coreCells = mesoscaleTileCoreCells;

    if (solveInputs.grid == nullptr || solveInputs.sourceColumns == nullptr || solveInputs.regionalCache == nullptr ||
        solveInputs.queryContext == nullptr || solveInputs.queryContext->processFields == nullptr ||
        !solveInputs.queryContext->processFields->valid ||
        solveInputs.sourceColumns->stratigraphy.columnCount != solveInputs.grid->totalCellCount ||
        solveInputs.sourceColumns->stratigraphy.layers.empty()) {
        return result;
    }

    const auto& grid = *solveInputs.grid;
    const auto& columns = *solveInputs.sourceColumns;
    const auto& context = *solveInputs.queryContext;
    const auto& processFields = *context.processFields;
    const double radiusMeters = std::max(solveInputs.planetRadiusMeters, minimumRegionalPlanetRadiusMeters);
    const double nodeSpacingMeters =
        computeMesoscaleTileNodeSpacingMeters(tileKey, radiusMeters, solveInputs.mesoscaleTilesPerCubeFace);
    result.nodeSpacingMeters = nodeSpacingMeters;

    std::vector<detail::CoarseRegionalBridgeNode> coarseBridge;
    if (!detail::sampleCoarseRegionalBridgeGrid(tileKey, solveInputs, coarseBridge)) {
        return result;
    }

    const double centerGridCoordinate = 0.5 * static_cast<double>(mesoscaleTileGridSide - 1U);
    const glm::dvec3 tileCenterDirection = mesoscaleTileGridNodeToUnitDirection(
        tileKey, solveInputs.mesoscaleTilesPerCubeFace, centerGridCoordinate, centerGridCoordinate);
    const glm::dvec3 plusUDirection = mesoscaleTileGridNodeToUnitDirection(
        tileKey, solveInputs.mesoscaleTilesPerCubeFace, centerGridCoordinate + 1.0, centerGridCoordinate);
    const glm::dvec3 plusVDirection = mesoscaleTileGridNodeToUnitDirection(
        tileKey, solveInputs.mesoscaleTilesPerCubeFace, centerGridCoordinate, centerGridCoordinate + 1.0);
    const glm::dvec3 tileAxisU = brittleDiscontinuity::normalizeDirectionOrFallback(
        plusUDirection - tileCenterDirection * glm::dot(plusUDirection, tileCenterDirection),
        glm::dvec3{1.0, 0.0, 0.0});
    const glm::dvec3 tileAxisV = brittleDiscontinuity::normalizeDirectionOrFallback(
        plusVDirection - tileCenterDirection * glm::dot(plusVDirection, tileCenterDirection),
        glm::dvec3{0.0, 0.0, 1.0});

    // Build conservative ~2 km StratigraphicInventorySubgrid covering the tile footprint.
    const double tileSpanMeters = static_cast<double>(mesoscaleTileGridSide) * nodeSpacingMeters;
    const stratigraphicSubgrid::StratigraphicInventorySubgrid subgrid =
        stratigraphicSubgrid::buildRegionalStratigraphicSubgrid(
            columns, tileCenterDirection,
            stratigraphicSubgrid::StratigraphicSubgridBuildParameters{
                .windowSpanMeters = tileSpanMeters + 4'000.0,
                .cellSpacingMeters = stratigraphicSubgrid::defaultSubgridCellSpacingMeters,
                .worldSeed = solveInputs.planetSeed,
                .workQueue = context.workQueue,
            });
    if (subgrid.cells.empty()) {
        return result;
    }

    const std::uint32_t centerColumnIndex = world::voronoiSphere::locateVoronoiCell(
        grid, core::Vector3Double{tileCenterDirection.x, tileCenterDirection.y, tileCenterDirection.z});
    const double centerDatumElevation = coarseBridge[coarseBridge.size() / 2U].baselineElevationMeters;

    mesoscaleIncision::MesoscaleIncisionParameters incisionParameters{};
    incisionParameters.coreSideCells = mesoscaleTileCoreCells;
    incisionParameters.apronCells = mesoscaleTileApronCells;
    incisionParameters.nodeSpacingMeters = nodeSpacingMeters;
    incisionParameters.planetRadiusMeters = radiusMeters;
    incisionParameters.worldSeed = solveInputs.planetSeed;
    incisionParameters.evolutionStepCount = 3U;
    incisionParameters.stepDurationYears = 30'000.0;
    incisionParameters.surfaceGravityMetersPerSecondSquared = columns.parameters.surfaceGravityMetersPerSecondSquared;
    incisionParameters.enableShellLatticeDiscontinuities = false;
    incisionParameters.enableSeepageSappingCoupling = true;
    incisionParameters.useFixedHeadOuterBoundary = true;
    incisionParameters.workQueue = context.workQueue;

    mesoscaleIncision::DifferentialIncisionTile tile = mesoscaleIncision::createDifferentialIncisionTile(
        incisionParameters, tileCenterDirection, tileAxisU, centerDatumElevation);
    tile.eastUnitDirection = tileAxisU;
    tile.northUnitDirection = tileAxisV;
    tile.radialUpUnitDirection = tileCenterDirection;
    tile.baseRegimeInput = stratigraphicSubgrid::buildTectonicStrainRegimeFromPlanetColumns(
        columns, &processFields.deformation, centerColumnIndex, tileCenterDirection, centerDatumElevation,
        centerDatumElevation, solveInputs.planetSeed);

    std::vector<brittleDiscontinuity::ShearDiscontinuityPlane> ownedPlanes;
    if (!context.explicitDiscontinuityPlanes.empty()) {
        incisionParameters.explicitDiscontinuityPlanes = context.explicitDiscontinuityPlanes;
    } else {
        ownedPlanes =
            detail::collectTileGlobalDiscontinuityPlanes(columns, &processFields.deformation, tileCenterDirection,
                                                         0.75 * tileSpanMeters, radiusMeters, solveInputs.planetSeed);
        incisionParameters.explicitDiscontinuityPlanes = ownedPlanes;
    }

    // Keep beddingDipU/V zero on the tile profile so stratigraphic tilt comes strictly from planet-global Biot (1961)
    // continuum folds and Okada 3D shear discontinuities with zero tile-center coordinate phase jump across seams.
    // Anchor each subgrid cell's stratigraphic top to its pre-incision datum so incised valleys cut into deeper strata.
    RegionalLandscapeQueryContext regionalOnlyContext = context;
    regionalOnlyContext.enableMesoscaleStratifiedRefinement = false;
    regionalOnlyContext.filterWidthMeters = 0.0;
    tile.horizonProfiles.reserve(subgrid.cells.size());
    for (const auto& subgridCell : subgrid.cells) {
        const RegionalLandscapeSample cellRegional =
            solveInputs.regionalCache->sample(subgridCell.worldUnitDirection, regionalOnlyContext);
        const double preErosionTopMeters = subgridCell.referenceElevationMeters + cellRegional.elevationDeltaMeters -
                                           std::min(0.0, cellRegional.fluvialIncisionDeltaMeters) -
                                           std::min(0.0, cellRegional.glacialReliefDeltaMeters);
        tile.horizonProfiles.push_back(
            stratigraphicSubgrid::convertSubgridCellToHorizonProfile(subgridCell, preErosionTopMeters, 0.0, 0.0));
    }

    const double regionalNodeSpacingMeters = std::max(solveInputs.regionalCache->approximateNodeSpacingMeters(), 100.0);
    const double regionalCellArea = regionalNodeSpacingMeters * regionalNodeSpacingMeters;
    const double widthTransferRatio = std::clamp(nodeSpacingMeters / regionalNodeSpacingMeters, 0.01, 1.0);
    std::vector<double> regionalBaselineElevationMeters(mesoscaleTileNodeCount, 0.0);
    tile.nodeProfileIndices.assign(mesoscaleTileNodeCount, 0U);

    glm::dvec3 geographicEastUnit{1.0, 0.0, 0.0};
    glm::dvec3 geographicNorthUnit{0.0, 1.0, 0.0};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(tileCenterDirection, geographicEastUnit,
                                                           geographicNorthUnit);

    for (std::uint32_t rowIndex = 0U; rowIndex < mesoscaleTileGridSide; ++rowIndex) {
        const std::uint32_t coarseRowZero =
            std::min(rowIndex / detail::coarseRegionalBridgeStride, detail::coarseRegionalBridgeGridSide - 2U);
        const std::uint32_t coarseRowOne = coarseRowZero + 1U;
        const double fractionV = static_cast<double>(rowIndex - coarseRowZero * detail::coarseRegionalBridgeStride) /
                                 static_cast<double>(detail::coarseRegionalBridgeStride);
        const std::uint32_t rowBase = rowIndex * mesoscaleTileGridSide;

        for (std::uint32_t columnIndex = 0U; columnIndex < mesoscaleTileGridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            const std::uint32_t coarseColumnZero =
                std::min(columnIndex / detail::coarseRegionalBridgeStride, detail::coarseRegionalBridgeGridSide - 2U);
            const std::uint32_t coarseColumnOne = coarseColumnZero + 1U;
            const double fractionU =
                static_cast<double>(columnIndex - coarseColumnZero * detail::coarseRegionalBridgeStride) /
                static_cast<double>(detail::coarseRegionalBridgeStride);

            const std::size_t rowZeroOffset =
                static_cast<std::size_t>(coarseRowZero) * detail::coarseRegionalBridgeGridSide;
            const std::size_t rowOneOffset =
                static_cast<std::size_t>(coarseRowOne) * detail::coarseRegionalBridgeGridSide;
            const auto& bridgeZeroZero = coarseBridge[rowZeroOffset + coarseColumnZero];
            const auto& bridgeOneZero = coarseBridge[rowZeroOffset + coarseColumnOne];
            const auto& bridgeZeroOne = coarseBridge[rowOneOffset + coarseColumnZero];
            const auto& bridgeOneOne = coarseBridge[rowOneOffset + coarseColumnOne];

            const double baselineElevation = detail::interpolateBridgeBilinear(
                bridgeZeroZero.baselineElevationMeters, bridgeOneZero.baselineElevationMeters,
                bridgeZeroOne.baselineElevationMeters, bridgeOneOne.baselineElevationMeters, fractionU, fractionV);
            const double dryLandMask = detail::interpolateBridgeBilinear(
                bridgeZeroZero.dryLandMask, bridgeOneZero.dryLandMask, bridgeZeroOne.dryLandMask,
                bridgeOneOne.dryLandMask, fractionU, fractionV);
            const bool isSubmerged = dryLandMask < 0.5;
            regionalBaselineElevationMeters[nodeIndex] = baselineElevation;

            const glm::dvec3 nodeDirection =
                mesoscaleIncision::computeTileNodeOriginDirection(tile, rowIndex, columnIndex, radiusMeters);
            tile.nodeProfileIndices[nodeIndex] =
                stratigraphicSubgrid::locateNearestSubgridCellIndex(subgrid, nodeDirection);

            double scarpOffsetMeters = 0.0;
            if (!incisionParameters.explicitDiscontinuityPlanes.empty() && dryLandMask > 0.0) {
                brittleDiscontinuity::TectonicStrainRegimeInput nodeRegime = tile.baseRegimeInput;
                nodeRegime.crustMaterialOriginDirection = nodeDirection;
                nodeRegime.elevationMeters = baselineElevation;
                const auto structural = brittleDiscontinuity::evaluateBrittleDiscontinuityFieldWithPlanes(
                    nodeRegime, incisionParameters.explicitDiscontinuityPlanes);
                scarpOffsetMeters = dryLandMask * structural.verticalShearOffsetMeters;
            }

            const double precipitation = detail::interpolateBridgeBilinear(
                bridgeZeroZero.precipitationRateMetersPerSecond, bridgeOneZero.precipitationRateMetersPerSecond,
                bridgeZeroOne.precipitationRateMetersPerSecond, bridgeOneOne.precipitationRateMetersPerSecond,
                fractionU, fractionV);
            tile.surfaceElevationMeters[nodeIndex] = baselineElevation + scarpOffsetMeters;
            tile.baseLevelElevationMeters[nodeIndex] = baselineElevation - 800.0;
            tile.precipitationRateMetersPerSecond[nodeIndex] = precipitation;
            tile.glacierPresenceFraction[nodeIndex] = detail::interpolateBridgeBilinear(
                bridgeZeroZero.glacierFraction, bridgeOneZero.glacierFraction, bridgeZeroOne.glacierFraction,
                bridgeOneOne.glacierFraction, fractionU, fractionV);
            tile.vegetationCoverFraction[nodeIndex] = detail::interpolateBridgeBilinear(
                bridgeZeroZero.vegetationFraction, bridgeOneZero.vegetationFraction, bridgeZeroOne.vegetationFraction,
                bridgeOneOne.vegetationFraction, fractionU, fractionV);
            tile.submergedMask[nodeIndex] = isSubmerged ? std::uint8_t{1U} : std::uint8_t{0U};

            if (!isSubmerged && precipitation > 0.0) {
                const double drainageArea = detail::interpolateBridgeBilinear(
                    bridgeZeroZero.drainageAreaSquareMeters, bridgeOneZero.drainageAreaSquareMeters,
                    bridgeZeroOne.drainageAreaSquareMeters, bridgeOneOne.drainageAreaSquareMeters, fractionU,
                    fractionV);
                const double gradientEast = detail::interpolateBridgeBilinear(
                    bridgeZeroZero.gradientEast, bridgeOneZero.gradientEast, bridgeZeroOne.gradientEast,
                    bridgeOneOne.gradientEast, fractionU, fractionV);
                const double gradientNorth = detail::interpolateBridgeBilinear(
                    bridgeZeroZero.gradientNorth, bridgeOneZero.gradientNorth, bridgeZeroOne.gradientNorth,
                    bridgeOneOne.gradientNorth, fractionU, fractionV);
                tile.boundaryInflowDischargeCubicMetersPerSecond[nodeIndex] =
                    detail::computeMesoscalePerimeterInflowDischarge(
                        rowIndex, columnIndex, drainageArea, regionalCellArea, precipitation, widthTransferRatio,
                        gradientEast, gradientNorth, geographicEastUnit, geographicNorthUnit, tileAxisU, tileAxisV);
            }
        }
    }

    mesoscaleIncision::solveMesoscaleIncisionTile(tile, incisionParameters);
    detail::packSolvedMesoscaleTileNodes(tile, regionalBaselineElevationMeters, incisionParameters, result);
    return result;
}

} // namespace derivean::engine::regionalLandscape
