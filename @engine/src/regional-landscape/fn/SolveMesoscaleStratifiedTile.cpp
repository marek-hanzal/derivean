#include "regional-landscape/fn/SolveMesoscaleStratifiedTile.hpp"

#include "brittle-discontinuity/fn/EvaluateBrittleDiscontinuityField.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "mesoscale-incision/fn/SolveMesoscaleIncisionTile.hpp"
#include "mesoscale-incision/schema/DifferentialIncisionTile.hpp"
#include "mesoscale-incision/schema/MesoscaleIncisionParameters.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/InternalMesoscaleBridgeProfiles.hpp"
#include "regional-landscape/fn/InternalMesoscaleRegimeInterpolation.hpp"
#include "regional-landscape/fn/InternalMesoscaleRegionalBridge.hpp"
#include "regional-landscape/fn/InternalMesoscaleTileAssembly.hpp"
#include "regional-landscape/fn/MesoscaleTileBlendSet.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"

#include "work-queue/service/WorkQueue.hpp"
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

    const auto& centerBridgeNode = coarseBridge[coarseBridge.size() / 2U];
    const double tileSpanMeters = static_cast<double>(mesoscaleTileGridSide) * nodeSpacingMeters;

    mesoscaleIncision::MesoscaleIncisionParameters incisionParameters{
        .coreSideCells = mesoscaleTileCoreCells,
        .apronCells = mesoscaleTileApronCells,
        .nodeSpacingMeters = nodeSpacingMeters,
        .evolutionStepCount = 3U,
        .stepDurationYears = 30'000.0,
        .surfaceGravityMetersPerSecondSquared = columns.parameters.surfaceGravityMetersPerSecondSquared,
        .planetRadiusMeters = radiusMeters,
        .worldSeed = solveInputs.planetSeed,
        .enableShellLatticeDiscontinuities = false,
        .enableSeepageSappingCoupling = true,
        .useFixedHeadOuterBoundary = true,
        .workQueue = context.workQueue,
    };

    mesoscaleIncision::DifferentialIncisionTile tile =
        mesoscaleIncision::createDifferentialIncisionTile(incisionParameters, tileCenterDirection, tileAxisU, 0.0);
    tile.eastUnitDirection = tileAxisU;
    tile.northUnitDirection = tileAxisV;
    tile.radialUpUnitDirection = tileCenterDirection;
    tile.baseRegimeInput = centerBridgeNode.continuousRegime;

    std::vector<brittleDiscontinuity::ShearDiscontinuityPlane> ownedPlanes;
    if (!context.explicitDiscontinuityPlanes.empty()) {
        incisionParameters.explicitDiscontinuityPlanes = context.explicitDiscontinuityPlanes;
    } else {
        ownedPlanes =
            detail::collectTileGlobalDiscontinuityPlanes(columns, &processFields.deformation, tileCenterDirection,
                                                         centerBridgeNode.continuousRegime.crustMaterialOriginDirection,
                                                         0.75 * tileSpanMeters, radiusMeters, solveInputs.planetSeed);
        incisionParameters.explicitDiscontinuityPlanes = ownedPlanes;
    }

    detail::buildContinuousBridgeHorizonProfiles(columns, *solveInputs.regionalCache, coarseBridge, radiusMeters,
                                                 solveInputs.planetSeed, tile.horizonProfiles);

    const double regionalNodeSpacingMeters = std::max(solveInputs.regionalCache->approximateNodeSpacingMeters(), 100.0);
    const double regionalCellArea = regionalNodeSpacingMeters * regionalNodeSpacingMeters;
    const double widthTransferRatio = std::clamp(nodeSpacingMeters / regionalNodeSpacingMeters, 0.01, 1.0);
    std::vector<double> regionalBaselineElevationMeters(mesoscaleTileNodeCount, 0.0);
    tile.nodeProfileIndices.assign(mesoscaleTileNodeCount, 0U);
    tile.nodeProfileTopElevationMeters.assign(mesoscaleTileNodeCount, 0.0);
    tile.nodeRegimeInputs.resize(mesoscaleTileNodeCount);

    glm::dvec3 geographicEastUnit{1.0, 0.0, 0.0};
    glm::dvec3 geographicNorthUnit{0.0, 1.0, 0.0};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(tileCenterDirection, geographicEastUnit,
                                                           geographicNorthUnit);

    std::vector<brittleDiscontinuity::PreparedShearDiscontinuityPlane> preparedPlanes;
    preparedPlanes.reserve(incisionParameters.explicitDiscontinuityPlanes.size());
    for (const auto& plane : incisionParameters.explicitDiscontinuityPlanes) {
        preparedPlanes.push_back(brittleDiscontinuity::prepareShearDiscontinuityPlane(plane));
    }

    const auto populateInitRow = [&](std::uint32_t rowIndex) noexcept {
        const std::uint32_t coarseRowZero =
            std::min(rowIndex / detail::coarseRegionalBridgeStride, detail::coarseRegionalBridgeGridSide - 2U);
        const std::uint32_t coarseRowOne = coarseRowZero + 1U;
        const std::uint32_t nearestBridgeRow =
            std::min((rowIndex + detail::coarseRegionalBridgeStride / 2U) / detail::coarseRegionalBridgeStride,
                     detail::coarseRegionalBridgeGridSide - 1U);
        const double fractionV = static_cast<double>(rowIndex - coarseRowZero * detail::coarseRegionalBridgeStride) /
                                 static_cast<double>(detail::coarseRegionalBridgeStride);
        const std::uint32_t rowBase = rowIndex * mesoscaleTileGridSide;

        for (std::uint32_t columnIndex = 0U; columnIndex < mesoscaleTileGridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            const std::uint32_t coarseColumnZero =
                std::min(columnIndex / detail::coarseRegionalBridgeStride, detail::coarseRegionalBridgeGridSide - 2U);
            const std::uint32_t coarseColumnOne = coarseColumnZero + 1U;
            const std::uint32_t nearestBridgeColumn =
                std::min((columnIndex + detail::coarseRegionalBridgeStride / 2U) / detail::coarseRegionalBridgeStride,
                         detail::coarseRegionalBridgeGridSide - 1U);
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
            const double preErosionTopElevation = detail::interpolateBridgeBilinear(
                bridgeZeroZero.preErosionDatumElevationMeters, bridgeOneZero.preErosionDatumElevationMeters,
                bridgeZeroOne.preErosionDatumElevationMeters, bridgeOneOne.preErosionDatumElevationMeters, fractionU,
                fractionV);
            const double dryLandMask = detail::interpolateBridgeBilinear(
                bridgeZeroZero.dryLandMask, bridgeOneZero.dryLandMask, bridgeZeroOne.dryLandMask,
                bridgeOneOne.dryLandMask, fractionU, fractionV);
            const bool isSubmerged = dryLandMask < 0.5;
            regionalBaselineElevationMeters[nodeIndex] = baselineElevation;

            tile.nodeProfileIndices[nodeIndex] =
                nearestBridgeRow * detail::coarseRegionalBridgeGridSide + nearestBridgeColumn;
            tile.nodeProfileTopElevationMeters[nodeIndex] = preErosionTopElevation;

            brittleDiscontinuity::TectonicStrainRegimeInput nodeRegime = detail::interpolateBridgeRegimeBilinear(
                bridgeZeroZero.continuousRegime, bridgeOneZero.continuousRegime, bridgeZeroOne.continuousRegime,
                bridgeOneOne.continuousRegime, fractionU, fractionV);
            nodeRegime.elevationMeters = baselineElevation;
            tile.nodeRegimeInputs[nodeIndex] = nodeRegime;

            double scarpOffsetMeters = 0.0;
            if (!preparedPlanes.empty() && dryLandMask > 0.0) {
                scarpOffsetMeters =
                    dryLandMask * brittleDiscontinuity::evaluatePreparedShearVerticalOffsetOnly(
                                      nodeRegime.crustMaterialOriginDirection, nodeRegime.elevationMeters,
                                      nodeRegime.planetRadiusMeters, preparedPlanes);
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
    };
    if (context.workQueue != nullptr && context.workQueue->threadCount() > 1U) {
        context.workQueue->runBatch(mesoscaleTileGridSide, [&](std::size_t rowIndex) {
            populateInitRow(static_cast<std::uint32_t>(rowIndex));
        });
    } else {
        for (std::uint32_t rowIndex = 0U; rowIndex < mesoscaleTileGridSide; ++rowIndex) {
            populateInitRow(rowIndex);
        }
    }

    mesoscaleIncision::solveMesoscaleIncisionTile(tile, incisionParameters);
    detail::packSolvedMesoscaleTileNodes(tile, regionalBaselineElevationMeters, incisionParameters, result);
    return result;
}

} // namespace derivean::engine::regionalLandscape
