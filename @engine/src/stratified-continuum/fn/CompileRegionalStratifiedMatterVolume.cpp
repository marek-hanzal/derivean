#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/AdvanceStratifiedContinuumStep.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnCompiler.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/InternalStratifiedCompilationHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedContinuumStepWorkspace.hpp"
#include "surface-relief/fn/SampleStratifiedContinuumColumnInput.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::stratifiedContinuum {

std::shared_ptr<StratifiedMatterVolumeTile> buildExplicitStratifiedMatterVolumeTile(
    const StratifiedMatterVolumeTileKey& tileKey, const glm::dvec3& centerDirectionUnit, const glm::dvec3& eastAxisUnit,
    const glm::dvec3& northAxisUnit, double planetRadiusMeters, double edgeBlendMarginMeters,
    StratifiedContinuumMaterialCatalog catalog, StratifiedMatterVolume volume) {
    auto tile = std::make_shared<StratifiedMatterVolumeTile>();
    tile->key = tileKey;
    tile->centerDirectionUnit = glm::normalize(centerDirectionUnit);
    tile->eastAxisUnit = glm::normalize(eastAxisUnit);
    tile->northAxisUnit = glm::normalize(northAxisUnit);
    tile->planetRadiusMeters = std::max(planetRadiusMeters, 1'000.0);
    tile->halfExtentEastMeters = 0.5 * static_cast<double>(volume.columnCountEast) * volume.columnSpacingMeters;
    tile->halfExtentNorthMeters = 0.5 * static_cast<double>(volume.columnCountNorth) * volume.columnSpacingMeters;
    tile->edgeBlendMarginMeters = std::max(edgeBlendMarginMeters, 0.0);
    tile->catalog = catalog;
    tile->volume = std::move(volume);
    refreshStratifiedTileEnvelope(*tile);
    return tile;
}

std::shared_ptr<StratifiedMatterVolumeTile> compileRegionalStratifiedMatterVolumeTile(
    const surfaceExplorer::PlanetarySurfaceRelief& planetary, const StratifiedMatterVolumeTileKey& tileKey,
    double planetRadiusMeters, const StratifiedTileCompilationParameters& parameters) {
    const std::uint32_t countEast = std::clamp(parameters.columnCountEast, 8U, 256U);
    const std::uint32_t countNorth = std::clamp(parameters.columnCountNorth, 8U, 256U);
    const double spacingMeters = std::clamp(parameters.columnSpacingMeters, 0.25, 2.0);
    const double tileEdgeMeters = static_cast<double>(std::max(countEast, countNorth)) * spacingMeters;
    const double tilePitchMeters =
        computeStratifiedTileNominalPitchMeters(tileEdgeMeters, parameters.edgeBlendMarginMeters);
    const std::uint32_t tilesPerFace = computeStratifiedTilesPerCubeFace(planetRadiusMeters, tilePitchMeters);
    const StratifiedTileTangentFrame frame = buildStratifiedTileTangentFrame(tileKey, tilesPerFace);
    const double halfEastMeters = 0.5 * static_cast<double>(countEast) * spacingMeters;
    const double halfNorthMeters = 0.5 * static_cast<double>(countNorth) * spacingMeters;

    constexpr std::uint32_t anchorStrideCells = 4U;
    const std::uint32_t anchorCountEast = (countEast + anchorStrideCells - 1U) / anchorStrideCells + 1U;
    const std::uint32_t anchorCountNorth = (countNorth + anchorStrideCells - 1U) / anchorStrideCells + 1U;
    const std::size_t anchorTotal = static_cast<std::size_t>(anchorCountEast) * anchorCountNorth;
    std::vector<glm::dvec3> anchorDirections(anchorTotal);
    std::vector<StratifiedCompilationColumnInput> anchorInputs(anchorTotal);

    for (std::size_t anchorIndex = 0U; anchorIndex < anchorTotal; ++anchorIndex) {
        const std::uint32_t anchorEast = static_cast<std::uint32_t>(anchorIndex % anchorCountEast);
        const std::uint32_t anchorNorth = static_cast<std::uint32_t>(anchorIndex / anchorCountEast);
        const double offsetEast =
            -halfEastMeters + static_cast<double>(std::min(anchorEast * anchorStrideCells, countEast)) * spacingMeters;
        const double offsetNorth =
            -halfNorthMeters +
            static_cast<double>(std::min(anchorNorth * anchorStrideCells, countNorth)) * spacingMeters;
        anchorDirections[anchorIndex] =
            glm::normalize(frame.centerDirectionUnit + (offsetEast / planetRadiusMeters) * frame.eastAxisUnit +
                           (offsetNorth / planetRadiusMeters) * frame.northAxisUnit);
    }

    detail::runDeterministicIndexBatch(anchorTotal, parameters.workQueue, [&](std::size_t anchorIndex) {
        std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
        anchorInputs[anchorIndex] = surfaceExplorer::sampleStratifiedContinuumColumnInput(
            planetary, anchorDirections[anchorIndex], spacingMeters, triangleHint, false);
    });

    double lowestSurfaceMeters = std::numeric_limits<double>::infinity();
    bool anyDryNonMoltenAnchor = false;
    bool anyActiveOutcropFeature = false;
    for (const StratifiedCompilationColumnInput& anchor : anchorInputs) {
        lowestSurfaceMeters = std::min(lowestSurfaceMeters, anchor.surfaceElevationMeters);
        if (!anchor.submergedUnderStandingLiquid && !anchor.moltenSurfaceActive) {
            anyDryNonMoltenAnchor = true;
            if ((anchor.macroSlopeMagnitude > 0.38 || anchor.hasActiveOutcropSeepage ||
                 anchor.brittleDamageFraction > 0.35) &&
                anchor.regolithCoverThicknessMeters < 0.35) {
                anyActiveOutcropFeature = true;
            }
        }
    }
    if (!anyDryNonMoltenAnchor || !std::isfinite(lowestSurfaceMeters) ||
        (parameters.requireActiveOutcropFeature && !anyActiveOutcropFeature)) {
        auto inactiveTile = std::make_shared<StratifiedMatterVolumeTile>();
        inactiveTile->key = tileKey;
        inactiveTile->centerDirectionUnit = frame.centerDirectionUnit;
        inactiveTile->eastAxisUnit = frame.eastAxisUnit;
        inactiveTile->northAxisUnit = frame.northAxisUnit;
        inactiveTile->planetRadiusMeters = planetRadiusMeters;
        inactiveTile->halfExtentEastMeters = halfEastMeters;
        inactiveTile->halfExtentNorthMeters = halfNorthMeters;
        inactiveTile->active = false;
        return inactiveTile;
    }

    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const surfaceExplorer::StratifiedTileAuthoritativeSamplingContext tileSamplingContext =
        surfaceExplorer::prepareStratifiedTileAuthoritativeSamplingContext(planetary, anchorDirections,
                                                                           planetRadiusMeters);
    const double basalElevationMeters =
        lowestSurfaceMeters - std::max(parameters.columnDepthBelowLowestSurfaceMeters, 4.0);
    const double cellAreaSquareMeters = spacingMeters * spacingMeters;
    const std::size_t columnTotal = static_cast<std::size_t>(countEast) * countNorth;
    auto& workspace = detail::acquireStratifiedContinuumStepWorkspace();
    workspace.chunkedSpansArena.resetForColumns(columnTotal);
    const std::size_t chunkCount = workspace.chunkedSpansArena.activeChunkCount;
    workspace.chunkBoundaryFluxes.assign(chunkCount, StratifiedVolumeBoundaryFluxes{});

    detail::runDeterministicIndexBatch(chunkCount, parameters.workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * deterministicChunkColumns;
        const std::size_t endColumn = std::min(columnTotal, beginColumn + deterministicChunkColumns);
        StratifiedColumnSpanBucket columnBucket{};
        world::CompensatedSum chunkDrainedSolidSum{};
        world::CompensatedSum chunkDrainedFluidSum{};
        std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> chunkDrainedSoluteSums{};
        std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();

        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::uint32_t eastIndex = static_cast<std::uint32_t>(columnIndex % countEast);
            const std::uint32_t northIndex = static_cast<std::uint32_t>(columnIndex / countEast);
            const double offsetEast = -halfEastMeters + (static_cast<double>(eastIndex) + 0.5) * spacingMeters;
            const double offsetNorth = -halfNorthMeters + (static_cast<double>(northIndex) + 0.5) * spacingMeters;
            const glm::dvec3 unitDirection =
                glm::normalize(frame.centerDirectionUnit + (offsetEast / planetRadiusMeters) * frame.eastAxisUnit +
                               (offsetNorth / planetRadiusMeters) * frame.northAxisUnit);

            StratifiedCompilationColumnInput input = detail::interpolateCompilationColumnInput(
                anchorInputs, anchorCountEast, anchorCountNorth,
                (static_cast<double>(eastIndex) + 0.5) / static_cast<double>(anchorStrideCells),
                (static_cast<double>(northIndex) + 0.5) / static_cast<double>(anchorStrideCells));
            input.beddingNormalUnit = unitDirection;
            if (tileSamplingContext.hasAuthoritativeStratigraphy) {
                surfaceExplorer::populateAuthoritativeColumnHorizonStack(
                    planetary, &tileSamplingContext, unitDirection, input.surfaceElevationMeters, planetRadiusMeters,
                    catalog, triangleHint, input);
            }

            detail::compileStratifiedColumnSpansFromInput(input, basalElevationMeters,
                                                          unitDirection * planetRadiusMeters, catalog, columnBucket);
            double drainedSolid = 0.0;
            double drainedFluid = 0.0;
            std::array<double, maximumReactiveSoluteSpeciesCount> drainedSolute{};
            canonicalizeColumnSpans(columnBucket, catalog, drainedSolid, drainedFluid, drainedSolute);
            world::accumulate(chunkDrainedSolidSum, drainedSolid * cellAreaSquareMeters);
            world::accumulate(chunkDrainedFluidSum, drainedFluid * cellAreaSquareMeters);
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                world::accumulate(chunkDrainedSoluteSums[speciesIndex],
                                  drainedSolute[speciesIndex] * cellAreaSquareMeters);
            }
            workspace.chunkedSpansArena.appendColumnElements(chunkIndex, columnIndex, columnBucket.asSpan());
        }

        StratifiedVolumeBoundaryFluxes chunkFlux{};
        chunkFlux.weatheredExportSolidMassKilograms = world::combined(chunkDrainedSolidSum);
        chunkFlux.seepageOutflowCarrierFluidMassKilograms = world::combined(chunkDrainedFluidSum);
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            chunkFlux.seepageOutflowSoluteMassKilograms[speciesIndex] =
                world::combined(chunkDrainedSoluteSums[speciesIndex]);
        }
        workspace.chunkBoundaryFluxes[chunkIndex] = chunkFlux;
    });

    StratifiedMatterVolume volume = buildStratifiedVolumeFromColumnArena(
        countEast, countNorth, spacingMeters, -halfEastMeters, -halfNorthMeters, basalElevationMeters,
        workspace.chunkedSpansArena, catalog, parameters.workQueue);
    detail::reduceColumnBoundaryFluxes(workspace.chunkBoundaryFluxes, volume.cumulativeBoundaryFluxes);

    if (anyActiveOutcropFeature && parameters.initialEvolutionStepCount > 0U) {
        StratifiedEvolutionParameters evolutionParameters{
            .stepDeltaSeconds = std::max(parameters.initialEvolutionStepDeltaSeconds, 1.0),
            .percolationSubstepCount = 2U,
            .enablePercolationAndImbibition = true,
            .enablePoreFluidSolidification = false,
            .enableReactiveMineralTransfer = true,
            .enableStressControlledWeathering = true,
            .enableOverhangCollapse = true,
            .enableLateralSeepageOutflow = true,
            .enableExposedFaceEvaporation = true,
            .weatheredGrainExportFraction = 0.0,
            .workQueue = parameters.workQueue,
        };
        for (std::uint32_t stepIndex = 0U; stepIndex < parameters.initialEvolutionStepCount; ++stepIndex) {
            static_cast<void>(advanceStratifiedContinuumStep(volume, catalog, evolutionParameters));
        }
    }

    return buildExplicitStratifiedMatterVolumeTile(tileKey, frame.centerDirectionUnit, frame.eastAxisUnit,
                                                   frame.northAxisUnit, planetRadiusMeters,
                                                   parameters.edgeBlendMarginMeters, catalog, std::move(volume));
}

} // namespace derivean::engine::stratifiedContinuum
