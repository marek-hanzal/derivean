#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/AdvanceStratifiedContinuumStep.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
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
namespace {

using SoluteConcentrationArray = std::array<double, maximumReactiveSoluteSpeciesCount>;

} // namespace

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
    std::vector<StratifiedCompilationColumnInput> anchorInputs(anchorTotal);

    detail::runDeterministicIndexBatch(anchorTotal, parameters.workQueue, [&](std::size_t anchorIndex) {
        const std::uint32_t anchorEast = static_cast<std::uint32_t>(anchorIndex % anchorCountEast);
        const std::uint32_t anchorNorth = static_cast<std::uint32_t>(anchorIndex / anchorCountEast);
        const double offsetEast =
            -halfEastMeters + static_cast<double>(std::min(anchorEast * anchorStrideCells, countEast)) * spacingMeters;
        const double offsetNorth =
            -halfNorthMeters +
            static_cast<double>(std::min(anchorNorth * anchorStrideCells, countNorth)) * spacingMeters;
        const glm::dvec3 unitDirection =
            glm::normalize(frame.centerDirectionUnit + (offsetEast / planetRadiusMeters) * frame.eastAxisUnit +
                           (offsetNorth / planetRadiusMeters) * frame.northAxisUnit);
        std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
        anchorInputs[anchorIndex] = surfaceExplorer::sampleStratifiedContinuumColumnInput(planetary, unitDirection,
                                                                                          spacingMeters, triangleHint);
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
    const double basalElevationMeters =
        lowestSurfaceMeters - std::max(parameters.columnDepthBelowLowestSurfaceMeters, 4.0);
    const std::size_t columnTotal = static_cast<std::size_t>(countEast) * countNorth;
    auto& workspace = detail::acquireStratifiedContinuumStepWorkspace();
    workspace.chunkedSpansArena.resetForColumns(columnTotal);
    const std::size_t chunkCount = workspace.chunkedSpansArena.activeChunkCount;

    detail::runDeterministicIndexBatch(chunkCount, parameters.workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * deterministicChunkColumns;
        const std::size_t endColumn = std::min(columnTotal, beginColumn + deterministicChunkColumns);
        StratifiedColumnSpanBucket columnBucket{};
        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            columnBucket.clear();
            const std::uint32_t eastIndex = static_cast<std::uint32_t>(columnIndex % countEast);
            const std::uint32_t northIndex = static_cast<std::uint32_t>(columnIndex / countEast);
            const StratifiedCompilationColumnInput input = detail::interpolateCompilationColumnInput(
                anchorInputs, anchorCountEast, anchorCountNorth,
                (static_cast<double>(eastIndex) + 0.5) / static_cast<double>(anchorStrideCells),
                (static_cast<double>(northIndex) + 0.5) / static_cast<double>(anchorStrideCells));
            const double topElevationMeters = std::max(input.surfaceElevationMeters, basalElevationMeters + 0.5);
            const std::uint32_t primaryRow = detail::selectPrimarySolidRowIndex(input);
            const double columnDepthMeters = topElevationMeters - basalElevationMeters;
            const bool exposedOutcropColumn = !input.submergedUnderStandingLiquid && !input.moltenSurfaceActive &&
                                              input.regolithCoverThicknessMeters < 0.35 &&
                                              (input.macroSlopeMagnitude > 0.38 || input.hasActiveOutcropSeepage ||
                                               input.brittleDamageFraction > 0.35);
            const double baseSaturation =
                std::clamp(std::max(input.seepageWetnessFraction,
                                    input.subsurfaceFluidTableHeadMeters > basalElevationMeters ? 0.45 : 0.05),
                           0.0, 1.0);
            const SoluteConcentrationArray ambientSolutes{0.08, 0.04, 0.02 + 0.06 * input.constituentMassFractions[6U],
                                                          0.0};
            if (!exposedOutcropColumn || columnDepthMeters < 5.0) {
                columnBucket.push_back(makeStratifiedColumnSpan(
                    basalElevationMeters, topElevationMeters, primaryRow, input.porosityFraction,
                    input.cementationFraction, input.brittleDamageFraction, input.temperatureKelvin,
                    aqueousCarrierFluidRowIndex, baseSaturation, ambientSolutes, catalog));
            } else {
                const double offsetEast = -halfEastMeters + (static_cast<double>(eastIndex) + 0.5) * spacingMeters;
                const double offsetNorth = -halfNorthMeters + (static_cast<double>(northIndex) + 0.5) * spacingMeters;
                const glm::dvec3 unitDirection =
                    glm::normalize(frame.centerDirectionUnit + (offsetEast / planetRadiusMeters) * frame.eastAxisUnit +
                                   (offsetNorth / planetRadiusMeters) * frame.northAxisUnit);
                const double jointProximity =
                    detail::evaluateJointCorridorProximity(unitDirection * planetRadiusMeters, input, 3.0);
                const double capThicknessMeters =
                    std::clamp(1.6 + 1.4 * input.competenceFraction, 1.2, 0.32 * columnDepthMeters);
                const double weakThicknessMeters =
                    std::clamp(2.8 + 1.8 * input.seepageWetnessFraction, 1.5, 0.40 * columnDepthMeters);
                const double upperContactMeters = topElevationMeters - capThicknessMeters;
                const double lowerContactMeters =
                    std::max(basalElevationMeters + 1.0, upperContactMeters - weakThicknessMeters);
                const std::uint32_t capRow =
                    input.constituentMassFractions[6U] > 0.08 ? ferruginousCementedCapSolidRowIndex : primaryRow;
                const double weakDamage = std::clamp(input.brittleDamageFraction + 0.55 * jointProximity, 0.0, 1.0);
                const double weakSaturation =
                    std::clamp(std::max(baseSaturation, input.seepageWetnessFraction), 0.0, 1.0);
                const double sappingDrive =
                    jointProximity * (0.45 * input.brittleDamageFraction + 0.55 * weakSaturation);
                const SoluteConcentrationArray leachingSolutes{0.01, 0.01, 0.01, 0.0};
                const SoluteConcentrationArray caprockSolutes{0.10, 0.08,
                                                              0.25 + 0.40 * input.constituentMassFractions[6U], 0.0};

                columnBucket.push_back(makeStratifiedColumnSpan(
                    basalElevationMeters, lowerContactMeters, lowPermeabilitySealSolidRowIndex,
                    std::clamp(input.porosityFraction * 0.55, 0.04, 0.25),
                    std::clamp(input.cementationFraction + 0.15, 0.0, 1.0), input.brittleDamageFraction * 0.35,
                    input.temperatureKelvin, aqueousCarrierFluidRowIndex, std::clamp(weakSaturation + 0.25, 0.0, 1.0),
                    ambientSolutes, catalog));
                if (sappingDrive < 0.62) {
                    columnBucket.push_back(makeStratifiedColumnSpan(
                        lowerContactMeters, upperContactMeters, primaryRow,
                        std::clamp(input.porosityFraction + 0.12 * jointProximity, 0.08, 0.52),
                        std::clamp(input.cementationFraction * (1.0 - 0.65 * jointProximity), 0.04, 0.90), weakDamage,
                        input.temperatureKelvin, aqueousCarrierFluidRowIndex, weakSaturation, leachingSolutes,
                        catalog));
                }
                columnBucket.push_back(makeStratifiedColumnSpan(
                    upperContactMeters, topElevationMeters, capRow,
                    std::clamp(input.porosityFraction * 0.65, 0.04, 0.30),
                    std::clamp(input.cementationFraction + 0.25, 0.45, 0.98), input.brittleDamageFraction * 0.25,
                    input.temperatureKelvin, aqueousCarrierFluidRowIndex, baseSaturation * 0.60, caprockSolutes,
                    catalog));
            }
            double drainedSolid = 0.0;
            double drainedFluid = 0.0;
            std::array<double, maximumReactiveSoluteSpeciesCount> drainedSolute{};
            canonicalizeColumnSpans(columnBucket, catalog, drainedSolid, drainedFluid, drainedSolute);
            workspace.chunkedSpansArena.appendColumnElements(chunkIndex, columnIndex, columnBucket.asSpan());
        }
    });

    StratifiedMatterVolume volume = buildStratifiedVolumeFromColumnArena(
        countEast, countNorth, spacingMeters, -halfEastMeters, -halfNorthMeters, basalElevationMeters,
        workspace.chunkedSpansArena, catalog, parameters.workQueue);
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
