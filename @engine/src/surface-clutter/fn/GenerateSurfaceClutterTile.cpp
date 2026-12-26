#include "surface-clutter/fn/GenerateSurfaceClutterTile.hpp"

#include "dual-contouring/fn/InternalRockCleavagePlanes.hpp"
#include "surface-clutter/constant/SurfaceClutterConstants.hpp"
#include "surface-clutter/fn/BuildSurfaceClutterArchetypeAtlas.hpp"
#include "surface-clutter/fn/InternalSurfaceClutterInstanceAssembly.hpp"
#include "surface-clutter/fn/InternalSurfaceClutterPlacement.hpp"
#include "surface-clutter/fn/InternalSurfaceClutterReliefSampling.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/CompositeSurfaceReliefOverlays.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationPotential.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::engine::surfaceClutter {

SurfaceClutterTileData generateSurfaceClutterTile(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::SurfaceRelief& relief, double radiusMeters,
    const SurfaceClutterTileKey& tileKey, const surfaceExplorer::SingleDelaunayTriangleRegion* sharedSingleTriangle,
    const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters) {
    const std::uint8_t clampedTier = tileKey.tier > 0U ? surfaceClutterMacroBoulderTier : surfaceClutterNearDetailTier;
    const double tileSizeMeters = surfaceClutterTileSizesMeters[clampedTier];
    const glm::dvec2 tileOriginChartMeters{
        static_cast<double>(tileKey.tileIndexX) * tileSizeMeters,
        static_cast<double>(tileKey.tileIndexZ) * tileSizeMeters,
    };

    SurfaceClutterTileData tileData{};
    tileData.tileKey = SurfaceClutterTileKey{
        .tileIndexX = tileKey.tileIndexX,
        .tileIndexZ = tileKey.tileIndexZ,
        .tier = clampedTier,
    };
    tileData.tileOriginChartMeters = tileOriginChartMeters;
    tileData.tileSizeMeters = tileSizeMeters;

    if (!relief.planetaryCells || !surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief.planetaryCells) ||
        !relief.planetaryCells->processFields.valid || !(radiusMeters > 0.0)) {
        return tileData;
    }
    const surfaceExplorer::PlanetarySurfaceRelief& planetary = *relief.planetaryCells;
    const detail::ActiveClutterOverlayContext overlayContext =
        detail::buildActiveClutterOverlayContext(explorer, relief, radiusMeters, tileOriginChartMeters, tileSizeMeters);

    thread_local simulation::crustalImpacts::RegionalImpactCraterSet localRegionalCraters{};
    surfaceExplorer::SingleDelaunayTriangleRegion localSingleTriangle{};
    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;
    if (sharedSingleTriangle == nullptr || sharedRegionalCraters == nullptr) {
        surfaceExplorer::prepareChartRegionImpactCraters(
            planetary, explorer, radiusMeters, tileOriginChartMeters - glm::dvec2{1.0, 1.0},
            tileOriginChartMeters + glm::dvec2{tileSizeMeters + 1.0, tileSizeMeters + 1.0}, localRegionalCraters,
            &triangleHint, &localSingleTriangle);
    }
    const surfaceExplorer::SingleDelaunayTriangleRegion* activeSingleTriangle =
        sharedSingleTriangle != nullptr ? sharedSingleTriangle
                                        : (localSingleTriangle.valid ? &localSingleTriangle : nullptr);
    const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters =
        sharedRegionalCraters != nullptr ? sharedRegionalCraters
                                         : (localRegionalCraters.valid ? &localRegionalCraters : nullptr);

    const SurfaceClutterArchetypeAtlas& archetypeAtlas = acquireSharedSurfaceClutterArchetypeAtlas();
    const std::uint32_t maximumInstances = surfaceClutterMaximumInstancesPerTile[clampedTier];
    const std::uint32_t cellsPerAxis = clampedTier == surfaceClutterMacroBoulderTier ? 7U : 9U;
    const double cellStrideMeters = tileSizeMeters / static_cast<double>(cellsPerAxis);
    const double cellJitterMargin = clampedTier == surfaceClutterMacroBoulderTier ? 0.18 : 0.15;

    tileData.instances.reserve(maximumInstances);
    double minimumElevationMeters = std::numeric_limits<double>::infinity();
    double maximumElevationMeters = -std::numeric_limits<double>::infinity();

    for (std::uint32_t cellZ = 0U; cellZ < cellsPerAxis && tileData.instances.size() < maximumInstances; ++cellZ) {
        for (std::uint32_t cellX = 0U; cellX < cellsPerAxis && tileData.instances.size() < maximumInstances; ++cellX) {
            const std::uint32_t candidateSlot = cellZ * cellsPerAxis + cellX;
            std::uint64_t generatorState =
                detail::seedSurfaceClutterCandidate(planetary.planetSeed, tileData.tileKey, candidateSlot);
            const double jitterX =
                dualContouring::detail::sampleUniformRange(generatorState, cellJitterMargin, 1.0 - cellJitterMargin);
            const double jitterZ =
                dualContouring::detail::sampleUniformRange(generatorState, cellJitterMargin, 1.0 - cellJitterMargin);
            const glm::dvec2 chartPointMeters =
                tileOriginChartMeters +
                glm::dvec2{static_cast<double>(cellX) + jitterX, static_cast<double>(cellZ) + jitterZ} *
                    cellStrideMeters;
            const glm::dvec3 directionUnit =
                detail::chartPointToUnitDirection(explorer, radiusMeters, chartPointMeters);

            const auto located = surfaceExplorer::locatePlanetaryDelaunayTriangleWithHint(
                planetary, directionUnit, triangleHint, false, activeSingleTriangle);
            if (!std::isfinite(located.surfaceTemperatureKelvin) ||
                static_cast<double>(located.surfaceTemperatureKelvin) >= surfaceClutterMoltenTemperatureCeilingKelvin ||
                static_cast<double>(located.liquidMassFraction) >= surfaceClutterMoltenLiquidFractionCeiling) {
                continue;
            }

            double sampledElevationMeters = 0.0;
            auto materialSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
                planetary, directionUnit, triangleHint, &sampledElevationMeters, nullptr, activeRegionalCraters, false,
                activeSingleTriangle, 0.25);
            if (overlayContext.hasActiveOverlay) {
                surfaceExplorer::compositeSurfaceReliefOverlays(overlayContext.overlayRelief, directionUnit, false,
                                                                true, materialSample, sampledElevationMeters);
            }
            if (!std::isfinite(sampledElevationMeters) || !std::isfinite(materialSample.surfaceTemperatureKelvin) ||
                static_cast<double>(materialSample.surfaceTemperatureKelvin) >=
                    surfaceClutterMoltenTemperatureCeilingKelvin ||
                static_cast<double>(materialSample.liquidMassFraction) >= surfaceClutterMoltenLiquidFractionCeiling) {
                continue;
            }

            const auto& ocean = materialSample.oceanSurfaceDecomposition;
            const double waterDepthMeters =
                ocean.hasWater ? std::max(ocean.effectiveWaterDepthMeters, ocean.planetaryWaterDepthMeters) : 0.0;
            if (ocean.hasWater && waterDepthMeters > surfaceClutterSubmergedWaterDepthCeilingMeters) {
                continue;
            }
            const double groundElevationMeters =
                ocean.hasWater ? ocean.solidBedElevationMeters : sampledElevationMeters;

            const surfaceRockFormations::RockFormationPointLandformContext pointContext =
                surfaceRockFormations::evaluateRockFormationPointContext(planetary, located, directionUnit,
                                                                         groundElevationMeters);

            constexpr double finiteDifferenceStepMeters = 0.45;
            const double elevationEastPlus =
                detail::sampleSolidGroundElevationMeters(explorer, planetary, overlayContext, radiusMeters,
                                                         chartPointMeters + glm::dvec2{finiteDifferenceStepMeters, 0.0},
                                                         triangleHint, activeRegionalCraters, activeSingleTriangle);
            const double elevationEastMinus =
                detail::sampleSolidGroundElevationMeters(explorer, planetary, overlayContext, radiusMeters,
                                                         chartPointMeters - glm::dvec2{finiteDifferenceStepMeters, 0.0},
                                                         triangleHint, activeRegionalCraters, activeSingleTriangle);
            const double elevationSouthPlus =
                detail::sampleSolidGroundElevationMeters(explorer, planetary, overlayContext, radiusMeters,
                                                         chartPointMeters + glm::dvec2{0.0, finiteDifferenceStepMeters},
                                                         triangleHint, activeRegionalCraters, activeSingleTriangle);
            const double elevationSouthMinus =
                detail::sampleSolidGroundElevationMeters(explorer, planetary, overlayContext, radiusMeters,
                                                         chartPointMeters - glm::dvec2{0.0, finiteDifferenceStepMeters},
                                                         triangleHint, activeRegionalCraters, activeSingleTriangle);

            const double slopeEast = (elevationEastPlus - elevationEastMinus) / (2.0 * finiteDifferenceStepMeters);
            const double slopeSouth = (elevationSouthPlus - elevationSouthMinus) / (2.0 * finiteDifferenceStepMeters);
            const double effectiveSlopeGradient = std::max({
                std::hypot(slopeEast, slopeSouth),
                pointContext.landformEvaluation.combinedSlopeMagnitude >= 0.0
                    ? pointContext.landformEvaluation.combinedSlopeMagnitude
                    : 0.0,
                static_cast<double>(pointContext.processSample.macroSlopeMagnitude),
                static_cast<double>(pointContext.processSample.topographicReliefSlope),
            });

            const double heightAboveWaterMeters =
                ocean.hasWater
                    ? -waterDepthMeters
                    : (pointContext.hasNearbyWater ? (groundElevationMeters - pointContext.waterSurfaceElevationMeters)
                                                   : 1.0e6);
            const detail::ClutterPlacementDecision decision = detail::evaluateClutterPlacementDecision(
                detail::ClutterCandidateEnvironment{
                    .tier = clampedTier,
                    .slopeGradient = effectiveSlopeGradient,
                    .heightAboveWaterMeters = heightAboveWaterMeters,
                    .chartPointMeters = chartPointMeters,
                    .planetSeed = planetary.planetSeed,
                    .hasAtmosphere = !planetary.processFields.valid || planetary.processFields.hasAtmosphere,
                    .hasResolvedProcess = pointContext.hasResolvedProcess,
                    .layerStack = materialSample.layerStack,
                    .opticalProperties = materialSample.opticalProperties,
                    .processSample = pointContext.processSample,
                    .landformEvaluation = pointContext.landformEvaluation,
                },
                generatorState);
            if (!decision.shouldSpawn) {
                continue;
            }

            const SurfaceClutterArchetypeLevelSlice& slice = archetypeAtlas.slices[decision.archetypeIndex][0U];
            const double boundingRadiusMeters =
                static_cast<double>(slice.boundingRadiusUnit) * decision.uniformScaleMeters;
            if (detail::doesCandidateClipRockFormation(explorer, planetary, radiusMeters, chartPointMeters,
                                                       directionUnit, groundElevationMeters, boundingRadiusMeters,
                                                       pointContext)) {
                continue;
            }

            const glm::dvec3 surfaceNormal = glm::normalize(glm::dvec3{-slopeEast, 1.0, -slopeSouth});
            const SurfaceClutterInstance instance = detail::assembleGroundedSurfaceClutterInstance(
                slice, decision, materialSample, chartPointMeters, groundElevationMeters, surfaceNormal,
                effectiveSlopeGradient, generatorState);
            tileData.instances.push_back(instance);
            minimumElevationMeters =
                std::min(minimumElevationMeters, instance.chartPositionMeters.y - boundingRadiusMeters);
            maximumElevationMeters =
                std::max(maximumElevationMeters, instance.chartPositionMeters.y + boundingRadiusMeters);
        }
    }

    if (!tileData.instances.empty()) {
        tileData.minimumElevationMeters = minimumElevationMeters;
        tileData.maximumElevationMeters = maximumElevationMeters;
    }
    return tileData;
}

} // namespace derivean::engine::surfaceClutter
