#include "terrain-archetypes/fn/EvaluateMicroClutterArchetype.hpp"

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalDetachedClastField.hpp"
#include "terrain-archetypes/fn/InternalGroundVegetationClutter.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterLattice.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::engine::terrainArchetypes {
namespace {

constexpr std::uint64_t clastStreamSeedSalt = 0x434C415354475244ULL;
constexpr std::uint64_t vegetationStreamSeedSalt = 0x5645475455465431ULL;

[[nodiscard]] core::Vector3Double evaluateSculptedTerrainNormal(const core::Vector3Double& candidateDirection,
                                                                double sculptedElevationMeters,
                                                                const WorldArchetypeContext& worldContext,
                                                                const RegionalArchetypeWeights& regionalWeights,
                                                                double horizontalFilterWidthMeters) noexcept {
    if (regionalWeights.isFallback || regionalWeights.primaryIdentifier == ArchetypeIdentifier::LiquidWaterOcean ||
        regionalWeights.primaryIdentifier == ArchetypeIdentifier::MoltenSilicateOcean) {
        return candidateDirection;
    }
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const double stepMeters = std::clamp(horizontalFilterWidthMeters, 0.35, 1.0);
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(candidateDirection, eastTangent, northTangent);
    const core::Vector3Double eastDirection = detail::sanitizeUnitDirectionVector(
        core::addVectors(candidateDirection, core::scaleVector(eastTangent, stepMeters / planetRadiusMeters)));
    const core::Vector3Double northDirection = detail::sanitizeUnitDirectionVector(
        core::addVectors(candidateDirection, core::scaleVector(northTangent, stepMeters / planetRadiusMeters)));
    const ArchetypeLandCornerElevationSample eastSample = evaluateArchetypeLandCornerElevationSample(
        eastDirection, worldContext, regionalWeights, 1.0, horizontalFilterWidthMeters);
    const ArchetypeLandCornerElevationSample northSample = evaluateArchetypeLandCornerElevationSample(
        northDirection, worldContext, regionalWeights, 1.0, horizontalFilterWidthMeters);
    if (!eastSample.valid || !northSample.valid) {
        return candidateDirection;
    }
    const double gradientEast = (eastSample.solidBedElevationMeters - sculptedElevationMeters) / stepMeters;
    const double gradientNorth = (northSample.solidBedElevationMeters - sculptedElevationMeters) / stepMeters;
    return detail::sanitizeUnitDirectionVector(
        core::subtractVectors(core::subtractVectors(candidateDirection, core::scaleVector(eastTangent, gradientEast)),
                              core::scaleVector(northTangent, gradientNorth)));
}

[[nodiscard]] bool passesCheapVegetationColumnPrecheck(const WorldArchetypeContext& context,
                                                       const RegionalArchetypeWeights& weights) noexcept {
    return !weights.isFallback &&
           weights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)] < 0.05f &&
           weights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean)] < 0.25f &&
           detail::sanitizeNonNegativeDouble(context.waterDepthMeters) <= groundVegetationMaximumWaterDepthMeters &&
           detail::sanitizeNonNegativeDouble(context.vegetationCarbonKilogramsPerSquareMeter) > 0.22 &&
           detail::sanitizeFiniteDouble(context.budykoAridityIndex, 1.0) < 3.6 &&
           detail::sanitizeClampedUnitDouble(context.surfaceIceFraction) < 0.25;
}

template <typename SampleContextCallback>
void scatterTileInstancesWithSampler(const MicroClutterTileBounds& tileBounds, std::uint64_t planetSeed,
                                     const ArchetypeLodContext& lodContext, const ArchetypeDebugSettings& debugSettings,
                                     SampleContextCallback&& sampleWorldContext,
                                     std::vector<ArchetypeInstanceRecord>& instancesOut) {
    if (!debugSettings.enableMicroLayer || !debugSettings.enableInstanceChannel || debugSettings.forceFallbackMode ||
        !(tileBounds.edgeMeters > 0.0)) {
        return;
    }
    const double clastVisibility = detail::evaluateClastVisibilityWeight(lodContext);
    const double vegetationVisibility = detail::evaluateGroundVegetationVisibilityWeight(lodContext);
    if (!(clastVisibility > 0.0) && !(vegetationVisibility > 0.0)) {
        return;
    }
    const double safeRadiusMeters = detail::resolveTilePlanetRadiusMeters(tileBounds);
    const double safeFilterMeters = detail::sanitizeNonNegativeDouble(lodContext.horizontalFilterWidthMeters);
    ArchetypeDebugSettings volumeOnlySettings = debugSettings;
    volumeOnlySettings.enableMicroLayer = false;
    volumeOnlySettings.enableInstanceChannel = false;

    const auto runStream = [&](std::uint64_t streamSalt, std::uint64_t survivalSalt, double latticeSpacingMeters,
                               double visibilityWeight, bool isVegetationStream, std::size_t maximumStreamInstances) {
        if (!(visibilityWeight > 0.0)) {
            return;
        }
        detail::forEachPlanetFixedTileLatticeCandidate(
            tileBounds, planetSeed, streamSalt, latticeSpacingMeters, maximumStreamInstances,
            [&](const detail::PlanetFixedLatticeCandidate& candidate) -> bool {
                const double precheckRoll = detail::evaluateStratifiedCellSurvivalRoll(
                    candidate.horizontalCell, candidate.verticalCell,
                    detail::mixSplitMix64Bits(candidate.cellSeed ^ survivalSalt));
                if (!(precheckRoll < std::min(1.0, visibilityWeight / std::max(candidate.dominantAxisCosine, 0.577)))) {
                    return false;
                }
                const WorldArchetypeContext localContext = sampleWorldContext(candidate.unitDirection);
                const RegionalArchetypeWeights regionalWeights =
                    evaluateRegionalArchetype(localContext, volumeOnlySettings);
                if (regionalWeights.isFallback ||
                    (isVegetationStream && !passesCheapVegetationColumnPrecheck(localContext, regionalWeights))) {
                    return false;
                }
                const LocalFeatureArchetypeResult localFeature = evaluateLocalFeatureArchetype(
                    localContext.worldPositionMeters, localContext, regionalWeights, lodContext, volumeOnlySettings);
                if (isVegetationStream &&
                    !(detail::evaluateGroundVegetationHabitability(localContext, regionalWeights, localFeature.volume,
                                                                   candidate.unitDirection, candidate.unitDirection)
                          .densityWeight > 0.0)) {
                    return false;
                }
                const double sculptedElevationMeters =
                    localContext.elevationMeters - localFeature.volume.signedDistanceMeters;
                const core::Vector3Double surfacePositionMeters =
                    core::scaleVector(candidate.unitDirection, safeRadiusMeters + sculptedElevationMeters);
                const core::Vector3Double terrainNormalUnit = evaluateSculptedTerrainNormal(
                    candidate.unitDirection, sculptedElevationMeters, localContext, regionalWeights, safeFilterMeters);

                ArchetypeInstanceRecord record{};
                const bool emitted =
                    isVegetationStream
                        ? detail::tryBuildGroundVegetationInstance(candidate, surfacePositionMeters, terrainNormalUnit,
                                                                   localContext, regionalWeights, localFeature.volume,
                                                                   visibilityWeight, record)
                        : detail::tryBuildDetachedClastInstance(candidate, surfacePositionMeters, terrainNormalUnit,
                                                                localContext, regionalWeights, localFeature.volume,
                                                                visibilityWeight, record);
                if (emitted) {
                    instancesOut.push_back(record);
                }
                return emitted;
            });
    };

    runStream(clastStreamSeedSalt, detail::clastSurvivalHashSalt, microClutterClastLatticeSpacingMeters,
              clastVisibility, false, maximumClastInstancesPerMicroClutterTile);
    runStream(vegetationStreamSeedSalt, detail::vegetationSurvivalHashSalt, microClutterVegetationLatticeSpacingMeters,
              vegetationVisibility, true, maximumVegetationInstancesPerMicroClutterTile);
}

} // namespace

std::vector<ArchetypeInstanceRecord> evaluateMicroClutterArchetype(const core::Vector3Double& tileOriginMeters,
                                                                   const WorldArchetypeContext& worldContext,
                                                                   const RegionalArchetypeWeights& regionalWeights,
                                                                   const ArchetypeVolumeSample& volumeSample,
                                                                   const ArchetypeLodContext& lodContext,
                                                                   const ArchetypeDebugSettings& debugSettings) {
    std::vector<ArchetypeInstanceRecord> instances;
    if (!debugSettings.enableMicroLayer || !debugSettings.enableInstanceChannel || debugSettings.forceFallbackMode ||
        regionalWeights.isFallback || volumeSample.isFallbackGrey) {
        return instances;
    }
    const double clastVisibility = detail::evaluateClastVisibilityWeight(lodContext);
    const double vegetationVisibility = detail::evaluateGroundVegetationVisibilityWeight(lodContext);
    if (!(clastVisibility > 0.0) && !(vegetationVisibility > 0.0)) {
        return instances;
    }

    const double safeRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const bool hasFiniteTileOrigin =
        core::finitePosition(tileOriginMeters) && core::computeVectorLength(tileOriginMeters) > 100.0;
    const core::Vector3Double originDirection = hasFiniteTileOrigin
                                                    ? detail::sanitizeUnitDirectionVector(tileOriginMeters)
                                                    : detail::sanitizeUnitDirectionVector(worldContext.unitDirection);
    const double sculptedRadiusMeters =
        (hasFiniteTileOrigin ? core::computeVectorLength(tileOriginMeters)
                             : (safeRadiusMeters + detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0))) -
        detail::sanitizeFiniteDouble(volumeSample.signedDistanceMeters, 0.0);

    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(originDirection, eastTangent, northTangent);
    const MicroClutterTileBounds patchBounds{originDirection,
                                             eastTangent,
                                             core::scaleVector(northTangent, -1.0),
                                             -microClutterPatchHalfExtentMeters,
                                             -microClutterPatchHalfExtentMeters,
                                             2.0 * microClutterPatchHalfExtentMeters,
                                             safeRadiusMeters};

    const auto runSampleStream = [&](std::uint64_t streamSalt, double latticeSpacingMeters, double visibilityWeight,
                                     bool isVegetationStream, std::size_t maximumStreamInstances) {
        if (!(visibilityWeight > 0.0)) {
            return;
        }
        detail::forEachPlanetFixedTileLatticeCandidate(
            patchBounds, worldContext.planetSeed, streamSalt, latticeSpacingMeters, maximumStreamInstances,
            [&](const detail::PlanetFixedLatticeCandidate& candidate) -> bool {
                const core::Vector3Double surfaceMeters =
                    core::scaleVector(candidate.unitDirection, sculptedRadiusMeters);
                ArchetypeInstanceRecord record{};
                const bool emitted =
                    isVegetationStream
                        ? detail::tryBuildGroundVegetationInstance(candidate, surfaceMeters, candidate.unitDirection,
                                                                   worldContext, regionalWeights, volumeSample,
                                                                   visibilityWeight, record)
                        : detail::tryBuildDetachedClastInstance(candidate, surfaceMeters, candidate.unitDirection,
                                                                worldContext, regionalWeights, volumeSample,
                                                                visibilityWeight, record);
                if (emitted) {
                    instances.push_back(record);
                }
                return emitted;
            });
    };

    runSampleStream(clastStreamSeedSalt, microClutterClastLatticeSpacingMeters, clastVisibility, false,
                    maximumClastInstancesPerArchetypeSample);
    runSampleStream(vegetationStreamSeedSalt, microClutterVegetationLatticeSpacingMeters, vegetationVisibility, true,
                    maximumVegetationInstancesPerArchetypeSample);
    return instances;
}

std::vector<ArchetypeInstanceRecord> evaluateMicroClutterTileInstances(const MicroClutterTileBounds& tileBounds,
                                                                       const surfaceExplorer::SurfaceRelief& relief,
                                                                       const ArchetypeLodContext& lodContext,
                                                                       const LiveArchetypeEvents& liveEvents,
                                                                       const ArchetypeDebugSettings& debugSettings) {
    std::vector<ArchetypeInstanceRecord> instances;
    const double safeRadiusMeters = detail::resolveTilePlanetRadiusMeters(tileBounds);
    const std::uint64_t planetSeed = relief.planetaryCells ? relief.planetaryCells->planetSeed : 0U;
    std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
    scatterTileInstancesWithSampler(
        tileBounds, planetSeed, lodContext, debugSettings,
        [&](const core::Vector3Double& candidateDirection) noexcept {
            return sampleWorldArchetypeContextDirect(relief, candidateDirection, safeRadiusMeters, triangleHint,
                                                     liveEvents);
        },
        instances);
    return instances;
}

std::vector<ArchetypeInstanceRecord> evaluateMicroClutterTileInstances(const MicroClutterTileBounds& tileBounds,
                                                                       const WorldArchetypeContext& referenceContext,
                                                                       const ArchetypeLodContext& lodContext,
                                                                       const LiveArchetypeEvents& liveEvents,
                                                                       const ArchetypeDebugSettings& debugSettings) {
    std::vector<ArchetypeInstanceRecord> instances;
    const WorldArchetypeContext baseContext =
        debugSettings.enableWorldLayer ? applyLiveArchetypeEvents(referenceContext, liveEvents) : referenceContext;
    const double safeRadiusMeters =
        (std::isfinite(tileBounds.planetRadiusMeters) && tileBounds.planetRadiusMeters > 0.0)
            ? tileBounds.planetRadiusMeters
            : (baseContext.planetRadiusMeters > 0.0 ? baseContext.planetRadiusMeters : defaultPlanetRadiusMeters);
    scatterTileInstancesWithSampler(
        tileBounds, baseContext.planetSeed, lodContext, debugSettings,
        [&](const core::Vector3Double& candidateDirection) noexcept {
            WorldArchetypeContext localContext = baseContext;
            localContext.unitDirection = candidateDirection;
            localContext.planetRadiusMeters = safeRadiusMeters;
            localContext.worldPositionMeters =
                core::scaleVector(candidateDirection, safeRadiusMeters + localContext.elevationMeters);
            return localContext;
        },
        instances);
    return instances;
}

} // namespace derivean::engine::terrainArchetypes
