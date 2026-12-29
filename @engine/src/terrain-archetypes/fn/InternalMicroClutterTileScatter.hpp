#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalDetachedClastField.hpp"
#include "terrain-archetypes/fn/InternalGroundVegetationClutter.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterLattice.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterVolumeStackBridge.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/ArchetypeDebugSettings.hpp"
#include "terrain-archetypes/schema/ArchetypeInstanceRecord.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/MicroClutterTileBounds.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr std::uint64_t microClutterClastStreamSeedSalt = 0x434C415354475244ULL;
inline constexpr std::uint64_t microClutterVegetationStreamSeedSalt = 0x5645475455465431ULL;

[[nodiscard]] inline double evaluateSculptedSurfaceElevationMeters(
    const core::Vector3Double& unitDirection, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, double horizontalFilterWidthMeters,
    ArchetypeCachedPointSample* cachedPointOut = nullptr) noexcept {
    if (regionalWeights.isFallback || regionalWeights.primaryIdentifier == ArchetypeIdentifier::LiquidWaterOcean ||
        regionalWeights.primaryIdentifier == ArchetypeIdentifier::MoltenSilicateOcean) {
        return worldContext.elevationMeters;
    }
    const ArchetypeLandCornerElevationSample sample = evaluateArchetypeLandCornerElevationSample(
        unitDirection, worldContext, regionalWeights, 1.0, horizontalFilterWidthMeters, cachedPointOut);
    return sample.valid ? sample.solidBedElevationMeters : worldContext.elevationMeters;
}

[[nodiscard]] inline core::Vector3Double evaluateSculptedTerrainNormal(const core::Vector3Double& candidateDirection,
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
    const core::Vector3Double eastDirection = sanitizeUnitDirectionVector(
        core::addVectors(candidateDirection, core::scaleVector(eastTangent, stepMeters / planetRadiusMeters)));
    const core::Vector3Double northDirection = sanitizeUnitDirectionVector(
        core::addVectors(candidateDirection, core::scaleVector(northTangent, stepMeters / planetRadiusMeters)));
    const double eastElevation = evaluateSculptedSurfaceElevationMeters(eastDirection, worldContext, regionalWeights,
                                                                        horizontalFilterWidthMeters);
    const double northElevation = evaluateSculptedSurfaceElevationMeters(northDirection, worldContext, regionalWeights,
                                                                         horizontalFilterWidthMeters);
    const double gradientEast = (eastElevation - sculptedElevationMeters) / stepMeters;
    const double gradientNorth = (northElevation - sculptedElevationMeters) / stepMeters;
    return sanitizeUnitDirectionVector(
        core::subtractVectors(core::subtractVectors(candidateDirection, core::scaleVector(eastTangent, gradientEast)),
                              core::scaleVector(northTangent, gradientNorth)));
}

[[nodiscard]] inline bool passesCheapVegetationColumnPrecheck(const WorldArchetypeContext& context,
                                                              const RegionalArchetypeWeights& weights) noexcept {
    return !weights.isFallback &&
           weights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)] < 0.05f &&
           weights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean)] < 0.25f &&
           sanitizeNonNegativeDouble(context.waterDepthMeters) <= groundVegetationMaximumWaterDepthMeters &&
           sanitizeNonNegativeDouble(context.vegetationCarbonKilogramsPerSquareMeter) > 0.22 &&
           sanitizeFiniteDouble(context.budykoAridityIndex, 1.0) < 3.6 &&
           sanitizeClampedUnitDouble(context.surfaceIceFraction) < 0.25;
}

struct MicroClutterAnchorSurfaceState {
    LocalFeatureArchetypeResult localFeature{};
    double anchorElevationMeters = 0.0;
    core::Vector3Double anchorSurfaceMeters{};
    core::Vector3Double terrainNormalUnit{0.0, 1.0, 0.0};
    MicroClutterGeologicalDrive geologicalDrive{};
};

[[nodiscard]] inline MicroClutterAnchorSurfaceState evaluateMicroClutterAnchorSurfaceState(
    const core::Vector3Double& anchorDirection, const WorldArchetypeContext& localContext,
    const RegionalArchetypeWeights& regionalWeights, const ArchetypeLodContext& lodContext,
    const ArchetypeDebugSettings& volumeOnlySettings, double safeRadiusMeters, double safeFilterMeters) noexcept {
    MicroClutterAnchorSurfaceState state{};
    state.localFeature = evaluateLocalFeatureArchetype(localContext.worldPositionMeters, localContext, regionalWeights,
                                                       lodContext, volumeOnlySettings);
    ArchetypeCachedPointSample anchorCachedPoint{};
    state.anchorElevationMeters = evaluateSculptedSurfaceElevationMeters(anchorDirection, localContext, regionalWeights,
                                                                         safeFilterMeters, &anchorCachedPoint);
    state.anchorSurfaceMeters = core::scaleVector(anchorDirection, safeRadiusMeters + state.anchorElevationMeters);
    state.terrainNormalUnit = evaluateSculptedTerrainNormal(anchorDirection, state.anchorElevationMeters, localContext,
                                                            regionalWeights, safeFilterMeters);
    state.geologicalDrive =
        evaluateMicroClutterGeologicalDrive(state.anchorSurfaceMeters, state.terrainNormalUnit, localContext,
                                            regionalWeights, state.localFeature.volume, &anchorCachedPoint);
    return state;
}

template <typename SampleContextCallback>
void scatterMicroClutterTileInstances(const MicroClutterTileBounds& tileBounds, std::uint64_t planetSeed,
                                      const ArchetypeLodContext& lodContext,
                                      const ArchetypeDebugSettings& debugSettings,
                                      SampleContextCallback&& sampleWorldContext,
                                      std::vector<ArchetypeInstanceRecord>& instancesOut) {
    if (!debugSettings.enableMicroLayer || !debugSettings.enableInstanceChannel || debugSettings.forceFallbackMode ||
        !(tileBounds.edgeMeters > 0.0)) {
        return;
    }
    const double clastVisibility = evaluateClastVisibilityWeight(lodContext);
    const double vegetationVisibility = evaluateGroundVegetationVisibilityWeight(lodContext);
    if (!(clastVisibility > 0.0) && !(vegetationVisibility > 0.0)) {
        return;
    }
    const double safeRadiusMeters = resolveTilePlanetRadiusMeters(tileBounds);
    const double safeFilterMeters = sanitizeNonNegativeDouble(lodContext.horizontalFilterWidthMeters);
    ArchetypeDebugSettings volumeOnlySettings = debugSettings;
    volumeOnlySettings.enableMicroLayer = false;
    volumeOnlySettings.enableInstanceChannel = false;

    if (clastVisibility > 0.0) {
        std::size_t emittedClasts = 0U;
        forEachPlanetFixedClusterAnchorCandidate(
            tileBounds, planetSeed, microClutterClastStreamSeedSalt, microClutterClastLatticeSpacingMeters,
            microClutterClastClusterHaloMeters, [&](const PlanetFixedLatticeCandidate& anchor) -> bool {
                if (emittedClasts >= maximumClastInstancesPerMicroClutterTile) {
                    return false;
                }
                if (!(evaluateStratifiedCellSurvivalRoll(anchor.horizontalCell, anchor.verticalCell,
                                                         mixSplitMix64Bits(anchor.cellSeed ^ clastSurvivalHashSalt)) <
                      0.62)) {
                    return true;
                }
                const WorldArchetypeContext localContext = sampleWorldContext(anchor.unitDirection);
                const RegionalArchetypeWeights regionalWeights =
                    evaluateRegionalArchetype(localContext, volumeOnlySettings);
                if (regionalWeights.isFallback) {
                    return true;
                }
                const MicroClutterAnchorSurfaceState surfaceState = evaluateMicroClutterAnchorSurfaceState(
                    anchor.unitDirection, localContext, regionalWeights, lodContext, volumeOnlySettings,
                    safeRadiusMeters, safeFilterMeters);
                const DetachedClastCandidateProfile profile = evaluateDetachedClastProfile(
                    localContext, regionalWeights, surfaceState.localFeature.volume, surfaceState.terrainNormalUnit,
                    anchor.unitDirection, surfaceState.geologicalDrive,
                    mixSplitMix64Bits(anchor.cellSeed ^ 0x434C415354564152ULL));
                std::array<ClastClusterMemberCandidate, maximumClastClusterMembers> members{};
                const std::size_t memberCount = generateDetachedClastPowerLawCluster(
                    anchor, surfaceState.terrainNormalUnit, safeRadiusMeters, profile, surfaceState.geologicalDrive,
                    clastVisibility, members);
                for (std::size_t index = 0U;
                     index < memberCount && emittedClasts < maximumClastInstancesPerMicroClutterTile; ++index) {
                    if (!isDirectionInsideMicroClutterTile(tileBounds, members[index].unitDirection)) {
                        continue;
                    }
                    const double memberElevation =
                        index == 0U
                            ? surfaceState.anchorElevationMeters
                            : evaluateSculptedSurfaceElevationMeters(members[index].unitDirection,
                                                                     sampleWorldContext(members[index].unitDirection),
                                                                     regionalWeights, safeFilterMeters);
                    instancesOut.push_back(buildDetachedClastMemberRecord(
                        members[index],
                        core::scaleVector(members[index].unitDirection, safeRadiusMeters + memberElevation),
                        surfaceState.terrainNormalUnit, localContext, profile));
                    ++emittedClasts;
                }
                return emittedClasts < maximumClastInstancesPerMicroClutterTile;
            });
    }

    if (vegetationVisibility > 0.0) {
        std::size_t emittedTufts = 0U;
        forEachPlanetFixedClusterAnchorCandidate(
            tileBounds, planetSeed, microClutterVegetationStreamSeedSalt, microClutterVegetationLatticeSpacingMeters,
            microClutterVegetationClusterHaloMeters, [&](const PlanetFixedLatticeCandidate& anchor) -> bool {
                if (emittedTufts >= maximumVegetationInstancesPerMicroClutterTile) {
                    return false;
                }
                if (!(evaluateStratifiedCellSurvivalRoll(
                          anchor.horizontalCell, anchor.verticalCell,
                          mixSplitMix64Bits(anchor.cellSeed ^ vegetationSurvivalHashSalt)) < 0.78)) {
                    return true;
                }
                const WorldArchetypeContext localContext = sampleWorldContext(anchor.unitDirection);
                const RegionalArchetypeWeights regionalWeights =
                    evaluateRegionalArchetype(localContext, volumeOnlySettings);
                if (!passesCheapVegetationColumnPrecheck(localContext, regionalWeights)) {
                    return true;
                }
                const MicroClutterAnchorSurfaceState surfaceState = evaluateMicroClutterAnchorSurfaceState(
                    anchor.unitDirection, localContext, regionalWeights, lodContext, volumeOnlySettings,
                    safeRadiusMeters, safeFilterMeters);
                const GroundVegetationHabitabilitySample habitability = evaluateGroundVegetationHabitability(
                    localContext, regionalWeights, surfaceState.localFeature.volume, surfaceState.terrainNormalUnit,
                    anchor.unitDirection, surfaceState.geologicalDrive);
                std::array<GrassClumpMemberCandidate, maximumGrassClumpTufts> tufts{};
                const std::size_t tuftCount = generateShelteredGrassClump(
                    anchor, surfaceState.anchorSurfaceMeters, safeRadiusMeters, localContext, habitability,
                    vegetationVisibility, planetSeed, microClutterClastStreamSeedSalt, tufts);
                for (std::size_t index = 0U;
                     index < tuftCount && emittedTufts < maximumVegetationInstancesPerMicroClutterTile; ++index) {
                    if (!isDirectionInsideMicroClutterTile(tileBounds, tufts[index].unitDirection)) {
                        continue;
                    }
                    const double memberElevation =
                        index == 0U
                            ? surfaceState.anchorElevationMeters
                            : evaluateSculptedSurfaceElevationMeters(tufts[index].unitDirection,
                                                                     sampleWorldContext(tufts[index].unitDirection),
                                                                     regionalWeights, safeFilterMeters);
                    instancesOut.push_back(buildGroundVegetationTuftRecord(
                        tufts[index], core::scaleVector(tufts[index].unitDirection, safeRadiusMeters + memberElevation),
                        surfaceState.terrainNormalUnit, surfaceState.localFeature.volume, habitability));
                    ++emittedTufts;
                }
                return emittedTufts < maximumVegetationInstancesPerMicroClutterTile;
            });
    }
}

} // namespace derivean::engine::terrainArchetypes::detail
