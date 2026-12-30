#include "terrain-archetypes/fn/EvaluateMicroClutterArchetype.hpp"

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalDetachedClastField.hpp"
#include "terrain-archetypes/fn/InternalGroundVegetationClutter.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterLattice.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterTileScatter.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterVolumeStackBridge.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::engine::terrainArchetypes {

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
    const core::Vector3Double originSurface = core::scaleVector(originDirection, sculptedRadiusMeters);
    const detail::MicroClutterGeologicalDrive drive = detail::evaluateMicroClutterGeologicalDrive(
        originSurface, originDirection, worldContext, regionalWeights, volumeSample, nullptr);

    if (clastVisibility > 0.0) {
        std::size_t emittedClasts = 0U;
        detail::forEachPlanetFixedClusterAnchorCandidate(
            patchBounds, worldContext.planetSeed, detail::microClutterClastStreamSeedSalt,
            microClutterClastLatticeSpacingMeters, microClutterClastClusterHaloMeters,
            [&](const detail::PlanetFixedLatticeCandidate& anchor) -> bool {
                const detail::DetachedClastCandidateProfile profile = detail::evaluateDetachedClastProfile(
                    worldContext, regionalWeights, volumeSample, anchor.unitDirection, anchor.unitDirection, drive,
                    detail::mixSplitMix64Bits(anchor.cellSeed ^ 0x434C415354564152ULL));
                std::array<detail::ClastClusterMemberCandidate, detail::maximumClastClusterMembers> members{};
                const std::size_t memberCount = detail::generateDetachedClastPowerLawCluster(
                    anchor, anchor.unitDirection, safeRadiusMeters, profile, drive, clastVisibility, members);
                for (std::size_t index = 0U;
                     index < memberCount && emittedClasts < maximumClastInstancesPerArchetypeSample; ++index) {
                    if (!detail::isDirectionInsideMicroClutterTile(patchBounds, members[index].unitDirection)) {
                        continue;
                    }
                    instances.push_back(detail::buildDetachedClastMemberRecord(
                        members[index], core::scaleVector(members[index].unitDirection, sculptedRadiusMeters),
                        members[index].unitDirection, worldContext, profile));
                    ++emittedClasts;
                }
                return emittedClasts < maximumClastInstancesPerArchetypeSample;
            });
    }
    if (vegetationVisibility > 0.0) {
        const detail::GroundVegetationHabitabilitySample habitability = detail::evaluateGroundVegetationHabitability(
            worldContext, regionalWeights, volumeSample, originDirection, originDirection, drive);
        if (habitability.densityWeight > 0.0) {
            std::size_t emittedTufts = 0U;
            detail::forEachPlanetFixedClusterAnchorCandidate(
                patchBounds, worldContext.planetSeed, detail::microClutterVegetationStreamSeedSalt,
                microClutterVegetationLatticeSpacingMeters, microClutterVegetationClusterHaloMeters,
                [&](const detail::PlanetFixedLatticeCandidate& anchor) -> bool {
                    const core::Vector3Double anchorSurface =
                        core::scaleVector(anchor.unitDirection, sculptedRadiusMeters);
                    std::array<detail::GrassClumpMemberCandidate, detail::maximumGrassClumpTufts> tufts{};
                    const std::size_t tuftCount = detail::generateShelteredGrassClump(
                        anchor, anchorSurface, safeRadiusMeters, worldContext, habitability, vegetationVisibility,
                        worldContext.planetSeed, detail::microClutterClastStreamSeedSalt, tufts);
                    for (std::size_t index = 0U;
                         index < tuftCount && emittedTufts < maximumVegetationInstancesPerArchetypeSample; ++index) {
                        if (!detail::isDirectionInsideMicroClutterTile(patchBounds, tufts[index].unitDirection)) {
                            continue;
                        }
                        instances.push_back(detail::buildGroundVegetationTuftRecord(
                            tufts[index], core::scaleVector(tufts[index].unitDirection, sculptedRadiusMeters),
                            tufts[index].unitDirection, volumeSample, habitability));
                        ++emittedTufts;
                    }
                    return emittedTufts < maximumVegetationInstancesPerArchetypeSample;
                });
        }
    }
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
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState =
        (relief.planetaryCells && relief.planetaryCells->processFields.sourceColumns)
            ? &relief.planetaryCells->processFields.sourceColumns->stratigraphy
            : nullptr;
    std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
    thread_local DirectColumnTriangleCache triangleCache{};
    ++triangleCache.generation;
    detail::scatterMicroClutterTileInstances(
        tileBounds, planetSeed, lodContext, debugSettings,
        [&](const core::Vector3Double& candidateDirection) noexcept {
            return sampleWorldArchetypeContextDirect(relief, candidateDirection, safeRadiusMeters, triangleHint,
                                                     liveEvents, &triangleCache);
        },
        instances, stratigraphyState);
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
    detail::scatterMicroClutterTileInstances(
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
