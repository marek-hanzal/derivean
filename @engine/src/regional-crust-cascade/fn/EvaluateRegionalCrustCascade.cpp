// Cohesive single-owner regional cascade evaluator (~275 lines): routes Stage A/B/C tile lookups, cross-face
// tangent blending, Stage C sub-2m outcrop micro-relief, and shared Stage B/C radiant conduit composition.
#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/RegionalCrossFaceBlending.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/fn/SampleRegionalCrustTile.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

[[nodiscard]] const RegionalCrustTile* lookupTileBorrowed(RegionalCrustCascadeCache& cache,
                                                          const RegionalCrustSourceView& sourceView,
                                                          RegionalCrustTileStage stage, std::uint8_t faceIndex,
                                                          std::uint32_t tileX, std::uint32_t tileY,
                                                          core::WorkQueue* workQueue, bool cacheOnlyNonBlocking) {
    if (cacheOnlyNonBlocking) {
        return cache.tryFindCachedTileBorrowed(sourceView, stage, faceIndex, tileX, tileY);
    }
    return cache.acquireTileBorrowed(sourceView, stage, faceIndex, tileX, tileY, workQueue);
}

} // namespace

RegionalCrustTileSample sampleRegionalCascadeStage(RegionalCrustCascadeCache& cache,
                                                   const RegionalCrustSourceView& sourceView,
                                                   const core::Vector3Double& unitDirection,
                                                   RegionalCrustTileStage stage, core::WorkQueue* workQueue,
                                                   bool cacheOnlyNonBlocking) {
    const std::uint32_t gridResolution = computeStageGridResolution(stage, sourceView.planetRadiusMeters);
    std::array<CrossFaceBlendCandidate, 3U> candidates{};
    const std::uint32_t candidateCount = collectCrossFaceBlendCandidates(unitDirection, gridResolution, candidates);
    if (candidateCount == 0U) {
        return {};
    }
    if (candidateCount == 1U) {
        const auto& candidate = candidates[0U];
        const RegionalCrustTile* tile =
            lookupTileBorrowed(cache, sourceView, stage, candidate.faceIndex, candidate.tileX, candidate.tileY,
                               workQueue, cacheOnlyNonBlocking);
        return tile != nullptr ? sampleRegionalCrustTile(*tile, candidate.coordinateU, candidate.coordinateV)
                               : RegionalCrustTileSample{};
    }

    RegionalCrustTileSample blended{};
    double accumulatedWeight = 0.0;
    double dominantOverhangWeight = 0.0;
    bool allTriviallyFlat = true;
    for (std::uint32_t index = 0U; index < candidateCount; ++index) {
        const auto& candidate = candidates[index];
        const RegionalCrustTile* tile =
            lookupTileBorrowed(cache, sourceView, stage, candidate.faceIndex, candidate.tileX, candidate.tileY,
                               workQueue, cacheOnlyNonBlocking);
        if (tile == nullptr) {
            if (cacheOnlyNonBlocking) {
                return {};
            }
            continue;
        }
        const auto part = sampleRegionalCrustTile(*tile, candidate.coordinateU, candidate.coordinateV);
        if (!part.valid) {
            continue;
        }
        const double weight = candidate.normalizedWeight;
        const float weightFloat = static_cast<float>(weight);
        blended.elevationMeters += weight * part.elevationMeters;
        blended.rockDamage += weightFloat * part.rockDamage;
        blended.impactBrecciaDamage += weightFloat * part.impactBrecciaDamage;
        blended.granularThicknessMeters += weightFloat * part.granularThicknessMeters;
        blended.exhumationDepthMeters += weightFloat * part.exhumationDepthMeters;
        blended.caprockCompetence += weightFloat * part.caprockCompetence;
        blended.ejectaOpacity += weightFloat * part.ejectaOpacity;
        blended.ejectaExhumationDepthMeters += weightFloat * part.ejectaExhumationDepthMeters;
        blended.quenchedCrustFraction += weightFloat * part.quenchedCrustFraction;
        blended.mobileFluidThicknessMeters += weightFloat * part.mobileFluidThicknessMeters;
        blended.radiantTemperatureOverrideKelvin += weightFloat * part.radiantTemperatureOverrideKelvin;
        if (part.hasOverhangGap && weight > dominantOverhangWeight) {
            dominantOverhangWeight = weight;
            blended.hasOverhangGap = true;
            blended.overhangFloorElevationMeters = part.overhangFloorElevationMeters;
            blended.overhangCeilingElevationMeters = part.overhangCeilingElevationMeters;
            blended.overhangRoofElevationMeters = part.overhangRoofElevationMeters;
        }
        allTriviallyFlat = allTriviallyFlat && part.isTriviallyFlat;
        accumulatedWeight += weight;
    }
    if (accumulatedWeight > 0.0) {
        const double inverseWeight = 1.0 / accumulatedWeight;
        const float inverseFloat = static_cast<float>(inverseWeight);
        blended.elevationMeters *= inverseWeight;
        blended.rockDamage *= inverseFloat;
        blended.impactBrecciaDamage *= inverseFloat;
        blended.granularThicknessMeters *= inverseFloat;
        blended.exhumationDepthMeters *= inverseFloat;
        blended.caprockCompetence *= inverseFloat;
        blended.ejectaOpacity *= inverseFloat;
        blended.ejectaExhumationDepthMeters *= inverseFloat;
        blended.quenchedCrustFraction *= inverseFloat;
        blended.mobileFluidThicknessMeters *= inverseFloat;
        blended.radiantTemperatureOverrideKelvin *= inverseFloat;
        blended.valid = true;
        blended.isTriviallyFlat = allTriviallyFlat;
    }
    return blended;
}

RegionalCrustTileSample sampleRegionalCascadeBlended(RegionalCrustCascadeCache& cache,
                                                     const RegionalCrustSourceView& sourceView,
                                                     const core::Vector3Double& unitDirection,
                                                     const RegionalCascadeSamplingOptions& options,
                                                     double& cascadeWeightOut, core::WorkQueue* workQueue) {
    const bool nonBlocking = options.allowNonBlockingVisualFallback && !options.forceAuthoritativeStageB;
    const auto resolveStageBOrFallback = [&]() -> RegionalCrustTileSample {
        const auto stageB = sampleRegionalCascadeStage(cache, sourceView, unitDirection,
                                                       RegionalCrustTileStage::StageBMicro, workQueue, nonBlocking);
        if (stageB.valid) {
            cascadeWeightOut = 1.0;
            return stageB;
        }
        if (nonBlocking) {
            const auto stageAFallback = sampleRegionalCascadeStage(
                cache, sourceView, unitDirection, RegionalCrustTileStage::StageAMacro, workQueue, true);
            cascadeWeightOut = stageAFallback.valid ? 1.0 : 0.0;
            return stageAFallback;
        }
        cascadeWeightOut = 0.0;
        return {};
    };

    if (options.forceAuthoritativeStageB ||
        (options.allowStageCVisualDetail && options.anchorDistanceMeters <= stageCVisualFullRadiusMeters)) {
        const auto stageC = sampleRegionalCascadeStage(cache, sourceView, unitDirection,
                                                       RegionalCrustTileStage::StageCOutcrop, workQueue, nonBlocking);
        if (stageC.valid) {
            cascadeWeightOut = 1.0;
            return stageC;
        }
        if (nonBlocking) {
            return resolveStageBOrFallback();
        }
        cascadeWeightOut = 0.0;
        return {};
    }
    const double distance = options.anchorDistanceMeters;
    if (options.allowStageCVisualDetail && distance < stageCVisualFadeEndRadiusMeters) {
        const double stageBFraction =
            smoothstepZeroOne((distance - stageCVisualFullRadiusMeters) /
                              (stageCVisualFadeEndRadiusMeters - stageCVisualFullRadiusMeters));
        const auto stageCSample = sampleRegionalCascadeStage(
            cache, sourceView, unitDirection, RegionalCrustTileStage::StageCOutcrop, workQueue, nonBlocking);
        const auto stageBSample = sampleRegionalCascadeStage(
            cache, sourceView, unitDirection, RegionalCrustTileStage::StageBMicro, workQueue, nonBlocking);
        if (stageCSample.valid && stageBSample.valid) {
            cascadeWeightOut = 1.0;
            return blendRegionalCrustTileSamples(stageCSample, stageBSample, stageBFraction);
        }
        if (stageBSample.valid) {
            cascadeWeightOut = 1.0;
            return stageBSample;
        }
        return resolveStageBOrFallback();
    }
    if (distance <= stageBVisualFullRadiusMeters) {
        return resolveStageBOrFallback();
    }
    if (distance < stageBVisualFadeEndRadiusMeters) {
        const double stageAFraction =
            smoothstepZeroOne((distance - stageBVisualFullRadiusMeters) /
                              (stageBVisualFadeEndRadiusMeters - stageBVisualFullRadiusMeters));
        const auto stageBSample = sampleRegionalCascadeStage(
            cache, sourceView, unitDirection, RegionalCrustTileStage::StageBMicro, workQueue, nonBlocking);
        const auto stageASample = sampleRegionalCascadeStage(
            cache, sourceView, unitDirection, RegionalCrustTileStage::StageAMacro, workQueue, nonBlocking);
        if (stageBSample.valid && stageASample.valid) {
            cascadeWeightOut = 1.0;
            return blendRegionalCrustTileSamples(stageBSample, stageASample, stageAFraction);
        }
        if (stageASample.valid) {
            cascadeWeightOut = 1.0;
            return stageASample;
        }
        cascadeWeightOut = 0.0;
        return {};
    }
    if (distance <= stageAVisualFullRadiusMeters) {
        const auto stageASample = sampleRegionalCascadeStage(
            cache, sourceView, unitDirection, RegionalCrustTileStage::StageAMacro, workQueue, nonBlocking);
        cascadeWeightOut = stageASample.valid ? 1.0 : 0.0;
        return stageASample;
    }
    if (distance < stageAVisualFadeEndRadiusMeters) {
        const auto stageASample = sampleRegionalCascadeStage(
            cache, sourceView, unitDirection, RegionalCrustTileStage::StageAMacro, workQueue, nonBlocking);
        if (!stageASample.valid) {
            cascadeWeightOut = 0.0;
            return {};
        }
        const double fadeOut = smoothstepZeroOne((distance - stageAVisualFullRadiusMeters) /
                                                 (stageAVisualFadeEndRadiusMeters - stageAVisualFullRadiusMeters));
        cascadeWeightOut = 1.0 - fadeOut;
        return stageASample;
    }
    cascadeWeightOut = 0.0;
    return {};
}

void warmRegionalCascadeDirections(RegionalCrustCascadeCache& cache, const RegionalCrustSourceView& sourceView,
                                   std::span<const core::Vector3Double> stageADirections,
                                   std::span<const core::Vector3Double> stageBDirections, core::WorkQueue* workQueue,
                                   std::span<const core::Vector3Double> stageCDirections) {
    const std::uint32_t stageAResolution = computeStageAGridResolution(sourceView.planetRadiusMeters);
    const std::uint32_t stageBResolution = computeStageBGridResolution(sourceView.planetRadiusMeters);
    const std::uint32_t stageCResolution = computeStageCGridResolution(sourceView.planetRadiusMeters);
    std::array<CrossFaceBlendCandidate, 3U> candidates{};

    for (const auto& direction : stageADirections) {
        const std::uint32_t count = collectCrossFaceBlendCandidates(direction, stageAResolution, candidates);
        for (std::uint32_t index = 0U; index < count; ++index) {
            static_cast<void>(cache.acquireStageATile(sourceView, candidates[index].faceIndex, candidates[index].tileX,
                                                      candidates[index].tileY, workQueue));
        }
    }
    for (const auto& direction : stageBDirections) {
        const std::uint32_t count = collectCrossFaceBlendCandidates(direction, stageBResolution, candidates);
        for (std::uint32_t index = 0U; index < count; ++index) {
            static_cast<void>(cache.acquireStageBTile(sourceView, candidates[index].faceIndex, candidates[index].tileX,
                                                      candidates[index].tileY, workQueue));
        }
    }
    for (const auto& direction : stageCDirections) {
        const std::uint32_t count = collectCrossFaceBlendCandidates(direction, stageCResolution, candidates);
        for (std::uint32_t index = 0U; index < count; ++index) {
            static_cast<void>(cache.acquireStageCTile(sourceView, candidates[index].faceIndex, candidates[index].tileX,
                                                      candidates[index].tileY, workQueue));
        }
    }
}

void enqueueBackgroundRegionalCascadeDirections(RegionalCrustCascadeCache& cache,
                                                const RegionalCrustSourceView& sourceView,
                                                std::span<const core::Vector3Double> stageADirections,
                                                std::span<const core::Vector3Double> stageBDirections,
                                                std::span<const core::Vector3Double> stageCDirections) {
    const std::uint32_t stageAResolution = computeStageAGridResolution(sourceView.planetRadiusMeters);
    const std::uint32_t stageBResolution = computeStageBGridResolution(sourceView.planetRadiusMeters);
    const std::uint32_t stageCResolution = computeStageCGridResolution(sourceView.planetRadiusMeters);
    std::array<CrossFaceBlendCandidate, 3U> candidates{};
    std::vector<RegionalCrustTileKey> uniqueKeys;
    uniqueKeys.reserve(stageADirections.size() + stageBDirections.size() + stageCDirections.size());

    const auto appendStage = [&](std::span<const core::Vector3Double> directions, RegionalCrustTileStage stage,
                                 std::uint32_t resolution) {
        for (const auto& direction : directions) {
            const std::uint32_t count = collectCrossFaceBlendCandidates(direction, resolution, candidates);
            for (std::uint32_t index = 0U; index < count; ++index) {
                const RegionalCrustTileKey key{
                    .sourceRunIdentity = sourceView.sourceRunIdentity,
                    .sourceMatterRevision = sourceView.sourceMatterRevision,
                    .sourceCrustalSurfaceRevision = sourceView.sourceCrustalSurfaceRevision,
                    .faceIndex = candidates[index].faceIndex,
                    .stage = stage,
                    .tileX = candidates[index].tileX,
                    .tileY = candidates[index].tileY,
                };
                if (std::find(uniqueKeys.begin(), uniqueKeys.end(), key) == uniqueKeys.end()) {
                    uniqueKeys.push_back(key);
                }
            }
        }
    };
    // Prioritize Stage C -> Stage B -> Stage A (child acquisitions warm parents automatically).
    appendStage(stageCDirections, RegionalCrustTileStage::StageCOutcrop, stageCResolution);
    appendStage(stageBDirections, RegionalCrustTileStage::StageBMicro, stageBResolution);
    appendStage(stageADirections, RegionalCrustTileStage::StageAMacro, stageAResolution);
    cache.enqueueBackgroundWarm(sourceView, uniqueKeys);
}

} // namespace derivean::engine::regionalCrustCascade
