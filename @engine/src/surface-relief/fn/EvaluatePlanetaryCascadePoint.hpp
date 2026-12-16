// Cohesive planetary cascade point evaluator (~387 lines): owns tile-key footprint tracking, live cache presence
// hashing, tracked cross-face stage sampling, and single-/dual-stage crustal point dispatch.
#pragma once

#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"
#include "regional-crust-cascade/fn/RegionalCrossFaceBlending.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/fn/SampleRegionalCrustTile.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"
#include "surface-relief/fn/EvaluateUnifiedCrustalPoint.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <span>
#include <vector>

namespace derivean::engine::surfaceExplorer {

enum class PlanetaryCascadeEvaluationMode : std::uint8_t {
    BaseOnly = 0U,
    StageBOnly = 1U,
    StageAOnly = 2U,
    StageBToStageA = 3U,
    StageAToBase = 4U,
    StageCOnly = 5U,
    StageCToStageB = 6U,
};

struct DualStagePlanetaryPointEvaluation {
    UnifiedCrustalPointEvaluation primary{};
    UnifiedCrustalPointEvaluation secondary{};
    bool hasDistinctSecondary = false;
};

[[nodiscard]] inline std::uint64_t packRegionalCascadeTileKey(regionalCrustCascade::RegionalCrustTileStage stage,
                                                              std::uint8_t faceIndex, std::uint32_t tileCoordinateX,
                                                              std::uint32_t tileCoordinateY) noexcept {
    return (static_cast<std::uint64_t>(stage) << 56U) | (static_cast<std::uint64_t>(faceIndex) << 48U) |
           (static_cast<std::uint64_t>(tileCoordinateX) << 24U) | static_cast<std::uint64_t>(tileCoordinateY);
}

inline void unpackRegionalCascadeTileKey(std::uint64_t packedTileKey,
                                         regionalCrustCascade::RegionalCrustTileStage& stageOut,
                                         std::uint8_t& faceIndexOut, std::uint32_t& tileCoordinateXOut,
                                         std::uint32_t& tileCoordinateYOut) noexcept {
    stageOut = static_cast<regionalCrustCascade::RegionalCrustTileStage>((packedTileKey >> 56U) & 0xFFULL);
    faceIndexOut = static_cast<std::uint8_t>((packedTileKey >> 48U) & 0xFFULL);
    tileCoordinateXOut = static_cast<std::uint32_t>((packedTileKey >> 24U) & 0xFFFFFFULL);
    tileCoordinateYOut = static_cast<std::uint32_t>(packedTileKey & 0xFFFFFFULL);
}

[[nodiscard]] inline std::uint64_t mixRegionalCascadePresenceHash(std::uint64_t hash, std::uint64_t packedTileKey,
                                                                  bool present) noexcept {
    constexpr std::uint64_t prime = 1099511628211ULL;
    hash ^= packedTileKey;
    hash *= prime;
    hash ^= present ? 1ULL : 0ULL;
    hash *= prime;
    return hash;
}

inline constexpr std::uint64_t regionalCascadePresenceHashSeed = 14695981039346656037ULL;

struct PlanetaryCascadeTileFootprint {
    struct Entry {
        std::uint64_t packedTileKey = 0U;
        bool present = false;
    };

    std::vector<Entry> entries;
    std::uint64_t lastRecordedTileKey = std::numeric_limits<std::uint64_t>::max();
    bool lastRecordedPresent = false;
    bool observedInconsistentPresence = false;

    void recordTileObservation(std::uint64_t packedTileKey, bool present) {
        if (packedTileKey == lastRecordedTileKey) {
            if (present != lastRecordedPresent) {
                observedInconsistentPresence = true;
            }
            return;
        }
        lastRecordedTileKey = packedTileKey;
        lastRecordedPresent = present;
        for (auto& entry : entries) {
            if (entry.packedTileKey == packedTileKey) {
                if (entry.present != present) {
                    observedInconsistentPresence = true;
                    entry.present = present;
                }
                return;
            }
        }
        entries.push_back(Entry{packedTileKey, present});
    }

    void finalize(std::vector<std::uint64_t>& sortedTileKeysOut, std::uint64_t& presenceHashOut, bool& anyMissingOut) {
        std::sort(entries.begin(), entries.end(), [](const Entry& left, const Entry& right) noexcept {
            return left.packedTileKey < right.packedTileKey;
        });
        sortedTileKeysOut.clear();
        sortedTileKeysOut.reserve(entries.size());
        std::uint64_t hash = regionalCascadePresenceHashSeed;
        anyMissingOut = false;
        for (const Entry& entry : entries) {
            sortedTileKeysOut.push_back(entry.packedTileKey);
            hash = mixRegionalCascadePresenceHash(hash, entry.packedTileKey, entry.present);
            anyMissingOut = anyMissingOut || !entry.present;
        }
        presenceHashOut = hash;
    }
};

[[nodiscard]] inline std::uint64_t computeLiveRegionalCascadePresenceHash(
    regionalCrustCascade::RegionalCrustCascadeCache& cache,
    const regionalCrustCascade::RegionalCrustSourceView& sourceView, std::span<const std::uint64_t> sortedTileKeys,
    bool& anyMissingOut) noexcept {
    std::uint64_t hash = regionalCascadePresenceHashSeed;
    anyMissingOut = false;
    for (const std::uint64_t packedTileKey : sortedTileKeys) {
        regionalCrustCascade::RegionalCrustTileStage stage = regionalCrustCascade::RegionalCrustTileStage::StageAMacro;
        std::uint8_t faceIndex = 0U;
        std::uint32_t tileCoordinateX = 0U;
        std::uint32_t tileCoordinateY = 0U;
        unpackRegionalCascadeTileKey(packedTileKey, stage, faceIndex, tileCoordinateX, tileCoordinateY);
        const bool present =
            cache.tryFindCachedTileBorrowed(sourceView, stage, faceIndex, tileCoordinateX, tileCoordinateY) != nullptr;
        hash = mixRegionalCascadePresenceHash(hash, packedTileKey, present);
        anyMissingOut = anyMissingOut || !present;
    }
    return hash;
}

[[nodiscard]] inline regionalCrustCascade::RegionalCrustTileSample sampleRegionalCascadeStageTracked(
    regionalCrustCascade::RegionalCrustCascadeCache& cache,
    const regionalCrustCascade::RegionalCrustSourceView& sourceView, const core::Vector3Double& unitDirection,
    regionalCrustCascade::RegionalCrustTileStage stage, bool cacheOnlyNonBlocking,
    PlanetaryCascadeTileFootprint* footprint) {
    using namespace regionalCrustCascade;
    const std::uint32_t gridResolution = computeStageGridResolution(stage, sourceView.planetRadiusMeters);
    std::array<CrossFaceBlendCandidate, 3U> candidates{};
    const std::uint32_t candidateCount = collectCrossFaceBlendCandidates(unitDirection, gridResolution, candidates);
    RegionalCrustTileSample accumulated{};
    double accumulatedWeight = 0.0;
    bool missingNonBlockingTile = false;
    for (std::uint32_t index = 0U; index < candidateCount; ++index) {
        const auto& candidate = candidates[index];
        const RegionalCrustTile* tile = cacheOnlyNonBlocking
                                            ? cache.tryFindCachedTileBorrowed(sourceView, stage, candidate.faceIndex,
                                                                              candidate.tileX, candidate.tileY)
                                            : cache.acquireTileBorrowed(sourceView, stage, candidate.faceIndex,
                                                                        candidate.tileX, candidate.tileY, nullptr);
        if (footprint != nullptr) {
            footprint->recordTileObservation(
                packRegionalCascadeTileKey(stage, candidate.faceIndex, candidate.tileX, candidate.tileY),
                tile != nullptr);
        }
        if (tile == nullptr) {
            missingNonBlockingTile = missingNonBlockingTile || cacheOnlyNonBlocking;
            continue;
        }
        if (missingNonBlockingTile) {
            continue;
        }
        const auto part = sampleRegionalCrustTile(*tile, candidate.coordinateU, candidate.coordinateV);
        if (!part.valid) {
            continue;
        }
        if (candidateCount == 1U) {
            return part;
        }
        if (accumulatedWeight == 0.0) {
            accumulated = part;
            accumulatedWeight = candidate.normalizedWeight;
        } else {
            accumulatedWeight += candidate.normalizedWeight;
            accumulated =
                blendRegionalCrustTileSamples(accumulated, part, candidate.normalizedWeight / accumulatedWeight);
        }
    }
    return missingNonBlockingTile ? RegionalCrustTileSample{} : accumulated;
}

[[nodiscard]] inline regionalCrustCascade::RegionalCrustSourceView makeRegionalCrustSourceView(
    const PlanetarySurfaceRelief& relief) noexcept {
    return regionalCrustCascade::RegionalCrustSourceView{
        .surfaceGrid = relief.grid.get(),
        .crustalSurface = relief.crustalSurface.get(),
        .impactCatalog = relief.impactCatalog.get(),
        .impactSpatialIndex = relief.impactSpatialIndex.get(),
        .cellElevationsMeters = relief.cellElevationsMeters,
        .cellHorizonElevationsMeters = relief.cellHorizonElevationsMeters,
        .cellPlasticDamages = relief.cellPlasticDamages,
        .cellSlopeMagnitudes = relief.cellSlopeMagnitudes,
        .cellSurfaceTemperaturesKelvin = relief.cellSurfaceTemperaturesKelvin,
        .cellStratigraphy = relief.cellStratigraphy,
        .planetRadiusMeters = relief.referenceRadiusMeters,
        .characteristicCellSpacingMeters = relief.characteristicCellSpacingMeters,
        .sourceRunIdentity = relief.sourceRunIdentity,
        .sourceMatterRevision = relief.sourceMatterRevision,
        .sourceCrustalSurfaceRevision = relief.sourceCrustalSurfaceRevision,
        .hasPlasticDamage = relief.hasPlasticDamage,
        .hasStratigraphy = relief.hasStratigraphy,
        .usesCrustalSurfaceGrid = relief.usesCrustalSurfaceGrid,
    };
}

[[nodiscard]] inline DualStagePlanetaryPointEvaluation evaluatePlanetarySurfaceDualStagePoint(
    const PlanetarySurfaceRelief& relief, const core::Vector3Double& direction, std::uint32_t nearestCellIndex,
    const std::array<double, 3U>& vertexElevations, const std::array<double, 3U>& vertexDamages,
    const std::array<double, 3U>& vertexHorizons, const std::array<double, 3U>& vertexSlopes,
    const std::array<CellStratigraphySummary, 3U>& vertexStratigraphy, const std::array<double, 3U>& barycentricWeights,
    float surfaceTemperatureKelvin, const glm::vec3& fallbackAlbedo, PlanetaryCascadeEvaluationMode evaluationMode,
    bool cacheOnlyNonBlocking, PlanetaryCascadeTileFootprint* footprint) {
    using namespace regionalCrustCascade;
    const auto evaluateBaseLayer = [&]() noexcept {
        return evaluateUnifiedCrustalSurfacePoint(
            *relief.grid, direction, nearestCellIndex, vertexElevations, vertexDamages, vertexHorizons, vertexSlopes,
            vertexStratigraphy, barycentricWeights, relief.characteristicCellSpacingMeters, relief.hasPlasticDamage,
            relief.hasStratigraphy, surfaceTemperatureKelvin, fallbackAlbedo, relief.impactCatalog.get(),
            relief.impactSpatialIndex.get(), true);
    };
    DualStagePlanetaryPointEvaluation result{};
    const bool cascadeActive = relief.usesCrustalSurfaceGrid && !relief.isUniformElevation &&
                               relief.regionalCascadeCache != nullptr &&
                               evaluationMode != PlanetaryCascadeEvaluationMode::BaseOnly;
    if (!cascadeActive) {
        result.primary = evaluateBaseLayer();
        result.secondary = result.primary;
        return result;
    }

    const auto sourceView = makeRegionalCrustSourceView(relief);
    const double linearBaseElevation = barycentricWeights[0] * vertexElevations[0] +
                                       barycentricWeights[1] * vertexElevations[1] +
                                       barycentricWeights[2] * vertexElevations[2];
    const auto resolveStage = [&](const RegionalCrustTileSample& sample) noexcept {
        return evaluateUnifiedCrustalSurfacePointFromCascade(
            sample, linearBaseElevation, vertexHorizons, vertexStratigraphy, barycentricWeights, relief.hasStratigraphy,
            surfaceTemperatureKelvin, fallbackAlbedo);
    };

    if (evaluationMode == PlanetaryCascadeEvaluationMode::StageCOnly) {
        const auto stageC =
            sampleRegionalCascadeStageTracked(*relief.regionalCascadeCache, sourceView, direction,
                                              RegionalCrustTileStage::StageCOutcrop, cacheOnlyNonBlocking, footprint);
        if (stageC.valid) {
            result.primary = resolveStage(stageC);
        } else if (cacheOnlyNonBlocking) {
            const auto stageB = sampleRegionalCascadeStageTracked(*relief.regionalCascadeCache, sourceView, direction,
                                                                  RegionalCrustTileStage::StageBMicro, true, footprint);
            if (stageB.valid) {
                result.primary = resolveStage(stageB);
            } else {
                const auto stageA =
                    sampleRegionalCascadeStageTracked(*relief.regionalCascadeCache, sourceView, direction,
                                                      RegionalCrustTileStage::StageAMacro, true, footprint);
                result.primary = stageA.valid ? resolveStage(stageA) : evaluateBaseLayer();
            }
        } else {
            result.primary = evaluateBaseLayer();
        }
        result.secondary = result.primary;
        return result;
    }
    if (evaluationMode == PlanetaryCascadeEvaluationMode::StageCToStageB) {
        const auto stageC =
            sampleRegionalCascadeStageTracked(*relief.regionalCascadeCache, sourceView, direction,
                                              RegionalCrustTileStage::StageCOutcrop, cacheOnlyNonBlocking, footprint);
        const auto stageB =
            sampleRegionalCascadeStageTracked(*relief.regionalCascadeCache, sourceView, direction,
                                              RegionalCrustTileStage::StageBMicro, cacheOnlyNonBlocking, footprint);
        if (stageB.valid) {
            result.secondary = resolveStage(stageB);
        } else if (cacheOnlyNonBlocking) {
            const auto stageA = sampleRegionalCascadeStageTracked(*relief.regionalCascadeCache, sourceView, direction,
                                                                  RegionalCrustTileStage::StageAMacro, true, footprint);
            result.secondary = stageA.valid ? resolveStage(stageA) : evaluateBaseLayer();
        } else {
            result.secondary = evaluateBaseLayer();
        }
        result.primary = stageC.valid ? resolveStage(stageC) : result.secondary;
        result.hasDistinctSecondary = true;
        return result;
    }
    if (evaluationMode == PlanetaryCascadeEvaluationMode::StageAOnly) {
        const auto stageA =
            sampleRegionalCascadeStageTracked(*relief.regionalCascadeCache, sourceView, direction,
                                              RegionalCrustTileStage::StageAMacro, cacheOnlyNonBlocking, footprint);
        result.primary = stageA.valid ? resolveStage(stageA) : evaluateBaseLayer();
        result.secondary = result.primary;
        return result;
    }
    if (evaluationMode == PlanetaryCascadeEvaluationMode::StageBOnly) {
        const auto stageB =
            sampleRegionalCascadeStageTracked(*relief.regionalCascadeCache, sourceView, direction,
                                              RegionalCrustTileStage::StageBMicro, cacheOnlyNonBlocking, footprint);
        if (stageB.valid) {
            result.primary = resolveStage(stageB);
        } else if (cacheOnlyNonBlocking) {
            const auto stageA = sampleRegionalCascadeStageTracked(*relief.regionalCascadeCache, sourceView, direction,
                                                                  RegionalCrustTileStage::StageAMacro, true, footprint);
            result.primary = stageA.valid ? resolveStage(stageA) : evaluateBaseLayer();
        } else {
            result.primary = evaluateBaseLayer();
        }
        result.secondary = result.primary;
        return result;
    }
    if (evaluationMode == PlanetaryCascadeEvaluationMode::StageBToStageA) {
        const auto stageB =
            sampleRegionalCascadeStageTracked(*relief.regionalCascadeCache, sourceView, direction,
                                              RegionalCrustTileStage::StageBMicro, cacheOnlyNonBlocking, footprint);
        const auto stageA =
            sampleRegionalCascadeStageTracked(*relief.regionalCascadeCache, sourceView, direction,
                                              RegionalCrustTileStage::StageAMacro, cacheOnlyNonBlocking, footprint);
        result.secondary = stageA.valid ? resolveStage(stageA) : evaluateBaseLayer();
        result.primary = stageB.valid ? resolveStage(stageB) : result.secondary;
        result.hasDistinctSecondary = true;
        return result;
    }
    const auto stageA =
        sampleRegionalCascadeStageTracked(*relief.regionalCascadeCache, sourceView, direction,
                                          RegionalCrustTileStage::StageAMacro, cacheOnlyNonBlocking, footprint);
    result.secondary = evaluateBaseLayer();
    result.primary = stageA.valid ? resolveStage(stageA) : result.secondary;
    result.hasDistinctSecondary = true;
    return result;
}

// Dispatches one planetary point query cleanly through the two-stage regional cascade (with smooth 10% cross-fade to
// L_surface + macro craters beyond 58-64 km) or falls back directly to L_surface when cascade is inactive.
[[nodiscard]] inline UnifiedCrustalPointEvaluation evaluatePlanetarySurfacePointWithCascade(
    const PlanetarySurfaceRelief& relief, const core::Vector3Double& direction, std::uint32_t nearestCellIndex,
    const std::array<double, 3U>& vertexElevations, const std::array<double, 3U>& vertexDamages,
    const std::array<double, 3U>& vertexHorizons, const std::array<double, 3U>& vertexSlopes,
    const std::array<CellStratigraphySummary, 3U>& vertexStratigraphy, const std::array<double, 3U>& barycentricWeights,
    float surfaceTemperatureKelvin, const glm::vec3& fallbackAlbedo,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* cascadeOptions) noexcept {
    if (relief.usesCrustalSurfaceGrid && !relief.isUniformElevation && relief.regionalCascadeCache != nullptr) {
        const regionalCrustCascade::RegionalCascadeSamplingOptions resolvedOptions =
            cascadeOptions != nullptr ? *cascadeOptions : regionalCrustCascade::RegionalCascadeSamplingOptions{};
        double cascadeWeight = 0.0;
        const auto sourceView = makeRegionalCrustSourceView(relief);
        const auto cascadeSample = regionalCrustCascade::sampleRegionalCascadeBlended(
            *relief.regionalCascadeCache, sourceView, direction, resolvedOptions, cascadeWeight);
        if (cascadeSample.valid && cascadeWeight > 0.0) {
            const double linearBaseElevation = barycentricWeights[0] * vertexElevations[0] +
                                               barycentricWeights[1] * vertexElevations[1] +
                                               barycentricWeights[2] * vertexElevations[2];
            auto evaluated = evaluateUnifiedCrustalSurfacePointFromCascade(
                cascadeSample, linearBaseElevation, vertexHorizons, vertexStratigraphy, barycentricWeights,
                relief.hasStratigraphy, surfaceTemperatureKelvin, fallbackAlbedo);
            if (cascadeWeight < 1.0) {
                const auto farEvaluated = evaluateUnifiedCrustalSurfacePoint(
                    *relief.grid, direction, nearestCellIndex, vertexElevations, vertexDamages, vertexHorizons,
                    vertexSlopes, vertexStratigraphy, barycentricWeights, relief.characteristicCellSpacingMeters,
                    relief.hasPlasticDamage, relief.hasStratigraphy, surfaceTemperatureKelvin, fallbackAlbedo,
                    relief.impactCatalog.get(), relief.impactSpatialIndex.get(), true);
                const float blendFloat = static_cast<float>(cascadeWeight);
                evaluated.elevationMeters = farEvaluated.elevationMeters +
                                            cascadeWeight * (evaluated.elevationMeters - farEvaluated.elevationMeters);
                evaluated.effectiveTemperatureKelvin =
                    glm::mix(farEvaluated.effectiveTemperatureKelvin, evaluated.effectiveTemperatureKelvin, blendFloat);
                evaluated.matteAlbedoRgb = glm::mix(farEvaluated.matteAlbedoRgb, evaluated.matteAlbedoRgb, blendFloat);
                if (cascadeWeight < 0.85) {
                    evaluated.hasOverhangGap = false;
                }
            }
            return evaluated;
        }
        return evaluateUnifiedCrustalSurfacePoint(
            *relief.grid, direction, nearestCellIndex, vertexElevations, vertexDamages, vertexHorizons, vertexSlopes,
            vertexStratigraphy, barycentricWeights, relief.characteristicCellSpacingMeters, relief.hasPlasticDamage,
            relief.hasStratigraphy, surfaceTemperatureKelvin, fallbackAlbedo, relief.impactCatalog.get(),
            relief.impactSpatialIndex.get(), !resolvedOptions.forceAuthoritativeStageB);
    }
    return evaluateUnifiedCrustalSurfacePoint(
        *relief.grid, direction, nearestCellIndex, vertexElevations, vertexDamages, vertexHorizons, vertexSlopes,
        vertexStratigraphy, barycentricWeights, relief.characteristicCellSpacingMeters, relief.hasPlasticDamage,
        relief.hasStratigraphy, surfaceTemperatureKelvin, fallbackAlbedo, relief.impactCatalog.get(),
        relief.impactSpatialIndex.get());
}

} // namespace derivean::engine::surfaceExplorer
