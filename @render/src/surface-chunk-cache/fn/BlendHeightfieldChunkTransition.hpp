#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkGeologicalStructure.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkMagmaCrust.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace derivean::render::world {

inline constexpr double heightfieldTemporalTransitionDurationSeconds = 0.35;
inline constexpr double heightfieldTemporalTransitionMinimumElevationMeters = 0.05;
// Conservative 1080p / 62 deg vertical FOV pixel angle (~0.001 rad/px) multiplied by a 0.75 px threshold.
inline constexpr double heightfieldTemporalTransitionMinimumAngularDeltaRadians = 0.00075;
inline constexpr double heightfieldTemporalTransitionConnectedEpsilonMeters = 1.0e-4;

struct HeightfieldElevationTransitionDelta {
    double maximumElevationDifferenceMeters = 0.0;
    double maximumElevationMeters = -std::numeric_limits<double>::infinity();
};

// C2 smoothstep-ramped constant-velocity profile (20% ease-in, 60% plateau, 20% ease-out): preserves zero start/end
// velocity and acceleration while capping peak slope at 1.25x linear (vs 1.5x for cubic smoothstep) so 60 FPS
// single-frame transitions remain smooth over the 0.35 s duration.
[[nodiscard]] inline float evaluateTemporalTransitionWeight(double displayTimeSeconds, double startTimeSeconds,
                                                            double durationSeconds) noexcept {
    if (!(durationSeconds > 0.0)) {
        return 1.0f;
    }
    const double fraction = std::clamp((displayTimeSeconds - startTimeSeconds) / durationSeconds, 0.0, 1.0);
    constexpr double rampFraction = 0.20;
    constexpr double plateauScale = 1.0 / (1.0 - rampFraction);
    if (fraction < rampFraction) {
        const double localFraction = fraction / rampFraction;
        const double cubed = localFraction * localFraction * localFraction;
        return static_cast<float>(plateauScale * rampFraction * cubed * (1.0 - 0.5 * localFraction));
    }
    if (fraction > 1.0 - rampFraction) {
        const double localFraction = (1.0 - fraction) / rampFraction;
        const double cubed = localFraction * localFraction * localFraction;
        return static_cast<float>(1.0 - plateauScale * rampFraction * cubed * (1.0 - 0.5 * localFraction));
    }
    return static_cast<float>((fraction - 0.5 * rampFraction) * plateauScale);
}

[[nodiscard]] inline bool canMorphHeightfieldChunkReplacement(
    const CachedSurfaceChunkGeometry& existingEntry, const CachedSurfaceChunkGeometry& replacementEntry) noexcept {
    return existingEntry.roofKind == SurfaceChunkRoofKind::Heightfield &&
           replacementEntry.roofKind == SurfaceChunkRoofKind::Heightfield &&
           existingEntry.heightfieldRoofWords.size() == heightfieldSurfaceChunkDrawWords &&
           replacementEntry.heightfieldRoofWords.size() == heightfieldSurfaceChunkDrawWords &&
           existingEntry.heightfieldRoofWords[0U] == replacementEntry.heightfieldRoofWords[0U];
}

[[nodiscard]] inline HeightfieldElevationTransitionDelta measureHeightfieldElevationTransition(
    std::span<const glm::vec4> sourceWords, std::span<const glm::vec4> targetWords) noexcept {
    HeightfieldElevationTransitionDelta delta{};
    constexpr std::size_t primaryElevationBaseWord = 2U;
    for (std::size_t wordOffset = 0U; wordOffset < heightfieldPaddedElevationWords; ++wordOffset) {
        const glm::vec4 source = sourceWords[primaryElevationBaseWord + wordOffset];
        const glm::vec4 target = targetWords[primaryElevationBaseWord + wordOffset];
        for (glm::length_t lane = 0; lane < 4; ++lane) {
            delta.maximumElevationDifferenceMeters = std::max(
                delta.maximumElevationDifferenceMeters, static_cast<double>(std::abs(target[lane] - source[lane])));
            delta.maximumElevationMeters =
                std::max(delta.maximumElevationMeters, static_cast<double>(std::max(source[lane], target[lane])));
        }
    }
    return delta;
}

[[nodiscard]] inline double computeConservativeChunkCameraDistanceMeters(
    glm::vec4 chunk, double chunkMaximumElevationMeters, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    double planetRadiusMeters) noexcept {
    const double west = static_cast<double>(chunk.x);
    const double north = static_cast<double>(chunk.y);
    const double edge = static_cast<double>(chunk.z);
    const glm::dvec2 closestChart{std::clamp(explorer.chartMeters.x, west, west + edge),
                                  std::clamp(explorer.chartMeters.y, north, north + edge)};
    const double horizontalDistanceMeters =
        glm::length(engine::surfaceExplorer::projectSurfaceChart(closestChart, planetRadiusMeters) -
                    engine::surfaceExplorer::projectSurfaceChart(explorer.chartMeters, planetRadiusMeters));
    const double verticalDistanceMeters =
        engine::surfaceExplorer::hasActiveAbsoluteFlightElevation(explorer) &&
                std::isfinite(chunkMaximumElevationMeters)
            ? std::max(0.0, explorer.absoluteFlightElevationMeters - chunkMaximumElevationMeters)
            : 0.0;
    return std::max(std::hypot(horizontalDistanceMeters, verticalDistanceMeters), 1.0);
}

[[nodiscard]] inline bool surfaceChunkRectanglesTouchOrOverlap(glm::vec4 firstChunk, glm::vec4 secondChunk) noexcept {
    const double firstWest = static_cast<double>(firstChunk.x);
    const double firstNorth = static_cast<double>(firstChunk.y);
    const double firstEdge = static_cast<double>(firstChunk.z);
    const double secondWest = static_cast<double>(secondChunk.x);
    const double secondNorth = static_cast<double>(secondChunk.y);
    const double secondEdge = static_cast<double>(secondChunk.z);
    return firstWest <= secondWest + secondEdge && secondWest <= firstWest + firstEdge &&
           firstNorth <= secondNorth + secondEdge && secondNorth <= firstNorth + firstEdge;
}

inline void blendHeightfieldRoofWords(std::span<const glm::vec4> sourceWords, std::span<const glm::vec4> targetWords,
                                      float blendWeight, std::vector<glm::vec4>& destinationWords) {
    destinationWords.resize(targetWords.size());
    if (blendWeight <= 0.0f) {
        std::copy(sourceWords.begin(), sourceWords.end(), destinationWords.begin());
        return;
    }
    if (blendWeight >= 1.0f) {
        std::copy(targetWords.begin(), targetWords.end(), destinationWords.begin());
        return;
    }
    destinationWords[0U] = targetWords[0U];
    destinationWords[1U] = blendPackedGeologicalStructureWords(sourceWords[1U], targetWords[1U], blendWeight);
    constexpr std::size_t vertexCount = heightfieldVerticesPerSide * heightfieldVerticesPerSide;
    constexpr std::size_t stageBaseWord = 2U;
    constexpr std::size_t temperatureBaseWord = stageBaseWord + heightfieldPaddedElevationWords;
    constexpr std::size_t albedoBaseWord = temperatureBaseWord + heightfieldVertexAttributeWords;
    for (std::size_t wordOffset = 0U; wordOffset < heightfieldPaddedElevationWords; ++wordOffset) {
        const glm::vec4 source = sourceWords[stageBaseWord + wordOffset];
        destinationWords[stageBaseWord + wordOffset] =
            source + blendWeight * (targetWords[stageBaseWord + wordOffset] - source);
    }
    for (std::size_t wordOffset = 0U; wordOffset < heightfieldVertexAttributeWords; ++wordOffset) {
        const glm::vec4 source = sourceWords[temperatureBaseWord + wordOffset];
        const glm::vec4 target = targetWords[temperatureBaseWord + wordOffset];
        if (source == target) {
            destinationWords[temperatureBaseWord + wordOffset] = source;
            continue;
        }
        glm::vec4 blended{0.0f};
        for (glm::length_t lane = 0; lane < 4; ++lane) {
            const std::size_t scalarIndex = wordOffset * 4U + static_cast<std::size_t>(lane);
            if (scalarIndex >= vertexCount) {
                blended[lane] = blendWeight >= 0.5f ? target[lane] : source[lane];
                continue;
            }
            blended[lane] = blendPackedSurfaceTemperatureAndAttributes(source[lane], target[lane], blendWeight);
        }
        destinationWords[temperatureBaseWord + wordOffset] = blended;
    }
    for (std::size_t wordOffset = 0U; wordOffset < heightfieldVertexAttributeWords; ++wordOffset) {
        const glm::vec4 source = sourceWords[albedoBaseWord + wordOffset];
        const glm::vec4 target = targetWords[albedoBaseWord + wordOffset];
        if (source == target) {
            destinationWords[albedoBaseWord + wordOffset] = source;
            continue;
        }
        glm::vec4 blended{0.0f};
        for (glm::length_t lane = 0; lane < 4; ++lane) {
            const std::size_t scalarIndex = wordOffset * 4U + static_cast<std::size_t>(lane);
            if (scalarIndex >= vertexCount) {
                blended[lane] =
                    scalarIndex == surfaceChunkMagmaCrustAlbedoSlot
                        ? blendPackedSurfaceChunkMagmaCrustHeaderWord(source[lane], target[lane], blendWeight)
                        : (blendWeight >= 0.5f ? target[lane] : source[lane]);
                continue;
            }
            if (source[lane] == target[lane]) {
                blended[lane] = source[lane];
            } else {
                const glm::vec3 sourceLinearAlbedo = unpackSurfaceMatteAlbedoFromSafeFloat(source[lane]);
                const glm::vec3 targetLinearAlbedo = unpackSurfaceMatteAlbedoFromSafeFloat(target[lane]);
                const float sourceWaterFraction = unpackSurfaceLiquidWaterFractionFromSafeFloat(source[lane]);
                const float targetWaterFraction = unpackSurfaceLiquidWaterFractionFromSafeFloat(target[lane]);
                const float sourceSnowIceCover = unpackSurfaceSnowIceCoverFromSafeFloat(source[lane]);
                const float targetSnowIceCover = unpackSurfaceSnowIceCoverFromSafeFloat(target[lane]);
                blended[lane] = packSurfaceMatteAlbedoToSafeFloat(
                    sourceLinearAlbedo + blendWeight * (targetLinearAlbedo - sourceLinearAlbedo),
                    sourceWaterFraction + blendWeight * (targetWaterFraction - sourceWaterFraction),
                    sourceSnowIceCover + blendWeight * (targetSnowIceCover - sourceSnowIceCover));
            }
        }
        destinationWords[albedoBaseWord + wordOffset] = blended;
    }
}

inline void updateSurfaceChunkEstimatedBytesWithTransition(CachedSurfaceChunkGeometry& entry) noexcept {
    updateEstimatedSurfaceChunkBytes(entry);
    entry.estimatedBytes +=
        (entry.transitionSourceHeightfieldWords.capacity() + entry.transitionTargetHeightfieldWords.capacity()) *
        sizeof(glm::vec4);
}

inline void finishHeightfieldChunkTransitionToTarget(CachedSurfaceChunkGeometry& entry,
                                                     double displayTimeSeconds) noexcept {
    entry.heightfieldRoofWords = std::move(entry.transitionTargetHeightfieldWords);
    entry.transitionSourceHeightfieldWords.clear();
    entry.transitionSourceHeightfieldWords.shrink_to_fit();
    entry.transitionTargetHeightfieldWords.clear();
    entry.transitionTargetHeightfieldWords.shrink_to_fit();
    entry.transitionStartTimeSeconds = 0.0;
    entry.transitionDurationSeconds = 0.0;
    entry.lastTransitionDisplayTimeSeconds = displayTimeSeconds;
    entry.transitionActive = false;
}

[[nodiscard]] inline bool advanceHeightfieldChunkTransition(CachedSurfaceChunkGeometry& entry,
                                                            double displayTimeSeconds) {
    if (!entry.transitionActive || displayTimeSeconds <= entry.lastTransitionDisplayTimeSeconds) {
        return false;
    }
    const double elapsedSeconds = displayTimeSeconds - entry.transitionStartTimeSeconds;
    if (!(entry.transitionDurationSeconds > 0.0) || elapsedSeconds >= entry.transitionDurationSeconds) {
        finishHeightfieldChunkTransitionToTarget(entry, displayTimeSeconds);
        return true;
    }
    const float blendWeight = evaluateTemporalTransitionWeight(displayTimeSeconds, entry.transitionStartTimeSeconds,
                                                               entry.transitionDurationSeconds);
    blendHeightfieldRoofWords(entry.transitionSourceHeightfieldWords, entry.transitionTargetHeightfieldWords,
                              blendWeight, entry.heightfieldRoofWords);
    entry.lastTransitionDisplayTimeSeconds = displayTimeSeconds;
    return true;
}

} // namespace derivean::render::world
