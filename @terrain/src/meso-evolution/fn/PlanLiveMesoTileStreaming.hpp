#pragma once

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/schema/PlanetaryMesoTileKey.hpp"
#include "predictive-streaming/fn/PredictStreamingFocus.hpp"
#include "predictive-streaming/schema/PredictiveStreamingFocus.hpp"
#include "predictive-streaming/schema/PredictiveStreamingMotion.hpp"
#include "predictive-streaming/schema/PredictiveStreamingParameters.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <limits>
#include <span>

namespace derivean::terrain::meso_evolution {

// Velocity- and view-predictive 2x2 Meso window plan with observer-tile residency guarantee.
struct LiveMesoTileWindowPlan {
    std::int32_t splitEastIndex = 0;
    std::int32_t splitSouthIndex = 0;
    std::int32_t observerTileEastIndex = 0;
    std::int32_t observerTileSouthIndex = 0;
    std::array<PlanetaryMesoTileKey, liveMesoTileSlotCount> desiredKeys{};
    engine::predictiveStreaming::PredictiveStreamingFocus splitFocus{};
    engine::predictiveStreaming::PredictiveStreamingFocus priorityFocus{};
};

[[nodiscard]] inline LiveMesoTileWindowPlan planLiveMesoTileWindow(
    glm::dvec2 observerChartMeters, const engine::predictiveStreaming::PredictiveStreamingMotion& streamingMotion,
    std::uint64_t planetSeed, std::uint64_t sourceMatterRevision, std::uint64_t chartFrameHash) noexcept {
    const double innerSpanMeters = static_cast<double>(liveMesoTileInnerSpanMeters);
    const auto observerTileEast = static_cast<std::int32_t>(std::floor(observerChartMeters.x / innerSpanMeters));
    const auto observerTileSouth = static_cast<std::int32_t>(std::floor(observerChartMeters.y / innerSpanMeters));

    const glm::dvec2 horizontalVelocity{streamingMotion.velocityMetersPerSecond.x,
                                        streamingMotion.velocityMetersPerSecond.z};
    const glm::dvec2 horizontalForward =
        streamingMotion.hasForwardDirection
            ? glm::dvec2{streamingMotion.forwardDirectionUnit.x, streamingMotion.forwardDirectionUnit.z}
            : glm::dvec2{0.0, 0.0};

    // Keep stationary split 100% symmetric (zero camera-turn thrashing) while shifting fast-flight 2x2 split up to
    // 2,500 m ahead along travel velocity — strictly preserving >= 2,500 m rear coverage (> 2.4x the 1,024 m fade).
    engine::predictiveStreaming::PredictiveStreamingParameters splitParameters{};
    splitParameters.baseRadiusMeters = innerSpanMeters;
    splitParameters.safetyBubbleRadiusMeters = 0.25 * innerSpanMeters;
    splitParameters.lookaheadSeconds = 20.0;
    splitParameters.maximumLeadOffsetMeters = 0.25 * innerSpanMeters;
    splitParameters.stationaryViewBiasFraction = 0.0;

    const engine::predictiveStreaming::PredictiveStreamingFocus splitFocus =
        engine::predictiveStreaming::predictStreamingFocusHorizontal(observerChartMeters, horizontalVelocity,
                                                                     horizontalForward, splitParameters);

    const auto rawSplitEast = static_cast<std::int32_t>(std::llround(splitFocus.focusCenterMeters.x / innerSpanMeters));
    const auto rawSplitSouth =
        static_cast<std::int32_t>(std::llround(splitFocus.focusCenterMeters.z / innerSpanMeters));
    const std::int32_t splitEast = std::clamp(rawSplitEast, observerTileEast, observerTileEast + 1);
    const std::int32_t splitSouth = std::clamp(rawSplitSouth, observerTileSouth, observerTileSouth + 1);

    engine::predictiveStreaming::PredictiveStreamingParameters priorityParameters = splitParameters;
    priorityParameters.stationaryViewBiasFraction = streamingMotion.hasForwardDirection ? 0.15 : 0.0;
    const engine::predictiveStreaming::PredictiveStreamingFocus priorityFocus =
        engine::predictiveStreaming::predictStreamingFocusHorizontal(observerChartMeters, horizontalVelocity,
                                                                     horizontalForward, priorityParameters);

    return LiveMesoTileWindowPlan{
        .splitEastIndex = splitEast,
        .splitSouthIndex = splitSouth,
        .observerTileEastIndex = observerTileEast,
        .observerTileSouthIndex = observerTileSouth,
        .desiredKeys = {{
            {splitEast - 1, splitSouth - 1, planetSeed, sourceMatterRevision, chartFrameHash}, // NW
            {splitEast, splitSouth - 1, planetSeed, sourceMatterRevision, chartFrameHash},     // NE
            {splitEast - 1, splitSouth, planetSeed, sourceMatterRevision, chartFrameHash},     // SW
            {splitEast, splitSouth, planetSeed, sourceMatterRevision, chartFrameHash},         // SE
        }},
        .splitFocus = splitFocus,
        .priorityFocus = priorityFocus,
    };
}

inline void sortMissingMesoQuadrantsByPredictivePriority(std::span<std::uint32_t> missingQuadrants,
                                                         const LiveMesoTileWindowPlan& windowPlan) noexcept {
    const auto isObserverQuadrant = [&](std::uint32_t quadrantIndex) noexcept {
        const PlanetaryMesoTileKey& tileKey = windowPlan.desiredKeys[quadrantIndex];
        return tileKey.tileEastIndex == windowPlan.observerTileEastIndex &&
               tileKey.tileSouthIndex == windowPlan.observerTileSouthIndex;
    };
    const auto evaluateQuadrantPriorityScore = [&](std::uint32_t quadrantIndex) noexcept -> double {
        const PlanetaryMesoTileKey& tileKey = windowPlan.desiredKeys[quadrantIndex];
        const glm::dvec2 tileCenterMeters =
            computePlanetaryMesoTileCenterChartMeters(tileKey.tileEastIndex, tileKey.tileSouthIndex);
        return engine::predictiveStreaming::evaluateDirectionalStreamingPriorityHorizontal(windowPlan.priorityFocus,
                                                                                           tileCenterMeters)
            .priorityScore;
    };
    std::sort(missingQuadrants.begin(), missingQuadrants.end(),
              [&](std::uint32_t firstQuadrant, std::uint32_t secondQuadrant) noexcept {
                  const bool firstIsObserver = isObserverQuadrant(firstQuadrant);
                  const bool secondIsObserver = isObserverQuadrant(secondQuadrant);
                  if (firstIsObserver != secondIsObserver) {
                      return firstIsObserver;
                  }
                  const double firstScore = evaluateQuadrantPriorityScore(firstQuadrant);
                  const double secondScore = evaluateQuadrantPriorityScore(secondQuadrant);
                  if (std::abs(firstScore - secondScore) > 1.0e-12) {
                      return firstScore > secondScore;
                  }
                  return firstQuadrant < secondQuadrant;
              });
}

[[nodiscard]] inline std::uint32_t selectPredictiveMesoEvictionSlot(std::span<const PlanetaryMesoTileKey> slotKeys,
                                                                    std::span<const bool> slotValidFlags,
                                                                    std::span<const std::uint64_t> slotLastUsedFrames,
                                                                    const LiveMesoTileWindowPlan& windowPlan) noexcept {
    const auto slotCount =
        static_cast<std::uint32_t>(std::min({slotKeys.size(), slotValidFlags.size(), slotLastUsedFrames.size()}));
    for (std::uint32_t slotIndex = 0U; slotIndex < slotCount; ++slotIndex) {
        if (!slotValidFlags[slotIndex]) {
            return slotIndex;
        }
    }

    std::uint32_t victimSlot = 0U;
    bool foundVictim = false;
    double highestEvictionUrgency = -std::numeric_limits<double>::infinity();
    std::uint64_t oldestFrameForTie = std::numeric_limits<std::uint64_t>::max();
    for (std::uint32_t slotIndex = 0U; slotIndex < slotCount; ++slotIndex) {
        const bool neededNow = std::any_of(windowPlan.desiredKeys.begin(), windowPlan.desiredKeys.end(),
                                           [&](const PlanetaryMesoTileKey& key) {
                                               return slotKeys[slotIndex] == key;
                                           });
        if (neededNow) {
            continue;
        }
        const glm::dvec2 slotCenterMeters = computePlanetaryMesoTileCenterChartMeters(
            slotKeys[slotIndex].tileEastIndex, slotKeys[slotIndex].tileSouthIndex);
        const double evictionUrgency = engine::predictiveStreaming::evaluateDirectionalStreamingPriorityHorizontal(
                                           windowPlan.priorityFocus, slotCenterMeters)
                                           .evictionUrgencyScore;
        const bool strictlyMoreUrgent = !foundVictim || (evictionUrgency > highestEvictionUrgency + 1.0e-6);
        const bool tiedUrgencyOlderFrame = foundVictim &&
                                           std::abs(evictionUrgency - highestEvictionUrgency) <= 1.0e-6 &&
                                           slotLastUsedFrames[slotIndex] < oldestFrameForTie;
        if (strictlyMoreUrgent || tiedUrgencyOlderFrame) {
            foundVictim = true;
            highestEvictionUrgency = evictionUrgency;
            oldestFrameForTie = slotLastUsedFrames[slotIndex];
            victimSlot = slotIndex;
        }
    }
    return victimSlot;
}

} // namespace derivean::terrain::meso_evolution
