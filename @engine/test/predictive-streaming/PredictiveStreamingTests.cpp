// Cohesive unit & 120 m/s trajectory benchmark tests for @engine/src/predictive-streaming/ (348 lines).
#include "predictive-streaming/PredictiveStreamingTests.hpp"

#include "predictive-streaming/fn/PredictStreamingFocus.hpp"
#include "predictive-streaming/fn/ResolveSurfaceExplorerStreamingMotion.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::predictiveStreaming;

struct FlightSimulationMetrics {
    std::uint64_t totalScheduledBakes = 0U;
    std::uint64_t behindCameraBakes = 0U;
    std::uint64_t enteredTileChecks = 0U;
    std::uint64_t enteredTileHits = 0U;
    std::uint64_t forwardCorridorChecks = 0U;
    std::uint64_t forwardCorridorHits = 0U;
    double leadTimeSumSeconds = 0.0;
    std::uint64_t leadTimeSampleCount = 0U;
};

[[nodiscard]] bool doublesBitEqual(double firstValue, double secondValue) noexcept {
    return std::bit_cast<std::uint64_t>(firstValue) == std::bit_cast<std::uint64_t>(secondValue);
}

[[nodiscard]] bool verifyStationarySymmetryAndSafetyBubble() {
    PredictiveStreamingParameters parameters{};
    parameters.baseRadiusMeters = 200.0;
    parameters.safetyBubbleRadiusMeters = 40.0;
    parameters.lookaheadSeconds = 1.5;
    parameters.maximumLeadOffsetMeters = 80.0;
    parameters.stationaryViewBiasFraction = 0.0;

    const glm::dvec3 observer{120.0, 10.0, -45.0};
    const PredictiveStreamingFocus focus =
        predictStreamingFocus(observer, {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, parameters);
    const bool zeroLead = focus.leadOffsetMeters == glm::dvec3{0.0, 0.0, 0.0} && focus.focusCenterMeters == observer &&
                          !focus.directionalActive && focus.forwardSemiAxisMeters == parameters.baseRadiusMeters &&
                          focus.trailingSemiAxisMeters == parameters.baseRadiusMeters &&
                          focus.lateralSemiAxisMeters == parameters.baseRadiusMeters;

    const DirectionalStreamingPriority ahead =
        evaluateDirectionalStreamingPriority(focus, observer + glm::dvec3{120.0, 0.0, 0.0});
    const DirectionalStreamingPriority behind =
        evaluateDirectionalStreamingPriority(focus, observer + glm::dvec3{-120.0, 0.0, 0.0});
    const DirectionalStreamingPriority sideways =
        evaluateDirectionalStreamingPriority(focus, observer + glm::dvec3{0.0, 0.0, 120.0});
    const bool exactSymmetry = doublesBitEqual(ahead.priorityScore, behind.priorityScore) &&
                               doublesBitEqual(ahead.priorityScore, sideways.priorityScore) &&
                               doublesBitEqual(ahead.evictionUrgencyScore, behind.evictionUrgencyScore);

    const DirectionalStreamingPriority feet = evaluateDirectionalStreamingPriority(focus, observer);
    const DirectionalStreamingPriority safetyEdge =
        evaluateDirectionalStreamingPriority(focus, observer + glm::dvec3{-39.0, 0.0, 0.0});
    const bool safetyProtected = feet.insideSafetyBubble && feet.priorityScore == 2.0 &&
                                 feet.evictionUrgencyScore == -2.0 && safetyEdge.insideSafetyBubble &&
                                 safetyEdge.priorityScore > ahead.priorityScore &&
                                 safetyEdge.evictionUrgencyScore < ahead.evictionUrgencyScore;

    const bool passed = zeroLead && exactSymmetry && safetyProtected;
    if (!passed) {
        std::fprintf(stderr, "  [predictive-streaming] stationary symmetry/safety failed\n");
    }
    return passed;
}

[[nodiscard]] bool verifyHighSpeedAsymmetryAndEdgeClamping() {
    PredictiveStreamingParameters parameters{};
    parameters.baseRadiusMeters = 200.0;
    parameters.safetyBubbleRadiusMeters = 40.0;
    parameters.lookaheadSeconds = 1.5;
    parameters.maximumLeadOffsetMeters = 100.0;
    parameters.stationaryViewBiasFraction = 0.0;

    const glm::dvec3 observer{0.0, 0.0, 0.0};
    const PredictiveStreamingFocus fastFocus =
        predictStreamingFocus(observer, {120.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, parameters);
    const DirectionalStreamingPriority feet = evaluateDirectionalStreamingPriority(fastFocus, observer);
    const DirectionalStreamingPriority ahead = evaluateDirectionalStreamingPriority(fastFocus, {150.0, 0.0, 0.0});
    const DirectionalStreamingPriority behind = evaluateDirectionalStreamingPriority(fastFocus, {-150.0, 0.0, 0.0});

    const double forwardOverBehindPriorityRatio = ahead.priorityScore / std::max(behind.priorityScore, 1.0e-9);
    const double behindOverForwardEvictionRatio =
        behind.evictionUrgencyScore / std::max(ahead.evictionUrgencyScore, 1.0e-9);
    const bool asymmetryOk = fastFocus.directionalActive && std::abs(fastFocus.leadOffsetMeters.x - 100.0) < 1.0e-6 &&
                             feet.priorityScore == 2.0 && feet.priorityScore > ahead.priorityScore &&
                             forwardOverBehindPriorityRatio >= 2.5 && behindOverForwardEvictionRatio >= 3.0;

    // Sudden 180-degree opposite view while flying +120 m/s East: velocity must dominate with zero cancellation!
    const PredictiveStreamingFocus rearViewFocus =
        predictStreamingFocus(observer, {120.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}, parameters);
    const bool rearViewSafe = rearViewFocus.directionalActive && rearViewFocus.travelAxisUnit.x > 0.999 &&
                              std::isfinite(rearViewFocus.focusCenterMeters.x);

    // Sudden 180-degree velocity reversal + 2000 m/s spike + NaN/Inf sanitization + bitwise determinism.
    const PredictiveStreamingFocus spikeFocusFirst =
        predictStreamingFocus(observer, {-2000.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, parameters);
    const PredictiveStreamingFocus spikeFocusSecond =
        predictStreamingFocus(observer, {-2000.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, parameters);
    const double spikeLeadLength = glm::length(spikeFocusFirst.leadOffsetMeters);
    const bool spikeSafeAndDeterministic =
        std::isfinite(spikeLeadLength) && spikeLeadLength <= parameters.maximumLeadOffsetMeters + 1.0e-9 &&
        spikeFocusFirst.travelAxisUnit.x < -0.999 &&
        doublesBitEqual(spikeFocusFirst.leadOffsetMeters.x, spikeFocusSecond.leadOffsetMeters.x) &&
        doublesBitEqual(spikeFocusFirst.forwardSemiAxisMeters, spikeFocusSecond.forwardSemiAxisMeters);

    const double quietNan = std::numeric_limits<double>::quiet_NaN();
    const double positiveInfinity = std::numeric_limits<double>::infinity();
    const PredictiveStreamingFocus nanFocus =
        predictStreamingFocus({quietNan, 0.0, positiveInfinity}, {positiveInfinity, quietNan, -positiveInfinity},
                              {quietNan, quietNan, quietNan}, parameters);
    const DirectionalStreamingPriority nanPriority =
        evaluateDirectionalStreamingPriority(nanFocus, {quietNan, positiveInfinity, 0.0});
    const bool nanSafe = std::isfinite(nanFocus.focusCenterMeters.x) && std::isfinite(nanFocus.focusCenterMeters.z) &&
                         std::isfinite(nanFocus.forwardSemiAxisMeters) && std::isfinite(nanPriority.priorityScore) &&
                         std::isfinite(nanPriority.evictionUrgencyScore);

    // Verify SurfaceExplorer motion extraction helper produces expected horizontal flight velocity & forward unit.
    surfaceExplorer::SurfaceExplorer explorer{};
    explorer.flying = true;
    explorer.yawRadians = 0.5 * 3.14159265358979323846;
    explorer.pitchRadians = 0.0;
    explorer.lastObservedFlightVelocityMetersPerSecond = {120.0, 0.0};
    const PredictiveStreamingMotion resolvedMotion = resolveSurfaceExplorerStreamingMotion(explorer);
    const bool motionHelperOk = resolvedMotion.hasForwardDirection &&
                                std::abs(resolvedMotion.velocityMetersPerSecond.x - 120.0) < 1.0e-6 &&
                                resolvedMotion.forwardDirectionUnit.x > 0.999;

    const bool passed = asymmetryOk && rearViewSafe && spikeSafeAndDeterministic && nanSafe && motionHelperOk;
    std::printf(
        "  [predictive-streaming] 120m/s forward/behind priorityRatio=%.2fx evictionRatio=%.2fx spikeLead=%.1fm "
        "pass=%d\n",
        forwardOverBehindPriorityRatio, behindOverForwardEvictionRatio, spikeLeadLength, passed ? 1 : 0);
    return passed;
}

[[nodiscard]] FlightSimulationMetrics simulateHighSpeedFlightStreaming(bool usePredictiveEllipsoid) {
    constexpr double tileSizeMeters = 64.0;
    constexpr double baseRadiusMeters = 512.0;
    constexpr double safetyBubbleRadiusMeters = 96.0;
    constexpr std::uint32_t tileCacheCapacity = 96U;
    constexpr std::uint32_t bakesPerFrameBudget = 4U;
    constexpr std::uint32_t asyncLatencyFrames = 2U;
    constexpr std::uint32_t totalFrames = 300U;
    constexpr double frameDeltaSeconds = 1.0 / 60.0;
    constexpr double cruiseSpeedMetersPerSecond = 120.0;

    struct TileSlotState {
        std::uint32_t readyFrame = 0U;
        std::uint32_t lastUsedFrame = 0U;
        bool enteredCounted = false;
    };

    using TileKey = std::pair<std::int32_t, std::int32_t>;
    std::map<TileKey, TileSlotState> residentAndInFlightTiles;

    PredictiveStreamingParameters parameters{};
    parameters.baseRadiusMeters = baseRadiusMeters;
    parameters.safetyBubbleRadiusMeters = safetyBubbleRadiusMeters;
    if (usePredictiveEllipsoid) {
        parameters.lookaheadSeconds = 2.0;
        parameters.maximumLeadOffsetMeters = 256.0;
        parameters.forwardElongationMultiplier = predictiveStreamingDefaultForwardElongationMultiplier;
        parameters.trailingShrinkMultiplier = predictiveStreamingDefaultTrailingShrinkMultiplier;
        parameters.lateralScaleMultiplier = predictiveStreamingDefaultLateralScaleMultiplier;
    } else {
        parameters.lookaheadSeconds = 0.0;
        parameters.maximumLeadOffsetMeters = 0.0;
        parameters.forwardElongationMultiplier = 1.0;
        parameters.trailingShrinkMultiplier = 1.0;
        parameters.lateralScaleMultiplier = 1.0;
    }

    glm::dvec2 observerPosition{0.0, 0.0};
    FlightSimulationMetrics metrics{};

    for (std::uint32_t frameIndex = 0U; frameIndex < totalFrames; ++frameIndex) {
        const double headingRadians = 0.35 + 0.12 * std::sin(static_cast<double>(frameIndex) * 0.02);
        const glm::dvec2 forwardUnit{std::cos(headingRadians), std::sin(headingRadians)};
        const glm::dvec2 velocityMetersPerSecond = forwardUnit * cruiseSpeedMetersPerSecond;
        observerPosition += velocityMetersPerSecond * frameDeltaSeconds;

        const PredictiveStreamingFocus focus =
            predictStreamingFocusHorizontal(observerPosition, velocityMetersPerSecond, forwardUnit, parameters);

        const auto tileKeyAt = [&](glm::dvec2 positionMeters) noexcept -> TileKey {
            return {
                static_cast<std::int32_t>(std::floor(positionMeters.x / tileSizeMeters)),
                static_cast<std::int32_t>(std::floor(positionMeters.y / tileSizeMeters)),
            };
        };

        // Measure residency after 30-frame warmup (0.5 s) under continuous 120 m/s cruise.
        if (frameIndex >= 30U) {
            const TileKey feetTile = tileKeyAt(observerPosition);
            ++metrics.enteredTileChecks;
            if (auto iterator = residentAndInFlightTiles.find(feetTile);
                iterator != residentAndInFlightTiles.end() && iterator->second.readyFrame <= frameIndex) {
                ++metrics.enteredTileHits;
                if (!iterator->second.enteredCounted) {
                    iterator->second.enteredCounted = true;
                    metrics.leadTimeSumSeconds +=
                        static_cast<double>(frameIndex - iterator->second.readyFrame) * frameDeltaSeconds;
                    ++metrics.leadTimeSampleCount;
                }
            }
            for (int probeStep = 1; probeStep <= 6; ++probeStep) {
                const glm::dvec2 aheadPoint = observerPosition + forwardUnit * (static_cast<double>(probeStep) * 64.0);
                const TileKey aheadTile = tileKeyAt(aheadPoint);
                ++metrics.forwardCorridorChecks;
                if (auto iterator = residentAndInFlightTiles.find(aheadTile);
                    iterator != residentAndInFlightTiles.end() && iterator->second.readyFrame <= frameIndex) {
                    ++metrics.forwardCorridorHits;
                }
            }
        }

        const std::int32_t scanRadiusTiles = 15;
        const TileKey centerTile = tileKeyAt(observerPosition);

        struct CandidateTile {
            TileKey key{};
            double priorityScore = 0.0;
            bool behindCamera = false;
        };

        std::vector<CandidateTile> missingCandidates;
        for (std::int32_t offsetY = -scanRadiusTiles; offsetY <= scanRadiusTiles; ++offsetY) {
            for (std::int32_t offsetX = -scanRadiusTiles; offsetX <= scanRadiusTiles; ++offsetX) {
                const TileKey key{centerTile.first + offsetX, centerTile.second + offsetY};
                const glm::dvec2 tileCenter{(static_cast<double>(key.first) + 0.5) * tileSizeMeters,
                                            (static_cast<double>(key.second) + 0.5) * tileSizeMeters};
                const DirectionalStreamingPriority evaluated =
                    evaluateDirectionalStreamingPriorityHorizontal(focus, tileCenter);
                if (!evaluated.insideSafetyBubble && !evaluated.insidePredictiveEllipsoid) {
                    continue;
                }
                if (auto iterator = residentAndInFlightTiles.find(key); iterator != residentAndInFlightTiles.end()) {
                    iterator->second.lastUsedFrame = frameIndex;
                    continue;
                }
                const double forwardDot = glm::dot(tileCenter - observerPosition, forwardUnit);
                missingCandidates.push_back(CandidateTile{
                    .key = key,
                    .priorityScore = evaluated.priorityScore,
                    .behindCamera = forwardDot < 0.0,
                });
            }
        }

        std::sort(missingCandidates.begin(), missingCandidates.end(),
                  [](const CandidateTile& firstTile, const CandidateTile& secondTile) noexcept {
                      if (std::abs(firstTile.priorityScore - secondTile.priorityScore) > 1.0e-12) {
                          return firstTile.priorityScore > secondTile.priorityScore;
                      }
                      return firstTile.key < secondTile.key;
                  });

        const std::size_t bakeCount =
            std::min<std::size_t>(missingCandidates.size(), static_cast<std::size_t>(bakesPerFrameBudget));
        for (std::size_t index = 0U; index < bakeCount; ++index) {
            while (residentAndInFlightTiles.size() >= tileCacheCapacity) {
                auto victimIterator = residentAndInFlightTiles.begin();
                double worstEvictionUrgency = -std::numeric_limits<double>::infinity();
                for (auto iterator = residentAndInFlightTiles.begin(); iterator != residentAndInFlightTiles.end();
                     ++iterator) {
                    const glm::dvec2 tileCenter{(static_cast<double>(iterator->first.first) + 0.5) * tileSizeMeters,
                                                (static_cast<double>(iterator->first.second) + 0.5) * tileSizeMeters};
                    const double urgency =
                        evaluateDirectionalStreamingPriorityHorizontal(focus, tileCenter).evictionUrgencyScore;
                    if (urgency > worstEvictionUrgency) {
                        worstEvictionUrgency = urgency;
                        victimIterator = iterator;
                    }
                }
                residentAndInFlightTiles.erase(victimIterator);
            }
            const CandidateTile& chosen = missingCandidates[index];
            residentAndInFlightTiles.emplace(chosen.key, TileSlotState{.readyFrame = frameIndex + asyncLatencyFrames,
                                                                       .lastUsedFrame = frameIndex,
                                                                       .enteredCounted = false});
            ++metrics.totalScheduledBakes;
            if (chosen.behindCamera) {
                ++metrics.behindCameraBakes;
            }
        }
    }

    return metrics;
}

[[nodiscard]] bool verifyFlightTrajectoryComparisonBenchmark() {
    const FlightSimulationMetrics symmetric = simulateHighSpeedFlightStreaming(false);
    const FlightSimulationMetrics predictive = simulateHighSpeedFlightStreaming(true);

    const double symmetricFeetHitPercent =
        100.0 * static_cast<double>(symmetric.enteredTileHits) / std::max<double>(symmetric.enteredTileChecks, 1.0);
    const double predictiveFeetHitPercent =
        100.0 * static_cast<double>(predictive.enteredTileHits) / std::max<double>(predictive.enteredTileChecks, 1.0);
    const double symmetricForwardHitPercent = 100.0 * static_cast<double>(symmetric.forwardCorridorHits) /
                                              std::max<double>(symmetric.forwardCorridorChecks, 1.0);
    const double predictiveForwardHitPercent = 100.0 * static_cast<double>(predictive.forwardCorridorHits) /
                                               std::max<double>(predictive.forwardCorridorChecks, 1.0);
    const double symmetricBehindWastePercent =
        100.0 * static_cast<double>(symmetric.behindCameraBakes) / std::max<double>(symmetric.totalScheduledBakes, 1.0);
    const double predictiveBehindWastePercent = 100.0 * static_cast<double>(predictive.behindCameraBakes) /
                                                std::max<double>(predictive.totalScheduledBakes, 1.0);
    const double symmetricMeanLeadSeconds =
        symmetric.leadTimeSumSeconds / std::max<double>(symmetric.leadTimeSampleCount, 1.0);
    const double predictiveMeanLeadSeconds =
        predictive.leadTimeSumSeconds / std::max<double>(predictive.leadTimeSampleCount, 1.0);

    const bool passed = predictiveFeetHitPercent >= 99.0 && predictiveForwardHitPercent > symmetricForwardHitPercent &&
                        predictiveBehindWastePercent < 25.0 &&
                        predictiveBehindWastePercent < symmetricBehindWastePercent * 0.5 &&
                        predictiveMeanLeadSeconds > symmetricMeanLeadSeconds;

    std::printf(
        "  [predictive-streaming] 120m/s-flight | symmetric: feetHit=%.1f%% fwd384mHit=%.1f%% behindWaste=%.1f%% "
        "lead=%.2fs | predictive: feetHit=%.1f%% fwd384mHit=%.1f%% behindWaste=%.1f%% lead=%.2fs | pass=%d\n",
        symmetricFeetHitPercent, symmetricForwardHitPercent, symmetricBehindWastePercent, symmetricMeanLeadSeconds,
        predictiveFeetHitPercent, predictiveForwardHitPercent, predictiveBehindWastePercent, predictiveMeanLeadSeconds,
        passed ? 1 : 0);
    return passed;
}

} // namespace

bool checkPredictiveStreaming() {
    const bool stationaryOk = verifyStationarySymmetryAndSafetyBubble();
    const bool asymmetryOk = verifyHighSpeedAsymmetryAndEdgeClamping();
    const bool trajectoryOk = verifyFlightTrajectoryComparisonBenchmark();
    return stationaryOk && asymmetryOk && trajectoryOk;
}

} // namespace derivean::engine::test
