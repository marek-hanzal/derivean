#include "predictive-streaming/fn/PredictStreamingFocus.hpp"

#include "predictive-streaming/constant/PredictiveStreamingConstants.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::predictiveStreaming {
namespace {

[[nodiscard]] double sanitizeFiniteScalar(double value, double fallbackValue) noexcept {
    return std::isfinite(value) ? value : fallbackValue;
}

[[nodiscard]] glm::dvec3 sanitizeFiniteVector(glm::dvec3 vector) noexcept {
    return {
        sanitizeFiniteScalar(vector.x, 0.0),
        sanitizeFiniteScalar(vector.y, 0.0),
        sanitizeFiniteScalar(vector.z, 0.0),
    };
}

[[nodiscard]] glm::dvec3 clampVectorComponents(glm::dvec3 vector, double maximumMagnitude) noexcept {
    return {
        std::clamp(vector.x, -maximumMagnitude, maximumMagnitude),
        std::clamp(vector.y, -maximumMagnitude, maximumMagnitude),
        std::clamp(vector.z, -maximumMagnitude, maximumMagnitude),
    };
}

[[nodiscard]] bool tryNormalizeVector(glm::dvec3 vector, glm::dvec3& unitVectorOut) noexcept {
    const double squaredLength = glm::dot(vector, vector);
    if (!std::isfinite(squaredLength) ||
        squaredLength <= predictiveStreamingDirectionEpsilon * predictiveStreamingDirectionEpsilon) {
        return false;
    }
    const double inverseLength = 1.0 / std::sqrt(squaredLength);
    if (!std::isfinite(inverseLength)) {
        return false;
    }
    unitVectorOut = vector * inverseLength;
    return true;
}

[[nodiscard]] double evaluateSmoothStep(double lowerEdge, double upperEdge, double value) noexcept {
    const double span = upperEdge - lowerEdge;
    if (span <= 0.0) {
        return value >= upperEdge ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - lowerEdge) / span, 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

} // namespace

PredictiveStreamingFocus predictStreamingFocus(glm::dvec3 observerPositionMeters,
                                               glm::dvec3 observerVelocityMetersPerSecond,
                                               glm::dvec3 observerForwardDirection,
                                               const PredictiveStreamingParameters& parameters) noexcept {
    const glm::dvec3 safeObserverPosition = sanitizeFiniteVector(observerPositionMeters);
    const glm::dvec3 safeVelocity = clampVectorComponents(sanitizeFiniteVector(observerVelocityMetersPerSecond),
                                                          predictiveStreamingMaximumSanitizedSpeedMetersPerSecond);
    const glm::dvec3 safeForward = clampVectorComponents(sanitizeFiniteVector(observerForwardDirection), 1.0e6);

    const double baseRadiusMeters =
        std::max(sanitizeFiniteScalar(parameters.baseRadiusMeters, 100.0), predictiveStreamingMinimumRadiusMeters);
    const double safetyBubbleRadiusMeters =
        std::clamp(sanitizeFiniteScalar(parameters.safetyBubbleRadiusMeters, 0.0), 0.0, baseRadiusMeters);
    const double maximumPermittedLeadMeters = std::max(0.0, baseRadiusMeters - safetyBubbleRadiusMeters);
    const double maximumLeadOffsetMeters =
        std::clamp(sanitizeFiniteScalar(parameters.maximumLeadOffsetMeters, 0.0), 0.0, maximumPermittedLeadMeters);
    const double lookaheadSeconds = std::max(sanitizeFiniteScalar(parameters.lookaheadSeconds, 0.0), 0.0);
    const double stationarySpeedThresholdMetersPerSecond =
        std::max(sanitizeFiniteScalar(parameters.stationarySpeedThresholdMetersPerSecond,
                                      predictiveStreamingDefaultStationarySpeedMetersPerSecond),
                 1.0e-4);
    const double cruiseSpeedReferenceMetersPerSecond =
        std::max(sanitizeFiniteScalar(parameters.cruiseSpeedReferenceMetersPerSecond,
                                      predictiveStreamingDefaultCruiseSpeedMetersPerSecond),
                 stationarySpeedThresholdMetersPerSecond + 1.0e-3);
    const double forwardElongationMultiplier =
        std::max(sanitizeFiniteScalar(parameters.forwardElongationMultiplier,
                                      predictiveStreamingDefaultForwardElongationMultiplier),
                 1.0);
    const double trailingShrinkMultiplier = std::clamp(
        sanitizeFiniteScalar(parameters.trailingShrinkMultiplier, predictiveStreamingDefaultTrailingShrinkMultiplier),
        0.1, 1.0);
    const double lateralScaleMultiplier = std::clamp(
        sanitizeFiniteScalar(parameters.lateralScaleMultiplier, predictiveStreamingDefaultLateralScaleMultiplier), 0.1,
        2.0);
    const double viewDirectionBlendWeight = std::clamp(
        sanitizeFiniteScalar(parameters.viewDirectionBlendWeight, predictiveStreamingDefaultViewDirectionBlendWeight),
        0.0, 0.5);
    const double stationaryViewBiasFraction =
        std::clamp(sanitizeFiniteScalar(parameters.stationaryViewBiasFraction, 0.0), 0.0, 1.0);

    const double rawSpeedMetersPerSecond = glm::length(safeVelocity);
    const double speedMetersPerSecond = std::min(sanitizeFiniteScalar(rawSpeedMetersPerSecond, 0.0),
                                                 predictiveStreamingMaximumSanitizedSpeedMetersPerSecond);

    glm::dvec3 velocityDirectionUnit{1.0, 0.0, 0.0};
    const bool hasVelocityDirection = tryNormalizeVector(safeVelocity, velocityDirectionUnit);
    glm::dvec3 forwardDirectionUnit{1.0, 0.0, 0.0};
    const bool hasForwardDirection = tryNormalizeVector(safeForward, forwardDirectionUnit);

    const double velocityActivation =
        evaluateSmoothStep(0.0, stationarySpeedThresholdMetersPerSecond, speedMetersPerSecond);
    const double velocityStretch =
        std::clamp((speedMetersPerSecond - stationarySpeedThresholdMetersPerSecond) /
                       (cruiseSpeedReferenceMetersPerSecond - stationarySpeedThresholdMetersPerSecond),
                   0.0, 1.0);

    glm::dvec3 travelAxisUnit{1.0, 0.0, 0.0};
    bool directionalActive = false;
    if (hasVelocityDirection && velocityActivation > 0.0) {
        if (hasForwardDirection && viewDirectionBlendWeight > 0.0) {
            // Attenuate view blending to zero when looking strictly backward against travel velocity so opposite
            // velocity and look directions can never cancel to a zero vector during sudden turns or rear-view flight.
            const double directionalAlignment =
                std::clamp(glm::dot(velocityDirectionUnit, forwardDirectionUnit), -1.0, 1.0);
            const double effectiveViewWeight = viewDirectionBlendWeight * (0.5 + 0.5 * directionalAlignment);
            const glm::dvec3 blendedAxis = velocityDirectionUnit + forwardDirectionUnit * effectiveViewWeight;
            if (!tryNormalizeVector(blendedAxis, travelAxisUnit)) {
                travelAxisUnit = velocityDirectionUnit;
            }
        } else {
            travelAxisUnit = velocityDirectionUnit;
        }
        directionalActive =
            (velocityStretch > 0.0 || speedMetersPerSecond * lookaheadSeconds * velocityActivation > 0.0);
    } else if (hasForwardDirection) {
        travelAxisUnit = forwardDirectionUnit;
        directionalActive = (stationaryViewBiasFraction > 0.0);
    }

    const double effectiveStretch =
        hasForwardDirection ? std::max(velocityStretch, stationaryViewBiasFraction) : velocityStretch;
    const double velocityLeadMeters = speedMetersPerSecond * lookaheadSeconds * velocityActivation;
    const double stationaryViewLeadMeters =
        hasForwardDirection ? (maximumLeadOffsetMeters * stationaryViewBiasFraction) : 0.0;
    const double leadDistanceMeters =
        directionalActive ? std::min(std::max(velocityLeadMeters, stationaryViewLeadMeters), maximumLeadOffsetMeters)
                          : 0.0;
    const glm::dvec3 leadOffsetMeters = travelAxisUnit * leadDistanceMeters;

    const double forwardSemiAxisMeters =
        std::max(baseRadiusMeters * (1.0 + (forwardElongationMultiplier - 1.0) * effectiveStretch),
                 predictiveStreamingMinimumRadiusMeters);
    const double trailingSemiAxisMeters =
        std::max({baseRadiusMeters * (1.0 + (trailingShrinkMultiplier - 1.0) * effectiveStretch),
                  safetyBubbleRadiusMeters, predictiveStreamingMinimumRadiusMeters});
    const double lateralSemiAxisMeters =
        std::max({baseRadiusMeters * (1.0 + (lateralScaleMultiplier - 1.0) * effectiveStretch),
                  safetyBubbleRadiusMeters, predictiveStreamingMinimumRadiusMeters});

    return PredictiveStreamingFocus{
        .observerPositionMeters = safeObserverPosition,
        .focusCenterMeters = safeObserverPosition + leadOffsetMeters,
        .leadOffsetMeters = leadOffsetMeters,
        .travelAxisUnit = travelAxisUnit,
        .speedMetersPerSecond = speedMetersPerSecond,
        .speedStretchFactor = effectiveStretch,
        .baseRadiusMeters = baseRadiusMeters,
        .safetyBubbleRadiusMeters = safetyBubbleRadiusMeters,
        .forwardSemiAxisMeters = forwardSemiAxisMeters,
        .trailingSemiAxisMeters = trailingSemiAxisMeters,
        .lateralSemiAxisMeters = lateralSemiAxisMeters,
        .directionalActive = directionalActive,
    };
}

PredictiveStreamingFocus predictStreamingFocusHorizontal(glm::dvec2 observerChartMeters,
                                                         glm::dvec2 observerVelocityMetersPerSecond,
                                                         glm::dvec2 observerForwardDirection,
                                                         const PredictiveStreamingParameters& parameters) noexcept {
    return predictStreamingFocus(glm::dvec3{observerChartMeters.x, 0.0, observerChartMeters.y},
                                 glm::dvec3{observerVelocityMetersPerSecond.x, 0.0, observerVelocityMetersPerSecond.y},
                                 glm::dvec3{observerForwardDirection.x, 0.0, observerForwardDirection.y}, parameters);
}

DirectionalStreamingPriority evaluateDirectionalStreamingPriority(const PredictiveStreamingFocus& focus,
                                                                  glm::dvec3 candidatePositionMeters) noexcept {
    const glm::dvec3 safeCandidate = sanitizeFiniteVector(candidatePositionMeters);
    const glm::dvec3 offsetMeters = safeCandidate - focus.observerPositionMeters;
    const double radialSquaredMeters = std::max(glm::dot(offsetMeters, offsetMeters), 0.0);
    const double radialDistanceMeters = std::sqrt(radialSquaredMeters);
    const double longitudinalOffsetMeters = glm::dot(offsetMeters, focus.travelAxisUnit);
    const double lateralSquaredMeters =
        std::max(radialSquaredMeters - longitudinalOffsetMeters * longitudinalOffsetMeters, 0.0);

    const double longitudinalSemiAxisMeters =
        std::max((longitudinalOffsetMeters >= 0.0) ? focus.forwardSemiAxisMeters : focus.trailingSemiAxisMeters,
                 predictiveStreamingMinimumRadiusMeters);
    const double lateralSemiAxisMeters = std::max(focus.lateralSemiAxisMeters, predictiveStreamingMinimumRadiusMeters);

    const double normalizedLongitudinal = longitudinalOffsetMeters / longitudinalSemiAxisMeters;
    const double normalizedLateralSquared = lateralSquaredMeters / (lateralSemiAxisMeters * lateralSemiAxisMeters);
    const double normalizedEllipsoidDistanceSquared =
        std::max(normalizedLongitudinal * normalizedLongitudinal + normalizedLateralSquared, 0.0);
    const double normalizedEllipsoidDistance = std::sqrt(normalizedEllipsoidDistanceSquared);

    const bool insideSafetyBubble = (focus.safetyBubbleRadiusMeters > 0.0)
                                        ? (radialDistanceMeters <= focus.safetyBubbleRadiusMeters)
                                        : (radialDistanceMeters <= predictiveStreamingDirectionEpsilon);

    double priorityScore = 0.0;
    double evictionUrgencyScore = 0.0;
    if (insideSafetyBubble) {
        const double safetyRadiusFraction =
            (focus.safetyBubbleRadiusMeters > 0.0)
                ? std::clamp(radialDistanceMeters / focus.safetyBubbleRadiusMeters, 0.0, 1.0)
                : 0.0;
        priorityScore = 2.0 - safetyRadiusFraction;
        evictionUrgencyScore = -(2.0 - safetyRadiusFraction);
    } else {
        priorityScore = 1.0 / (1.0 + normalizedEllipsoidDistanceSquared);
        evictionUrgencyScore = normalizedEllipsoidDistance;
    }

    return DirectionalStreamingPriority{
        .radialDistanceMeters = radialDistanceMeters,
        .longitudinalOffsetMeters = longitudinalOffsetMeters,
        .normalizedEllipsoidDistance = normalizedEllipsoidDistance,
        .priorityScore = priorityScore,
        .evictionUrgencyScore = evictionUrgencyScore,
        .insideSafetyBubble = insideSafetyBubble,
        .insidePredictiveEllipsoid = normalizedEllipsoidDistance <= 1.0,
    };
}

DirectionalStreamingPriority evaluateDirectionalStreamingPriorityHorizontal(const PredictiveStreamingFocus& focus,
                                                                            glm::dvec2 candidateChartMeters) noexcept {
    return evaluateDirectionalStreamingPriority(focus, glm::dvec3{candidateChartMeters.x, 0.0, candidateChartMeters.y});
}

} // namespace derivean::engine::predictiveStreaming
