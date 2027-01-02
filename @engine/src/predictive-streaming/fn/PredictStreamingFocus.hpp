#pragma once

#include "predictive-streaming/schema/DirectionalStreamingPriority.hpp"
#include "predictive-streaming/schema/PredictiveStreamingFocus.hpp"
#include "predictive-streaming/schema/PredictiveStreamingParameters.hpp"

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::predictiveStreaming {

// Computes the canonical asymmetric velocity- and view-predictive streaming focus in 3D chart space
// (X = east, Y = elevation, Z = south). Strictly deterministic, finite, and branchless-safe even under NaN/Inf,
// sudden 180-degree turns, or extreme speed spikes.
[[nodiscard]] PredictiveStreamingFocus predictStreamingFocus(glm::dvec3 observerPositionMeters,
                                                             glm::dvec3 observerVelocityMetersPerSecond,
                                                             glm::dvec3 observerForwardDirection,
                                                             const PredictiveStreamingParameters& parameters) noexcept;

// Horizontal 2D chart-space convenience overload mapping (east, south) -> (east, 0, south).
[[nodiscard]] PredictiveStreamingFocus predictStreamingFocusHorizontal(
    glm::dvec2 observerChartMeters, glm::dvec2 observerVelocityMetersPerSecond, glm::dvec2 observerForwardDirection,
    const PredictiveStreamingParameters& parameters) noexcept;

// Evaluates loading priority and eviction urgency for a 3D candidate position against an asymmetric streaming focus.
// Candidates inside safetyBubbleRadiusMeters around the observer always outrank outside candidates and resist eviction.
[[nodiscard]] DirectionalStreamingPriority evaluateDirectionalStreamingPriority(
    const PredictiveStreamingFocus& focus, glm::dvec3 candidatePositionMeters) noexcept;

// Horizontal 2D chart-space convenience overload mapping (east, south) -> (east, 0, south).
[[nodiscard]] DirectionalStreamingPriority evaluateDirectionalStreamingPriorityHorizontal(
    const PredictiveStreamingFocus& focus, glm::dvec2 candidateChartMeters) noexcept;

} // namespace derivean::engine::predictiveStreaming
